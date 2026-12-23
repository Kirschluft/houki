//! Reading and writing text files, plain or compressed: what every input
//! (VCF, map, iHS outputs) and output (.out, .norm, .windows, log tables)
//! shares.

use crate::output::{BGZF_EOF, bgzf};
use flate2::bufread::MultiGzDecoder;
use flate2::{Decompress, FlushDecompress, Status};
use std::fmt;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Arc, Mutex};

/// Text buffers handed back for reuse. Inflating a batch writes into a
/// buffer taken from here, and the batch's text goes back here once nothing
/// refers to it any more (`Pooled`), so the buffers of a run are allocated
/// once instead of once per batch: freeing them from one thread and
/// allocating them on another made glibc return and map them again, and the
/// fresh pages faulted in (at 1M haplotypes, 15M page faults and a fifth of
/// the load's CPU time in the kernel).
pub struct Recycle {
    free: Mutex<Vec<Vec<u8>>>,
    /// Most buffers kept; more are freed.
    keep: usize,
}

impl Recycle {
    pub fn new(keep: usize) -> Arc<Recycle> {
        Arc::new(Recycle {
            free: Mutex::new(Vec::new()),
            keep,
        })
    }

    /// A buffer of `n` bytes, their content unspecified (a reused buffer
    /// keeps its old text; only bytes beyond its old length are zeroed).
    pub fn take(&self, n: usize) -> Vec<u8> {
        let mut b = self.free.lock().unwrap().pop().unwrap_or_default();
        b.resize(n, 0);
        b
    }

    pub fn give(&self, b: Vec<u8>) {
        if b.capacity() == 0 {
            return;
        }
        let mut free = self.free.lock().unwrap();
        if free.len() < self.keep {
            free.push(b);
        }
    }
}

/// Text that goes back to its `Recycle` when dropped (if it has one).
pub struct Pooled {
    text: Vec<u8>,
    pool: Option<Arc<Recycle>>,
}

impl Pooled {
    pub fn new(text: Vec<u8>, pool: Option<Arc<Recycle>>) -> Pooled {
        Pooled { text, pool }
    }
}

impl std::ops::Deref for Pooled {
    type Target = [u8];
    fn deref(&self) -> &[u8] {
        &self.text
    }
}

impl Drop for Pooled {
    fn drop(&mut self) {
        if let Some(pool) = &self.pool {
            pool.give(std::mem::take(&mut self.text));
        }
    }
}

/// A path that names something other than a regular file or a directory
/// (`/dev/null`, a pipe): outputs go to it as they are, without a suffix.
pub fn is_special(path: &str) -> bool {
    std::fs::metadata(path).is_ok_and(|m| !m.is_file() && !m.is_dir())
}

/// Open text for reading: plain, or gzip/bgzip (told by its first bytes, so
/// a name need not end in .gz); `-` is standard input.
pub fn open_input(path: &str) -> std::io::Result<Box<dyn TextIn>> {
    open_input_threads(path, 1)
}

/// `open_input`, decompressing BGZF on up to `threads` threads. Plain gzip,
/// which cannot be split, is read on one.
pub fn open_input_threads(path: &str, threads: usize) -> std::io::Result<Box<dyn TextIn>> {
    let raw: Box<dyn Read + Send> = if path == "-" {
        Box::new(std::io::stdin())
    } else {
        let mut file = File::open(path)?;
        if threads > 1 && is_plain_file(&file)? {
            return Ok(Box::new(ParallelText::plain(file, threads)?));
        }
        check_bgzf_end(&file)?;
        if cfg!(windows) {
            use std::io::{Seek, SeekFrom};
            file.seek(SeekFrom::Start(0))?;
        }
        Box::new(file)
    };
    open_reader(raw, threads)
}

/// A bgzip file on disk must end with the empty block bgzip writes last.
/// Without it the file was cut short at a block boundary, which reads as a
/// clean end: every row up to there would be scored and nothing would say
/// that the rest is missing. A pipe cannot be checked this way.
fn check_bgzf_end(file: &File) -> std::io::Result<()> {
    let meta = file.metadata()?;
    let mut head = [0u8; 18];
    if !meta.is_file() || meta.len() < 18 {
        return Ok(());
    }
    read_exact_at(file, &mut head, 0)?;
    if !is_bgzf(&head) {
        return Ok(());
    }
    let mut tail = [0u8; 28];
    if meta.len() >= 28 {
        read_exact_at(file, &mut tail, meta.len() - 28)?;
    }
    if tail != BGZF_EOF {
        return Err(bad(
            "the file does not end with bgzip's end-of-file block, so it is cut short \
             (an interrupted copy or download?). If it is whole, compress it again with bgzip",
        ));
    }
    Ok(())
}

/// Is `file` a regular file of plain text (not gzip), which workers can read
/// in ranges?
fn is_plain_file(file: &File) -> std::io::Result<bool> {
    if !file.metadata()?.is_file() {
        return Ok(false);
    }
    if file.metadata()?.len() < 2 {
        return Ok(true);
    }
    let mut head = [0u8; 2];
    read_exact_at(file, &mut head, 0)?;
    Ok(head != [0x1f, 0x8b])
}

/// Fill `buf` from `file` at byte `offset`. Workers share one file this
/// way. On Unix the file's cursor stays where it is; on Windows the read
/// moves it, so a caller that goes on to read `file` in sequence rewinds it.
#[cfg(unix)]
fn read_exact_at(file: &File, buf: &mut [u8], offset: u64) -> std::io::Result<()> {
    std::os::unix::fs::FileExt::read_exact_at(file, buf, offset)
}

#[cfg(windows)]
fn read_exact_at(file: &File, mut buf: &mut [u8], mut offset: u64) -> std::io::Result<()> {
    use std::io::{Error, ErrorKind};
    use std::os::windows::fs::FileExt;
    while !buf.is_empty() {
        match file.seek_read(buf, offset) {
            Ok(0) => return Err(Error::from(ErrorKind::UnexpectedEof)),
            Ok(n) => {
                buf = &mut buf[n..];
                offset += n as u64;
            }
            Err(e) if e.kind() == ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(())
}

/// `open_input_threads` on a reader: a file, standard input, or a bgzip file
/// positioned at the start of one of its blocks.
pub fn open_reader(raw: Box<dyn Read + Send>, threads: usize) -> std::io::Result<Box<dyn TextIn>> {
    let mut r = BufReader::with_capacity(1 << 20, raw);
    let head = r.fill_buf()?;
    Ok(if threads > 1 && is_bgzf(head) {
        Box::new(ParallelText::new(r, threads))
    } else if head.starts_with(&[0x1f, 0x8b]) {
        // bgzip is a series of gzip members; MultiGzDecoder reads them all.
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(r)))
    } else {
        Box::new(r)
    })
}

/// Is the file at `path` bgzip-compressed (told by its first block header)?
pub fn file_is_bgzf(path: &str) -> bool {
    let mut head = [0u8; 18];
    File::open(path).is_ok_and(|mut f| f.read_exact(&mut head).is_ok() && is_bgzf(&head))
}

/// A bgzip file from the BGZF virtual offset `at` on (a block's file offset
/// in the upper 48 bits, the offset in its text in the lower 16), with
/// `head` read before it: a VCF's header, then its rows from an index's
/// offset.
pub fn open_at(
    path: &str,
    at: u64,
    head: Vec<u8>,
    threads: usize,
) -> std::io::Result<Box<dyn TextIn>> {
    use std::io::{Seek, SeekFrom};
    let mut f = File::open(path)?;
    check_bgzf_end(&f)?;
    f.seek(SeekFrom::Start(at >> 16))?;
    let mut body = open_reader(Box::new(f), threads)?;
    let mut skip = (at & 0xffff) as usize;
    while skip > 0 {
        let n = body.fill_buf()?.len().min(skip);
        if n == 0 {
            return Err(bad("the index points past the end of a block"));
        }
        body.consume(n);
        skip -= n;
    }
    Ok(Box::new(Prefixed { head, pos: 0, body }))
}

/// `head`, then `body`.
struct Prefixed {
    head: Vec<u8>,
    pos: usize,
    body: Box<dyn TextIn>,
}

impl Read for Prefixed {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let text = self.fill_buf()?;
        let n = buf.len().min(text.len());
        buf[..n].copy_from_slice(&text[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl BufRead for Prefixed {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        if self.pos < self.head.len() {
            Ok(&self.head[self.pos..])
        } else {
            self.body.fill_buf()
        }
    }
    fn consume(&mut self, n: usize) {
        if self.pos < self.head.len() {
            self.pos = (self.pos + n).min(self.head.len());
        } else {
            self.body.consume(n)
        }
    }
}

impl TextIn for Prefixed {
    fn set_text_batch(&mut self, bytes: usize) {
        self.body.set_text_batch(bytes)
    }
    fn take_batches(&mut self) -> Option<Batches> {
        let mut b = self.body.take_batches()?;
        if self.pos < self.head.len() {
            let start = std::mem::replace(&mut self.pos, 0);
            b.text.insert(0, (std::mem::take(&mut self.head), start));
        }
        Some(b)
    }
}

/// A BGZF block header: gzip with FEXTRA, and a `BC` subfield first.
fn is_bgzf(head: &[u8]) -> bool {
    head.len() >= 18 && head[..4] == [0x1f, 0x8b, 8, 4] && head[12..14] == *b"BC"
}

/// Decompressed bytes per task, by default ~1 MiB: one worker inflates a
/// batch and parses the rows in it.
///
/// A row split between batches is copied to be joined, so a batch narrower
/// than a few rows copies much of the text (at 1M haplotypes a row is
/// ~2 MB). So `set_text_batch` raises this once the row width is known
/// (`parse_text`); small panels keep the default.
pub const BGZF_TEXT_BATCH: usize = 1 << 20;

/// Bytes of a plain file per task, by default: as `BGZF_TEXT_BATCH`.
const PLAIN_TEXT_BATCH: usize = BGZF_TEXT_BATCH;

/// Most blocks in one batch, whatever the byte target asks for.
const BGZF_MAX_BLOCKS: usize = 2048;
/// The most text a BGZF block holds.
const BGZF_MAX_TEXT: usize = 1 << 16;

/// Most bytes of decompressed text in flight at once, which bounds how far
/// `set_text_batch` may raise the target.
const BGZF_IN_FLIGHT_BUDGET: usize = 512 << 20;

/// What the block reader hands on: a batch of whole compressed blocks, a
/// range of a plain file for the worker to read, or why it could not read
/// the next one.
pub enum Batch {
    Blocks(Vec<Vec<u8>>),
    Range(Arc<File>, u64, usize),
    Failed(std::io::Error),
}

impl Batch {
    /// The batch's text, in a buffer from `recycle`: inflated, or read.
    pub fn into_text(self, recycle: &Recycle) -> std::io::Result<Vec<u8>> {
        match self {
            Batch::Blocks(blocks) => inflate_blocks(&blocks, recycle),
            Batch::Range(file, at, len) => {
                let mut text = recycle.take(len);
                read_exact_at(&file, &mut text, at)?;
                Ok(text)
            }
            Batch::Failed(e) => Err(e),
        }
    }
}

/// Input split into batches that workers turn into text on their own
/// (`TextIn::take_batches`, `Batch::into_text`): BGZF in batches of whole
/// blocks, each of which inflates on its own, or a plain file in byte
/// ranges. A reader thread splits BGZF into blocks (each says how long it
/// is), or a plain file into ranges;
/// batches read ahead are bounded by tokens: the reader takes one per batch
/// and the consumer returns it once the batch is done with, so memory is
/// bounded. If the consumer stops early (a `--chrom` that ends, an error),
/// dropping its end closes the channels and the reader ends.
///
/// Read as text (`BufRead`, for the header), batches are inflated on the
/// calling thread, one at a time.
pub struct ParallelText {
    /// The batches and their tokens, until `take_batches` hands them over.
    source: Option<(Receiver<Batch>, SyncSender<()>)>,
    /// Decompressed bytes the block reader aims for per batch; `set_text_batch`
    /// raises it, and the reader picks the new value up on its next batch.
    target: Arc<AtomicUsize>,
    /// The least `set_text_batch` sets.
    floor: usize,
    in_flight: usize,
    text: Vec<u8>,
    pos: usize,
    failed: bool,
    recycle: Arc<Recycle>,
}

/// What `TextIn::take_batches` hands over.
pub struct Batches {
    /// Text already inflated, to come before the batches, each with where in
    /// its buffer it starts.
    pub text: Vec<(Vec<u8>, usize)>,
    /// The rest of the input, in file order.
    pub batches: Receiver<Batch>,
    /// One to send back for each batch received, once done with it.
    pub tokens: SyncSender<()>,
    /// Where to take inflated text from and give it back to.
    pub recycle: Arc<Recycle>,
}

impl ParallelText {
    /// BGZF from `input`, for `threads` workers.
    pub fn new(input: impl Read + Send + 'static, threads: usize) -> ParallelText {
        ParallelText::with_batch(input, threads, BGZF_TEXT_BATCH)
    }

    /// `new` with batches of `bytes` of text at first (tests: small batches).
    pub fn with_batch(
        input: impl Read + Send + 'static,
        threads: usize,
        bytes: usize,
    ) -> ParallelText {
        let mut input = input;
        ParallelText::from_source(threads, bytes, move |want| {
            match read_blocks(&mut input, want) {
                Ok((blocks, end)) => (Batch::Blocks(blocks), end),
                Err(e) => (Batch::Failed(e), true),
            }
        })
    }

    /// A plain text file in batches of byte ranges, which the workers read
    /// themselves (`Batch::into_text`): one reader thread copying the text
    /// from the page cache was the load's ceiling on plain VCFs (1.8 GB:
    /// 0.40 s at 44 threads against 0.75 s at one).
    pub fn plain(file: File, threads: usize) -> std::io::Result<ParallelText> {
        ParallelText::plain_with_batch(file, threads, PLAIN_TEXT_BATCH)
    }

    /// `plain` with batches of `bytes` at first (tests: small batches).
    pub fn plain_with_batch(
        file: File,
        threads: usize,
        bytes: usize,
    ) -> std::io::Result<ParallelText> {
        let len = file.metadata()?.len();
        let file = Arc::new(file);
        let mut at = 0u64;
        Ok(ParallelText::from_source(threads, bytes, move |want| {
            let n = (want as u64).min(len - at);
            let batch = Batch::Range(Arc::clone(&file), at, n as usize);
            at += n;
            (batch, at == len)
        }))
    }

    /// Batches from `next(target bytes)`, which says whether it gave the
    /// last, read ahead on a thread of its own.
    fn from_source(
        threads: usize,
        bytes: usize,
        mut next: impl FnMut(usize) -> (Batch, bool) + Send + 'static,
    ) -> ParallelText {
        // Twice the workers: tokens come back in file order, so a slow batch
        // holds the ones after it, and the workers need others to go on with.
        let in_flight = 2 * threads + 2;
        let target = Arc::new(AtomicUsize::new(bytes));
        let reader_target = Arc::clone(&target);
        let (tokens, token_rx) = sync_channel::<()>(in_flight);
        for _ in 0..in_flight {
            tokens.send(()).unwrap();
        }
        let (batch_tx, batches) = sync_channel::<Batch>(in_flight);
        std::thread::spawn(move || {
            while token_rx.recv().is_ok() {
                let (batch, end) = next(reader_target.load(Ordering::Relaxed));
                if batch_tx.send(batch).is_err() || end {
                    return;
                }
            }
        });
        // Alive at once at most: the batches in flight, and per worker one
        // being parsed and one row being joined.
        let recycle = Recycle::new(in_flight + 2 * threads);
        ParallelText {
            source: Some((batches, tokens)),
            target,
            floor: bytes,
            in_flight,
            text: Vec::new(),
            pos: 0,
            failed: false,
            recycle,
        }
    }

    /// Make the current text non-empty unless the input has ended.
    fn refill(&mut self) -> std::io::Result<()> {
        while self.pos == self.text.len() && !self.failed {
            let Some((batches, tokens)) = &self.source else {
                return Ok(());
            };
            let Ok(batch) = batches.recv() else {
                return Ok(()); // the end
            };
            let text = batch.into_text(&self.recycle);
            let _ = tokens.send(());
            match text {
                Ok(text) => {
                    let old = std::mem::replace(&mut self.text, text);
                    self.recycle.give(old);
                    self.pos = 0;
                }
                Err(e) => {
                    self.failed = true;
                    return Err(e);
                }
            }
        }
        Ok(())
    }
}

impl Read for ParallelText {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let text = self.fill_buf()?;
        let n = buf.len().min(text.len());
        buf[..n].copy_from_slice(&text[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl BufRead for ParallelText {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        self.refill()?;
        Ok(&self.text[self.pos..])
    }
    fn consume(&mut self, n: usize) {
        self.pos = (self.pos + n).min(self.text.len());
    }
}

impl TextIn for ParallelText {
    /// Raise the batch target, bounded by the in-flight budget so that wide
    /// rows cannot turn into gigabytes of buffered text. Never lowers it.
    fn set_text_batch(&mut self, bytes: usize) {
        let cap = (BGZF_IN_FLIGHT_BUDGET / self.in_flight).max(self.floor);
        let want = bytes.min(cap).max(self.floor);
        self.target.fetch_max(want, Ordering::Relaxed);
    }

    fn take_batches(&mut self) -> Option<Batches> {
        if self.failed {
            return None;
        }
        let (batches, tokens) = self.source.take()?;
        let mut text = Vec::new();
        if self.pos < self.text.len() {
            let start = std::mem::replace(&mut self.pos, 0);
            text.push((std::mem::take(&mut self.text), start));
        }
        Some(Batches {
            text,
            batches,
            tokens,
            recycle: Arc::clone(&self.recycle),
        })
    }
}

/// The first and last line end of `s`.
pub fn lines_in(s: &[u8]) -> Option<(usize, usize)> {
    find_newline(s).map(|f| (f, rfind_newline(s).unwrap()))
}

/// Bytes compared per step by the newline searches: a fixed-size chunk
/// reduced with `|` compiles to vector compares, where a byte loop does one
/// byte per cycle (at 1M haplotypes, 2 MB rows, a byte loop on the thread
/// that cuts text at line ends held the whole load at ~10 GB/s).
const NL_CHUNK: usize = 64;

/// The first `\n` in `s`.
pub fn find_newline(s: &[u8]) -> Option<usize> {
    let (chunks, _) = s.as_chunks::<NL_CHUNK>();
    let at = chunks
        .iter()
        .position(|c| c.iter().fold(false, |any, &b| any | (b == b'\n')))
        .unwrap_or(chunks.len())
        * NL_CHUNK;
    s[at..].iter().position(|&b| b == b'\n').map(|i| at + i)
}

/// The last `\n` in `s`.
pub fn rfind_newline(s: &[u8]) -> Option<usize> {
    let (_, chunks) = s.as_rchunks::<NL_CHUNK>();
    // Whole chunks after the last one holding a line end (all of them: none).
    let skip = chunks
        .iter()
        .rev()
        .position(|c| c.iter().fold(false, |any, &b| any | (b == b'\n')))
        .unwrap_or(chunks.len());
    s[..s.len() - skip * NL_CHUNK]
        .iter()
        .rposition(|&b| b == b'\n')
}

/// Text input that may also hand over the rest of itself as batches that
/// workers turn into text on their own (`ParallelText`: BGZF blocks, ranges
/// of a plain file); other input is read as a stream.
pub trait TextIn: BufRead + Send {
    /// Ask for pieces of about `bytes` at a time. A reader that batches its
    /// input uses this once the caller knows how wide a row is, so that a
    /// piece holds whole lines; one that does not may ignore it.
    fn set_text_batch(&mut self, _bytes: usize) {}

    /// The rest of the input as batches, for a consumer that turns them into
    /// text on its own workers; None if this reader has none (gzip,
    /// standard input). The reader is at its end afterwards.
    fn take_batches(&mut self) -> Option<Batches> {
        None
    }
}

impl<R: Read + Send> TextIn for BufReader<R> {}
impl TextIn for &[u8] {}
impl<T: TextIn + ?Sized> TextIn for Box<T> {
    fn set_text_batch(&mut self, bytes: usize) {
        (**self).set_text_batch(bytes)
    }
    fn take_batches(&mut self) -> Option<Batches> {
        (**self).take_batches()
    }
}

/// Any `BufRead` as `TextIn`, copying.
pub struct Copying<R>(pub R);

impl<R: BufRead> Read for Copying<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        self.0.read(buf)
    }
}
impl<R: BufRead> BufRead for Copying<R> {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        self.0.fill_buf()
    }
    fn consume(&mut self, n: usize) {
        self.0.consume(n)
    }
}
impl<R: BufRead + Send> TextIn for Copying<R> {}

fn bad(what: &str) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::InvalidData, format!("BGZF: {what}"))
}

/// Whole blocks until their text reaches `target` bytes (at least one block,
/// at most `BGZF_MAX_BLOCKS`), and whether the input ended. Each block's last
/// four bytes are its ISIZE, so the text is counted without inflating it.
fn read_blocks(input: &mut impl Read, target: usize) -> std::io::Result<(Vec<Vec<u8>>, bool)> {
    let mut blocks = Vec::new();
    let mut text = 0usize;
    while text < target.max(1) && blocks.len() < BGZF_MAX_BLOCKS {
        let mut head = [0u8; 12];
        match read_full(input, &mut head)? {
            0 => return Ok((blocks, true)),
            12 => {}
            _ => return Err(bad("truncated block header")),
        }
        if head[..4] != [0x1f, 0x8b, 8, 4] {
            return Err(bad(
                "not a BGZF block (a plain gzip member in a bgzip file?)",
            ));
        }
        let xlen = u16::from_le_bytes([head[10], head[11]]) as usize;
        let mut extra = vec![0u8; xlen];
        if read_full(input, &mut extra)? != xlen {
            return Err(bad("truncated extra field"));
        }
        // Subfields: SI1 SI2 SLEN(2) data; BSIZE is the BC subfield.
        let mut bsize = None;
        let mut i = 0;
        while i + 4 <= xlen {
            let slen = u16::from_le_bytes([extra[i + 2], extra[i + 3]]) as usize;
            if extra[i..i + 2] == *b"BC" && slen == 2 && i + 6 <= xlen {
                bsize = Some(u16::from_le_bytes([extra[i + 4], extra[i + 5]]) as usize);
            }
            i += 4 + slen;
        }
        let total = bsize.ok_or_else(|| bad("no BC subfield"))? + 1;
        let rest = total
            .checked_sub(12 + xlen + 8)
            .ok_or_else(|| bad("block size too small"))?
            + 8;
        let mut block = vec![0u8; rest];
        if read_full(input, &mut block)? != rest {
            return Err(bad("truncated block"));
        }
        let isize_bytes = &block[block.len() - 4..];
        let isize = u32::from_le_bytes(isize_bytes.try_into().unwrap()) as usize;
        // The format's limit; the length is also what `inflate_blocks`
        // reserves, so a corrupt one must not be believed.
        if isize > BGZF_MAX_TEXT {
            return Err(bad("block text longer than 64 KiB"));
        }
        text += isize;
        blocks.push(block);
    }
    Ok((blocks, false))
}

/// Read until `buf` is full or the input ends; the bytes read.
fn read_full(input: &mut impl Read, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match input.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

/// Inflate blocks (deflate data, then CRC32 and length of the text) and
/// join their text, in a buffer from `recycle`.
///
/// Each block inflates into its own slice of one buffer sized up front.
/// Not `decompress_vec`: it zero-fills the vector's whole spare capacity on
/// every call, which over a batch of n blocks is quadratic -- at 1M
/// haplotypes (8 MB batches) memset was 44% of the run's CPU time.
pub fn inflate_blocks(blocks: &[Vec<u8>], recycle: &Recycle) -> std::io::Result<Vec<u8>> {
    let size = |b: &Vec<u8>| u32::from_le_bytes(b[b.len() - 4..].try_into().unwrap()) as usize;
    let mut text = recycle.take(blocks.iter().map(size).sum());
    let mut z = Decompress::new(false);
    let mut at = 0;
    for b in blocks {
        let (data, tail) = b.split_at(b.len() - 8);
        let want_crc = u32::from_le_bytes(tail[..4].try_into().unwrap());
        let out = &mut text[at..at + size(b)];
        z.reset(false);
        let before = z.total_out();
        let status = z.decompress(data, out, FlushDecompress::Finish);
        let written = (z.total_out() - before) as usize;
        match status {
            Ok(Status::StreamEnd) => {}
            // The slice is full and the data goes on: longer than ISIZE says.
            Ok(_) if written == out.len() => {
                return Err(bad("block length or CRC32 does not match"));
            }
            Ok(_) => return Err(bad("deflate data ends early")),
            Err(e) => return Err(bad(&e.to_string())),
        }
        let mut crc = flate2::Crc::new();
        crc.update(&out[..written]);
        if written != out.len() || crc.sum() != want_crc {
            return Err(bad("block length or CRC32 does not match"));
        }
        at += written;
    }
    Ok(text)
}

/// How an output's text is stored.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Encoding {
    Plain,
    /// BGZF, as bgzip writes it; see `output::bgzf`.
    Bgzf,
}

impl Encoding {
    /// Text as it goes into the file. Pieces encoded separately (on several
    /// threads) can be written one after another.
    pub fn encode(self, text: Vec<u8>) -> Vec<u8> {
        match self {
            Encoding::Plain => text,
            Encoding::Bgzf => bgzf(&text),
        }
    }
}

/// An output file, plain or BGZF. Writing through `Write` passes bytes as
/// they are (already encoded, as `write_ordered` gives them); `text` encodes
/// first. `finish` ends a BGZF file and flushes: call it, or the file may be
/// incomplete.
pub struct OutFile {
    w: BufWriter<File>,
    encoding: Encoding,
}

/// The outputs this process has created, for `created`.
static CREATED: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());

/// Every file `OutFile::create` has made in this process, in order. A run's
/// settings record lists only these: a file of the same name that an
/// earlier run left is not this run's.
pub fn created() -> Vec<String> {
    CREATED
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .clone()
}

impl OutFile {
    pub fn create(path: &str, encoding: Encoding) -> std::io::Result<OutFile> {
        let w = BufWriter::new(File::create(path)?);
        CREATED
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .push(path.to_string());
        Ok(OutFile { w, encoding })
    }

    pub fn encoding(&self) -> Encoding {
        self.encoding
    }

    /// Encode `text` and write it.
    pub fn text(&mut self, text: &str) -> std::io::Result<()> {
        let bytes = self.encoding.encode(text.as_bytes().to_vec());
        self.w.write_all(&bytes)
    }

    pub fn finish(mut self) -> std::io::Result<()> {
        if self.encoding == Encoding::Bgzf {
            self.w.write_all(&BGZF_EOF)?;
        }
        self.w.flush()
    }
}

impl Write for OutFile {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.w.write(buf)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.w.flush()
    }
}

/// A tab-separated table with a header, for the log.
#[derive(Clone, Debug)]
pub struct Table(String);

impl Table {
    pub fn new(columns: &[&str]) -> Table {
        Table(columns.join("\t") + "\n")
    }

    pub fn row<T: fmt::Display>(&mut self, cells: impl IntoIterator<Item = T>) {
        let cells: Vec<String> = cells.into_iter().map(|c| c.to_string()).collect();
        self.0 += &cells.join("\t");
        self.0.push('\n');
    }
}

impl fmt::Display for Table {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(&self.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_bgzip_file_cut_at_a_block_boundary_is_an_error() {
        // Three blocks and the end-of-file block. Cut after the second
        // block the file is well-formed gzip, and only the missing end
        // block says that rows are gone.
        let dir = std::env::temp_dir().join(format!("houki-bgzf-end-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let blocks: Vec<Vec<u8>> = ["a\n", "b\n", "c\n"]
            .iter()
            .map(|t| bgzf(t.as_bytes()))
            .collect();
        let whole = [blocks.concat(), BGZF_EOF.to_vec()].concat();
        let cut = blocks[..2].concat();
        let read = |name: &str, bytes: &[u8], threads: usize| {
            let path = dir.join(name);
            std::fs::write(&path, bytes).unwrap();
            let mut text = String::new();
            open_input_threads(path.to_str().unwrap(), threads)
                .and_then(|mut r| r.read_to_string(&mut text))
                .map(|_| text)
        };
        for threads in [1, 3] {
            assert_eq!(read("whole.gz", &whole, threads).unwrap(), "a\nb\nc\n");
            let e = read("cut.gz", &cut, threads).err().unwrap();
            assert_eq!(e.kind(), std::io::ErrorKind::InvalidData);
            assert!(e.to_string().contains("cut short"), "{e}");
            // Two whole files one after the other end with the second's block.
            let twice = [whole.clone(), whole.clone()].concat();
            assert_eq!(
                read("twice.gz", &twice, threads).unwrap(),
                "a\nb\nc\na\nb\nc\n"
            );
        }
        // Plain gzip has no such block and is read as before.
        use flate2::{Compression, write::GzEncoder};
        let mut e = GzEncoder::new(Vec::new(), Compression::default());
        e.write_all(b"a\nb\n").unwrap();
        assert_eq!(read("plain.gz", &e.finish().unwrap(), 1).unwrap(), "a\nb\n");
    }

    #[test]
    fn writes_and_reads_back_both_encodings() {
        let dir = std::env::temp_dir().join(format!("houki-textio-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (name, enc) in [("t.txt", Encoding::Plain), ("t.txt.gz", Encoding::Bgzf)] {
            let path = dir.join(name);
            let path = path.to_str().unwrap();
            let mut f = OutFile::create(path, enc).unwrap();
            f.text("head\n").unwrap();
            f.write_all(&f.encoding().encode(b"a\tb\n".to_vec()))
                .unwrap();
            f.finish().unwrap();
            let mut back = String::new();
            open_input(path).unwrap().read_to_string(&mut back).unwrap();
            assert_eq!(back, "head\na\tb\n", "{name}");
        }
        #[cfg(unix)]
        assert!(is_special("/dev/null"));
        assert!(!is_special(dir.to_str().unwrap()));
        let mut t = Table::new(&["chrom", "n"]);
        t.row(["1", "5"]);
        t.row([2, 7]);
        assert_eq!(t.to_string(), "chrom\tn\n1\t5\n2\t7\n");
    }

    /// Text of `n` lines that compresses unevenly, so blocks differ in size.
    fn sample(n: usize) -> Vec<u8> {
        let mut t = Vec::new();
        let mut x = 12345u64;
        for i in 0..n {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            t.extend_from_slice(
                format!("{i}\t{}\t{}\n", x >> 40, "ACGT".repeat((x % 7) as usize)).as_bytes(),
            );
        }
        t
    }

    fn bgzip(text: &[u8]) -> Vec<u8> {
        let mut z = bgzf(text);
        z.extend_from_slice(&BGZF_EOF);
        z
    }

    #[test]
    fn parallel_bgzf_reads_back_in_order() {
        // ~5 MB: several batches of 64 blocks, so order across workers matters.
        let text = sample(200_000);
        let z = bgzip(&text);
        for threads in [1, 2, 3, 8] {
            let mut back = Vec::new();
            ParallelText::new(std::io::Cursor::new(z.clone()), threads)
                .read_to_end(&mut back)
                .unwrap();
            assert!(back == text, "{threads} threads");
        }
        assert!(is_bgzf(&z));
    }

    #[test]
    fn parallel_bgzf_rejects_damage() {
        let z = bgzip(&sample(50_000));
        // A flipped bit in the first block's CRC.
        let mut crc = z.clone();
        let bsize = u16::from_le_bytes([z[16], z[17]]) as usize;
        crc[bsize + 1 - 8] ^= 1;
        // Cut in the middle of a block.
        let cut = z[..z.len() / 2 + 7].to_vec();
        // A text length beyond the format's 64 KiB (found by fuzzing: the
        // length was reserved before the data was read).
        let mut long = z.clone();
        long[bsize + 1 - 4..bsize + 1].copy_from_slice(&u32::MAX.to_le_bytes());
        for (what, bytes) in [("crc", crc), ("cut", cut), ("long", long)] {
            let mut back = Vec::new();
            let e = ParallelText::new(std::io::Cursor::new(bytes), 4)
                .read_to_end(&mut back)
                .expect_err(what);
            assert_eq!(e.kind(), std::io::ErrorKind::InvalidData, "{what}: {e}");
        }
    }

    #[test]
    fn parallel_bgzf_stops_when_dropped_early() {
        // The --chrom case: the parser stops reading long before the end.
        let z = bgzip(&sample(400_000));
        for _ in 0..20 {
            let mut r = ParallelText::new(std::io::Cursor::new(z.clone()), 4);
            let mut first = [0u8; 100];
            r.read_exact(&mut first).unwrap();
            assert!(first.starts_with(b"0\t"));
        }
    }

    #[test]
    fn threads_fall_back_for_plain_gzip_and_plain_text() {
        use flate2::{Compression, write::GzEncoder};
        let dir = std::env::temp_dir().join(format!("houki-bgzf-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let text = sample(30_000);
        let mut gz = GzEncoder::new(Vec::new(), Compression::fast());
        gz.write_all(&text).unwrap();
        for (name, bytes) in [
            ("plain.gz", gz.finish().unwrap()),
            ("b.gz", bgzip(&text)),
            ("t.txt", text.clone()),
        ] {
            let path = dir.join(name);
            std::fs::write(&path, bytes).unwrap();
            let mut back = Vec::new();
            open_input_threads(path.to_str().unwrap(), 6)
                .unwrap()
                .read_to_end(&mut back)
                .unwrap();
            assert!(back == text, "{name}");
        }
    }
}
