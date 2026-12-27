//! Reading and writing text files, plain or compressed: what every input
//! (VCF, map, iHS outputs) and output (.out, .norm, .windows, log tables)
//! shares.

use crate::inflate::table::{BitTable, Place};
use crate::inflate::{self, Inflater};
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
    /// keeps its old text; only bytes beyond its old length are zeroed). One
    /// too small is replaced: a new one comes zeroed from the allocator.
    pub fn take(&self, n: usize) -> Vec<u8> {
        let mut b = self.free.lock().unwrap().pop().unwrap_or_default();
        if b.capacity() < n {
            return vec![0; n];
        }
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
        // The reader takes large pieces itself (`BlockReader`): after what is
        // buffered, straight from the input.
        let head = std::io::Cursor::new(head.to_vec());
        Box::new(ParallelText::new(head.chain(r.into_inner()), threads))
    } else if is_bgzf(head) {
        Box::new(BlockText::new(r))
    } else if head.starts_with(&[0x1f, 0x8b]) {
        // Gzip may be several members one after another; all are read.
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
    fn set_row_len(&mut self, bytes: usize) {
        self.body.set_row_len(bytes)
    }
    fn next_raw(&mut self) -> std::io::Result<Raw<'_>> {
        if self.pos < self.head.len() {
            let start = std::mem::replace(&mut self.pos, self.head.len());
            return Ok(Raw::Text(&self.head[start..]));
        }
        self.body.next_raw()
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
/// ~2 MB). So `set_row_len` raises this once the row width is known
/// (`parse_routed`); small panels keep the default.
pub const BGZF_TEXT_BATCH: usize = 1 << 20;

/// Bytes of a plain file per task, by default: as `BGZF_TEXT_BATCH`.
const PLAIN_TEXT_BATCH: usize = BGZF_TEXT_BATCH;

/// Rows in a batch of BGZF blocks and of a plain file, where rows are wide
/// (`set_row_len`). A worker holds a plain batch as text, but BGZF one
/// block of text at a time (`input/blocks.rs`), so more rows cost little
/// there and fewer of them are split.
const BGZF_ROWS: usize = 16;
const PLAIN_ROWS: usize = 4;

/// The most text a BGZF block holds.
const BGZF_MAX_TEXT: usize = 1 << 16;

/// Compressed bytes read at a time, which also bounds a batch.
const BGZF_PIECE: usize = 1 << 20;

/// Most bytes in flight at once, about, which bounds how far `set_row_len`
/// may raise the target: of a plain file its text, of BGZF what is left of a
/// batch once parsed.
const PLAIN_IN_FLIGHT: usize = 512 << 20;
const BGZF_IN_FLIGHT: usize = 1 << 30;

/// What the block reader hands on: a batch of whole compressed blocks, a
/// range of a plain file for the worker to read, or why it could not read
/// the next one.
pub enum Batch {
    Blocks(Blocks),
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

/// Compressed blocks that follow one another in the input, in a piece of it
/// (`BlockReader`) that other batches may share.
pub struct Blocks {
    piece: Arc<Pooled>,
    /// Each block's deflate data, CRC32 and ISIZE.
    at: Vec<std::ops::Range<usize>>,
}

impl Blocks {
    /// Each block's deflate data, CRC32 and ISIZE.
    pub fn iter(&self) -> impl Iterator<Item = &[u8]> {
        self.at.iter().map(|r| &self.piece[r.clone()])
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
    /// Decompressed bytes the block reader aims for per batch; `set_row_len`
    /// raises it, and the reader picks the new value up on its next batch.
    target: Arc<AtomicUsize>,
    /// The least `set_row_len` sets.
    floor: usize,
    /// The batches are BGZF blocks, not ranges of a plain file.
    bgzf: bool,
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
        ParallelText::with_piece(input, threads, bytes, BGZF_PIECE)
    }

    /// `with_batch`, reading `piece` bytes at a time (tests: small pieces).
    pub fn with_piece(
        input: impl Read + Send + 'static,
        threads: usize,
        bytes: usize,
        piece: usize,
    ) -> ParallelText {
        let mut blocks = BlockReader::new(input, piece);
        ParallelText::from_source(threads, bytes, true, move |want| match blocks.next(want) {
            Ok((blocks, end)) => (Batch::Blocks(blocks), end),
            Err(e) => (Batch::Failed(e), true),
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
        Ok(ParallelText::from_source(
            threads,
            bytes,
            false,
            move |want| {
                let n = (want as u64).min(len - at);
                let batch = Batch::Range(Arc::clone(&file), at, n as usize);
                at += n;
                (batch, at == len)
            },
        ))
    }

    /// Batches from `next(target bytes)`, which says whether it gave the
    /// last, read ahead on a thread of its own.
    fn from_source(
        threads: usize,
        bytes: usize,
        bgzf: bool,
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
            bgzf,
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
    /// Raise the batch target to several rows, bounded so that wide rows
    /// cannot turn into gigabytes in flight. Never lowers it.
    fn set_row_len(&mut self, bytes: usize) {
        let want = if self.bgzf {
            // Left of a batch are its rows' bits, a sixteenth of their text,
            // and the text of the rows split at its ends, one on average.
            let each = BGZF_IN_FLIGHT / self.in_flight;
            let rows = BGZF_ROWS * bytes;
            if bytes + rows / 16 <= each {
                rows
            } else {
                each
            }
        } else {
            (PLAIN_ROWS * bytes).min(PLAIN_IN_FLIGHT / self.in_flight)
        };
        self.target
            .fetch_max(want.max(self.floor), Ordering::Relaxed);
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

/// BGZF read on the calling thread, one block at a time, each inflated
/// straight into one text buffer that serves the whole file. `next_raw` hands
/// the blocks out as they are, for a consumer that inflates them where it
/// reads them. No thread is started.
pub struct BlockText<R> {
    input: R,
    /// `text[pos..end]` is inflated and unread. The rest is room for more,
    /// kept initialised so that a block inflates into it as it is, and holds
    /// nothing: inflating may write past a block's text.
    text: Vec<u8>,
    pos: usize,
    end: usize,
    /// One compressed block, and its header's extra field.
    block: Vec<u8>,
    extra: Vec<u8>,
    inflater: BlockInflater,
    /// The input has ended, or failed.
    done: bool,
}

impl<R: Read> BlockText<R> {
    /// BGZF from `input`, from the start of a block.
    pub fn new(input: R) -> BlockText<R> {
        BlockText {
            input,
            text: Vec::new(),
            pos: 0,
            end: 0,
            block: Vec::new(),
            extra: Vec::new(),
            inflater: BlockInflater::new(),
            done: false,
        }
    }

    /// Inflate the next block behind the text at hand; false at the end.
    fn inflate_next(&mut self) -> std::io::Result<bool> {
        if self.done {
            return Ok(false);
        }
        let more = self.try_inflate_next();
        self.done = !matches!(more, Ok(true));
        more
    }

    fn try_inflate_next(&mut self) -> std::io::Result<bool> {
        let Some(len) = read_block(&mut self.input, &mut self.extra, &mut self.block)? else {
            return Ok(false);
        };
        let end = self.end + len;
        // Room past the block, for the decoder to overrun into.
        let room = end + inflate::MARGIN;
        if room > self.text.len() {
            self.text.resize(room.max(2 * self.text.len()), 0);
        }
        inflate_block(
            &mut self.inflater,
            &self.block,
            &mut self.text[self.end..],
            len,
        )?;
        self.end = end;
        Ok(true)
    }

    /// Move the unread text to the front of the buffer.
    fn compact(&mut self) {
        self.text.copy_within(self.pos..self.end, 0);
        self.end -= self.pos;
        self.pos = 0;
    }
}

impl<R: Read> Read for BlockText<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let text = self.fill_buf()?;
        let n = buf.len().min(text.len());
        buf[..n].copy_from_slice(&text[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl<R: Read> BufRead for BlockText<R> {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        // Blocks without text (an end-of-file block between two files) are
        // passed over.
        while self.pos == self.end && !self.done {
            self.compact();
            self.inflate_next()?;
        }
        Ok(&self.text[self.pos..self.end])
    }
    fn consume(&mut self, n: usize) {
        self.pos = (self.pos + n).min(self.end);
    }
}

impl<R: Read + Send> TextIn for BlockText<R> {
    fn next_raw(&mut self) -> std::io::Result<Raw<'_>> {
        if self.pos < self.end {
            let start = std::mem::replace(&mut self.pos, self.end);
            return Ok(Raw::Text(&self.text[start..self.end]));
        }
        if self.done {
            return Ok(Raw::End);
        }
        let more = read_block(&mut self.input, &mut self.extra, &mut self.block);
        self.done = !matches!(more, Ok(Some(_)));
        Ok(match more? {
            Some(_) => Raw::Block(&self.block),
            None => Raw::End,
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

/// The high bit of each byte of `w` that is `\n` or below.
#[inline(always)]
pub(crate) fn up_to_newline(w: u64) -> u64 {
    const LOW: u64 = 0x7F7F_7F7F_7F7F_7F7F;
    !(((w & LOW) + 0x7575_7575_7575_7575) | w) & !LOW
}

/// What `TextIn::next_raw` gives.
pub enum Raw<'a> {
    /// Text that the reader had at hand, consumed by the call.
    Text(&'a [u8]),
    /// A block as `BlockInflater::inflate` takes it.
    Block(&'a [u8]),
    /// The input has ended.
    End,
    /// This reader has no blocks; read it as a `BufRead`.
    Unsupported,
}

/// Text input that may also hand over the rest of itself as batches that
/// workers turn into text on their own (`ParallelText`: BGZF blocks, ranges
/// of a plain file), or its BGZF blocks one by one (`BlockText`); other input
/// is read as a stream.
pub trait TextIn: BufRead + Send {
    /// Say that a row is about `bytes` long, once that is known. A reader
    /// that batches its input makes its batches several rows long; one that
    /// does not may ignore it.
    fn set_row_len(&mut self, _bytes: usize) {}

    /// The next BGZF block, for a consumer that inflates it itself, on the
    /// calling thread; before the first one, the text inflated already.
    fn next_raw(&mut self) -> std::io::Result<Raw<'_>> {
        Ok(Raw::Unsupported)
    }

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
    fn set_row_len(&mut self, bytes: usize) {
        (**self).set_row_len(bytes)
    }
    fn next_raw(&mut self) -> std::io::Result<Raw<'_>> {
        (**self).next_raw()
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

/// Read the next block's deflate data, CRC32 and ISIZE into `block`; the
/// length its text will have, or None at the end of the input. `extra` is
/// room for the header's extra field. Both buffers may be reused.
fn read_block(
    input: &mut impl Read,
    extra: &mut Vec<u8>,
    block: &mut Vec<u8>,
) -> std::io::Result<Option<usize>> {
    let mut head = [0u8; 12];
    match read_full(input, &mut head)? {
        0 => return Ok(None),
        12 => {}
        _ => return Err(bad("truncated block header")),
    }
    check_magic(&head)?;
    let xlen = u16::from_le_bytes([head[10], head[11]]) as usize;
    extra.resize(xlen, 0);
    if read_full(input, extra)? != xlen {
        return Err(bad("truncated extra field"));
    }
    let rest = block_len(extra)? - 12 - xlen;
    // A buffer too small is replaced, not grown: nothing of it is kept, and
    // a new one comes zeroed from the allocator.
    if block.capacity() < rest {
        *block = vec![0u8; rest];
    } else {
        block.resize(rest, 0);
    }
    if read_full(input, block)? != rest {
        return Err(bad("truncated block"));
    }
    checked_text_len(block).map(Some)
}

/// Whether a block's header, at least 4 bytes of it, starts as BGZF's do.
fn check_magic(head: &[u8]) -> std::io::Result<()> {
    if head[..4] != [0x1f, 0x8b, 8, 4] {
        return Err(bad(
            "not a BGZF block (a plain gzip member in a bgzip file?)",
        ));
    }
    Ok(())
}

/// The length of a whole block, from its header's extra field: at least that
/// of the header, the CRC32 and ISIZE.
fn block_len(extra: &[u8]) -> std::io::Result<usize> {
    let xlen = extra.len();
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
    if total < 12 + xlen + 8 {
        return Err(bad("block size too small"));
    }
    Ok(total)
}

/// `text_len`, at most the format's limit: the text buffers are sized by it,
/// so a corrupt one must not be believed.
fn checked_text_len(block: &[u8]) -> std::io::Result<usize> {
    let isize = text_len(block);
    if isize > BGZF_MAX_TEXT {
        return Err(bad("block text longer than 64 KiB"));
    }
    Ok(isize)
}

/// A block's ISIZE, its last four bytes.
fn text_len(block: &[u8]) -> usize {
    u32::from_le_bytes(block[block.len() - 4..].try_into().unwrap()) as usize
}

/// What inflating BGZF blocks keeps between them: houki's own decoder, and
/// flate2's for a block that it does not take.
pub(crate) struct BlockInflater {
    own: Inflater,
    z: Decompress,
}

impl BlockInflater {
    pub fn new() -> BlockInflater {
        BlockInflater {
            own: Inflater::new(),
            z: Decompress::new(false),
        }
    }

    /// Inflate a block (`Blocks::iter`, `Raw::Block`) into the front of `text`,
    /// which has room for `BGZF_ROOM` bytes; the length of its text.
    pub fn inflate(&mut self, block: &[u8], text: &mut [u8]) -> std::io::Result<usize> {
        let len = text_len(block);
        inflate_block(self, block, text, len)?;
        Ok(len)
    }

    /// Inflate a block of a table of `samples` samples, whose text goes on at
    /// `at`, into `table`. False if it is damaged or not all clean: `inflate`
    /// says which.
    pub fn inflate_table(
        &mut self,
        block: &[u8],
        table: &mut BitTable,
        at: Place,
        samples: usize,
    ) -> bool {
        let (data, tail) = block.split_at(block.len() - 8);
        let crc = u32::from_le_bytes(tail[..4].try_into().unwrap());
        table.inflate(&mut self.own, data, at, samples, text_len(block), crc)
    }
}

/// Room for a block's text, and for the decoder to overrun into.
pub(crate) const BGZF_ROOM: usize = BGZF_MAX_TEXT + inflate::MARGIN;

/// Inflate a block (deflate data, then CRC32 and length of the text) into
/// `text[..len]`, where `len` is the length the block gives, and check both.
/// What `text` holds past `len` may be overwritten; `inflate::MARGIN` bytes
/// of room there make decoding faster.
///
/// `inflate::Inflater` goes first. A block that it refuses, or whose text
/// does not match, is decoded again by flate2, whose verdict and error
/// message are taken.
fn inflate_block(
    d: &mut BlockInflater,
    block: &[u8],
    text: &mut [u8],
    len: usize,
) -> std::io::Result<()> {
    let (data, tail) = block.split_at(block.len() - 8);
    let want_crc = u32::from_le_bytes(tail[..4].try_into().unwrap());
    if d.own.inflate(data, text) == Ok(len) && crc32(&text[..len]) == want_crc {
        return Ok(());
    }
    inflate_flate2(&mut d.z, data, want_crc, &mut text[..len])?;
    debug_assert!(
        false,
        "flate2 takes a block that inflate::Inflater does not"
    );
    Ok(())
}

fn crc32(text: &[u8]) -> u32 {
    let mut crc = flate2::Crc::new();
    crc.update(text);
    crc.sum()
}

/// `inflate_block` by flate2 alone, into `out` of the block's text length.
fn inflate_flate2(
    z: &mut Decompress,
    data: &[u8],
    want_crc: u32,
    out: &mut [u8],
) -> std::io::Result<()> {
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
    if written != out.len() || crc32(&out[..written]) != want_crc {
        return Err(bad("block length or CRC32 does not match"));
    }
    Ok(())
}

/// The block at the front of `raw`: the range of its deflate data, CRC32 and
/// ISIZE. The inner error says what is cut short where `raw` ends too early.
type BlockAt = Result<std::ops::Range<usize>, &'static str>;

fn block_at(raw: &[u8]) -> std::io::Result<BlockAt> {
    if raw.len() < 12 {
        return Ok(Err("truncated block header"));
    }
    check_magic(raw)?;
    let start = 12 + u16::from_le_bytes([raw[10], raw[11]]) as usize;
    if raw.len() < start {
        return Ok(Err("truncated extra field"));
    }
    let end = block_len(&raw[12..start])?;
    if raw.len() < end {
        return Ok(Err("truncated block"));
    }
    Ok(Ok(start..end))
}

/// The most bytes `block_at` needs to see: a whole block, or a header.
const BGZF_MAX_BLOCK: usize = 12 + (1 << 16);

/// Cuts a BGZF input into batches of whole blocks. The input is read in large
/// pieces, and a batch is a range of one: a block is neither copied nor
/// given a buffer of its own, but for one split between two pieces.
struct BlockReader<R> {
    input: R,
    /// Bytes read at a time.
    size: usize,
    pool: Arc<Recycle>,
    /// `piece[pos..end]` is read and not yet in a batch.
    piece: Arc<Pooled>,
    pos: usize,
    end: usize,
    /// The input has ended.
    ended: bool,
}

impl<R: Read> BlockReader<R> {
    fn new(input: R, size: usize) -> BlockReader<R> {
        BlockReader {
            input,
            size,
            // More are alive only while the workers lag behind.
            pool: Recycle::new(64),
            piece: Arc::new(Pooled::new(Vec::new(), None)),
            pos: 0,
            end: 0,
            ended: false,
        }
    }

    /// Whole blocks until their text reaches `target` bytes or the piece at
    /// hand ends (at least one block, but at the end of the input), and
    /// whether the input has ended. Each block's last four bytes are its
    /// ISIZE, so the text is counted without inflating it.
    fn next(&mut self, target: usize) -> std::io::Result<(Blocks, bool)> {
        let mut at = Vec::new();
        let mut text = 0usize;
        while text < target.max(1) {
            let raw = &self.piece[self.pos..self.end];
            // Blocks before one that is damaged are handed on first.
            let block = match block_at(raw) {
                Ok(Ok(r)) => checked_text_len(&raw[r.clone()]).map(|len| Ok((r, len))),
                Ok(Err(what)) => Ok(Err(what)),
                Err(e) => Err(e),
            };
            match block {
                Ok(Ok((r, len))) => {
                    text += len;
                    at.push(self.pos + r.start..self.pos + r.end);
                    self.pos += r.end;
                }
                _ if !at.is_empty() => break,
                Err(e) => return Err(e),
                Ok(Err(_)) if !self.ended => self.read_piece()?,
                Ok(Err(_)) if raw.is_empty() => break,
                Ok(Err(what)) => return Err(bad(what)),
            }
        }
        let blocks = Blocks {
            piece: Arc::clone(&self.piece),
            at,
        };
        Ok((blocks, self.ended && self.pos == self.end))
    }

    /// The next piece, after the start of a block that the last one cut off.
    fn read_piece(&mut self) -> std::io::Result<()> {
        let mut buf = self.pool.take(self.size + BGZF_MAX_BLOCK);
        let left = self.end - self.pos;
        buf[..left].copy_from_slice(&self.piece[self.pos..self.end]);
        let room = left + self.size;
        self.end = left + read_full(&mut self.input, &mut buf[left..room])?;
        self.pos = 0;
        self.ended = self.end < room;
        self.piece = Arc::new(Pooled::new(buf, Some(Arc::clone(&self.pool))));
        Ok(())
    }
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

/// Inflate blocks and join their text, in a buffer from `recycle`.
///
/// Each block inflates into its own slice of one buffer sized up front.
/// Not `decompress_vec`: it zero-fills the vector's whole spare capacity on
/// every call, which over a batch of n blocks is quadratic -- at 1M
/// haplotypes (8 MB batches) memset was 44% of the run's CPU time.
fn inflate_blocks(blocks: &Blocks, recycle: &Recycle) -> std::io::Result<Vec<u8>> {
    let total = blocks.iter().map(text_len).sum();
    // Room past the last block, for the decoder to overrun into. What it
    // writes past any other lands where the next block's text goes.
    let mut text = recycle.take(total + inflate::MARGIN);
    let mut d = BlockInflater::new();
    let mut at = 0;
    for b in blocks.iter() {
        let len = text_len(b);
        inflate_block(&mut d, b, &mut text[at..], len)?;
        at += len;
    }
    text.truncate(total);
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
    fn blocks_split_between_pieces_are_read_whole() {
        let text = sample(3000);
        let z = bgzip_in(&text, 700);
        for piece in [1, 17, 1000, z.len() - 1, z.len(), z.len() + 1] {
            for target in [1, 5000, usize::MAX] {
                let mut r = BlockReader::new(&z[..], piece);
                let recycle = Recycle::new(1);
                let mut back = Vec::new();
                loop {
                    let (blocks, end) = r.next(target).unwrap();
                    if target == 1 {
                        assert!(blocks.at.len() <= 1);
                    }
                    back.extend(inflate_blocks(&blocks, &recycle).unwrap());
                    if end {
                        break;
                    }
                }
                assert!(back == text, "pieces of {piece}, batches of {target}");
            }
        }
    }

    #[test]
    fn blocks_before_damage_are_handed_on_first() {
        let text = sample(3000);
        let z = bgzip_in(&text, 700);
        let second = u16::from_le_bytes([z[16], z[17]]) as usize + 1;
        let with = |at: usize, bytes: &[u8]| {
            let mut z = z.clone();
            z[at..at + bytes.len()].copy_from_slice(bytes);
            z
        };
        for (bytes, want) in [
            (z[..second + 5].to_vec(), "truncated block header"),
            (z[..second + 15].to_vec(), "truncated extra field"),
            (z[..second + 40].to_vec(), "truncated block"),
            (with(second + 1, &[0]), "not a BGZF block"),
            (with(second + 12, b"XX"), "no BC subfield"),
            (with(second + 16, &[9, 0]), "block size too small"),
            (
                with(
                    second + u16::from_le_bytes([z[second + 16], z[second + 17]]) as usize - 3,
                    &[255; 4],
                ),
                "block text longer than 64 KiB",
            ),
        ] {
            // The one-thread reader says the same.
            let mut back = Vec::new();
            let e = block_text(&bytes).read_to_end(&mut back).unwrap_err();
            assert!(e.to_string().contains(want), "{want}: {e}");
            for piece in [1, 1000, 1 << 20] {
                let mut r = BlockReader::new(&bytes[..], piece);
                let (blocks, end) = r.next(usize::MAX).unwrap();
                assert!(blocks.at.len() == 1 && !end, "{want}, pieces of {piece}");
                let e = r.next(usize::MAX).err().expect(want);
                assert_eq!(e.kind(), std::io::ErrorKind::InvalidData);
                assert!(e.to_string().contains(want), "{want}: {e}");
            }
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

    /// BGZF of `text` in blocks of at most `size` bytes of it, then the
    /// end-of-file block.
    fn bgzip_in(text: &[u8], size: usize) -> Vec<u8> {
        let mut z: Vec<u8> = text.chunks(size).flat_map(bgzf).collect();
        z.extend_from_slice(&BGZF_EOF);
        z
    }

    fn block_text(z: &[u8]) -> BlockText<std::io::Cursor<Vec<u8>>> {
        BlockText::new(std::io::Cursor::new(z.to_vec()))
    }

    #[test]
    fn block_bgzf_reads_as_the_gzip_decoder_does() {
        let text = sample(20_000);
        for text in [&text[..], &text[..text.len() - 1], b""] {
            let z = bgzip(text);
            let mut want = Vec::new();
            MultiGzDecoder::new(&z[..]).read_to_end(&mut want).unwrap();
            let mut back = Vec::new();
            let mut r = block_text(&z);
            loop {
                let n = {
                    let buf = r.fill_buf().unwrap();
                    back.extend_from_slice(buf);
                    buf.len()
                };
                if n == 0 {
                    break;
                }
                r.consume(n);
            }
            assert!(back == want && back == text, "{} bytes", text.len());
        }
        // Two files one after another: an empty block in the middle.
        let twice = [bgzip(b"a\n"), bgzip(b"b\n")].concat();
        let mut back = String::new();
        block_text(&twice).read_to_string(&mut back).unwrap();
        assert_eq!(back, "a\nb\n");
    }

    #[test]
    fn block_bgzf_hands_out_its_blocks() {
        // Short lines, then lines longer than several blocks, then short ones
        // and a last line with no line end.
        let mut text = sample(3000);
        for n in [70_000, 200_000, 65_536, 1] {
            text.extend(std::iter::repeat_n(b'x', n));
            text.push(b'\n');
        }
        text.extend(sample(3000));
        text.extend_from_slice(b"tail");
        // Blocks as bgzip writes them, and small ones, so that lines end
        // and start everywhere.
        for z in [bgzip(&text), bgzip_in(&text, 999)] {
            // Nothing, and some of the text read as a header is.
            for header in [0, 1, 5] {
                let mut r = block_text(&z);
                let mut back = Vec::new();
                for _ in 0..header {
                    r.read_until(b'\n', &mut back).unwrap();
                }
                let mut inflater = BlockInflater::new();
                let mut room = vec![0; BGZF_ROOM];
                // Text only before the first block.
                let mut blocks = 0;
                loop {
                    match r.next_raw().unwrap() {
                        Raw::Text(t) => {
                            assert!(header > 0 && blocks == 0);
                            back.extend_from_slice(t);
                        }
                        Raw::Block(b) => {
                            let n = inflater.inflate(b, &mut room).unwrap();
                            back.extend_from_slice(&room[..n]);
                            blocks += 1;
                        }
                        Raw::End => break,
                        Raw::Unsupported => panic!("it has blocks"),
                    }
                }
                assert!(back == text, "{header} header lines");
                assert!(matches!(r.next_raw().unwrap(), Raw::End));
            }
        }
    }

    #[test]
    fn block_bgzf_rejects_damage() {
        let z = bgzip(&sample(50_000));
        let bsize = u16::from_le_bytes([z[16], z[17]]) as usize;
        let isize_at = bsize + 1 - 4..bsize + 1;
        let size = u32::from_le_bytes(z[isize_at.clone()].try_into().unwrap());
        let with_size = |n: u32| {
            let mut b = z.clone();
            b[isize_at.clone()].copy_from_slice(&n.to_le_bytes());
            b
        };
        let mut crc = z.clone();
        crc[bsize + 1 - 8] ^= 1;
        let cut = z[..z.len() - BGZF_EOF.len() - 5].to_vec();
        use flate2::{Compression, write::GzEncoder};
        let mut gz = GzEncoder::new(Vec::new(), Compression::default());
        gz.write_all(b"more\n").unwrap();
        let member = [&z[..z.len() - BGZF_EOF.len()], &gz.finish().unwrap()].concat();
        let mismatch = "block length or CRC32 does not match";
        for (what, bytes, want) in [
            ("crc", crc, mismatch),
            ("cut", cut, "truncated block"),
            ("short size", with_size(size - 1), mismatch),
            ("long size", with_size(size + 1), mismatch),
            (
                "huge size",
                with_size(u32::MAX),
                "block text longer than 64 KiB",
            ),
            ("gzip member", member, "not a BGZF block"),
        ] {
            let mut back = Vec::new();
            let read = block_text(&bytes).read_to_end(&mut back).err();
            let mut r = block_text(&bytes);
            let mut room = vec![0; BGZF_ROOM];
            let blocks = loop {
                let read = match r.next_raw() {
                    Ok(Raw::Block(b)) => BlockInflater::new().inflate(b, &mut room),
                    Ok(_) => break None,
                    Err(e) => Err(e),
                };
                if let Err(e) = read {
                    break Some(e);
                }
            };
            for e in [read, blocks] {
                let e = e.expect(what);
                assert_eq!(e.kind(), std::io::ErrorKind::InvalidData, "{what}: {e}");
                assert!(e.to_string().contains(want), "{what}: {e}");
            }
        }
        // A reader, unlike a file, cannot be checked for the end-of-file
        // block: one cut at a block boundary reads as ending there, as it
        // does on several threads.
        let text = sample(100);
        let mut back = Vec::new();
        block_text(&bgzf(&text)).read_to_end(&mut back).unwrap();
        assert!(back == text);
    }

    /// Blocks as `read_block` gives them (deflate data, CRC32, length) of
    /// texts of several kinds, at several levels, with each block's text.
    fn raw_blocks() -> Vec<(Vec<u8>, Vec<u8>)> {
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        let mut random = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x >> 16
        };
        let mut texts = vec![vec![], b"x\n".to_vec(), vec![b'0'; BGZF_MAX_TEXT]];
        texts.push((0..BGZF_MAX_TEXT).map(|_| random() as u8).collect());
        texts.extend(sample(5000).chunks(0xff00).map(<[u8]>::to_vec));
        for fields in [5, 100, 3000] {
            let mut table = Vec::new();
            while table.len() < 0xff00 {
                for i in 0..fields {
                    let a = if random() % 50 == 0 { "0|1" } else { "0|0" };
                    table.extend_from_slice(a.as_bytes());
                    table.push(if i + 1 < fields { b'\t' } else { b'\n' });
                }
            }
            table.truncate(0xff00);
            texts.push(table);
        }
        let mut blocks = Vec::new();
        for text in texts {
            for level in [0, 1, 6, 9] {
                let mut data = vec![0; 2 * text.len() + 1000];
                let mut z = flate2::Compress::new(flate2::Compression::new(level), false);
                let status = z.compress(&text, &mut data, flate2::FlushCompress::Finish);
                assert_eq!(status.unwrap(), Status::StreamEnd);
                data.truncate(z.total_out() as usize);
                data.extend(crc32(&text).to_le_bytes());
                data.extend((text.len() as u32).to_le_bytes());
                blocks.push((data, text.clone()));
            }
        }
        blocks
    }

    /// `block` by flate2 alone: the text, or the error's message.
    fn by_flate2(block: &[u8]) -> Result<Vec<u8>, String> {
        let (data, tail) = block.split_at(block.len() - 8);
        let crc = u32::from_le_bytes(tail[..4].try_into().unwrap());
        let mut out = vec![0; text_len(block)];
        inflate_flate2(&mut Decompress::new(false), data, crc, &mut out)
            .map_err(|e| e.to_string())?;
        Ok(out)
    }

    #[test]
    fn inflate_block_gives_flate2s_text() {
        let mut d = BlockInflater::new();
        for (block, text) in raw_blocks() {
            let len = text_len(&block);
            assert!(by_flate2(&block).unwrap() == text);
            for slack in [0, 1, inflate::MARGIN, 1000] {
                let mut out = vec![0xA5; len + slack];
                inflate_block(&mut d, &block, &mut out, len).unwrap();
                assert!(out[..len] == text, "{len} bytes, {slack} spare");
            }
        }
        // Through a batch, where each block has the next one behind it.
        let (mut piece, mut at, mut texts) = (Vec::new(), Vec::new(), Vec::new());
        for (block, text) in raw_blocks() {
            at.push(piece.len()..piece.len() + block.len());
            piece.extend(block);
            texts.extend(text);
        }
        let piece = Arc::new(Pooled::new(piece, None));
        let blocks = Blocks { piece, at };
        let recycle = Recycle::new(1);
        for _ in 0..2 {
            let text = inflate_blocks(&blocks, &recycle).unwrap();
            assert!(text == texts);
            recycle.give(text);
        }
    }

    #[test]
    fn inflate_block_names_damage_as_flate2_does() {
        let text = b"0|0\t0|1\t".repeat(500);
        let mut d = vec![0; 2 * text.len()];
        let mut z = flate2::Compress::new(flate2::Compression::new(6), false);
        z.compress(&text, &mut d, flate2::FlushCompress::Finish)
            .unwrap();
        d.truncate(z.total_out() as usize);
        let block = |data: &[u8], crc: u32, len: usize| {
            [data, &crc.to_le_bytes(), &(len as u32).to_le_bytes()].concat()
        };
        let (crc, len) = (crc32(&text), text.len());
        let mismatch = "BGZF: block length or CRC32 does not match";
        let mut inflater = BlockInflater::new();
        let mut check = |block: &[u8], want: &str| {
            assert_eq!(by_flate2(block).unwrap_err(), want);
            let len = text_len(block);
            for slack in [0, inflate::MARGIN] {
                let mut out = vec![0; len + slack];
                let e = inflate_block(&mut inflater, block, &mut out, len).unwrap_err();
                assert_eq!(e.kind(), std::io::ErrorKind::InvalidData);
                assert_eq!(e.to_string(), want);
            }
        };
        check(&block(&d, crc ^ 1, len), mismatch);
        check(&block(&d, crc, len - 1), mismatch);
        check(&block(&d, crc, len + 1), mismatch);
        check(
            &block(&d[..d.len() / 2], crc, len),
            "BGZF: deflate data ends early",
        );
        check(&block(&[], crc, len), "BGZF: deflate data ends early");
        // Block type 3.
        check(
            &block(&[7, 0], crc, len),
            "BGZF: deflate decompression error: invalid block type",
        );
        // Whatever one damaged byte does, both agree.
        let good = block(&d, crc, len);
        for i in 0..d.len() {
            let mut bad = good.clone();
            bad[i] ^= 0x10;
            let mut out = vec![0; len + inflate::MARGIN];
            // A flip that leaves the text as it was (in the padding) is no damage.
            let got = inflate_block(&mut inflater, &bad, &mut out, len)
                .map(|()| out[..len].to_vec())
                .map_err(|e| e.to_string());
            assert!(got == by_flate2(&bad), "byte {i}");
        }
    }
}
