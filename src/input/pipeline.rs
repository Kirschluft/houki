//! Rows parsed on several threads and merged in file order: one driver for
//! every input. A feeder queues the text: batches that the workers turn
//! into text themselves (BGZF blocks, read as they are inflated:
//! `BlockParser`; ranges of a plain file), each cut at its first and last
//! line end by its worker, with a line split between batches going back to
//! the queue as a job of its own, ahead of the batches; or blocks of whole lines read from one stream (gzip, standard
//! input). The calling thread merges (`Mergers`).

use super::blocks::{BlockParser, Parsed};
use super::filter::Mergers;
use super::vcf::{RowSpec, Rows, parse_rows};
use crate::textio::{Batch, Batches, Pooled, Recycle, TextIn, lines_in};
use std::collections::{BTreeMap, VecDeque};
use std::io::{BufRead, Result};
use std::sync::mpsc::{Receiver, Sender, SyncSender, channel, sync_channel};
use std::sync::{Arc, Condvar, Mutex};

/// Where the text comes from.
pub(super) enum Source<R> {
    /// Batches the workers turn into text themselves.
    Batches(Batches),
    /// One stream, read in blocks of whole lines of this many bytes or more
    /// on the feeder thread (`next_block`).
    Stream(R, usize),
}

/// Parse the rows of `source` on `threads` workers and merge them in file
/// order into `merge`, until the input ends or `merge` needs no more.
pub(super) fn parse<R: TextIn>(
    source: Source<R>,
    threads: usize,
    spec: &RowSpec,
    merge: &mut Mergers,
) -> Result<()> {
    let jobs = Jobs::default();
    let (done_tx, done_rx) = channel::<Done>();
    let recycle = match &source {
        Source::Batches(b) => Arc::clone(&b.recycle),
        // Alive at once at most: the blocks in flight and one per worker.
        Source::Stream(..) => Recycle::new(stream_in_flight(threads) + threads),
    };
    std::thread::scope(|sc| {
        let jobs = &jobs;
        // However the merger ends, the workers and the feeder stop.
        let _close = CloseOnDrop(jobs);
        let (feeder, tokens) = Feeder::new(source, threads, &recycle);
        let feed_done = done_tx.clone();
        sc.spawn(move || feeder.run(jobs, feed_done));
        for _ in 0..threads {
            let (done, recycle) = (done_tx.clone(), Arc::clone(&recycle));
            sc.spawn(move || work(jobs, &done, &recycle, spec));
        }
        drop(done_tx);
        // Owns the tokens, so that they are dropped when the merger returns,
        // before the scope waits for its threads: a reader waiting for a
        // token then ends, and so does the feeder waiting for its next batch.
        let mut order = InOrder::new(jobs, tokens);
        loop {
            order.take_cuts();
            if !order.merge_ready(merge)? || order.finished() {
                return Ok(());
            }
            match done_rx.recv() {
                Ok(done) => order.receive(done),
                // Every worker is gone: nothing more will come.
                Err(_) => return Ok(()),
            }
        }
    })
}

/// Filter a block's rows, one `Rows` per target; false once all that was
/// selected is read. The block's unreadable row, if any, is an error only if
/// reading goes on.
pub(super) fn merge_rows(merge: &mut Mergers, rows: Vec<Rows>) -> Result<bool> {
    let more = merge.push(&rows)?;
    // The same error in every target's rows.
    match rows.into_iter().next().and_then(|r| r.error) {
        Some(msg) if more => Err(std::io::Error::new(std::io::ErrorKind::InvalidData, msg)),
        _ => Ok(more),
    }
}

/// The next `block` bytes or more of `fh`, ending at a line end, into
/// `text` (cleared first); false at EOF. Room for twice `block`: the block
/// is at least two rows wide (`parse_routed`), so the rest of the last row
/// fits without the text being copied to a larger buffer (on stdin at 16
/// threads, that copy on the feeder made the load 1.5x as long).
pub(super) fn next_block<R: BufRead>(fh: &mut R, block: usize, text: &mut Vec<u8>) -> Result<bool> {
    text.clear();
    text.reserve(2 * block);
    while text.len() < block {
        let buf = fh.fill_buf()?;
        if buf.is_empty() {
            break;
        }
        let take = buf.len().min(block - text.len());
        text.extend_from_slice(&buf[..take]);
        fh.consume(take);
    }
    if text.is_empty() {
        return Ok(false);
    }
    if text.last() != Some(&b'\n') {
        fh.read_until(b'\n', text)?;
    }
    Ok(true)
}

/// A range of a shared buffer of text; the buffer goes back to its reader
/// for reuse once no piece of it is left (`Pooled`).
type Piece = (Arc<Pooled>, std::ops::Range<usize>);

/// Parse whole lines given as pieces: one piece as it is, several (a line
/// split between buffers) joined in `line` first.
fn parse_pieces(pieces: &[Piece], line: &mut Vec<u8>, spec: &RowSpec) -> Result<Vec<Rows>> {
    match pieces {
        [(text, range)] => parse_rows(&text[range.clone()], spec),
        _ => {
            line.clear();
            for (text, range) in pieces {
                line.extend_from_slice(&text[range.clone()]);
            }
            parse_rows(line, spec)
        }
    }
}

/// Work for the workers.
enum Job {
    /// Text at hand, from where it starts.
    Text(usize, Vec<u8>, usize),
    /// Whole lines of a stream (`next_block`). A stream cut anywhere left
    /// the merger waiting, at every block, for a line split between two
    /// blocks to be parsed (stdin, cohort: load +11% at 16-44 threads).
    Lines(usize, Vec<u8>),
    /// A batch of BGZF blocks or a range of a plain file, or the reader's
    /// error.
    Batch(usize, Batch),
    /// A line split between pieces: its pieces, in order.
    Join(usize, Vec<Piece>),
}

/// A piece of text, cut at its first and last line end.
struct Cut {
    /// Up to and including the first line end: the end of the line the piece
    /// before began. All of the piece if it has no line end.
    head: Option<Piece>,
    /// Whether the piece has a line end.
    lines: bool,
    /// The whole lines between the first and last line end, parsed, if
    /// there are any.
    rows: Option<Result<Vec<Rows>>>,
    /// After the last line end: the start of a line the next piece ends.
    tail: Option<Piece>,
}

/// What a worker or the feeder hands back.
enum Done {
    Cut(usize, Result<Cut>),
    Joined(usize, Result<Vec<Rows>>),
    /// The number of pieces, once the last one is queued.
    End(usize),
}

/// The workers' queue: joined lines go first (the merger waits for them),
/// then pieces in file order.
#[derive(Default)]
struct Jobs {
    queue: Mutex<Queue>,
    ready: Condvar,
}

#[derive(Default)]
struct Queue {
    joins: VecDeque<Job>,
    pieces: VecDeque<Job>,
    closed: bool,
}

impl Jobs {
    /// False once the queue is closed.
    fn push(&self, job: Job) -> bool {
        let mut q = self.queue.lock().unwrap();
        if q.closed {
            return false;
        }
        match job {
            Job::Join(..) => q.joins.push_back(job),
            _ => q.pieces.push_back(job),
        }
        drop(q);
        self.ready.notify_one();
        true
    }

    /// The next job; None once the queue is closed and empty.
    fn take(&self) -> Option<Job> {
        let mut q = self.queue.lock().unwrap();
        loop {
            if let Some(job) = q.joins.pop_front().or_else(|| q.pieces.pop_front()) {
                return Some(job);
            }
            if q.closed {
                return None;
            }
            q = self.ready.wait(q).unwrap();
        }
    }

    /// No more jobs; with `drop_queued`, the ones queued are dropped too.
    fn close(&self, drop_queued: bool) {
        let mut q = self.queue.lock().unwrap();
        q.closed = true;
        if drop_queued {
            q.joins.clear();
            q.pieces.clear();
        }
        drop(q);
        self.ready.notify_all();
    }
}

/// Closes the queue, dropping what is queued, when dropped.
struct CloseOnDrop<'a>(&'a Jobs);

impl Drop for CloseOnDrop<'_> {
    fn drop(&mut self) {
        self.0.close(true);
    }
}

/// Queues the input's pieces in file order. A piece read ahead holds a
/// token, which the merger gives back once it has passed the piece, so
/// memory stays bounded: a batch reader takes them itself
/// (`Batches::tokens`); a stream's feeder takes one per piece it reads.
enum Feeder<R> {
    Batches {
        text: Vec<(Vec<u8>, usize)>,
        batches: Receiver<Batch>,
    },
    Stream {
        fh: R,
        block: usize,
        tokens: Receiver<()>,
        /// Where the blocks are read into: the buffers come back from the
        /// workers once parsed (allocated on one thread and freed on
        /// another, they were mapped and faulted in anew, as `Recycle`
        /// says).
        recycle: Arc<Recycle>,
    },
}

/// Blocks of a stream read ahead, at most. As `ParallelText`'s: tokens come
/// back in file order, so a slow block holds the ones after it, and the
/// workers need others to go on with.
fn stream_in_flight(threads: usize) -> usize {
    2 * threads + 2
}

/// The merger's end of the tokens: one to give back for each piece from
/// `first` on.
struct Tokens {
    give: SyncSender<()>,
    first: usize,
}

impl<R: TextIn> Feeder<R> {
    fn new(source: Source<R>, threads: usize, recycle: &Arc<Recycle>) -> (Feeder<R>, Tokens) {
        match source {
            // Text inflated before the batches holds no token.
            Source::Batches(b) => {
                let first = b.text.len();
                let feeder = Feeder::Batches {
                    text: b.text,
                    batches: b.batches,
                };
                (
                    feeder,
                    Tokens {
                        give: b.tokens,
                        first,
                    },
                )
            }
            Source::Stream(fh, block) => {
                let in_flight = stream_in_flight(threads);
                let (give, tokens) = sync_channel(in_flight);
                for _ in 0..in_flight {
                    give.send(()).unwrap();
                }
                let recycle = Arc::clone(recycle);
                let feeder = Feeder::Stream {
                    fh,
                    block,
                    tokens,
                    recycle,
                };
                (feeder, Tokens { give, first: 0 })
            }
        }
    }

    /// Queue every piece, then say how many there were. Stops once the
    /// queue is closed or the merger is gone.
    fn run(self, jobs: &Jobs, done: Sender<Done>) {
        let mut seq = 0;
        match self {
            Feeder::Batches { text, batches } => {
                for (t, start) in text {
                    if !jobs.push(Job::Text(seq, t, start)) {
                        return;
                    }
                    seq += 1;
                }
                for batch in batches {
                    if !jobs.push(Job::Batch(seq, batch)) {
                        return;
                    }
                    seq += 1;
                }
            }
            Feeder::Stream {
                mut fh,
                block,
                tokens,
                recycle,
            } => {
                while tokens.recv().is_ok() {
                    let mut text = recycle.take(0);
                    let (job, failed) = match next_block(&mut fh, block, &mut text) {
                        Ok(true) => (Job::Lines(seq, text), false),
                        Ok(false) => break,
                        Err(e) => (Job::Batch(seq, Batch::Failed(e)), true),
                    };
                    if !jobs.push(job) {
                        return;
                    }
                    seq += 1;
                    if failed {
                        break;
                    }
                }
            }
        }
        let _ = done.send(Done::End(seq));
    }
}

/// A worker: take jobs until the queue closes or the merger is gone.
fn work(jobs: &Jobs, done: &Sender<Done>, recycle: &Arc<Recycle>, spec: &RowSpec) {
    // A line split between pieces is joined here, reusing the space.
    let mut line = Vec::new();
    let mut blocks = BlockParser::new();
    while let Some(job) = jobs.take() {
        let out = match job {
            Job::Text(seq, t, start) => Done::Cut(seq, Ok(cut(t, start, recycle, spec))),
            Job::Lines(seq, text) => {
                let rows = parse_rows(&text, spec);
                recycle.give(text);
                Done::Cut(seq, Ok(Cut::whole(rows)))
            }
            Job::Batch(seq, Batch::Blocks(b)) => {
                let parsed = blocks.parse(&b, spec, || recycle.take(0));
                Done::Cut(seq, parsed.map(|p| Cut::parsed(p, recycle)))
            }
            Job::Batch(seq, batch) => {
                let text = batch.into_text(recycle);
                Done::Cut(seq, text.map(|t| cut(t, 0, recycle, spec)))
            }
            Job::Join(key, pieces) => Done::Joined(key, parse_pieces(&pieces, &mut line, spec)),
        };
        if done.send(out).is_err() {
            return;
        }
    }
}

impl Cut {
    /// Whole lines, parsed: nothing to join with the pieces around them.
    fn whole(rows: Result<Vec<Rows>>) -> Cut {
        Cut {
            head: None,
            lines: true,
            rows: Some(rows),
            tail: None,
        }
    }

    /// A batch of BGZF blocks, read by `BlockParser`.
    fn parsed(p: Parsed, recycle: &Arc<Recycle>) -> Cut {
        let piece = |text: Vec<u8>| {
            let n = text.len();
            let text = Pooled::new(text, Some(Arc::clone(recycle)));
            (n > 0).then(|| (Arc::new(text), 0..n))
        };
        Cut {
            head: piece(p.head),
            lines: p.rows.is_some(),
            rows: p.rows.map(Ok),
            tail: piece(p.tail),
        }
    }
}

/// `text` from `start` on, cut at its first and last line end, with the
/// whole lines between parsed.
fn cut(text: Vec<u8>, start: usize, recycle: &Arc<Recycle>, spec: &RowSpec) -> Cut {
    let n = text.len();
    let lines = lines_in(&text[start..]).map(|(f, l)| (start + f, start + l));
    let rows = lines
        .filter(|(f, l)| f < l)
        .map(|(f, l)| parse_rows(&text[f + 1..l + 1], spec));
    let text = Arc::new(Pooled::new(text, Some(Arc::clone(recycle))));
    let piece = |r: std::ops::Range<usize>| (!r.is_empty()).then(|| (Arc::clone(&text), r));
    match lines {
        None => Cut {
            head: piece(start..n),
            lines: false,
            rows: None,
            tail: None,
        },
        Some((f, l)) => Cut {
            head: piece(start..f + 1),
            lines: true,
            rows,
            tail: piece(l + 1..n),
        },
    }
}

/// What to merge next, in file order: rows at hand (or the error the input
/// ends in), or a joined line still being parsed.
enum Next {
    Rows(Result<Vec<Rows>>),
    Joined(usize),
}

/// The merger's side: what the workers hand back, put back into file order.
struct InOrder<'a> {
    jobs: &'a Jobs,
    tokens: Tokens,
    /// Cut pieces not yet in order, by sequence number.
    cuts: BTreeMap<usize, Result<Cut>>,
    /// Joined lines parsed, by join number.
    joined: BTreeMap<usize, Result<Vec<Rows>>>,
    order: VecDeque<Next>,
    /// The pieces of the line the last piece in order began.
    joint: Vec<Piece>,
    /// The next piece in order, and the next join number.
    next: usize,
    joins: usize,
    /// How many pieces there are, once known; `usize::MAX` once all are in
    /// order and every join is queued.
    end: Option<usize>,
}

impl<'a> InOrder<'a> {
    fn new(jobs: &'a Jobs, tokens: Tokens) -> InOrder<'a> {
        InOrder {
            jobs,
            tokens,
            cuts: BTreeMap::new(),
            joined: BTreeMap::new(),
            order: VecDeque::new(),
            joint: Vec::new(),
            next: 0,
            joins: 0,
            end: None,
        }
    }

    fn receive(&mut self, done: Done) {
        match done {
            Done::Cut(seq, cut) => {
                self.cuts.insert(seq, cut);
            }
            Done::Joined(k, rows) => {
                self.joined.insert(k, rows);
            }
            Done::End(n) => self.end = self.end.or(Some(n)),
        }
    }

    /// Queue the line in `joint` as a job of its own, if there is one.
    fn join(&mut self) {
        let pieces = std::mem::take(&mut self.joint);
        if !pieces.is_empty() {
            self.jobs.push(Job::Join(self.joins, pieces));
            self.order.push_back(Next::Joined(self.joins));
            self.joins += 1;
        }
    }

    /// Cut pieces in file order into lines to merge.
    fn take_cuts(&mut self) {
        while let Some(cut) = self.cuts.remove(&self.next) {
            if self.next >= self.tokens.first {
                let _ = self.tokens.give.send(());
            }
            self.next += 1;
            match cut {
                Err(e) => {
                    self.order.push_back(Next::Rows(Err(e)));
                    self.end = Some(self.next);
                    break;
                }
                Ok(cut) => {
                    self.joint.extend(cut.head);
                    if cut.lines {
                        self.join();
                        self.order.extend(cut.rows.map(Next::Rows));
                        self.joint.extend(cut.tail);
                    }
                }
            }
        }
        if self.end == Some(self.next) {
            self.join();
            self.end = Some(usize::MAX);
            self.jobs.close(false);
        }
    }

    /// The next rows in order, if they are at hand.
    fn pop_ready(&mut self) -> Option<Result<Vec<Rows>>> {
        if let Next::Joined(k) = *self.order.front()? {
            let rows = self.joined.remove(&k)?;
            self.order.pop_front();
            return Some(rows);
        }
        let Some(Next::Rows(rows)) = self.order.pop_front() else {
            unreachable!("the front is rows")
        };
        Some(rows)
    }

    /// Merge what is ready, in order; false once all that was selected is
    /// read.
    fn merge_ready(&mut self, merge: &mut Mergers) -> Result<bool> {
        while let Some(rows) = self.pop_ready() {
            if !merge_rows(merge, rows?)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Everything is merged.
    fn finished(&self) -> bool {
        self.end == Some(usize::MAX) && self.order.is_empty()
    }
}
