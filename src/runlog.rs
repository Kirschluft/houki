//! What a run tells its user: a short report on stderr in sections (the
//! header, Input, Results, Check, Time and memory), the same report and the
//! detail tables in `<PREFIX>.log`, and a progress line while stderr is a
//! terminal. Warnings and hints are collected and printed together under
//! Check; an error is printed at once.

use std::fmt::Display;
use std::fs::File;
use std::io::{IsTerminal, Write};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::time::{Duration, Instant, SystemTime};

/// ANSI styles for a terminal.
#[derive(Clone, Copy)]
enum Style {
    Bold,
    Warn,
    Hint,
    Error,
}

impl Style {
    fn code(self) -> &'static str {
        match self {
            Style::Bold => "1",
            Style::Warn => "33",
            Style::Hint => "2",
            Style::Error => "1;31",
        }
    }
}

/// Whether stderr takes colour: a terminal, and no `NO_COLOR` set
/// (no-color.org).
fn colour_on_stderr() -> bool {
    std::io::stderr().is_terminal() && std::env::var_os("NO_COLOR").is_none_or(|v| v.is_empty())
}

/// `n` with thousands separated by commas: 12,820,250.
pub fn thousands(n: impl Into<u64>) -> String {
    let s = n.into().to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// Seconds for people: 0.49 s, 12.3 s, 4 min 05 s.
pub fn seconds(s: f64) -> String {
    if s < 10.0 {
        format!("{s:.2} s")
    } else if s < 60.0 {
        format!("{s:.1} s")
    } else {
        let whole = s.round() as u64;
        format!("{} min {:02} s", whole / 60, whole % 60)
    }
}

/// `text` in lines of at most `width` characters, broken at spaces; later
/// lines indented by two.
fn wrap(text: &str, width: usize) -> Vec<String> {
    let mut lines = vec![String::new()];
    for word in text.split(' ') {
        let line = lines.last_mut().unwrap();
        let len = line.chars().count();
        if len > 0 && len + 1 + word.chars().count() > width {
            lines.push(format!("  {word}"));
        } else {
            if len > 0 {
                line.push(' ');
            }
            line.push_str(word);
        }
    }
    lines
}

/// Names in a sentence: "iHS, nSL and iHH12".
pub fn and(names: &[impl AsRef<str>]) -> String {
    let names: Vec<&str> = names.iter().map(AsRef::as_ref).collect();
    match names.split_last() {
        Some((last, [])) => last.to_string(),
        Some((last, rest)) => format!("{} and {last}", rest.join(", ")),
        None => String::new(),
    }
}

/// "were not written", or "was not written" of one, after "n of m loci".
pub fn was_not(n: usize, done: &str) -> String {
    format!("{} not {done}", if n == 1 { "was" } else { "were" })
}

/// Rows of a block: a label, a value aligned on the right, and a note. A
/// label's leading spaces indent it under the one before.
#[derive(Default)]
pub struct Block {
    rows: Vec<(String, String, String)>,
}

impl Block {
    pub fn new() -> Block {
        Block::default()
    }

    pub fn row(
        &mut self,
        label: impl Into<String>,
        value: impl Into<String>,
        note: impl Into<String>,
    ) {
        self.rows.push((label.into(), value.into(), note.into()));
    }

    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }

    /// The value of the row labelled `label`.
    pub fn value(&self, label: &str) -> Option<&str> {
        self.rows
            .iter()
            .find(|r| r.0 == label)
            .map(|r| r.1.as_str())
    }

    pub fn lines(&self) -> Vec<String> {
        let wl = self
            .rows
            .iter()
            .map(|r| r.0.chars().count())
            .max()
            .unwrap_or(0);
        let wv = self
            .rows
            .iter()
            .map(|r| r.1.chars().count())
            .max()
            .unwrap_or(0);
        self.rows
            .iter()
            .map(|(l, v, n)| {
                let line = if v.is_empty() {
                    format!("{l:<wl$}  {:wv$}  {n}", "")
                } else {
                    format!("{l:<wl$}  {v:>wv$}  {n}")
                };
                line.trim_end().to_string()
            })
            .collect()
    }
}

/// A table with a header: the first column on the left, the rest on the
/// right. A row's cells past the last given are empty.
pub struct Grid {
    header: Vec<String>,
    rows: Vec<Vec<String>>,
}

impl Grid {
    pub fn new(header: &[&str]) -> Grid {
        Grid {
            header: header.iter().map(|s| s.to_string()).collect(),
            rows: Vec::new(),
        }
    }

    pub fn row(&mut self, cells: Vec<String>) {
        self.rows.push(cells);
    }

    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }

    fn lines(&self) -> Vec<String> {
        let n = self.header.len();
        let cell = |r: &Vec<String>, k: usize| r.get(k).cloned().unwrap_or_default();
        let width: Vec<usize> = (0..n)
            .map(|k| {
                std::iter::once(&self.header)
                    .chain(&self.rows)
                    .map(|r| cell(r, k).chars().count())
                    .max()
                    .unwrap_or(0)
            })
            .collect();
        std::iter::once(&self.header)
            .chain(&self.rows)
            .map(|r| {
                let cells: Vec<String> = (0..n)
                    .map(|k| {
                        let (c, w) = (cell(r, k), width[k]);
                        if k == 0 {
                            format!("{c:<w$}")
                        } else {
                            format!("{c:>w$}")
                        }
                    })
                    .collect();
                cells.join("  ").trim_end().to_string()
            })
            .collect()
    }
}

/// The log file for output prefix or file name `out`: `<PREFIX>.log`, or the
/// file name with `.out` or `.out.gz` replaced by `.log` (`x.ihs.out` ->
/// `x.ihs.log`, as selscan names it). None for a special file such as
/// `/dev/null`.
pub fn log_path(out: &str) -> Option<String> {
    if crate::textio::is_special(out) {
        return None;
    }
    Some(
        match out.strip_suffix(".gz").unwrap_or(out).strip_suffix(".out") {
            Some(stem) => format!("{stem}.log"),
            None => format!("{out}.log"),
        },
    )
}

/// `eprintln!` that does not panic when stderr is gone (closed by the
/// caller, or a pipe whose reader has ended): the log and the outputs are
/// still written, so the run goes on.
#[macro_export]
macro_rules! say {
    ($($arg:tt)*) => {{
        use std::io::Write as _;
        let _ = writeln!(std::io::stderr(), $($arg)*);
    }};
}

/// `eprint!`, as `say!`.
#[macro_export]
macro_rules! say_part {
    ($($arg:tt)*) => {{
        use std::io::Write as _;
        let _ = write!(std::io::stderr(), $($arg)*);
    }};
}

/// The report for stderr and the log, and detail for the log alone. Each
/// section is written when it is complete, so a run that stops on an error
/// leaves a log that says why.
pub struct RunLog {
    file: Option<File>,
    path: Option<String>,
    colour: bool,
    /// Warnings (true) and hints (false), for the Check section, each with
    /// the population it was raised for.
    checks: Vec<(bool, String, Option<String>)>,
    /// The populations of a run of several, in its order; else empty.
    populations: Vec<String>,
    /// The population whose warnings and hints are being raised.
    scope: Option<String>,
    /// Of a `buffered` log: the text kept for `absorb`.
    buffer: Option<String>,
}

/// The Check section's messages: every warning, then every hint, each group
/// in order of first appearance. A text raised for several `populations` is
/// listed once, after the names of those it came from unless that is all of
/// them.
fn merge_checks(
    mut checks: Vec<(bool, String, Option<String>)>,
    populations: &[String],
) -> Vec<(bool, String)> {
    checks.sort_by_key(|c| !c.0);
    let mut merged: Vec<(bool, String, Vec<String>)> = Vec::new();
    // Where each text raised for a population is.
    let mut seen = std::collections::HashMap::new();
    for (warn, msg, scope) in checks {
        let Some(p) = scope else {
            merged.push((warn, msg, Vec::new()));
            continue;
        };
        let at = *seen.entry((warn, msg.clone())).or_insert_with(|| {
            merged.push((warn, msg, Vec::new()));
            merged.len() - 1
        });
        if !merged[at].2.contains(&p) {
            merged[at].2.push(p);
        }
    }
    merged
        .into_iter()
        .map(|(warn, msg, from)| {
            if from.is_empty() || populations.iter().all(|p| from.contains(p)) {
                return (warn, msg);
            }
            let names = if from.len() > 3 {
                format!("{} and {} more", from[..3].join(", "), from.len() - 3)
            } else {
                from.join(", ")
            };
            (warn, format!("{names}: {msg}"))
        })
        .collect()
}

impl RunLog {
    /// Open the log at `path` (none: stderr only).
    pub fn open(path: Option<String>) -> std::io::Result<RunLog> {
        let file = path.as_deref().map(File::create).transpose()?;
        Ok(RunLog {
            file,
            path,
            colour: colour_on_stderr(),
            checks: Vec::new(),
            populations: Vec::new(),
            scope: None,
            buffer: None,
        })
    }

    /// A log for work that runs beside other work: it keeps its detail,
    /// warnings and hints, in this log's scope, until `absorb` adds them.
    /// Nothing it is given may go to the terminal.
    pub fn buffered(&self) -> RunLog {
        RunLog {
            file: None,
            path: None,
            colour: false,
            checks: Vec::new(),
            populations: Vec::new(),
            scope: self.scope.clone(),
            buffer: Some(String::new()),
        }
    }

    /// Add what the `buffered` log `part` kept, as if it had been said here.
    pub fn absorb(&mut self, part: RunLog) {
        if let Some(text) = &part.buffer {
            self.write(text);
        }
        self.checks.extend(part.checks);
    }

    pub fn path(&self) -> Option<&str> {
        self.path.as_deref()
    }

    /// One line, styled on a terminal, plain in the log.
    fn emit(&mut self, line: &str, style: Option<Style>) {
        debug_assert!(self.buffer.is_none(), "a buffered log cannot print");
        match style {
            Some(s) if self.colour && !line.is_empty() => {
                say!("\x1b[{}m{line}\x1b[0m", s.code())
            }
            _ => say!("{line}"),
        }
        self.write(&format!("{line}\n"));
    }

    /// The first line of a report: `houki 1.1.0`, or `houki 1.1.0 norm`.
    pub fn title(&mut self, text: impl Display) {
        self.emit(&text.to_string(), Some(Style::Bold));
    }

    /// A section's heading, after a blank line.
    pub fn section(&mut self, title: impl Display) {
        self.emit("", None);
        self.emit(&title.to_string(), Some(Style::Bold));
    }

    /// Lines in the current section, indented.
    pub fn say(&mut self, msg: impl Display) {
        for line in msg.to_string().lines() {
            self.emit(&format!("  {line}"), None);
        }
    }

    /// An empty line.
    pub fn blank(&mut self) {
        self.emit("", None);
    }

    /// A note under a table, dimmed on a terminal; long ones wrap.
    pub fn note(&mut self, msg: impl Display) {
        for line in wrap(&msg.to_string(), 76) {
            self.emit(&format!("  {line}"), Some(Style::Hint));
        }
    }

    /// Lines after the last section, unindented, after a blank line;
    /// the first letter of each in upper case.
    pub fn footer(&mut self, msg: impl Display) {
        let text = msg.to_string();
        if text.is_empty() {
            return;
        }
        self.emit("", None);
        for line in text.lines() {
            let mut c = line.chars();
            let line = match c.next() {
                Some(f) => f.to_uppercase().collect::<String>() + c.as_str(),
                None => String::new(),
            };
            for part in wrap(&line, 78) {
                self.emit(&part, None);
            }
        }
    }

    pub fn block(&mut self, b: &Block) {
        for line in b.lines() {
            self.emit(&format!("  {line}"), None);
        }
    }

    pub fn grid(&mut self, g: &Grid) {
        for (i, line) in g.lines().into_iter().enumerate() {
            let style = (i == 0).then_some(Style::Hint);
            self.emit(&format!("  {line}"), style);
        }
    }

    /// The populations of a run of several, for the Check section.
    pub fn set_populations(&mut self, populations: Vec<String>) {
        self.populations = populations;
    }

    /// The population the warnings and hints raised from here on are of;
    /// None for those of the whole run.
    pub fn set_scope(&mut self, population: Option<&str>) {
        self.scope = population.map(String::from);
    }

    /// A warning, for the Check section.
    pub fn warn(&mut self, msg: impl Display) {
        self.checks
            .push((true, msg.to_string(), self.scope.clone()));
    }

    /// A hint (something worth knowing, not wrong), for the Check section.
    pub fn hint(&mut self, msg: impl Display) {
        self.checks
            .push((false, msg.to_string(), self.scope.clone()));
    }

    /// The Check section: every warning (`!`), then every hint (`·`); none
    /// when there are neither.
    pub fn checks(&mut self) {
        if self.checks.is_empty() {
            return;
        }
        let checks = merge_checks(std::mem::take(&mut self.checks), &self.populations);
        self.section("Check");
        for (warn, msg) in checks {
            let (mark, style) = if warn {
                ("!", Style::Warn)
            } else {
                ("·", Style::Hint)
            };
            let lines: Vec<String> = msg.lines().flat_map(|l| wrap(l, 74)).collect();
            for (i, line) in lines.iter().enumerate() {
                let lead = if i == 0 { mark } else { " " };
                self.emit(&format!("  {lead} {line}"), Some(style));
            }
        }
    }

    /// An error, on stderr and in the log, after any checks collected so
    /// far; the caller then stops.
    pub fn error(&mut self, msg: impl Display) {
        self.checks();
        self.emit("", None);
        self.emit(&format!("error: {msg}"), Some(Style::Error));
    }

    /// A section's heading in the log alone, after a blank line.
    pub fn detail_section(&mut self, title: impl Display) {
        self.write(&format!("\n{title}\n"));
    }

    /// Lines of the current section in the log alone, indented as `block`'s.
    pub fn detail_block(&mut self, b: &Block) {
        for line in b.lines() {
            self.write(&format!("  {line}\n"));
        }
    }

    /// Text for the log alone.
    pub fn detail(&mut self, text: impl Display) {
        let mut text = text.to_string();
        if !text.ends_with('\n') {
            text.push('\n');
        }
        self.write(&text);
    }

    fn write(&mut self, text: &str) {
        if let Some(buffer) = &mut self.buffer {
            buffer.push_str(text);
        }
        if let Some(f) = &mut self.file
            && let Err(e) = f.write_all(text.as_bytes())
        {
            // Losing the log should not lose the run.
            say!("  ! cannot write the log: {e}. The run continues without it");
            self.file = None;
        }
    }
}

/// What a stage of a run tells its user beyond its rows in the report, so
/// that every stage reports the same way: warnings and hints for the Check
/// section, and a table of detail for the log alone.
pub trait Report {
    /// Each one a line under Check, marked `!`.
    fn warnings(&self) -> Vec<String> {
        Vec::new()
    }
    /// Each one a line under Check, marked `·`.
    fn hints(&self) -> Vec<String> {
        Vec::new()
    }
    /// A titled table for the log.
    fn detail(&self) -> Option<(String, crate::textio::Table)> {
        None
    }
}

impl RunLog {
    /// A stage's warnings and hints (for Check) and its detail (to the log).
    pub fn report(&mut self, r: &impl Report) {
        for w in r.warnings() {
            self.warn(w);
        }
        for h in r.hints() {
            self.hint(h);
        }
        if let Some((title, table)) = r.detail() {
            self.detail(format!("\n{title}:\n{table}"));
        }
    }
}

/// The command line, quoted for a POSIX shell where needed.
pub fn command_line() -> String {
    let safe = |a: &str| {
        !a.is_empty()
            && a.bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"-_./=:,+@%".contains(&b))
    };
    std::env::args()
        .map(|a| {
            if safe(&a) {
                a
            } else {
                format!("'{}'", a.replace('\'', r"'\''"))
            }
        })
        .collect::<Vec<_>>()
        .join(" ")
}

/// Now, as `YYYY-MM-DD HH:MM:SS UTC`.
pub fn utc_now() -> String {
    let secs = SystemTime::now()
        .duration_since(SystemTime::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    utc_date(secs)
}

/// Seconds since the Unix epoch as `YYYY-MM-DD HH:MM:SS UTC`.
fn utc_date(secs: u64) -> String {
    let (days, rem) = (secs / 86400, secs % 86400);
    // Civil date from days since 1970-01-01 (Howard Hinnant's algorithm).
    let z = days as i64 + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + (m <= 2) as i64;
    format!(
        "{y:04}-{m:02}-{d:02} {:02}:{:02}:{:02} UTC",
        rem / 3600,
        rem / 60 % 60,
        rem % 60
    )
}

/// Peak resident memory of this process in bytes, where the system says
/// (Linux: VmHWM).
pub fn peak_rss() -> Option<u64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    let line = status.lines().find(|l| l.starts_with("VmHWM:"))?;
    let kb: u64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kb * 1024)
}

/// Bytes as MiB or GiB, for people.
pub fn human_bytes(b: u64) -> String {
    let mib = b as f64 / (1u64 << 20) as f64;
    if mib < 1024.0 {
        format!("{mib:.1} MiB")
    } else {
        format!("{:.2} GiB", mib / 1024.0)
    }
}

/// A progress line on stderr, redrawn a few times a second while `done`
/// counts towards `total`. Shown only when stderr is a terminal, so logs and
/// pipes get none of it.
pub struct Progress {
    pub done: Arc<AtomicUsize>,
    stop: Arc<AtomicBool>,
    thread: Option<std::thread::JoinHandle<()>>,
}

impl Progress {
    pub fn start(what: &'static str, total: usize) -> Progress {
        let done = Arc::new(AtomicUsize::new(0));
        let stop = Arc::new(AtomicBool::new(false));
        let thread = (std::io::stderr().is_terminal() && total > 0).then(|| {
            let (done, stop) = (done.clone(), stop.clone());
            std::thread::spawn(move || {
                let t0 = Instant::now();
                while !stop.load(Ordering::Relaxed) {
                    std::thread::park_timeout(Duration::from_millis(250));
                    let d = done.load(Ordering::Relaxed).min(total);
                    let secs = t0.elapsed().as_secs_f64();
                    let eta = if d > 0 && secs > 1.0 {
                        format!(", about {:.0}s left", secs * (total - d) as f64 / d as f64)
                    } else {
                        String::new()
                    };
                    say_part!(
                        "\r\x1b[K  {what} {:.0}% ({d} of {total}){eta}",
                        100.0 * d as f64 / total as f64
                    );
                }
                say_part!("\r\x1b[K");
            })
        });
        Progress { done, stop, thread }
    }

    /// Stop and clear the line.
    pub fn finish(mut self) {
        self.stop.store(true, Ordering::Relaxed);
        if let Some(t) = self.thread.take() {
            t.thread().unpark();
            let _ = t.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn log_names() {
        assert_eq!(log_path("panel").as_deref(), Some("panel.log"));
        assert_eq!(log_path("x.ihs.out").as_deref(), Some("x.ihs.log"));
        assert_eq!(log_path("x.ihs.out.gz").as_deref(), Some("x.ihs.log"));
        #[cfg(unix)]
        assert_eq!(log_path("/dev/null"), None);
    }

    /// `merge_checks` of hints, each a text and its population, in a run of
    /// `populations`.
    fn merged(hints: &[(&str, Option<&str>)], populations: &[&str]) -> Vec<String> {
        let checks = hints
            .iter()
            .map(|&(msg, p)| (false, msg.to_string(), p.map(String::from)))
            .collect();
        let populations: Vec<String> = populations.iter().map(|p| p.to_string()).collect();
        merge_checks(checks, &populations)
            .into_iter()
            .map(|c| c.1)
            .collect()
    }

    #[test]
    fn a_text_of_every_population_is_listed_once_without_names() {
        let hints = [("x", Some("A")), ("x", Some("B")), ("x", Some("C"))];
        assert_eq!(merged(&hints, &["A", "B", "C"]), ["x"]);
    }

    #[test]
    fn a_text_of_some_populations_is_listed_after_their_names() {
        let hints = [
            ("x", Some("A")),
            ("y", Some("A")),
            ("x", Some("B")),
            ("x", Some("B")),
        ];
        assert_eq!(merged(&hints, &["A", "B", "C"]), ["A, B: x", "A: y"]);
    }

    #[test]
    fn more_than_three_names_are_counted() {
        let all = ["A", "B", "C", "D", "E", "F", "G", "H", "I"];
        let hints: Vec<_> = all[..8].iter().map(|&p| ("x", Some(p))).collect();
        assert_eq!(merged(&hints, &all), ["A, B, C and 5 more: x"]);
        assert_eq!(merged(&hints[..3], &all), ["A, B, C: x"]);
    }

    #[test]
    fn messages_of_the_whole_run_stay_as_they_are() {
        let hints = [("x", None), ("x", Some("A")), ("z", None), ("x", Some("B"))];
        assert_eq!(merged(&hints, &["A", "B"]), ["x", "x", "z"]);
    }

    #[test]
    fn without_populations_only_the_warnings_move_first() {
        let checks = [(false, "h"), (true, "w"), (false, "h"), (true, "v")]
            .map(|(warn, msg)| (warn, msg.to_string(), None));
        let got = merge_checks(checks.to_vec(), &[]);
        let want = [(true, "w"), (true, "v"), (false, "h"), (false, "h")]
            .map(|(warn, msg)| (warn, msg.to_string()));
        assert_eq!(got, want);
    }

    #[test]
    fn utc_dates() {
        // Against Python's datetime: the epoch, a leap day, today, and 2100
        // (not a leap year).
        for (secs, want) in [
            (0, "1970-01-01 00:00:00 UTC"),
            (951_782_400, "2000-02-29 00:00:00 UTC"),
            (1_793_318_399, "2026-10-29 23:59:59 UTC"),
            (4_107_628_799, "2100-03-01 23:59:59 UTC"),
        ] {
            assert_eq!(utc_date(secs), want);
        }
    }
}
