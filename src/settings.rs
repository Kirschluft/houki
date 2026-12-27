//! The settings record: what a run used, as data.
//!
//! Every scan and every `houki norm` writes one JSON file beside its log,
//! `<PREFIX>.settings.json`. It holds every setting with its default
//! applied, each statistic's own values under its own name, and it is split
//! by what a setting touches: `scan`, `norm` and `windows` decide the scores,
//! `input`, `output` and `run` do not. A program that wants to know how a
//! file was made reads this, not the log.
//!
//! The record is a tree of [`Value`]. One writer and one reader live here,
//! and the log's `parameters:` block is printed from the same tree
//! ([`text`]), so the three cannot say different things. `houki norm` reads
//! the record of the scan that wrote its input and carries that statistic's
//! `scan` settings into its own record ([`carried`]), so a normalised file
//! has one complete record beside it however it was made.

use crate::Region;
use crate::post::norm::{BinSpec, Crit, DensitySpec, Grouping, NormMethod};
use crate::post::windows::{Measure, WindowSpec, windows_path};

/// The record's layout. A reader checks it: a change that a reader of the
/// old layout would misread gets a new number.
pub const FORMAT: u64 = 1;

/// A JSON value. A map keeps the order it was built in.
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Null,
    Bool(bool),
    Num(f64),
    Str(String),
    List(Vec<Value>),
    Map(Vec<(String, Value)>),
}

impl From<bool> for Value {
    fn from(b: bool) -> Value {
        Value::Bool(b)
    }
}

impl From<f64> for Value {
    fn from(x: f64) -> Value {
        if x.is_finite() {
            Value::Num(x)
        } else {
            Value::Null
        }
    }
}

impl From<u64> for Value {
    fn from(x: u64) -> Value {
        Value::Num(x as f64)
    }
}

impl From<usize> for Value {
    fn from(x: usize) -> Value {
        Value::Num(x as f64)
    }
}

impl From<&str> for Value {
    fn from(s: &str) -> Value {
        Value::Str(s.to_string())
    }
}

impl From<String> for Value {
    fn from(s: String) -> Value {
        Value::Str(s)
    }
}

impl<T: Into<Value>> From<Option<T>> for Value {
    fn from(v: Option<T>) -> Value {
        v.map_or(Value::Null, Into::into)
    }
}

impl<T: Into<Value>> From<Vec<T>> for Value {
    fn from(v: Vec<T>) -> Value {
        Value::List(v.into_iter().map(Into::into).collect())
    }
}

/// A map from its entries, in their order.
pub fn map<const N: usize>(entries: [(&str, Value); N]) -> Value {
    Value::Map(
        entries
            .into_iter()
            .map(|(k, v)| (k.to_string(), v))
            .collect(),
    )
}

impl Value {
    /// The entry `key` of a map.
    pub fn get(&self, key: &str) -> Option<&Value> {
        match self {
            Value::Map(m) => m.iter().find(|(k, _)| k == key).map(|(_, v)| v),
            _ => None,
        }
    }

    /// The value at a path of keys.
    pub fn at(&self, path: &[&str]) -> Option<&Value> {
        path.iter().try_fold(self, |v, k| v.get(k))
    }

    pub fn as_str(&self) -> Option<&str> {
        match self {
            Value::Str(s) => Some(s),
            _ => None,
        }
    }

    pub fn as_list(&self) -> Option<&[Value]> {
        match self {
            Value::List(l) => Some(l),
            _ => None,
        }
    }

    /// Set or add the entry `key` of a map.
    pub fn set(&mut self, key: &str, value: Value) {
        if let Value::Map(m) = self {
            match m.iter_mut().find(|(k, _)| k == key) {
                Some(entry) => entry.1 = value,
                None => m.push((key.to_string(), value)),
            }
        }
    }

    /// The value on one line, as JSON.
    pub fn compact(&self) -> String {
        let mut s = String::new();
        self.write_into(&mut s, None);
        s
    }

    /// The value as a JSON document: one entry per line, lists of plain
    /// values on one line.
    pub fn write(&self) -> String {
        let mut s = String::new();
        self.write_into(&mut s, Some(0));
        s.push('\n');
        s
    }

    fn is_plain(&self) -> bool {
        !matches!(self, Value::List(_) | Value::Map(_))
    }

    fn write_into(&self, s: &mut String, indent: Option<usize>) {
        let pad = |s: &mut String, depth: usize| s.push_str(&"  ".repeat(depth));
        match self {
            Value::Null => s.push_str("null"),
            Value::Bool(b) => s.push_str(if *b { "true" } else { "false" }),
            Value::Num(x) => s.push_str(&number(*x)),
            Value::Str(t) => quote(t, s),
            Value::List(l) => {
                let lines = indent.filter(|_| !l.iter().all(Value::is_plain));
                s.push('[');
                for (i, v) in l.iter().enumerate() {
                    if i > 0 {
                        s.push_str(if lines.is_some() { "," } else { ", " });
                    }
                    if let Some(d) = lines {
                        s.push('\n');
                        pad(s, d + 1);
                    }
                    v.write_into(s, lines.map(|d| d + 1));
                }
                if let (Some(d), false) = (lines, l.is_empty()) {
                    s.push('\n');
                    pad(s, d);
                }
                s.push(']');
            }
            Value::Map(m) => {
                s.push('{');
                for (i, (k, v)) in m.iter().enumerate() {
                    if i > 0 {
                        s.push_str(if indent.is_some() { "," } else { ", " });
                    }
                    if let Some(d) = indent {
                        s.push('\n');
                        pad(s, d + 1);
                    }
                    quote(k, s);
                    s.push_str(": ");
                    v.write_into(s, indent.map(|d| d + 1));
                }
                if let (Some(d), false) = (indent, m.is_empty()) {
                    s.push('\n');
                    pad(s, d);
                }
                s.push('}');
            }
        }
    }

    /// A JSON document read back. Reads everything [`Value::write`] and
    /// [`Value::compact`] write, and standard JSON beside.
    pub fn parse(text: &str) -> Result<Value, String> {
        let mut p = Parser {
            text: text.as_bytes(),
            at: 0,
        };
        let v = p.value()?;
        p.space();
        if p.at != p.text.len() {
            return Err(p.error("text after the value"));
        }
        Ok(v)
    }
}

/// A number as JSON: an integer without a fraction, anything else as the
/// shortest text that reads back as the same f64.
fn number(x: f64) -> String {
    if !x.is_finite() {
        "null".to_string()
    } else if x.fract() == 0.0 && x.abs() < 1e15 {
        format!("{}", x as i64)
    } else {
        format!("{x}")
    }
}

fn quote(text: &str, s: &mut String) {
    s.push('"');
    for c in text.chars() {
        match c {
            '"' => s.push_str("\\\""),
            '\\' => s.push_str("\\\\"),
            '\n' => s.push_str("\\n"),
            '\r' => s.push_str("\\r"),
            '\t' => s.push_str("\\t"),
            c if (c as u32) < 0x20 => s.push_str(&format!("\\u{:04x}", c as u32)),
            c => s.push(c),
        }
    }
    s.push('"');
}

struct Parser<'a> {
    text: &'a [u8],
    at: usize,
}

impl Parser<'_> {
    fn error(&self, what: &str) -> String {
        format!("not a settings record: {what} at byte {}", self.at)
    }

    fn space(&mut self) {
        while self
            .text
            .get(self.at)
            .is_some_and(|c| c.is_ascii_whitespace())
        {
            self.at += 1;
        }
    }

    fn eat(&mut self, word: &str) -> bool {
        let ok = self.text[self.at..].starts_with(word.as_bytes());
        if ok {
            self.at += word.len();
        }
        ok
    }

    fn value(&mut self) -> Result<Value, String> {
        self.space();
        match self.text.get(self.at) {
            None => Err(self.error("the text ends")),
            Some(b'{') => {
                self.at += 1;
                let mut m = Vec::new();
                loop {
                    self.space();
                    if self.eat("}") {
                        break;
                    }
                    if !m.is_empty() && !self.eat(",") {
                        return Err(self.error("no comma between entries"));
                    }
                    self.space();
                    let key = self.string()?;
                    self.space();
                    if !self.eat(":") {
                        return Err(self.error("no colon after a key"));
                    }
                    m.push((key, self.value()?));
                }
                Ok(Value::Map(m))
            }
            Some(b'[') => {
                self.at += 1;
                let mut l = Vec::new();
                loop {
                    self.space();
                    if self.eat("]") {
                        break;
                    }
                    if !l.is_empty() && !self.eat(",") {
                        return Err(self.error("no comma between values"));
                    }
                    l.push(self.value()?);
                }
                Ok(Value::List(l))
            }
            Some(b'"') => self.string().map(Value::Str),
            Some(_) if self.eat("null") => Ok(Value::Null),
            Some(_) if self.eat("true") => Ok(Value::Bool(true)),
            Some(_) if self.eat("false") => Ok(Value::Bool(false)),
            Some(_) => {
                let from = self.at;
                while self
                    .text
                    .get(self.at)
                    .is_some_and(|c| matches!(c, b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E'))
                {
                    self.at += 1;
                }
                std::str::from_utf8(&self.text[from..self.at])
                    .ok()
                    .and_then(|t| t.parse::<f64>().ok())
                    .filter(|x| x.is_finite())
                    .map(Value::Num)
                    .ok_or_else(|| self.error("not a value"))
            }
        }
    }

    fn string(&mut self) -> Result<String, String> {
        if !self.eat("\"") {
            return Err(self.error("no string"));
        }
        let mut out = Vec::new();
        loop {
            let Some(&c) = self.text.get(self.at) else {
                return Err(self.error("a string does not end"));
            };
            self.at += 1;
            match c {
                b'"' => break,
                b'\\' => {
                    let Some(&e) = self.text.get(self.at) else {
                        return Err(self.error("a string does not end"));
                    };
                    self.at += 1;
                    let ch = match e {
                        b'"' => '"',
                        b'\\' => '\\',
                        b'/' => '/',
                        b'n' => '\n',
                        b'r' => '\r',
                        b't' => '\t',
                        b'b' => '\u{8}',
                        b'f' => '\u{c}',
                        b'u' => {
                            let hex = self
                                .text
                                .get(self.at..self.at + 4)
                                .and_then(|h| std::str::from_utf8(h).ok())
                                .and_then(|h| u32::from_str_radix(h, 16).ok())
                                .and_then(char::from_u32)
                                .ok_or_else(|| self.error("a bad \\u escape"))?;
                            self.at += 4;
                            hex
                        }
                        _ => return Err(self.error("a bad escape")),
                    };
                    out.extend_from_slice(ch.encode_utf8(&mut [0; 4]).as_bytes());
                }
                c => out.push(c),
            }
        }
        String::from_utf8(out).map_err(|_| self.error("a string that is not UTF-8"))
    }
}

/// The record beside the log of output prefix or file name `out`, by the
/// log's own rule (`runlog::log_path`): `<PREFIX>.settings.json`.
pub fn settings_path(out: &str) -> Option<String> {
    crate::runlog::log_path(out)
        .map(|log| format!("{}.settings.json", log.trim_end_matches(".log")))
}

/// The record beside a file `houki norm` wrote: `<norm file>.settings.json`.
pub fn norm_settings_path(norm_file: &str) -> String {
    format!("{}.settings.json", norm_file.trim_end_matches(".gz"))
}

/// The top of a record: the version, the layout and which command wrote it.
pub fn head(command: &str) -> Vec<(String, Value)> {
    vec![
        ("houki".to_string(), env!("CARGO_PKG_VERSION").into()),
        ("format".to_string(), FORMAT.into()),
        ("command".to_string(), command.into()),
    ]
}

/// How a statistic is normalised and summarised in windows.
pub struct Normalisation<'a> {
    pub bins: BinSpec,
    pub crit: Crit,
    pub method: NormMethod,
    pub grouping: &'a Grouping,
    pub density: Option<DensitySpec>,
    pub windows: Option<&'a WindowSpec>,
}

impl Normalisation<'_> {
    /// The `norm` settings. Each key is the option that sets it. A
    /// statistic with one genome-wide bin has no bins to name.
    pub fn norm(&self) -> Value {
        let (bins, width, mode): (Value, Value, Value) = match self.bins {
            BinSpec::Count(n) => (n.into(), Value::Null, "width".into()),
            BinSpec::Width(w) => (
                self.bins.step_and_count().1.into(),
                w.into(),
                "width".into(),
            ),
            BinSpec::Quantile(n) => (n.into(), Value::Null, "count".into()),
            BinSpec::Single => (Value::Null, Value::Null, Value::Null),
        };
        let (crit_val, crit_percent): (Value, Value) = match self.crit {
            Crit::Value(x) => (x.into(), Value::Null),
            Crit::Percent(p) => (Value::Null, p.into()),
        };
        map([
            ("bins", bins),
            ("bin_width", width),
            ("bin_mode", mode),
            ("crit_val", crit_val),
            ("crit_percent", crit_percent),
            ("norm_center", self.method.center.name().into()),
            ("norm_scale", self.method.scale.name().into()),
            (
                "norm_by",
                match self.grouping {
                    Grouping::Genome => "genome",
                    Grouping::Chrom => "chrom",
                    Grouping::Groups { .. } => "groups",
                }
                .into(),
            ),
            (
                "norm_groups",
                match self.grouping {
                    Grouping::Groups { file, .. } => file.as_str().into(),
                    _ => Value::Null,
                },
            ),
            ("density_norm", self.density.is_some().into()),
            ("density_window", self.density.map(|d| d.half_window).into()),
            ("p_value", self.method.p_value.map(|t| t.name()).into()),
            ("p_adjust", self.method.adjust.map(|a| a.name()).into()),
        ])
    }

    /// The `windows` settings, null without window summaries.
    pub fn windows(&self) -> Value {
        match self.windows {
            None => Value::Null,
            Some(w) => map([
                ("winsize", w.size.into()),
                ("win_step", w.step.into()),
                ("win_offset", w.offset.into()),
                ("min_snps", w.min_snps.into()),
                ("qbins", w.qbins.into()),
                ("win_crit", w.crit.into()),
                ("win_rank", w.rank.name().into()),
            ]),
        }
    }

    /// The options with which `houki norm` repeats this normalisation on
    /// other files of the statistic: every one of them spelled out, so the
    /// repeat does not depend on a default.
    pub fn args(&self) -> Vec<String> {
        let mut a: Vec<String> = Vec::new();
        let mut put = |flag: &str, value: Option<String>| {
            a.push(flag.to_string());
            a.extend(value);
        };
        match self.bins {
            BinSpec::Count(n) => put("--bins", Some(n.to_string())),
            BinSpec::Width(w) => put("--bin-width", Some(w.to_string())),
            BinSpec::Quantile(n) => {
                put("--bins", Some(n.to_string()));
                put("--bin-mode", Some("count".into()));
            }
            BinSpec::Single => {}
        }
        match self.crit {
            Crit::Value(x) => put("--crit-val", Some(x.to_string())),
            Crit::Percent(p) => put("--crit-percent", Some(p.to_string())),
        }
        put("--norm-center", Some(self.method.center.name().into()));
        put("--norm-scale", Some(self.method.scale.name().into()));
        match self.grouping {
            Grouping::Genome => put("--norm-by", Some("genome".into())),
            Grouping::Chrom => put("--norm-by", Some("chrom".into())),
            Grouping::Groups { file, .. } => put("--norm-groups", Some(file.clone())),
        }
        if let Some(d) = self.density {
            put("--density-norm", None);
            put("--density-window", Some(d.half_window.to_string()));
        }
        if let Some(t) = self.method.p_value {
            put("--p-value", Some(t.name().into()));
        }
        if let Some(m) = self.method.adjust {
            put("--p-adjust", Some(m.name().into()));
        }
        match self.windows {
            None => put("--no-windows", None),
            Some(w) => {
                put("--winsize", Some(w.size.to_string()));
                put("--win-step", Some(w.step.to_string()));
                put("--win-offset", Some(w.offset.to_string()));
                put("--min-snps", Some(w.min_snps.to_string()));
                put("--qbins", Some(w.qbins.to_string()));
                if w.rank != Measure::Share {
                    put("--win-rank", Some(w.rank.name().into()));
                }
                if let Some(x) = w.crit {
                    put("--win-crit", Some(x.to_string()));
                }
            }
        }
        a
    }

    /// One entry of a statistic's `files`: an output, its normalised file
    /// and that file's windows.
    pub fn files(&self, out: &str, norm_file: Option<&str>) -> Value {
        map([
            ("out", out.into()),
            ("norm", norm_file.into()),
            (
                "windows",
                norm_file
                    .zip(self.windows)
                    .map(|(f, w)| windows_path(f, w))
                    .into(),
            ),
        ])
    }
}

/// The files of a statistic that is not normalised.
pub fn raw_files(out: &str) -> Value {
    map([
        ("out", out.into()),
        ("norm", Value::Null),
        ("windows", Value::Null),
    ])
}

/// What `houki norm` carries over from the scans that wrote its inputs.
pub struct Carried {
    /// The statistic's `scan` settings, null where an input has no record.
    pub scan: Value,
    /// The scoring options the scan was given, to repeat it.
    pub scan_args: Value,
    /// The first setting two inputs were scanned differently in: the two
    /// files, the setting, and each file's value.
    pub differ: Option<(String, String, String, String, String)>,
    /// The first two inputs that were scanned on different samples: each
    /// file and its samples, in words.
    pub samples: Option<(String, String, String, String)>,
    /// The inputs without a record, which the two above leave out. Empty
    /// when no input has one, and there is nothing to compare.
    pub unchecked: Vec<String>,
}

/// The keys of a record's `input` that say which samples a scan read; a key
/// a record lacks counts as null.
const SAMPLE_KEYS: [&str; 4] = ["pop", "ref_pop", "pops", "population"];

/// The values of [`SAMPLE_KEYS`] in a record.
fn sample_set(record: &Value) -> [Value; 4] {
    SAMPLE_KEYS.map(|k| record.at(&["input", k]).cloned().unwrap_or(Value::Null))
}

/// A record's samples in words: its population of --pops, or else its
/// population files.
fn samples_named(record: &Value) -> String {
    let [pop, ref_pop, pops, population] = sample_set(record);
    match (population.as_str(), pop.as_str(), ref_pop.as_str()) {
        (Some(p), ..) => format!("population {p} of {}", plain(&pops)),
        (None, Some(a), Some(b)) => format!("--pop {a} and --ref-pop {b}"),
        (None, Some(a), None) => format!("--pop {a}"),
        (None, None, _) => "every sample".to_string(),
    }
}

/// The file name of a path.
fn base(path: &str) -> &str {
    path.rsplit(['/', '\\']).next().unwrap_or(path)
}

/// Leave in `record` only the output files in `written`: a statistic's
/// `out`, `norm` or `windows` that this run did not write becomes null.
/// A run that scores nothing writes no output, and a file of that name may
/// lie there from an earlier run with other settings.
pub fn keep_written(record: &mut Value, written: &[String]) {
    let Value::Map(top) = record else { return };
    let Some((_, Value::Map(stats))) = top.iter_mut().find(|(k, _)| k == "statistics") else {
        return;
    };
    for (_, stat) in stats {
        let Value::Map(parts) = stat else { continue };
        let Some((_, Value::List(files))) = parts.iter_mut().find(|(k, _)| k == "files") else {
            continue;
        };
        for file in files {
            let Value::Map(kinds) = file else { continue };
            for (_, path) in kinds {
                if matches!(path, Value::Str(p) if !written.contains(p)) {
                    *path = Value::Null;
                }
            }
        }
    }
}

/// The scan record of an output file of statistic `stat`, if one lies
/// beside it and names this file: `<PREFIX>.settings.json` for
/// `<PREFIX>.<stat>.out`, or the record of a run whose `--out` named the
/// file.
pub fn scan_record(file: &str, stat: &str) -> Option<Value> {
    let stem = file
        .strip_suffix(".gz")
        .unwrap_or(file)
        .strip_suffix(".out")?;
    let prefix = stem.strip_suffix(&format!(".{stat}"));
    [Some(stem), prefix].into_iter().flatten().find_map(|p| {
        let text = std::fs::read_to_string(format!("{p}.settings.json")).ok()?;
        let record = Value::parse(&text).ok()?;
        let named = record
            .at(&["statistics", stat, "files"])?
            .as_list()?
            .iter()
            .any(|f| f.get("out").and_then(Value::as_str).map(base) == Some(base(file)));
        (record.get("format") == Some(&FORMAT.into()) && named).then_some(record)
    })
}

/// The regions of the scan that wrote `file`, from its record; none without
/// a record.
pub fn scan_regions(file: &str, stat: &str) -> Vec<Region> {
    let record = scan_record(file, stat);
    record
        .as_ref()
        .and_then(|r| r.at(&["input", "regions"])?.as_list())
        .into_iter()
        .flatten()
        .filter_map(|r| r.as_str()?.parse().ok())
        .collect()
}

/// The scan settings of the files `houki norm` is given: those of the
/// first file where every file has a record, and whether the files that
/// have one agree.
pub fn carried(files: &[String], stat: &str) -> Carried {
    let records: Vec<Option<Value>> = files.iter().map(|f| scan_record(f, stat)).collect();
    let part = |r: &Value, key: &str| {
        r.at(&["statistics", stat, key])
            .cloned()
            .unwrap_or(Value::Null)
    };
    let recorded: Vec<(&String, &Value)> = files
        .iter()
        .zip(&records)
        .filter_map(|(f, r)| Some((f, r.as_ref()?)))
        .collect();
    let Some(&(first_file, first)) = recorded.first() else {
        return Carried {
            scan: Value::Null,
            scan_args: Value::Null,
            differ: None,
            samples: None,
            unchecked: Vec::new(),
        };
    };
    let unchecked: Vec<String> = files
        .iter()
        .zip(&records)
        .filter(|(_, r)| r.is_none())
        .map(|(f, _)| f.clone())
        .collect();
    let scan = part(first, "scan");
    let differ = recorded.iter().skip(1).find_map(|(f, r)| {
        let (path, a, b) = diff(&scan, &part(r, "scan")).into_iter().next()?;
        Some((first_file.clone(), f.to_string(), path, a, b))
    });
    let samples = recorded
        .iter()
        .skip(1)
        .find(|(_, r)| sample_set(r) != sample_set(first))
        .map(|(f, r)| {
            (
                first_file.clone(),
                samples_named(first),
                f.to_string(),
                samples_named(r),
            )
        });
    // One set of settings for all the files, only where all are known.
    let (scan, scan_args) = if unchecked.is_empty() {
        (scan, part(first, "scan_args"))
    } else {
        (Value::Null, Value::Null)
    };
    Carried {
        scan,
        scan_args,
        differ,
        samples,
        unchecked,
    }
}

/// Where two trees differ: the path of each differing value and what each
/// side holds there ("-" where a side has nothing).
pub fn diff(a: &Value, b: &Value) -> Vec<(String, String, String)> {
    fn walk(
        a: Option<&Value>,
        b: Option<&Value>,
        path: &str,
        out: &mut Vec<(String, String, String)>,
    ) {
        match (a, b) {
            (Some(Value::Map(x)), Some(Value::Map(y))) => {
                let keys = x.iter().map(|(k, _)| k).chain(
                    y.iter()
                        .map(|(k, _)| k)
                        .filter(|k| !x.iter().any(|(j, _)| j == *k)),
                );
                for k in keys {
                    let (va, vb) = (
                        x.iter().find(|(j, _)| j == k).map(|(_, v)| v),
                        y.iter().find(|(j, _)| j == k).map(|(_, v)| v),
                    );
                    let at = if path.is_empty() {
                        k.clone()
                    } else {
                        format!("{path}.{k}")
                    };
                    walk(va, vb, &at, out);
                }
            }
            (a, b) if a == b => {}
            (a, b) => out.push((
                path.to_string(),
                a.map_or("-".to_string(), plain),
                b.map_or("-".to_string(), plain),
            )),
        }
    }
    let mut out = Vec::new();
    walk(Some(a), Some(b), "", &mut out);
    out
}

/// A value for a line of text: a string without its quotes, "-" for null,
/// a list's values with spaces between.
fn plain(v: &Value) -> String {
    match v {
        Value::Null => "-".to_string(),
        Value::Str(s) => s.clone(),
        Value::List(l) if l.is_empty() => "-".to_string(),
        Value::List(l) => l.iter().map(plain).collect::<Vec<_>>().join(" "),
        Value::Map(m) => m
            .iter()
            .map(|(k, v)| format!("{} {}", k.replace('_', "-"), plain(v)))
            .collect::<Vec<_>>()
            .join(", "),
        v => v.compact(),
    }
}

/// The record as the log's `parameters:` block: one line for each part of
/// the run and for each part of each statistic, every setting by the name
/// of its option.
pub fn text(record: &Value, path: Option<&str>) -> String {
    let mut lines: Vec<(String, String)> = Vec::new();
    for part in ["input", "output", "run"] {
        if let Some(v @ Value::Map(_)) = record.get(part) {
            lines.push((part.to_string(), plain(v)));
        }
    }
    if let Some(Value::Map(stats)) = record.get("statistics") {
        for (stat, v) in stats {
            for part in ["scan", "norm", "windows"] {
                match v.get(part) {
                    Some(p @ Value::Map(_)) => lines.push((format!("{stat} {part}"), plain(p))),
                    Some(Value::Null) => lines.push((format!("{stat} {part}"), "none".into())),
                    _ => {}
                }
            }
        }
    }
    let width = lines.iter().map(|(k, _)| k.len()).max().unwrap_or(0);
    let mut s = match path {
        Some(p) => format!("parameters (as JSON in {p}):\n"),
        None => "parameters:\n".to_string(),
    };
    for (k, v) in lines {
        s += &format!("  {k:<width$}  {v}\n");
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_written_reads_back_the_same() {
        let v = map([
            ("houki", "1.1.0".into()),
            ("format", FORMAT.into()),
            ("nothing", Value::Null),
            ("flags", vec![true, false].into()),
            (
                "numbers",
                vec![0.05, 1e-8, 100000.0, -2.5, 0.1 + 0.2, 1e300, 0.0].into(),
            ),
            (
                "text",
                vec![
                    "plain",
                    "a \"quoted\" one",
                    "back\\slash",
                    "tab\there",
                    "line\nbreak",
                    "é ü 木",
                    "\u{1}",
                ]
                .into(),
            ),
            ("empty", map([])),
            ("none", Value::List(Vec::new())),
            (
                "nested",
                map([(
                    "list",
                    Value::List(vec![map([("k", 1u64.into())]), Value::Null]),
                )]),
            ),
        ]);
        assert_eq!(Value::parse(&v.write()).unwrap(), v);
        assert_eq!(Value::parse(&v.compact()).unwrap(), v);
        // Integers are written without a fraction.
        assert!(v.write().contains("100000,"), "{}", v.write());
        assert!(v.compact().contains("\"format\": 1,"), "{}", v.compact());
    }

    #[test]
    fn standard_json_is_read_and_broken_text_is_refused() {
        let v = Value::parse(" {\"a\":[1,2.5e3,-0.5],\"b\":\"x\\u00e9\\/\",\"c\":{}} ").unwrap();
        assert_eq!(
            v,
            map([
                ("a", vec![1.0, 2500.0, -0.5].into()),
                ("b", "xé/".into()),
                ("c", map([])),
            ])
        );
        for bad in [
            "",
            "{",
            "{\"a\" 1}",
            "[1 2]",
            "\"open",
            "{} x",
            "nul",
            "{\"a\":}",
            "1e999",
        ] {
            assert!(Value::parse(bad).is_err(), "{bad:?} was read");
        }
    }

    #[test]
    fn a_difference_is_named_by_its_path() {
        let a = map([("maf", 0.05.into()), ("deep", map([("x", 1u64.into())]))]);
        let b = map([
            ("maf", 0.01.into()),
            ("deep", map([("x", 1u64.into()), ("y", "new".into())])),
        ]);
        assert_eq!(
            diff(&a, &b),
            vec![
                ("maf".to_string(), "0.05".to_string(), "0.01".to_string()),
                ("deep.y".to_string(), "-".to_string(), "new".to_string()),
            ]
        );
        assert!(diff(&a, &a).is_empty());
    }

    #[test]
    fn the_normalisations_options_say_what_its_settings_say() {
        let windows = WindowSpec {
            size: 50_000,
            step: 25_000,
            offset: 0,
            min_snps: 5,
            qbins: 10,
            crit: Some(3.0),
            rank: Measure::Share,
        };
        let n = Normalisation {
            bins: BinSpec::Width(0.025),
            crit: Crit::Percent(0.01),
            method: NormMethod::default(),
            grouping: &Grouping::Chrom,
            density: None,
            windows: Some(&windows),
        };
        assert_eq!(n.norm().get("bins"), Some(&40u64.into()));
        assert_eq!(n.norm().get("bin_width"), Some(&0.025.into()));
        assert_eq!(n.windows().get("win_crit"), Some(&3.0.into()));
        let args = n.args().join(" ");
        assert_eq!(
            args,
            "--bin-width 0.025 --crit-percent 0.01 --norm-center mean --norm-scale sd \
             --norm-by chrom --winsize 50000 --win-step 25000 --win-offset 0 --min-snps 5 \
             --qbins 10 --win-crit 3"
        );
        // The measure is in the settings, and in the options when it is not
        // the default.
        assert_eq!(n.windows().get("win_rank"), Some(&"share".into()));
        for (rank, name) in [(Measure::Mean, "mean"), (Measure::Top, "top")] {
            let ranked = WindowSpec { rank, ..windows };
            let n = Normalisation {
                windows: Some(&ranked),
                ..n
            };
            assert_eq!(n.windows().get("win_rank"), Some(&name.into()));
            let args = n.args().join(" ");
            assert!(
                args.contains(&format!("--qbins 10 --win-rank {name} --win-crit 3")),
                "{args}"
            );
        }
        // One genome-wide bin: no bins to name, in the settings or the options.
        let one = Normalisation {
            bins: BinSpec::Single,
            crit: Crit::Value(2.0),
            density: Some(DensitySpec {
                half_window: 500_000,
            }),
            windows: None,
            ..n
        };
        assert_eq!(one.norm().get("bins"), Some(&Value::Null));
        assert_eq!(one.windows(), Value::Null);
        assert_eq!(
            one.args().join(" "),
            "--crit-val 2 --norm-center mean --norm-scale sd --norm-by chrom --density-norm \
             --density-window 500000 --no-windows"
        );
    }
}
