//! A run, stage by stage: what `houki --ihs` and `houki norm` do once their
//! options are checked. The command line (src/main.rs) only builds the specs.

use crate::garud::GarudParams;
use crate::incremental::GroupedUse;
use crate::input::{FloorReport, GeneticMap, Vcf, VcfFilter, read_vcf, read_vcf_many};
use crate::integrate::ihh12::Ihh12Params;
use crate::integrate::ihs::IhsNsl;
use crate::integrate::ihs::Params;
use crate::integrate::nsl::NslParams;
use crate::integrate::rsb::{RsbParams, XpJointRsb, XpRsb};
use crate::integrate::unphased::UnphasedParams;
use crate::integrate::xpehh::XpJoint;
use crate::integrate::xpehh::XpParams;
use crate::output::{
    self as output, CloseOnDrop, IhsLayout, Ordered, Output, PIECE, Unwritten, format_garud_rows,
    format_norm_rows, format_rows, norm_header, write_ordered, write_ordered_within,
};
use crate::panel::{Panel, min_minor};
use crate::post::files::normalise_files;
use crate::post::norm::{
    BinSpec, ChromScales, Crit, CritKind, DensitySpec, GroupSums, GroupedBins, Grouping, Moments,
    NormFormat, NormMethod, NormReport, sign_note,
};
use crate::post::windows::{
    SPARSE_HINT, WindowMaker, WindowSpec, WindowsReport, rank, sparse_excess, windows_path,
    write_windows,
};
use crate::runlog::{
    Block, Grid, Progress, RunLog, and, human_bytes, peak_rss, seconds, thousands, utc_now, was_not,
};
use crate::say;
use crate::scan::{Direction, Ihh, Loci, Outputs, Part, Statistic};
use crate::schedule::{ChunkTime, Machine, Schedule, scan_chunks};
use crate::textio::{Encoding, OutFile};
use std::sync::Mutex;
use std::time::Instant;

/// The work trace of a `--features trace` build, as `<PREFIX>.trace.tsv`
/// beside the log (none for a special output such as `/dev/null`).
fn write_trace(out: &str, log: &mut RunLog) -> Result<(), String> {
    let Some(path) = crate::runlog::log_path(out).map(|l| {
        let stem = l.strip_suffix(".log").unwrap_or(&l).to_string();
        format!("{stem}.trace.tsv")
    }) else {
        return Ok(());
    };
    std::fs::write(&path, crate::trace::total().table()).map_err(|e| format!("{path}: {e}"))?;
    log.hint(format!("work trace written to {path}"));
    Ok(())
}

/// The chunk timeline (`--trace-chunks`), one row per direction of each
/// chunk (a task) in start order, and a summary line: how busy the workers
/// were, and for how long at the end some of them had nothing left to take.
fn write_chunk_times(
    path: &str,
    panels: &[Panel],
    times: &[ChunkTime],
    log: &mut RunLog,
) -> Result<(), String> {
    use std::fmt::Write;
    let mut rows = times.to_vec();
    rows.sort_by(|a, b| a.start.total_cmp(&b.start));
    let mut s =
        String::from("chrom\torder\tside\tthread\tstart\tend\tcores\tsites\toverlap\trs\tre\n");
    for c in &rows {
        let (side, sites, overlap) = match c.side {
            Direction::Right => ("right", c.hi - c.rs, c.hi - c.re),
            Direction::Left => ("left", c.re - c.lo, c.rs - c.lo),
        };
        writeln!(
            s,
            "{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}",
            panels[c.panel].chrom,
            c.order,
            side,
            c.thread,
            c.start,
            c.end,
            c.re - c.rs,
            sites,
            overlap,
            c.rs,
            c.re
        )
        .unwrap();
    }
    std::fs::write(path, s).map_err(|e| format!("{path}: {e}"))?;

    let wall = rows.iter().map(|c| c.end).fold(0.0, f64::max);
    let busy: f64 = rows.iter().map(|c| c.end - c.start).sum();
    // The workers that took tasks: with teams, fewer than the threads.
    let workers = rows.iter().map(|c| c.thread + 1).max().unwrap_or(1);
    // The first worker to run out of chunks starts the tail.
    let mut last = vec![0.0f64; workers];
    for c in &rows {
        last[c.thread] = last[c.thread].max(c.end);
    }
    let first_idle = last.iter().copied().fold(f64::INFINITY, f64::min);
    log.hint(format!(
        "chunk timeline: {} tasks (chunk directions), workers busy {:.1}% of {:.2}s, the last {:.2}s with idle workers.\nWritten to {path}.",
        rows.len(),
        100.0 * busy / (workers as f64 * wall).max(f64::MIN_POSITIVE),
        wall,
        (wall - first_idle).max(0.0)
    ));
    Ok(())
}

/// `f(k)` for every `k < n` (mostly panels), on up to `threads` threads,
/// the results in the order of `k`. They are taken in order, one at a time.
fn per_panel<T: Send>(n: usize, threads: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let out: Vec<std::sync::Mutex<Option<T>>> = (0..n).map(|_| Default::default()).collect();
    std::thread::scope(|sc| {
        for _ in 0..threads.min(n).max(1) {
            sc.spawn(|| {
                loop {
                    let k = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if k >= n {
                        break;
                    }
                    *out[k].lock().unwrap() = Some(f(k));
                }
            });
        }
    });
    out.into_iter()
        .map(|m| m.into_inner().unwrap().expect("every panel done"))
        .collect()
}

/// The sites a thread reads at a time when the bins are summed.
const SUM_PIECE: usize = 1 << 16;

/// Durations of a run's sub-stages, for one line in the log: what a stage
/// costs is the first thing to know before making it faster.
struct Stages {
    done: Vec<(&'static str, f64)>,
    since: Instant,
}

impl Stages {
    fn new() -> Stages {
        Stages {
            done: Vec::new(),
            since: Instant::now(),
        }
    }

    /// The stage `name` ended now; the next one starts.
    fn mark(&mut self, name: &'static str) {
        self.done.push((name, self.since.elapsed().as_secs_f64()));
        self.since = Instant::now();
    }

    fn line(&self) -> String {
        let parts: Vec<String> = self
            .done
            .iter()
            .map(|(name, s)| format!("{name} {s:.3}s"))
            .collect();
        parts.join(", ")
    }
}

/// Everything a scan needs, checked.
pub struct ScanSpec {
    pub vcf: String,
    /// A genetic map to place the sites on.
    pub map: Option<String>,
    /// Raise every interval of the map to this share of its chromosome's
    /// mean rate before placing the sites (`--map-floor`).
    pub map_floor: Option<f64>,
    /// The reads of the VCF, each with its statistics: iHS and nSL on one
    /// population's sites, XP-EHH on both populations' (different samples
    /// and a different site rule, so a read of its own).
    pub reads: Vec<ReadSpec>,
    /// Scan each statistic in its own pass, even where they could share one
    /// (--separate-passes).
    pub separate_passes: bool,
    pub threads: usize,
    /// Print the TIMING (and COUNTERS) lines the bench scripts read.
    pub timing: bool,
    /// Write when and where each chunk was scanned to this file.
    pub trace_chunks: Option<String>,
    /// Threads per chunk direction, splitting the haplotypes (`--team`,
    /// src/team.rs); None lets the planner choose (`choose_teams`), 1 is the
    /// region split alone.
    pub team: Option<usize>,
    /// Defaults left in place that docs/setup.md advises changing; each is
    /// reported under Check where the data show it acts.
    pub advice: Advice,
}

/// Settings the run leaves at a default that docs/setup.md advises
/// changing, set by the CLI (not when --recommended or the option itself
/// is given). Under Check, two become hints and `unphased_maf` a warning, each
/// only where the data show the default acts.
#[derive(Clone, Copy, Debug, Default)]
pub struct Advice {
    /// iHH12 without --density-norm.
    pub ihh12_density: bool,
    /// iHH12 windows without --win-rank.
    pub ihh12_win_rank: bool,
    /// Unphased iHS or nSL without --maf. --recommended sets no MAF, so it
    /// leaves this warning on.
    pub unphased_maf: bool,
}

/// One read of the VCF: the samples and sites it keeps, and the statistics
/// computed on them, in output order.
pub struct ReadSpec {
    pub filter: VcfFilter,
    pub stats: Vec<StatSpec>,
    /// Sites below this MAF are read but not scored (`Panel::core_maf`,
    /// `--keep-low-freq`); 0 scores every site read.
    pub core_maf: f64,
    /// The population of a --pops read, which the report names; None for any
    /// other read.
    pub name: Option<String>,
}

impl ScanSpec {
    /// Every statistic of the run, in output order.
    pub fn stats(&self) -> impl Iterator<Item = &StatSpec> {
        self.reads.iter().flat_map(|r| r.stats.iter())
    }

    /// The --chrom and --region selection, the same for every read.
    pub fn regions(&self) -> &[crate::input::Region] {
        self.reads.first().map_or(&[], |r| &r.filter.regions)
    }
}

/// A statistic and its parameters.
#[derive(Clone, Copy, Debug)]
pub enum Stat {
    Ihs(Params),
    Nsl(NslParams),
    XpEhh(XpParams),
    XpNsl(XpParams),
    /// iHH12, one curve per core (its sides in `Locus::ihh1_*`).
    Ihh12(Ihh12Params),
    /// Unphased iHS or nSL (`--unphased`), as selscan writes them: named
    /// ihs and nsl (`Locus::unphased`).
    Unphased(UnphasedParams),
    /// H1, H12, H123 and H2/H1 in windows of sites.
    H12(GarudParams),
    /// Rsb: each population's INES (`Locus::ihh1_*` the first's).
    Rsb(RsbParams),
}

impl Stat {
    /// What it writes; H12 writes windows (`format_garud_rows`) instead.
    pub fn output(&self) -> &'static dyn Output {
        match self {
            Stat::Ihs(_) => &output::IHS,
            Stat::Nsl(_) => &output::NSL,
            Stat::XpEhh(_) => &output::XPEHH,
            Stat::XpNsl(_) => &output::XPNSL,
            Stat::Ihh12(_) => &output::IHH12,
            Stat::Unphased(u) if u.nsl => &output::UNPHASED_NSL,
            Stat::Unphased(_) => &output::UNPHASED_IHS,
            Stat::Rsb(_) => &output::RSB,
            Stat::H12(_) => unreachable!("H12 writes windows"),
        }
    }

    /// Its name in file names and in the score column, as selscan's.
    pub fn name(&self) -> &'static str {
        match self {
            Stat::H12(_) => "h12",
            _ => self.output().name(),
        }
    }

    /// Its name for people: "iHS", "nSL (unphased)".
    pub fn display(&self) -> String {
        match self {
            Stat::Ihs(_) => "iHS".into(),
            Stat::Nsl(_) => "nSL".into(),
            Stat::XpEhh(x) if x.unphased => "XP-EHH (unphased)".into(),
            Stat::XpNsl(x) if x.unphased => "XP-nSL (unphased)".into(),
            Stat::XpEhh(_) => "XP-EHH".into(),
            Stat::XpNsl(_) => "XP-nSL".into(),
            Stat::Ihh12(_) => "iHH12".into(),
            Stat::Unphased(u) if u.nsl => "nSL (unphased)".into(),
            Stat::Unphased(_) => "iHS (unphased)".into(),
            Stat::H12(_) => "H12".into(),
            Stat::Rsb(x) if x.unphased => "Rsb (unphased)".into(),
            Stat::Rsb(_) => "Rsb".into(),
        }
    }

    /// How far a curve of this statistic can reach from its core, as the
    /// schedule reads it (`Statistic::reach`).
    fn reach(&self) -> crate::Reach {
        match self {
            Stat::Ihs(x) => crate::Reach::bp(x.max_extend_bp),
            Stat::Ihh12(x) => crate::Reach::bp(x.max_extend_bp),
            Stat::Nsl(x) => match x.max_extend_sites {
                Some(k) => crate::Reach::Sites(k),
                None => crate::Reach::Unbounded,
            },
            Stat::XpEhh(x) | Stat::XpNsl(x) => x.extend,
            Stat::Unphased(x) => x.extend,
            Stat::Rsb(x) => x.extend,
            Stat::H12(_) => crate::Reach::Unbounded,
        }
    }

    /// The bounds a statistic counts in base pairs or in sites: its gap scale
    /// and largest gap (bp) and nSL's extension limit (sites), where it has them.
    fn bounds(&self) -> (Option<f64>, Option<u64>, Option<usize>) {
        let finite = |bp: f64| bp.is_finite().then_some(bp);
        let sites = |r: crate::Reach| match r {
            crate::Reach::Sites(k) | crate::Reach::Both(_, k) => Some(k),
            _ => None,
        };
        let gaps = |g: crate::Gaps| (finite(g.scale_bp()), g.max_gap());
        let ((scale, max_gap), sites) = match self {
            Stat::Ihs(x) => (gaps(x.gaps), None),
            Stat::Nsl(x) => (gaps(x.gaps), x.max_extend_sites),
            Stat::XpEhh(x) | Stat::XpNsl(x) => (gaps(x.gaps), sites(x.extend)),
            Stat::Ihh12(x) => (gaps(x.gaps), None),
            Stat::Unphased(x) => (gaps(x.gaps), sites(x.extend)),
            Stat::Rsb(x) => (gaps(x.gaps), sites(x.extend)),
            Stat::H12(_) => ((None, None), None),
        };
        (scale, max_gap, sites)
    }
}

/// One statistic of a run and where it goes.
pub struct StatSpec {
    pub stat: Stat,
    pub output: OutputSpec,
}

/// Where and how a statistic's output is written.
pub struct OutputSpec {
    pub file: String,
    pub layout: IhsLayout,
    pub encoding: Encoding,
    /// Normalisation (not with --no-norm).
    pub norm: Option<NormSpec>,
}

/// The normalised output, and its windows.
pub struct NormSpec {
    pub file: String,
    pub bins: BinSpec,
    pub crit: Crit,
    pub windows: Option<WindowSpec>,
    /// iHH12 only: standardise with the local marker density.
    pub density: Option<DensitySpec>,
    /// Centre, scale and p-value columns.
    pub method: NormMethod,
    /// Which chromosomes share bins.
    pub grouping: Grouping,
}

/// The scan's result, and what the stages after it read: one statistic's
/// results per panel, its own or one side of a joint scan's.
struct Scanned<'a> {
    spec: &'a ScanSpec,
    /// The statistic: its name, which loci it writes, its score.
    stat: Stat,
    out: &'a OutputSpec,
    panels: &'a [Panel],
    all: Vec<Vec<Ihh>>,
    /// With `--density-norm`: per panel, the score to standardise of each
    /// scored site (from `score.start`); NaN where none is written.
    density: Option<Vec<Vec<f64>>>,
    /// The threads this statistic's normalisation may keep busy.
    threads: usize,
}

/// What one statistic's pass took, for the closing sections. A pass that
/// scans two statistics carries its chunks and times on the first.
#[derive(Default)]
struct Pass {
    /// The statistic's `Stat::name`.
    stat: &'static str,
    /// The read's population (`ReadSpec::name`).
    population: Option<String>,
    /// The statistics scanned together, for the Time section: "iHS + nSL".
    label: String,
    chunks: usize,
    plan: f64,
    scan: f64,
    write: f64,
    norm: f64,
    /// The wall time of a pass's normalisation, on its first statistic:
    /// less than the sum of `norm` where statistics are normalised at once.
    norm_wall: f64,
    outcome: Outcome,
}

/// What a statistic came to, for its row of the Results table.
#[derive(Default)]
struct Outcome {
    /// For people: "iHS", "nSL (unphased)".
    name: String,
    /// The read's population (`ReadSpec::name`).
    population: Option<String>,
    /// Loci scored; None for H12, which writes windows.
    scored: Option<usize>,
    written: usize,
    /// Not written: (cut short at a sequence end or past --max-gap, zero iHH).
    unwritten: (usize, usize),
    /// Of those cut short, the ones with a gap over --max-gap within reach.
    at_gap: usize,
    /// --max-gap in bp, where it applies: a locus past a longer gap is not
    /// written.
    max_gap: Option<u64>,
    /// The limit in sites of nSL or unphased nSL.
    site_limit: Option<usize>,
    /// The mean gap in bp between the loci of the statistic's read.
    mean_gap: Option<u64>,
    norm: Option<NormOutcome>,
    windows: Option<WindowsOutcome>,
    /// H12: "windows of 400 sites, every 50".
    h12: Option<String>,
}

struct NormOutcome {
    written: usize,
    extreme: usize,
    rule: String,
    binning: String,
    method: String,
    density: Option<u64>,
}

struct WindowsOutcome {
    top: usize,
    what: String,
    best: Option<String>,
}

/// Run a scan: for each read, load, place on the map, scan, write,
/// normalise, windows, reporting each stage to `log`. An error names its
/// file.
pub fn scan(spec: &ScanSpec, log: &mut RunLog) -> Result<(), String> {
    let t0 = Instant::now();
    let mut t_load = 0.0;
    let mut map = None;
    let mut passes = Vec::new();
    if spec.reads.iter().any(|r| r.name.is_some()) {
        passes = scan_populations(spec, &mut map, &mut t_load, log)?;
    } else {
        for read in &spec.reads {
            let t_read = Instant::now();
            let v = read_vcf(&spec.vcf, &read.filter, spec.threads)
                .map_err(|e| format!("{}: {e}", spec.vcf))?;
            t_load += t_read.elapsed().as_secs_f64();
            let loaded = load_read(spec, read, v, &mut map, &mut t_load, log)?;
            log.section(if spec.reads.len() > 1 {
                let names: Vec<String> = read.stats.iter().map(|st| st.stat.display()).collect();
                format!("Input for {}", names.join(", "))
            } else {
                "Input".to_string()
            });
            log.block(&loaded.input);
            if !scorable(spec, read, &loaded.panels, log) {
                continue;
            }
            let n = loaded.panels.len();
            let mut scanned = scan_reads(spec, &[(read, 0..n)], &loaded.panels, log)?;
            for p in &mut scanned {
                p.outcome.mean_gap = loaded.mean_gap;
            }
            passes.extend(scanned);
        }
    }
    if passes.is_empty() {
        log.checks();
        return Ok(());
    }
    finish_run(spec, &passes, t0, t_load, log);
    Ok(())
}

/// The genetic map of a run, read once, and what --map-floor did to it.
type Map = Option<(GeneticMap, Option<FloorReport>)>;

/// One read's panels, its Input rows and the rows of the file it dropped.
struct Loaded {
    panels: Vec<Panel>,
    input: Block,
    dropped: u64,
    /// The mean gap in bp between its loci (`mean_gap`).
    mean_gap: Option<u64>,
}

/// One read's parsed panels described and placed on the map, with the
/// warnings and hints its data raise.
fn load_read(
    spec: &ScanSpec,
    read: &ReadSpec,
    v: Vcf,
    map: &mut Map,
    t_load: &mut f64,
    log: &mut RunLog,
) -> Result<Loaded, String> {
    let t_read = Instant::now();
    let (mut panels, mut input, dropped) = load(read, v, log);
    if let Some(path) = &spec.map {
        if map.is_none() {
            let read = GeneticMap::read(path).map_err(|e| e.to_string())?;
            *map = Some(match spec.map_floor {
                Some(f) => {
                    let (read, floor) = read.floored(f);
                    (read, Some(floor))
                }
                None => (read, None),
            });
        }
        let (map, floor) = map.as_ref().expect("read above");
        let mut placed = map
            .place_all(&mut panels)
            .map_err(|e| format!("{path}: {e}"))?;
        placed.floor = floor.as_ref().map(|f| FloorReport {
            factor: f.factor,
            chroms: f.chroms.clone(),
            skipped: f.skipped.clone(),
        });
        placed.rows(&mut input);
        log.report(&placed);
    }
    *t_load += t_read.elapsed().as_secs_f64();
    spacing(read, &panels, &mut input);
    let mean_gap = mean_gap(&panels);
    unphased_maf_warning(spec, read, &panels, log);
    Ok(Loaded {
        panels,
        input,
        dropped,
        mean_gap,
    })
}

/// The reads of --pops: every population loaded, one Input table of them all,
/// then each scanned and its panels dropped.
fn scan_populations(
    spec: &ScanSpec,
    map: &mut Map,
    t_load: &mut f64,
    log: &mut RunLog,
) -> Result<Vec<Pass>, String> {
    let name = |read: &ReadSpec| read.name.clone().unwrap_or_default();
    log.set_populations(spec.reads.iter().map(name).collect());
    // One parse of the file fills every population's panels.
    let t_read = Instant::now();
    let filters: Vec<VcfFilter> = spec.reads.iter().map(|r| r.filter.clone()).collect();
    let parsed = read_vcf_many(&spec.vcf, &filters, spec.threads)
        .map_err(|e| format!("{}: {e}", spec.vcf))?;
    *t_load += t_read.elapsed().as_secs_f64();
    let mut loaded = Vec::new();
    for (read, v) in spec.reads.iter().zip(parsed) {
        log.set_scope(read.name.as_deref());
        loaded.push(load_read(spec, read, v, map, t_load, log)?);
        log.set_scope(None);
    }
    log.section("Input");
    log.grid(&input_grid(&spec.reads, &loaded));
    for (read, l) in spec.reads.iter().zip(&loaded) {
        log.detail_section(format!("Input for {}", name(read)));
        log.detail_block(&l.input);
    }
    // Every population's panels in one queue, POPULATIONS_AT_ONCE of them.
    let mut passes = Vec::new();
    let mut loaded = spec.reads.iter().zip(loaded).peekable();
    while loaded.peek().is_some() {
        let (mut panels, mut reads) = (Vec::new(), Vec::new());
        let mut gaps = Vec::new();
        for (read, l) in loaded.by_ref().take(POPULATIONS_AT_ONCE) {
            log.set_scope(read.name.as_deref());
            if scorable(spec, read, &l.panels, log) {
                let from = panels.len();
                panels.extend(l.panels);
                gaps.push((read.name.as_deref(), l.mean_gap));
                reads.push((read, from..panels.len()));
            }
            log.set_scope(None);
        }
        if !reads.is_empty() {
            let mut scanned = scan_reads(spec, &reads, &panels, log)?;
            for p in &mut scanned {
                let of = gaps.iter().find(|g| g.0 == p.population.as_deref());
                p.outcome.mean_gap = of.and_then(|g| g.1);
            }
            passes.extend(scanned);
        }
    }
    Ok(passes)
}

/// Populations whose chunks share one queue: each holds its output files
/// open for as long.
const POPULATIONS_AT_ONCE: usize = 128;

/// One read's part of a pass: its statistics, one output file each, and its
/// panels among those scanned.
struct Job<'a> {
    population: Option<&'a str>,
    stats: Vec<&'a StatSpec>,
    panels: std::ops::Range<usize>,
}

/// The Input section of --pops: a row per population, from its block's rows.
fn input_grid(reads: &[ReadSpec], loaded: &[Loaded]) -> Grid {
    let mut g = Grid::new(&[
        "",
        "samples",
        "rows read",
        "dropped",
        "loci kept",
        "chromosomes",
        "median spacing",
    ]);
    for (read, l) in reads.iter().zip(loaded) {
        let value = |label: &str| l.input.value(label).unwrap_or("-").to_string();
        g.row(vec![
            read.name.clone().unwrap_or_default(),
            // "8 of 20"
            value("samples"),
            value("rows read"),
            thousands(l.dropped),
            value("loci kept"),
            thousands(l.panels.len() as u64),
            value("spacing"),
        ]);
    }
    g
}

/// The passes over the panels of `reads`, which have the same statistics
/// with the same parameters, each its range of `panels`: iHS and nSL in one,
/// and XP-EHH, XP-nSL and Rsb in one, unless --separate-passes. A pass takes
/// every read's chunks from one queue, so that many small panels keep the
/// threads busy without chunks that rescan each other's sites.
fn scan_reads<'a>(
    spec: &ScanSpec,
    reads: &[(&'a ReadSpec, std::ops::Range<usize>)],
    panels: &[Panel],
    log: &mut RunLog,
) -> Result<Vec<Pass>, String> {
    let mut passes = Vec::new();
    let read = reads[0].0;
    // Every read's part in a pass of the statistics `of` (of the first read).
    let jobs = |of: &[&StatSpec]| -> Vec<Job<'a>> {
        let at = |st: &&StatSpec| read.stats.iter().position(|x| std::ptr::eq(x, *st));
        let at: Vec<usize> = of.iter().map(|st| at(st).expect("its own")).collect();
        let job = |(read, panels): &(&'a ReadSpec, std::ops::Range<usize>)| {
            debug_assert!(at.iter().zip(of).all(|(&i, st)| {
                format!("{:?}", read.stats[i].stat) == format!("{:?}", st.stat)
            }));
            Job {
                population: read.name.as_deref(),
                stats: at.iter().map(|&i| &read.stats[i]).collect(),
                panels: panels.clone(),
            }
        };
        reads.iter().map(job).collect()
    };
    // iHH12 counts its own families (`IncrementalTop`) and window
    // statistics read the PBWT only: passes of their own, after the others
    // (their order in the run).
    let (ehh, own): (Vec<&StatSpec>, Vec<&StatSpec>) = read
        .stats
        .iter()
        .partition(|st| !matches!(st.stat, Stat::Ihh12(_) | Stat::H12(_)));
    match ehh.as_slice() {
        // XP-EHH, XP-nSL and Rsb: one pass, on one engine.
        [a, b, c] if !spec.separate_passes => {
            let (Stat::XpEhh(xpehh), Stat::XpNsl(xpnsl), Stat::Rsb(rsb)) = (a.stat, b.stat, c.stat)
            else {
                unreachable!("XP statistics come in the order XP-EHH, XP-nSL, Rsb");
            };
            passes.extend(run_pass(
                spec,
                &jobs(&[*a, *b, *c]),
                &XpJointRsb { xpehh, xpnsl, rsb },
                panels,
                log,
            )?);
        }
        // XP-EHH or XP-nSL, and Rsb.
        [a, b] if !spec.separate_passes && matches!(b.stat, Stat::Rsb(_)) => {
            let (Stat::XpEhh(xp) | Stat::XpNsl(xp), Stat::Rsb(rsb)) = (a.stat, b.stat) else {
                unreachable!("XP statistics come in the order XP-EHH, XP-nSL, Rsb");
            };
            passes.extend(run_pass(
                spec,
                &jobs(&[*a, *b]),
                &XpRsb { xp, rsb },
                panels,
                log,
            )?);
        }
        // Both from one PBWT and one engine per direction (docs/algorithm.md,
        // "Several statistics in one pass"), unless asked to scan them apart.
        [a, b] if !spec.separate_passes && matches!(a.stat, Stat::Ihs(_)) => {
            let (Stat::Ihs(ihs), Stat::Nsl(nsl)) = (a.stat, b.stat) else {
                unreachable!("statistics come in the order iHS, nSL");
            };
            passes.extend(run_pass(
                spec,
                &jobs(&[*a, *b]),
                &IhsNsl { ihs, nsl },
                panels,
                log,
            )?);
        }
        // XP-EHH and XP-nSL: one pass too, on the same engine.
        [a, b] if !spec.separate_passes && matches!(a.stat, Stat::XpEhh(_)) => {
            let (Stat::XpEhh(xpehh), Stat::XpNsl(xpnsl)) = (a.stat, b.stat) else {
                unreachable!("XP statistics come in the order XP-EHH, XP-nSL");
            };
            passes.extend(run_pass(
                spec,
                &jobs(&[*a, *b]),
                &XpJoint { xpehh, xpnsl },
                panels,
                log,
            )?);
        }
        stats => {
            for stat in stats {
                passes.extend(match stat.stat {
                    Stat::Ihs(prm) => run_pass(spec, &jobs(&[*stat]), &prm, panels, log)?,
                    Stat::Nsl(prm) => run_pass(spec, &jobs(&[*stat]), &prm, panels, log)?,
                    Stat::XpEhh(prm) | Stat::XpNsl(prm) => {
                        run_pass(spec, &jobs(&[*stat]), &prm, panels, log)?
                    }
                    Stat::Unphased(prm) => run_pass(spec, &jobs(&[*stat]), &prm, panels, log)?,
                    Stat::Rsb(prm) => run_pass(spec, &jobs(&[*stat]), &prm, panels, log)?,
                    Stat::Ihh12(_) | Stat::H12(_) => unreachable!("scanned apart"),
                });
            }
        }
    }
    for st in own {
        match st.stat {
            Stat::Ihh12(prm) => passes.extend(run_pass(spec, &jobs(&[st]), &prm, panels, log)?),
            Stat::H12(prm) => {
                for job in jobs(&[st]) {
                    let of = &panels[job.panels];
                    let st = job.stats[0];
                    log.set_scope(job.population);
                    passes.push(garud_pass(spec, job.population, st, &prm, of, log)?);
                    log.set_scope(None);
                }
            }
            _ => unreachable!("only iHH12 and H12 are scanned apart"),
        }
    }
    Ok(passes)
}

/// H1, H12, H123 and H2/H1 in windows of every panel, written in order.
fn garud_pass(
    spec: &ScanSpec,
    population: Option<&str>,
    st: &StatSpec,
    prm: &GarudParams,
    panels: &[Panel],
    log: &mut RunLog,
) -> Result<Pass, String> {
    let t0 = Instant::now();
    let (all, chunks) = crate::garud::scan_panels(panels, prm, spec.threads, spec.team);
    let t_scan = t0.elapsed().as_secs_f64();
    let t_write_start = Instant::now();
    let out = &st.output;
    let text = format_garud_rows(panels, &all, spec.threads);
    let mut w =
        OutFile::create(&out.file, out.encoding).map_err(|e| format!("{}: {e}", out.file))?;
    w.text(&text)
        .and_then(|_| w.finish())
        .map_err(|e| format!("{}: {e}", out.file))?;
    let written: usize = all.iter().map(Vec::len).sum();
    let short: Vec<&str> = panels
        .iter()
        .zip(&all)
        .filter(|(p, w)| w.is_empty() && !p.score.is_empty())
        .map(|(p, _)| p.chrom.as_str())
        .collect();
    if let Some(first) = short.first() {
        log.hint(format!(
            "{} chromosome{} fewer than {} sites and so no H12 window (first: {first})",
            short.len(),
            if short.len() == 1 { " has" } else { "s have" },
            prm.size
        ));
    }
    Ok(Pass {
        stat: st.stat.name(),
        population: population.map(String::from),
        label: "H12".into(),
        chunks,
        scan: t_scan,
        write: t_write_start.elapsed().as_secs_f64(),
        outcome: Outcome {
            name: "H12".into(),
            population: population.map(String::from),
            written,
            h12: Some(format!("windows of {} sites, every {}", prm.size, prm.step)),
            ..Outcome::default()
        },
        ..Pass::default()
    })
}

/// The closing sections: Results, Check, Time and memory, and the sign of
/// the scores.
fn finish_run(spec: &ScanSpec, passes: &[Pass], t0: Instant, t_load: f64, log: &mut RunLog) {
    let nstats = spec.stats().count();
    let total = t0.elapsed().as_secs_f64();
    let sum = |f: fn(&Pass) -> f64| passes.iter().map(f).sum::<f64>();
    let (t_scan, t_write) = (sum(|p| p.scan), sum(|p| p.write));
    for p in passes {
        log.detail(format!(
            "\ntimings{}: load {t_load:.3}s, scan {:.3}s (planning {:.3}s), \
             write {:.3}s, norm {:.3}s, total {total:.3}s",
            if nstats > 1 || p.population.is_some() {
                format!(" ({})", named(p.population.as_deref(), p.stat))
            } else {
                String::new()
            },
            p.scan,
            p.plan,
            p.write,
            p.norm
        ));
    }
    if spec.timing {
        // Machine-readable phase breakdown for bench/run.py. Emitted only on
        // request, so the default output is unchanged.
        say!("TIMING load={t_load:.4} scan={t_scan:.4} write={t_write:.4} total={total:.4}");
        if crate::counters::ENABLED {
            // Only a --features counters build counts anything; see
            // src/counters.rs for what each one means.
            let fields: Vec<String> = crate::counters::total()
                .fields()
                .iter()
                .map(|(name, value)| format!("{name}={value}"))
                .collect();
            say!("COUNTERS {}", fields.join(" "));
        }
    }
    let outcomes = passes.iter().map(|p| &p.outcome);
    if spec.reads.iter().any(|r| r.name.is_some()) {
        results_by_statistic(outcomes.clone(), log);
    } else {
        results(outcomes.clone(), log);
    }
    let mut hints = Vec::new();
    if spec.map.is_some() && spec.map_floor.is_none() {
        hints = zero_integral_hints(outcomes.clone());
    }
    hints.extend(gap_hints(outcomes));
    for (population, hint) in hints {
        log.set_scope(population.as_deref());
        log.hint(hint);
    }
    log.set_scope(None);
    log.checks();

    log.section("Time and memory");
    let mut b = Block::new();
    b.row("load", seconds(t_load), "");
    let scans = passes.iter().filter(|p| !p.label.is_empty());
    let per_population = spec.reads.iter().any(|r| r.name.is_some());
    if per_population {
        // One row per pass over all the populations that had it.
        let mut labels: Vec<&str> = Vec::new();
        for p in scans.clone() {
            if !labels.contains(&p.label.as_str()) {
                labels.push(&p.label);
            }
        }
        for label in labels {
            let of = scans.clone().filter(|p| p.label == label);
            let n = of.clone().count();
            let what = format!(
                "{}, {n} population{}, {}",
                in_one_pass(label, label),
                if n == 1 { "" } else { "s" },
                chunk_count(of.clone().map(|p| p.chunks).sum())
            );
            b.row("scan", seconds(of.map(|p| p.scan + p.write).sum()), what);
        }
    } else {
        for p in scans.clone() {
            b.row("scan", seconds(p.scan + p.write), scan_row(p));
        }
    }
    let t_norm = sum(|p| p.norm_wall);
    if passes.iter().any(|p| p.outcome.norm.is_some()) {
        b.row(
            "normalise",
            seconds(t_norm),
            "bins, normalised files, windows",
        );
    }
    b.row("total", seconds(total), "");
    if let Some(bytes) = peak_rss() {
        b.row("peak memory", human_bytes(bytes), "");
    }
    log.block(&b);
    if per_population {
        // Populations scanned from one queue have no times of their own.
        let own = scans.clone().all(|p| p.scan > 0.0);
        let mut b = Block::new();
        for p in scans {
            let time = if own {
                seconds(p.scan + p.write)
            } else {
                "-".into()
            };
            b.row("scan", time, scan_row(p));
        }
        log.detail_section("Scan by population");
        log.detail_block(&b);
    }

    let names: Vec<&str> = spec.stats().map(|s| s.stat.name()).collect();
    log.footer(sign_note(&names));
    log.detail(format!("finished: {}", utc_now()));
}

/// The Results section: one row per statistic, then what its columns mean
/// where that is not plain, and the most extreme window of each.
fn results<'a>(outcomes: impl Iterator<Item = &'a Outcome> + Clone, log: &mut RunLog) {
    log.section("Results");
    log.grid(&results_grid("", outcomes.clone(), |o| o.name.clone()));
    notes_and_best(
        log,
        results_notes(outcomes.clone()),
        &best_windows(outcomes),
    );
}

/// The Results section of --pops: a table per statistic with a row per
/// population, the notes once, and the most extreme windows in the log.
fn results_by_statistic<'a>(outcomes: impl Iterator<Item = &'a Outcome> + Clone, log: &mut RunLog) {
    log.section("Results");
    let mut names: Vec<&str> = Vec::new();
    for o in outcomes.clone() {
        if !names.contains(&o.name.as_str()) {
            names.push(&o.name);
        }
    }
    for (i, name) in names.into_iter().enumerate() {
        if i > 0 {
            log.blank();
        }
        let of = outcomes.clone().filter(|o| o.name == name);
        log.grid(&results_grid(name, of, |o| {
            o.population.clone().unwrap_or_default()
        }));
    }
    notes_and_best(log, results_notes(outcomes.clone()), &[]);
    let best = best_windows(outcomes);
    if !best.is_empty() {
        log.detail("\n  most extreme window");
        log.detail_block(&best_block(&best));
    }
}

/// The most extreme window of each statistic that has one: its name, with
/// the population, and the line.
fn best_windows<'a>(outcomes: impl Iterator<Item = &'a Outcome>) -> Vec<(String, String)> {
    outcomes
        .filter_map(|o| {
            let w = o.windows.as_ref()?;
            Some((o.full_name(), w.best.clone()?))
        })
        .collect()
}

impl Outcome {
    /// The statistic's name, after the population of a --pops read.
    fn full_name(&self) -> String {
        named(self.population.as_deref(), &self.name)
    }
}

/// A count of chunks, in words.
fn chunk_count(n: usize) -> String {
    format!(
        "{} chunk{}",
        thousands(n as u64),
        if n == 1 { "" } else { "s" }
    )
}

/// `shown` for the statistics of a pass, labelled `label`: a population's
/// name may hold a +, so it is `label` that is asked.
fn in_one_pass(label: &str, shown: &str) -> String {
    if label.contains('+') {
        format!("{shown} in one pass")
    } else {
        shown.to_string()
    }
}

/// The Time section's words for one pass.
fn scan_row(p: &Pass) -> String {
    let shown = named(p.population.as_deref(), &p.label);
    format!(
        "{}, {}",
        in_one_pass(&p.label, &shown),
        chunk_count(p.chunks)
    )
}

/// On a genetic map, a curve that lies in intervals without genetic distance
/// has an iHH of 0 and its locus is not written. One hint for each statistic
/// that loses more than 1% of its loci this way: `--map-floor` scores them.
fn zero_integral_hints<'a>(
    outcomes: impl Iterator<Item = &'a Outcome>,
) -> Vec<(Option<String>, String)> {
    outcomes
        .filter_map(|o| {
            let (scored, zero) = (o.scored?, o.unwritten.1);
            (100 * zero > scored).then(|| {
                let text = format!(
                    "{} of {} {} loci {} because an iHH came out 0 on the map.\n\
                     --map-floor gives every interval of the map some genetic distance, \
                     so such loci are scored (for example --map-floor 0.05).",
                    thousands(zero as u64),
                    thousands(scored as u64),
                    o.name,
                    was_not(zero, "written")
                );
                (o.population.clone(), text)
            })
        })
        .collect()
}

/// A sweep, or a stretch no one could genotype, can leave a gap longer than
/// --max-gap, and every curve that crosses it ends there: those loci are not
/// written, and a scan can lose a region's whole signal that way. One hint
/// for each statistic that does not write more than GAP_SHARE of its loci
/// with such a gap within reach. Where the loci are sparse for --max-gap
/// (`sparse_max_gap`), such gaps come from the spacing, and the hint names a
/// longer bound instead of none.
fn gap_hints<'a>(outcomes: impl Iterator<Item = &'a Outcome>) -> Vec<(Option<String>, String)> {
    outcomes
        .filter_map(|o| {
            let scored = o.scored?;
            let max_gap = o.max_gap?;
            (o.at_gap as f64 > GAP_SHARE * scored as f64).then(|| {
                // The hint, naming the bound or not.
                let lost = |bound: &str| {
                    format!(
                        "{} of {} {} loci next to a gap over --max-gap{bound} {}.",
                        thousands(o.at_gap as u64),
                        thousands(scored as u64),
                        o.name,
                        was_not(o.at_gap, "written")
                    )
                };
                let sparse = o
                    .mean_gap
                    .and_then(|g| Some((g, sparse_max_gap(g, max_gap)?)));
                let text = match sparse {
                    Some((mean, longer)) => {
                        let lost = lost(&format!(" {}", bp(max_gap)));
                        let mut text = format!(
                            "{lost}\n\
                             Loci here are {} apart on average, so such gaps are common. \
                             --max-gap {longer} ({SPARSE_GAP_FACTOR} times that) keeps \
                             more of these loci.",
                            about(mean)
                        );
                        if let Some(k) = o.site_limit.filter(|&k| k > SHORT_SITE_LIMIT) {
                            text.push_str(&format!(
                                "\nA longer site limit crosses more such gaps: on loci \
                                 this sparse, nSL's default of {SHORT_SITE_LIMIT} sites \
                                 keeps more loci than {k}."
                            ));
                        }
                        text
                    }
                    None => format!(
                        "{}\n\
                         A curve that crosses such a gap ends there, and a sweep can leave \
                         one. --max-gap 0 integrates across them instead.",
                        lost("")
                    ),
                };
                (o.population.clone(), text)
            })
        })
        .collect()
}

/// The share of a statistic's loci that have to be lost next to a long gap
/// before the run says so: on the real panels of docs/benchmarks.md the rule
/// costs 0.05%, so a run that loses a hundredfold more has an unusual gap.
const GAP_SHARE: f64 = 0.01;

/// The --max-gap suggested on sparse loci, in mean gaps between loci: 20
/// times the mean spacing, as the fitted settings of docs/research.md,
/// Section 3.53.
const SPARSE_GAP_FACTOR: u64 = 20;

/// The site limit up to which the gap hint says nothing of it: nSL's default.
const SHORT_SITE_LIMIT: usize = 100;

/// Where loci a mean `gap` bp apart are sparse for a --max-gap of `max_gap`
/// bp, the longer one to suggest: SPARSE_GAP_FACTOR gaps, to two significant
/// figures. None where that is no longer than `max_gap`.
fn sparse_max_gap(gap: u64, max_gap: u64) -> Option<u64> {
    let x = gap.saturating_mul(SPARSE_GAP_FACTOR);
    let mut unit = 1;
    while x / unit >= 100 {
        unit *= 10;
    }
    let rounded = (x.saturating_add(unit / 2) / unit).saturating_mul(unit);
    (rounded > max_gap).then_some(rounded)
}

/// The Results grid: one row per statistic, with the normalisation and
/// windows columns where any statistic has them.
fn results_grid<'a>(
    title: &str,
    outcomes: impl Iterator<Item = &'a Outcome> + Clone,
    name: impl Fn(&Outcome) -> String,
) -> Grid {
    let any_norm = outcomes.clone().any(|o| o.norm.is_some());
    let any_windows = outcomes.clone().any(|o| o.windows.is_some());
    let mut header = vec![title, "scored", "written", "not written"];
    if any_norm {
        header.extend(["normalised", "extreme"]);
    }
    if any_windows {
        header.push("top 1% windows");
    }
    let mut g = Grid::new(&header);
    let t = |n: usize| thousands(n as u64);
    let dash = || "-".to_string();
    for o in outcomes {
        let mut row = vec![name(o)];
        match o.scored {
            Some(scored) => row.extend([t(scored), t(o.written), t(o.unwritten.0 + o.unwritten.1)]),
            None => row.extend([dash(), format!("{} windows", t(o.written)), dash()]),
        }
        if any_norm {
            match &o.norm {
                Some(n) => row.extend([t(n.written), t(n.extreme)]),
                None => row.extend([dash(), dash()]),
            }
        }
        if any_windows {
            row.push(o.windows.as_ref().map_or_else(dash, |w| t(w.top)));
        }
        g.row(row);
    }
    g
}

/// What the Results columns mean, grouped where statistics share it.
fn results_notes<'a>(outcomes: impl Iterator<Item = &'a Outcome> + Clone) -> Vec<String> {
    let mut notes = Vec::new();
    if outcomes.clone().any(|o| o.unwritten.0 + o.unwritten.1 > 0) {
        let gaps = outcomes.clone().any(|o| o.max_gap.is_some());
        notes.push(format!(
            "not written: EHH had not decayed at a chromosome end{}, or iHH was 0 \
             (per chromosome in the log)",
            if gaps {
                " or the curve crossed a gap over --max-gap"
            } else {
                ""
            }
        ));
    }
    if let Some(b) = grouped(outcomes.clone(), |o| {
        o.norm.as_ref().map(|n| n.binning.clone())
    }) {
        // One method for every statistic of a run, so it is said once.
        let by = outcomes
            .clone()
            .find_map(|o| Some(&o.norm.as_ref()?.method));
        notes.push(format!(
            "normalised: {b}{}. Loci in bins of fewer than 20 are left out",
            by.map_or("", String::as_str)
        ));
    }
    if let Some(r) = grouped(outcomes.clone(), |o| {
        o.norm.as_ref().map(|n| n.rule.clone())
    }) {
        notes.push(format!("extreme: {r}"));
    }
    if let Some(w) = grouped(outcomes.clone(), |o| {
        o.windows.as_ref().map(|w| w.what.clone())
    }) {
        notes.push(format!("top 1% windows: {w}"));
    }
    // Once for each statistic, not once for each population.
    let mut add = |note: String| {
        if !notes.contains(&note) {
            notes.push(note);
        }
    };
    for o in outcomes {
        if let Some(h) = &o.h12 {
            add(format!("{}: {h}", o.name));
        }
        if let Some(w) = o.norm.as_ref().and_then(|n| n.density) {
            add(format!(
                "{}: standardised as iHH12 x sqrt(loci within {} bp on each side) \
                 (--density-norm)",
                o.name,
                thousands(w)
            ));
        }
    }
    notes
}

/// `f` of every outcome that has it: the value alone where all agree,
/// else each value with the statistics that share it: "A for iHS and nSL,
/// and B for iHH12". With --pops a statistic is named once where its
/// populations agree, else with each population: "A for CEU iHS".
fn grouped<'a>(
    outcomes: impl Iterator<Item = &'a Outcome> + Clone,
    f: impl Fn(&Outcome) -> Option<String>,
) -> Option<String> {
    let mut seen: Vec<(String, Vec<String>)> = Vec::new();
    for o in outcomes.clone() {
        if let Some(v) = f(o) {
            let agreed = outcomes
                .clone()
                .filter(|x| x.name == o.name)
                .all(|x| f(x).is_none_or(|w| w == v));
            let name = if agreed {
                o.name.clone()
            } else {
                o.full_name()
            };
            match seen.iter_mut().find(|(k, _)| *k == v) {
                Some((_, names)) if names.contains(&name) => {}
                Some((_, names)) => names.push(name),
                None => seen.push((v, vec![name])),
            }
        }
    }
    if seen.len() < 2 {
        return seen.pop().map(|(v, _)| v);
    }
    let mut each: Vec<String> = seen
        .iter()
        .map(|(v, names)| format!("{v} for {}", and(names)))
        .collect();
    let last = each.pop()?;
    Some(format!("{}, and {last}", each.join(", ")))
}

/// The notes under a Results grid, then the most extreme window of each
/// statistic that has one (name, line).
fn notes_and_best(log: &mut RunLog, notes: Vec<String>, best: &[(String, String)]) {
    log.blank();
    for n in notes {
        log.note(n);
    }
    if !best.is_empty() {
        log.blank();
        log.say("most extreme window");
        log.block(&best_block(best));
    }
}

/// The rows of the most extreme windows.
fn best_block(best: &[(String, String)]) -> Block {
    let mut b = Block::new();
    for (name, line) in best {
        b.row(format!("  {name}"), "", line.clone());
    }
    b
}

/// `name` with the population of a --pops read before it: "CEU iHS".
fn named(population: Option<&str>, name: &str) -> String {
    match population {
        Some(p) => format!("{p} {name}"),
        None => name.to_string(),
    }
}

/// Named only when a run has more than one statistic or a population (lines
/// of the log).
fn label(spec: &ScanSpec, population: Option<&str>, name: &str) -> String {
    if let Some(p) = population {
        format!("{p} {name}: ")
    } else if spec.stats().count() > 1 {
        format!("{name}: ")
    } else {
        String::new()
    }
}

/// What a pass keeps of one of its statistics while the rows are written:
/// the totals normalisation needs, and the counts of loci not written.
struct Keep {
    /// Per panel, one per site; empty when the statistic is not normalised.
    ihh: Vec<Mutex<Vec<Ihh>>>,
    /// Per panel: (written, cut short, zero iHH, cut short within reach of a
    /// gap over --max-gap). The last are counted again in the second.
    counts: Vec<Mutex<[usize; 4]>>,
    /// Per panel, the sites a gap over --max-gap follows, in order: the step
    /// from such a site to the next ends a curve. Empty when the statistic
    /// has no --max-gap, or the panel no gap that long.
    barriers: Vec<Vec<usize>>,
    /// How far a curve can reach from its core (`Stat::reach`).
    reach: crate::Reach,
}

/// The cap on bytes waiting for the ordered writer: well under the result
/// vectors it replaces (40 B a site per statistic; the chicken genome's
/// 11.3M sites, 430 MiB), above the peaks measured with chunks taken in
/// output order (85-311 MiB plain at 44-88 threads), so it holds workers back only behind an unusually slow chunk.
fn writer_cap(threads: usize) -> usize {
    (64 << 20) + (4 << 20) * threads
}

/// One pass over every panel: plan, scan, and write each chunk's rows of
/// every statistic of `stats` (one, or iHS and nSL together, as `S::Out`
/// holds them) as it is done, in output order; then normalise and make
/// windows from what was kept. One `Pass` per statistic, the scan's time and
/// chunks counted on the first.
fn run_pass<S>(
    spec: &ScanSpec,
    jobs: &[Job],
    s: &S,
    panels: &[Panel],
    log: &mut RunLog,
) -> Result<Vec<Pass>, String>
where
    S: Statistic,
    S::Out: Outputs,
{
    let (population, stats) = (jobs[0].population, &jobs[0].stats[..]);
    debug_assert_eq!(stats.len(), <S::Out as Outputs>::N);
    let names: Vec<&str> = stats.iter().map(|st| st.stat.name()).collect();
    let label = if jobs.len() > 1 {
        format!("{} populations {}: ", jobs.len(), names.join("+"))
    } else if stats.len() > 1 {
        format!("{}: ", named(population, &names.join("+")))
    } else {
        label(spec, population, names[0])
    };
    // Chromosomes are independent: positions restart on each, and no decay
    // curve crosses from one to the next. Their chunks share one queue.
    let t_scan_start = Instant::now();
    let schedule = Schedule::of(panels, s, spec.threads, spec.team, Machine::detect());
    let t_plan = t_scan_start.elapsed().as_secs_f64();
    log.detail(plan_line(&label, &schedule, panels, jobs.len()));

    // Every job's files, and what it keeps, one per statistic.
    let all_stats: Vec<&StatSpec> = jobs.iter().flat_map(|j| j.stats.iter().copied()).collect();
    let mut files = open_outputs(&all_stats)?;
    let keep: Vec<Vec<Keep>> = jobs
        .iter()
        .map(|j| {
            let of = &panels[j.panels.clone()];
            j.stats.iter().map(|st| Keep::new(st, of)).collect()
        })
        .collect();
    let n: usize = panels.iter().map(|p| p.score.len()).sum();
    let progress = Progress::start("scanning sites", n);
    let times = spec.trace_chunks.as_ref().map(|_| Mutex::new(Vec::new()));
    let cap = writer_cap(schedule.available);
    let ordered = Ordered::new(cap);
    let rows = Rows::new(panels, jobs, &keep, &ordered);
    // A panic in a scan worker, for the test of how the run ends then.
    let fail = std::env::var_os("HOUKI_TEST_PANIC").is_some();
    let (peak, grouped) = std::thread::scope(|sc| {
        let writer = sc.spawn(|| ordered.run(&mut files));
        // Closed also when a worker panics: the writer waits for the close,
        // and the scope for the writer, so the run would never end.
        let closing = CloseOnDrop(&ordered);
        let grouped = scan_chunks(
            panels,
            &schedule,
            s,
            &progress.done,
            times.as_ref(),
            || ordered.pace(),
            |_seq, k, rs, re, r: Vec<S::Out>| {
                assert!(!fail, "HOUKI_TEST_PANIC is set");
                rows.chunk(k, rs, re, &r)
            },
        );
        drop(closing);
        let peak = writer.join().expect("the writer thread panicked");
        (peak, grouped)
    });
    drop(rows);
    progress.finish();
    let t_scan = t_scan_start.elapsed().as_secs_f64();
    if let Some(line) = grouped_line(&grouped) {
        log.detail(format!("{label}{line}"));
    }
    let t_write_start = Instant::now();
    let peak = close_outputs(files, &all_stats, peak)?;
    let t_write = t_write_start.elapsed().as_secs_f64();
    log.detail(format!(
        "{label}rows written as chunks finished, in order, with at most {} waiting at once (cap {})",
        human_bytes(peak as u64),
        human_bytes(cap as u64)
    ));
    if let (Some(path), Some(times)) = (&spec.trace_chunks, times) {
        let times = times.into_inner().unwrap();
        write_chunk_times(path, panels, &times, log)?;
    }
    if crate::trace::ENABLED {
        write_trace(&stats[0].output.file, log)?;
    }

    let mut passes = finish_jobs(spec, jobs, panels, keep, log)?;
    let of = |job: &Job| {
        let plans = &schedule.plans[job.panels.clone()];
        plans.iter().map(|plan| plan.ranges.len()).sum::<usize>()
    };
    for (first, job) in passes.chunks_mut(stats.len()).map(|p| &mut p[0]).zip(jobs) {
        first.label = stats
            .iter()
            .map(|st| st.stat.display())
            .collect::<Vec<_>>()
            .join(" + ");
        first.chunks = of(job);
    }
    // The queue's time, on its first job.
    if let Some(first) = passes.first_mut() {
        first.plan = t_plan;
        first.scan = t_scan;
        first.write = t_write;
    }
    Ok(passes)
}

/// `finish_stats` for every job of a pass, as many at once as there are
/// threads, which are divided among them.
fn finish_jobs(
    spec: &ScanSpec,
    jobs: &[Job],
    panels: &[Panel],
    keep: Vec<Vec<Keep>>,
    log: &mut RunLog,
) -> Result<Vec<Pass>, String> {
    let t0 = Instant::now();
    let normalised = jobs[0].stats.iter().any(|st| st.output.norm.is_some());
    let at_once = if normalised {
        jobs.len().min(spec.threads)
    } else {
        1
    };
    let one = |job: &Job, keep, threads, log: &mut RunLog| {
        log.set_scope(job.population);
        let of = &panels[job.panels.clone()];
        let passes = finish_stats(spec, job.population, &job.stats, of, keep, threads, log);
        log.set_scope(None);
        passes
    };
    let mut passes = Vec::new();
    if at_once <= 1 {
        for (job, keep) in jobs.iter().zip(keep) {
            passes.extend(one(job, keep, spec.threads, log)?);
        }
        return Ok(passes);
    }
    let own = |keep: Vec<Keep>| Mutex::new(Some((keep, log.buffered())));
    let parts: Vec<_> = keep.into_iter().map(own).collect();
    let done = per_panel(jobs.len(), at_once, |i| {
        let (keep, mut part) = parts[i].lock().unwrap().take().expect("each job once");
        let passes = one(&jobs[i], keep, spec.threads / at_once, &mut part);
        (passes, part)
    });
    for (some, part) in done {
        log.absorb(part);
        passes.extend(some?);
    }
    for pass in &mut passes {
        pass.norm_wall = 0.0;
    }
    passes[0].norm_wall = t0.elapsed().as_secs_f64();
    Ok(passes)
}

/// `finish_stat` for every statistic of a pass, as many at once as there
/// are threads. The threads are divided among those running, so no more
/// than `spec.threads` are busy, and each statistic's part of the log is
/// kept until those before it are in.
fn finish_stats(
    spec: &ScanSpec,
    population: Option<&str>,
    stats: &[&StatSpec],
    panels: &[Panel],
    keep: Vec<Keep>,
    threads: usize,
    log: &mut RunLog,
) -> Result<Vec<Pass>, String> {
    let t0 = Instant::now();
    let normalised = stats.iter().filter(|st| st.output.norm.is_some()).count();
    let at_once = normalised.min(threads);
    let mut passes = Vec::new();
    if at_once <= 1 {
        for (st, keep) in stats.iter().zip(keep) {
            passes.push(finish_stat(
                spec, population, st, panels, keep, threads, log,
            )?);
        }
    } else {
        let jobs: Vec<Mutex<Option<(Keep, RunLog)>>> = keep
            .into_iter()
            .map(|keep| Mutex::new(Some((keep, log.buffered()))))
            .collect();
        let done = per_panel(jobs.len(), at_once, |i| {
            let (keep, mut part) = jobs[i].lock().unwrap().take().expect("each job once");
            let threads = threads / at_once + usize::from(i < threads % at_once);
            let pass = finish_stat(spec, population, stats[i], panels, keep, threads, &mut part);
            (pass, part)
        });
        // In order; as one after another, nothing after a failure is told.
        for (pass, part) in done {
            log.absorb(part);
            passes.push(pass?);
        }
    }
    if let Some(first) = passes.first_mut() {
        first.norm_wall = t0.elapsed().as_secs_f64();
    }
    Ok(passes)
}

/// The report's line on how a pass runs: its chunks, their overlap and the
/// teams (`Schedule::describe`).
fn plan_line(label: &str, schedule: &Schedule, panels: &[Panel], jobs: usize) -> String {
    let plans = &schedule.plans;
    let chunks: usize = plans.iter().map(|plan| plan.ranges.len()).sum();
    let teams = schedule.describe();
    if panels.len() == 1 {
        format!(
            "{label}{chunks} chunk(s), overlap {} loci, <= {:.2}x redundant work{teams}",
            plans[0].overlap_sites,
            plans[0].redundancy()
        )
    } else {
        format!(
            "{label}{chunks} chunk(s) over {} chromosomes{}{teams}",
            panels.len(),
            if jobs > 1 { " of the populations" } else { "" }
        )
    }
}

/// The report's line on a pass scanned by groups of haplotypes
/// (`incremental::Grouped`), if it was.
fn grouped_line(used: &GroupedUse) -> Option<String> {
    let GroupedUse { tasks, left, most } = *used;
    let after = match left {
        0 => String::new(),
        _ => format!(", too many in {left}, which went on without"),
    };
    (tasks > 0).then(|| {
        format!("{tasks} task(s) scanned groups of haplotypes, at most {most} at a site{after}")
    })
}

/// Each statistic's output file, its header written.
fn open_outputs(stats: &[&StatSpec]) -> Result<Vec<OutFile>, String> {
    stats
        .iter()
        .map(|st| {
            let out = &st.output;
            let err = |e: std::io::Error| format!("{}: {e}", out.file);
            let mut w = OutFile::create(&out.file, out.encoding).map_err(err)?;
            w.text(&format!("{}\n", st.stat.output().header(out.layout)))
                .map_err(err)?;
            Ok(w)
        })
        .collect()
}

/// The output files closed after the writer (`peak`: the most it held
/// waiting, or the first error, which stops it); that most.
fn close_outputs(
    files: Vec<OutFile>,
    stats: &[&StatSpec],
    peak: std::io::Result<usize>,
) -> Result<usize, String> {
    let peak = peak.map_err(|e| {
        // The writer stops at the first file it cannot write; name them.
        let names: Vec<&str> = stats.iter().map(|st| st.output.file.as_str()).collect();
        format!("{}: {e}", names.join(", "))
    })?;
    for (w, st) in files.into_iter().zip(stats) {
        w.finish().map_err(|e| format!("{}: {e}", st.output.file))?;
    }
    Ok(peak)
}

impl Keep {
    /// Nothing kept yet of statistic `st` over `panels`.
    fn new(st: &StatSpec, panels: &[Panel]) -> Keep {
        Keep {
            ihh: if st.output.norm.is_some() {
                panels
                    .iter()
                    .map(|p| Mutex::new(vec![Ihh::NONE; p.nsites()]))
                    .collect()
            } else {
                Vec::new()
            },
            counts: panels.iter().map(|_| Mutex::new([0; 4])).collect(),
            barriers: panels
                .iter()
                .map(|p| match st.stat.bounds().1 {
                    Some(g) => (0..p.pos.len().saturating_sub(1))
                        .filter(|&i| p.pos[i + 1] - p.pos[i] > g)
                        .collect(),
                    None => Vec::new(),
                })
                .collect(),
            reach: st.stat.reach(),
        }
    }

    /// Whether a gap over --max-gap lies within reach of the core at `site`,
    /// so that a curve of this statistic could have ended there. A locus cut
    /// short without one was cut short by a sequence end.
    fn near_barrier(&self, k: usize, p: &Panel, site: usize) -> bool {
        let b = &self.barriers[k];
        if b.is_empty() {
            return false;
        }
        // The window the core can reach, as the schedule bounds a chunk of
        // one site; the gap after site j is in it when both j and j + 1 are.
        let (lo, hi) = crate::schedule::extend_bounds(p, site, site + 1, self.reach);
        b.partition_point(|&j| j < lo) < b.partition_point(|&j| j + 1 < hi)
    }

    /// Sites `[lo, hi)` of panel `k` (`p`), `rows` of them written by `o`:
    /// the counts of loci not written, and their iHH where normalised; sites
    /// that are not cores (`Panel::is_core`) are neither.
    fn record(
        &self,
        k: usize,
        p: &Panel,
        o: &dyn Output,
        loci: &impl Loci,
        (lo, hi): (usize, usize),
        rows: usize,
    ) {
        let (mut end, mut zero, mut at_gap) = (0, 0, 0);
        for site in lo..hi {
            let l = loci.locus(site);
            if !p.is_core(site) {
                continue;
            } else if l.truncated {
                end += 1;
                at_gap += self.near_barrier(k, p, site) as usize;
            } else if !o.written(&l) {
                zero += 1;
            }
        }
        {
            let mut c = self.counts[k].lock().unwrap();
            c[0] += rows;
            c[1] += end;
            c[2] += zero;
            c[3] += at_gap;
        }
        if let Some(ihh) = self.ihh.get(k) {
            let mut v = ihh.lock().unwrap();
            for site in lo..hi {
                let l = loci.locus(site);
                v[site] = if o.written(&l) && p.is_core(site) {
                    o.kept(&l)
                } else {
                    Ihh::NONE
                };
            }
        }
    }
}

/// A piece's fragments so far: the sites they cover, and each fragment's
/// first site and text per output.
type Fragments = (usize, Vec<(usize, Vec<Vec<u8>>)>);

/// The rows of a pass's statistics, written as chunks finish: each chunk's
/// formatted (and encoded) on its worker piece by piece, each piece handed
/// to the ordered writer at once (the head chunk's go straight out), and
/// what `Keep` keeps of them.
struct Rows<'a> {
    panels: &'a [Panel],
    jobs: &'a [Job<'a>],
    keep: &'a [Vec<Keep>],
    /// Each panel's job.
    job: Vec<usize>,
    ordered: &'a Ordered,
    /// The writer's unit is the piece `write_ordered` uses: PIECE scored
    /// sites from each panel's first, numbered in output order over all
    /// panels (here each panel's first number), so the bytes (BGZF blocks
    /// included) do not depend on how chunks fall.
    piece_base: Vec<usize>,
    /// Pieces that straddle chunks, by number; the worker that completes
    /// one joins and encodes it.
    straddling: Mutex<std::collections::HashMap<usize, Fragments>>,
}

impl<'a> Rows<'a> {
    fn new(
        panels: &'a [Panel],
        jobs: &'a [Job<'a>],
        keep: &'a [Vec<Keep>],
        ordered: &'a Ordered,
    ) -> Rows<'a> {
        let piece_base = panels
            .iter()
            .scan(0, |acc, p| {
                let base = *acc;
                *acc += p.score.len().div_ceil(PIECE);
                Some(base)
            })
            .collect();
        let mut job = vec![0; panels.len()];
        for (i, j) in jobs.iter().enumerate() {
            job[j.panels.clone()].fill(i);
        }
        Rows {
            panels,
            jobs,
            keep,
            job,
            ordered,
            piece_base,
            straddling: Default::default(),
        }
    }

    /// Chunk `[rs, re)` of panel `k`, with its results `r` (from `rs`).
    fn chunk<T: Outputs>(&self, k: usize, rs: usize, re: usize, r: &[T]) {
        let p = &self.panels[k];
        let job = self.job[k];
        let stats = &self.jobs[job].stats;
        let (first, last) = (p.score.start, p.score.end);
        let mut lo = rs;
        while lo < re {
            let j = (lo - first) / PIECE;
            let (pa, pb) = (first + j * PIECE, (first + (j + 1) * PIECE).min(last));
            let hi = pb.min(re);
            let seq = j + self.piece_base[k];
            let texts = self.texts(k, rs, r, (lo, hi));
            let whole = if (lo, hi) == (pa, pb) {
                Some(texts)
            } else {
                self.fragment(seq, lo, hi - lo, pb - pa, texts)
            };
            if let Some(texts) = whole {
                let parts = texts
                    .into_iter()
                    .zip(stats)
                    .map(|(t, st)| st.output.encoding.encode(t))
                    .collect();
                self.ordered.push(seq, job * stats.len(), parts);
            }
            lo = hi;
        }
    }

    /// Sites `[lo, hi)` of panel `k` as text, one per statistic, from the
    /// results `r` of a chunk that starts at `rs`; what `Keep` keeps of them.
    fn texts<T: Outputs>(
        &self,
        k: usize,
        rs: usize,
        r: &[T],
        (lo, hi): (usize, usize),
    ) -> Vec<Vec<u8>> {
        let p = &self.panels[k];
        let job = &self.jobs[self.job[k]];
        let mut texts = Vec::with_capacity(job.stats.len());
        for (i, (st, keep)) in job.stats.iter().zip(&self.keep[self.job[k]]).enumerate() {
            let part = Part {
                base: rs,
                results: r,
                i,
            };
            let o = st.stat.output();
            let (text, rows) = format_rows(o, p, &part, lo, hi, st.output.layout);
            keep.record(k - job.panels.start, p, o, &part, (lo, hi), rows);
            texts.push(text);
        }
        texts
    }

    /// Piece `seq`'s fragment of `len` sites from `lo`, `texts`: the whole
    /// piece's texts, in site order, once its `size` sites are in.
    fn fragment(
        &self,
        seq: usize,
        lo: usize,
        len: usize,
        size: usize,
        texts: Vec<Vec<u8>>,
    ) -> Option<Vec<Vec<u8>>> {
        let mut map = self.straddling.lock().unwrap();
        let entry = map.entry(seq).or_default();
        entry.0 += len;
        entry.1.push((lo, texts));
        if entry.0 < size {
            return None;
        }
        let (_, mut frags) = map.remove(&seq).unwrap();
        drop(map);
        frags.sort_by_key(|f| f.0);
        let mut joined: Vec<Vec<u8>> = vec![Vec::new(); frags[0].1.len()];
        for (_, texts) in frags {
            for (all, t) in joined.iter_mut().zip(texts) {
                all.extend(t);
            }
        }
        Some(joined)
    }
}

/// After a statistic's rows are written: what was not written, then
/// normalisation and windows from the kept totals.
fn finish_stat(
    spec: &ScanSpec,
    population: Option<&str>,
    stat: &StatSpec,
    panels: &[Panel],
    keep: Keep,
    threads: usize,
    log: &mut RunLog,
) -> Result<Pass, String> {
    let label = label(spec, population, stat.stat.name());
    let counts: Vec<[usize; 4]> = keep
        .counts
        .into_iter()
        .map(|m| m.into_inner().unwrap())
        .collect();
    let mut outcome = unwritten(stat, panels, &counts, &label, log);
    outcome.population = population.map(String::from);

    let t_norm_start = Instant::now();
    let mut stages = Stages::new();
    if let Some(norm) = &stat.output.norm {
        let mut run = Scanned {
            spec,
            stat: stat.stat,
            out: &stat.output,
            panels,
            all: keep
                .ihh
                .into_iter()
                .map(|m| m.into_inner().unwrap())
                .collect(),
            density: None,
            threads,
        };
        if let Some(d) = norm.density {
            run.density = Some(run.density_scores(d));
            stages.mark("density");
        }
        let (bins, cutoffs, n) = run
            .write_norm(log, norm, &mut stages)
            .map_err(|e| format!("{}: {e}", norm.file))?;
        outcome.norm = Some(n);
        if let Some(w) = &norm.windows {
            let file = windows_path(&norm.file, w);
            outcome.windows = Some(
                run.write_windows(log, &bins, cutoffs, w, &file, &mut stages)
                    .map_err(|e| format!("{file}: {e}"))?,
            );
        }
    }
    let t_norm = t_norm_start.elapsed().as_secs_f64();
    if !stages.done.is_empty() {
        log.detail(format!("{label}norm stages: {}", stages.line()));
    }
    Ok(Pass {
        stat: stat.stat.name(),
        population: population.map(String::from),
        norm: t_norm,
        outcome,
        ..Pass::default()
    })
}

/// A statistic's outcome before normalisation, from its `counts` per panel
/// (written, at a sequence end, zero iHH); what was not written, reported.
fn unwritten(
    stat: &StatSpec,
    panels: &[Panel],
    counts: &[[usize; 4]],
    label: &str,
    log: &mut RunLog,
) -> Outcome {
    let unwritten = Unwritten {
        chroms: panels
            .iter()
            .zip(counts)
            .map(|(p, c)| (p.chrom.clone(), p.cores(), c[0], c[1], c[2]))
            .collect(),
        label: String::new(),
        gaps: stat.stat.bounds().1.is_some(),
    };
    let totals = unwritten.totals();
    let (_, max_gap, site_limit) = stat.stat.bounds();
    log.report(&unwritten.named(label));
    Outcome {
        name: stat.stat.display(),
        scored: Some(panels.iter().map(|p| p.cores()).sum()),
        written: counts.iter().map(|c| c[0]).sum(),
        unwritten: totals,
        at_gap: counts.iter().map(|c| c[3]).sum(),
        max_gap,
        site_limit: match &stat.stat {
            Stat::Nsl(_) => site_limit,
            Stat::Unphased(u) if u.nsl => site_limit,
            _ => None,
        },
        ..Outcome::default()
    }
}

/// A read's panels from its parsed VCF, and the Input section's rows, which
/// say what the filters did.
fn load(read: &ReadSpec, v: Vcf, log: &mut RunLog) -> (Vec<Panel>, Block, u64) {
    let filter = &read.filter;
    let mut panels = v.panels;
    for p in &mut panels {
        p.core_maf = read.core_maf;
    }
    let n: usize = panels.iter().map(|p| p.nsites()).sum();
    let scored: usize = panels.iter().map(|p| p.score.len()).sum();
    let mut b = Block::new();
    if let Some(pops) = &filter.populations {
        let kept = pops.pop.len() + pops.ref_pop.len();
        b.row(
            "samples",
            format!("{kept} of {}", v.samples_in_file),
            if read.name.is_some() {
                "read (--pops)".to_string()
            } else if pops.ref_pop.is_empty() {
                "read (--pop)".to_string()
            } else {
                format!(
                    "read (--pop {}, --ref-pop {})",
                    pops.pop.len(),
                    pops.ref_pop.len()
                )
            },
        );
    }
    let chroms = panels.len();
    v.report.rows(
        &mut b,
        format!(
            "on {chroms} chromosome{}, {} haplotypes",
            if chroms == 1 { "" } else { "s" },
            panels.first().map_or(0, |p| p.m)
        ),
        (scored < n).then(|| thousands(scored as u64)),
    );
    if read.core_maf > 0.0 {
        let below: usize = panels.iter().map(|p| p.score.len() - p.cores()).sum();
        b.row(
            format!("  MAF below {}", read.core_maf),
            thousands(below as u64),
            "kept for the curves, not scored (--keep-low-freq)",
        );
    }
    log.report(&v.report);
    // A file that is mostly unphased, read as phased: nearly every row is
    // dropped, and the report's count alone does not name the way out.
    let t = v.report.total();
    let unphased = t.bad(crate::input::Issue::Unphased);
    if !filter.unphased && unphased > 0 && 2 * unphased >= t.rows {
        log.warn(format!(
            "{} of {} rows were dropped because a genotype is unphased (0/1).\n\
             --unphased reads such data and computes the unphased statistics.",
            thousands(unphased),
            thousands(t.rows)
        ));
    }
    let dropped = t.rows.saturating_sub(t.kept);
    (panels, b, dropped)
}

/// How the loci are spaced, against the bounds this read's statistics count
/// in base pairs or sites: the median gap between neighbouring loci, how
/// many gaps --gap-scale shortens and --max-gap forbids, and how far the
/// site limit of nSL reaches at that spacing. The defaults are selscan's,
/// set on human data; these rows are where a user sees that they act
/// differently on theirs. None when no statistic has such a bound.
/// Returns the median gap, when it was found.
fn spacing(read: &ReadSpec, panels: &[Panel], b: &mut Block) -> Option<usize> {
    let mut gap_scale: Option<f64> = None;
    let mut max_gap: Option<u64> = None;
    let mut nsl_sites: Option<usize> = None;
    for st in &read.stats {
        let (g, m, k) = st.stat.bounds();
        gap_scale = gap_scale.or(g);
        max_gap = max_gap.or(m);
        nsl_sites = nsl_sites.or(k);
    }
    if gap_scale.is_none() && max_gap.is_none() && nsl_sites.is_none() {
        return None;
    }
    // Gaps below CAP bp are counted exactly; the median of real data is far
    // below it, and one above is reported as such.
    const CAP: usize = 1 << 16;
    let mut small = vec![0u32; CAP];
    let (mut n, mut over_scale, mut over_max) = (0u64, 0u64, 0u64);
    for p in panels {
        for w in p.pos.windows(2) {
            let g = w[1] - w[0];
            n += 1;
            if let Some(s) = small.get_mut(g as usize) {
                *s += 1;
            }
            over_scale += gap_scale.is_some_and(|x| g as f64 > x) as u64;
            over_max += max_gap.is_some_and(|x| g > x) as u64;
        }
    }
    if n == 0 {
        return None;
    }
    let mut seen = 0u64;
    let median = small.iter().position(|&c| {
        seen += c as u64;
        2 * seen > n
    });
    match median {
        Some(g) => b.row(
            "spacing",
            format!("{} bp", thousands(g as u64)),
            "median between loci",
        ),
        None => b.row(
            "spacing",
            format!("> {} bp", thousands(CAP as u64)),
            "median between loci",
        ),
    }
    if let Some(x) = gap_scale {
        b.row(
            format!("  gaps over {}", bp(x as u64)),
            thousands(over_scale),
            "each counted as that long (--gap-scale)",
        );
    }
    if let Some(x) = max_gap {
        b.row(
            format!("  gaps over {}", bp(x)),
            thousands(over_max),
            "a locus whose curve crosses one is not written (--max-gap)",
        );
    }
    if let (Some(k), Some(g)) = (nsl_sites, median) {
        b.row(
            "nSL reach",
            format!("~{}", nsl_reach(k, g)),
            format!("--max-extend-nsl {k} sites at this spacing"),
        );
    }
    median
}

/// The mean gap in bp between neighbouring loci, over every panel; None
/// where no panel has two.
fn mean_gap(panels: &[Panel]) -> Option<u64> {
    let (mut sum, mut n) = (0, 0);
    for w in panels.iter().flat_map(|p| p.pos.windows(2)) {
        sum += w[1] - w[0];
        n += 1;
    }
    (n > 0).then(|| sum / n)
}

/// A warning when unphased iHS or nSL run at the default --maf and score sites
/// whose minor allele has fewer copies than `minor_floor`.
fn unphased_maf_warning(spec: &ScanSpec, read: &ReadSpec, panels: &[Panel], log: &mut RunLog) {
    if !spec.advice.unphased_maf {
        return;
    }
    let names: Vec<String> = read
        .stats
        .iter()
        .filter(|st| matches!(st.stat, Stat::Unphased(_)))
        .map(|st| st.stat.display())
        .collect();
    let Some(m) = panels.first().map(|p| p.m) else {
        return;
    };
    if names.is_empty() {
        return;
    }
    let floor = minor_floor(m);
    let (mut below, mut scored) = (0, 0);
    for p in panels {
        for s in p.score.clone().filter(|&s| p.is_core(s)) {
            scored += 1;
            below += (p.n1[s].min(m as u32 - p.n1[s]) < floor) as usize;
        }
    }
    if below == 0 {
        return;
    }
    // Under 16 haplotypes the floor is above half the panel, so no --maf
    // keeps exactly the sites from the floor up.
    let remedy = match maf_for_floor(m, floor) {
        Some(maf) => format!("--maf {maf} leaves them out"),
        None => "No --maf leaves them out in a panel this small".to_string(),
    };
    let (has, its) = if names.len() == 1 {
        ("has", "its")
    } else {
        ("have", "their")
    };
    log.warn(format!(
        "{} of {} loci ({:.0}%) {} fewer than {floor} copies of the minor allele. \
         In a panel of {} haplotypes {} {has} a heavy tail of extreme neutral \
         scores at such loci, which lowers {its} power.\n\
         {remedy} (docs/setup.md).",
        thousands(below as u64),
        thousands(scored as u64),
        100.0 * below as f64 / scored as f64,
        if below == 1 { "has" } else { "have" },
        thousands(m as u64),
        and(&names),
    ));
}

/// The smallest count c of the minor allele with c * c >= 4 * `m`, `m` the
/// haplotypes: below it, unphased iHS and nSL have a heavy neutral tail
/// (docs/research.md, Section 3.42).
fn minor_floor(m: usize) -> u32 {
    let square = 4 * m as u64;
    let root = square.isqrt();
    (root + u64::from(root * root < square)) as u32
}

/// The --maf that drops exactly the sites with fewer than `floor` copies of
/// the minor allele among `m` haplotypes, as `min_minor` reads it: the one
/// with the fewest digits after the point, the largest of those. None if no
/// --maf (0 to 0.5) does.
fn maf_for_floor(m: usize, floor: u32) -> Option<f64> {
    (1..=17).find_map(|digits| {
        let scale = 10f64.powi(digits);
        // The largest d of this many digits at or below floor / m, or 0.5.
        let top = (f64::from(floor) / m as f64).min(0.5);
        let k = (top * scale).floor();
        // The product can round to either side of a whole number.
        [k + 1.0, k, k - 1.0]
            .into_iter()
            .map(|k| k / scale)
            .find(|&d| (0.0..=0.5).contains(&d) && min_minor(m, d) == floor)
    })
}

/// A length for people: "20 kb", "1.5 Mb", "750 bp".
fn bp(x: u64) -> String {
    if x >= 1_000_000 && x.is_multiple_of(100_000) {
        format!("{} Mb", x as f64 / 1e6)
    } else if x >= 1000 && x.is_multiple_of(100) {
        format!("{} kb", x as f64 / 1e3)
    } else {
        format!("{x} bp")
    }
}

/// How far nSL's limit of `sites` reaches where the loci are `gap` bp apart.
/// Any number of sites may be asked for: what is past u64 is given as its end.
fn nsl_reach(sites: usize, gap: usize) -> String {
    about((sites as u64).saturating_mul(gap as u64))
}

/// A length rounded for people: "~4.1 kb", "553 kb", "1.2 Mb".
fn about(x: u64) -> String {
    let x = x as f64;
    if x >= 1e6 {
        format!("{:.1} Mb", x / 1e6)
    } else if x >= 1e4 {
        format!("{:.0} kb", x / 1e3)
    } else if x >= 1e3 {
        format!("{:.1} kb", x / 1e3)
    } else {
        format!("{x:.0} bp")
    }
}

/// Warn about chromosomes nothing can be scored on; false when that is all
/// of them, and nothing will be written.
fn scorable(spec: &ScanSpec, read: &ReadSpec, panels: &[Panel], log: &mut RunLog) -> bool {
    // A decay curve needs a second site; a chromosome with fewer scores
    // nothing. Unplaced scaffolds can be thousands, so one line for all.
    let sparse: Vec<&str> = panels
        .iter()
        .filter(|p| p.nsites() < 2 || p.score.is_empty())
        .map(|p| p.chrom.as_str())
        .collect();
    if let Some(first) = sparse.first() {
        let one = sparse.len() == 1;
        log.warn(format!(
            "{} chromosome{} fewer than 2 sites after filtering, or none in the \
             region, so no locus on {} can be scored (first: {first}).\n\
             The log's filter table lists every chromosome.",
            sparse.len(),
            if one { " has" } else { "s have" },
            if one { "it" } else { "them" },
        ));
    }
    if panels.iter().all(|p| p.score.is_empty()) {
        let files: Vec<&str> = read.stats.iter().map(|s| s.output.file.as_str()).collect();
        // A file of that name on disk is an earlier run's, with whatever
        // settings that run had.
        let old: Vec<&str> = files
            .iter()
            .copied()
            .filter(|f| !crate::textio::is_special(f) && std::path::Path::new(f).exists())
            .collect();
        let stale = match old[..] {
            [] => String::new(),
            [one] => format!("\nThe {one} on disk is from an earlier run."),
            _ => format!("\n{} on disk are from an earlier run.", old.join(", ")),
        };
        log.warn(format!(
            "no sites to score, so {} {} not written.{stale}",
            files.join(", "),
            if files.len() == 1 { "was" } else { "were" }
        ));
        return false;
    }
    if read.stats.iter().any(|s| s.output.norm.is_some()) && !spec.regions().is_empty() {
        log.warn(
            "normalising within the --chrom/--region selection only.\n\
             For bins over a whole genome, run each part with --no-norm and then \
             houki norm on all the outputs.",
        );
    }
    true
}

impl Scanned<'_> {
    /// The scored sites of every panel, as each panel's (first, count).
    fn lens(&self) -> Vec<usize> {
        self.panels.iter().map(|p| p.score.len()).collect()
    }

    /// Every written locus normalised by its group's bins, as
    /// `Bins::normalise`, in output order. An iterator rather than a
    /// vector: a genome has millions, and they are read a few times.
    fn normalised<'b>(&'b self, bins: &'b GroupedBins) -> impl Iterator<Item = (f64, bool)> + 'b {
        (0..self.panels.len()).flat_map(move |k| {
            let group = bins.of(&self.panels[k].chrom);
            self.panel_loci(k)
                .filter_map(move |(f, x)| group.and_then(|b| b.normalise(f, x)))
        })
    }

    /// The written loci of panel `k`, as (site, freq, iHS). With
    /// `--density-norm` the score is the one it standardises.
    fn panel_sites(&self, k: usize) -> impl Iterator<Item = (usize, f64, f64)> + '_ {
        self.sites_in(k, self.panels[k].score.clone())
    }

    /// `panel_sites` within `sites` of its scored ones.
    fn sites_in(
        &self,
        k: usize,
        sites: std::ops::Range<usize>,
    ) -> impl Iterator<Item = (usize, f64, f64)> + '_ {
        let (p, res) = (&self.panels[k], &self.all[k]);
        let density = self.density.as_ref().map(|d| d[k].as_slice());
        sites.filter(|&s| res[s].written()).map(move |s| {
            (
                s,
                p.n1[s] as f64 / p.m as f64,
                density.map_or_else(
                    || self.stat.output().score(res[s]),
                    |y| y[s - p.score.start],
                ),
            )
        })
    }

    /// `--density-norm`'s score of every written locus, per panel: the
    /// density is counted over the written loci of the chromosome.
    fn density_scores(&self, spec: DensitySpec) -> Vec<Vec<f64>> {
        per_panel(self.panels.len(), self.threads, |k| {
            let (p, res) = (&self.panels[k], &self.all[k]);
            let sites: Vec<usize> = p.score.clone().filter(|&s| res[s].written()).collect();
            let pos: Vec<u64> = sites.iter().map(|&s| p.pos[s]).collect();
            let score: Vec<f64> = sites
                .iter()
                .map(|&s| self.stat.output().score(res[s]))
                .collect();
            let mut out = vec![f64::NAN; p.score.len()];
            for (&s, y) in sites.iter().zip(spec.scores(&pos, &score)) {
                out[s - p.score.start] = y;
            }
            out
        })
    }

    /// `loci` of panel `k` alone.
    fn panel_loci(&self, k: usize) -> impl Iterator<Item = (f64, f64)> + '_ {
        self.panel_sites(k).map(|(_, f, x)| (f, x))
    }

    /// Sum every written locus into its bins, in output order: the sums of
    /// floating-point numbers depend on it. With several threads the loci's
    /// frequencies and scores are computed in parallel, a window of pieces
    /// at a time, and still added one by one in that order.
    fn sum_loci(&self, sums: &mut GroupSums) {
        if self.threads <= 1 {
            for (k, p) in self.panels.iter().enumerate() {
                for (f, x) in self.panel_loci(k) {
                    sums.add(&p.chrom, f, x);
                }
            }
            return;
        }
        let mut pieces = self.panels.iter().enumerate().flat_map(|(k, p)| {
            let end = p.score.end;
            p.score
                .clone()
                .step_by(SUM_PIECE)
                .map(move |lo| (k, lo..(lo + SUM_PIECE).min(end)))
        });
        loop {
            // Sized by sites, so that short panels share the threads.
            let (mut window, mut sites) = (Vec::new(), 0);
            while sites < self.threads * SUM_PIECE
                && let Some((k, range)) = pieces.next()
            {
                sites += range.len();
                window.push((k, range));
            }
            if window.is_empty() {
                return;
            }
            let loci = per_panel(window.len(), self.threads, |i| {
                let (k, range) = &window[i];
                self.sites_in(*k, range.clone())
                    .map(|(_, f, x)| (f, x))
                    .collect::<Vec<_>>()
            });
            for (&(k, _), loci) in window.iter().zip(loci) {
                for (f, x) in loci {
                    sums.add(&self.panels[k].chrom, f, x);
                }
            }
        }
    }

    /// Normalise every written locus by frequency bin, over all chromosomes
    /// at once, and write them as `selscan norm --ihs` does. Returns the bins
    /// and the cutoffs, for the windows.
    fn write_norm(
        &self,
        log: &mut RunLog,
        norm: &NormSpec,
        stages: &mut Stages,
    ) -> std::io::Result<(GroupedBins, (f64, f64), NormOutcome)> {
        // Summed in output order, which is the order selscan sums a file in.
        let mut sums = GroupSums::new(norm.grouping.clone(), norm.bins, norm.method);
        if sums.wants_freqs() {
            for (k, p) in self.panels.iter().enumerate() {
                for (f, _) in self.panel_loci(k) {
                    sums.count_freq(&p.chrom, f);
                }
            }
        }
        self.sum_loci(&mut sums);
        let mut bins = sums.finish();
        if bins.adjusts() {
            // Every written score, for the adjustment over all of them.
            let written: Vec<f64> = self
                .normalised(&bins)
                .filter_map(|(z, written)| written.then_some(z))
                .collect();
            bins.adjust(written.into_iter());
        }
        stages.mark("bins");
        // The cutoffs come from every normalised score, as in selscan.
        let format = NormFormat::of(self.stat.name());
        let one_tailed = format.crit == CritKind::Upper;
        let (lower, upper) = format.cutoffs(match norm.crit {
            Crit::Value(_) => norm.crit.cutoffs(&mut Vec::new(), one_tailed),
            Crit::Percent(_) => {
                let mut z: Vec<f64> = self.normalised(&bins).map(|(z, _)| z).collect();
                norm.crit.cutoffs(&mut z, one_tailed)
            }
        });
        stages.mark("cutoffs");
        let encoding = self.out.encoding;
        let mut w = OutFile::create(&norm.file, encoding)?;
        w.text(&format!(
            "{}\n",
            norm_header(self.stat.output(), norm.method)
        ))?;
        // With one thread, as ever: a formatter beside this writer.
        let write = if self.spec.threads > 1 {
            write_ordered_within
        } else {
            write_ordered
        };
        // Per piece, for the report: the extreme loci, and the written
        // scores' moments.
        let pieces: Mutex<Vec<(usize, usize, usize, Moments)>> = Mutex::default();
        let written = write(
            &mut w,
            &self.lens(),
            self.threads,
            |k: usize, lo: usize, hi: usize| {
                let p = &self.panels[k];
                let first = p.score.start;
                let (lo, hi) = (first + lo, first + hi);
                let density = self.density.as_ref().map(|d| d[k].as_slice());
                // A chromosome with no group had no locus to write.
                let Some(group) = bins.of(&p.chrom) else {
                    return (Vec::new(), 0);
                };
                let (mut extreme, mut m) = (0, Moments::default());
                let (text, rows) = format_norm_rows(
                    self.stat.output(),
                    p,
                    &self.all[k],
                    lo,
                    hi,
                    group,
                    (lower, upper),
                    density,
                    |z| {
                        extreme += (z >= upper || z <= lower) as usize;
                        m.add(z);
                    },
                );
                pieces.lock().unwrap().push((k, lo, extreme, m));
                (encoding.encode(text), rows)
            },
        )?;
        w.finish()?;
        stages.mark("write .norm");

        let mut pieces = pieces.into_inner().unwrap();
        pieces.sort_by_key(|&(k, lo, ..)| (k, lo));
        let extreme: usize = pieces.iter().map(|&(_, _, e, _)| e).sum();
        let mut scales = ChromScales::default();
        for (k, _, _, m) in pieces {
            scales.push(&self.panels[k].chrom, m);
        }
        let report = NormReport {
            source: self.stat.display(),
            bins: &bins,
            crit: norm.crit,
            cutoffs: (lower, upper),
            written,
            extreme,
            unbinned: 0,
            density: norm.density,
            scales,
        };
        log.report(&report);
        let outcome = NormOutcome {
            written,
            extreme,
            rule: report.extreme_rule(),
            binning: report.binning(),
            method: report.method(),
            density: norm.density.map(|d| d.half_window),
        };
        Ok((bins, (lower, upper), outcome))
    }

    /// Gather the normalised loci of every chromosome into windows, rank
    /// them together, and write them.
    fn write_windows(
        &self,
        log: &mut RunLog,
        bins: &GroupedBins,
        norm_cutoffs: (f64, f64),
        spec: &WindowSpec,
        file: &str,
        stages: &mut Stages,
    ) -> std::io::Result<WindowsOutcome> {
        // Windows never cross chromosomes and a maker closes every window at
        // the next chromosome, so one maker per chromosome, in parallel and
        // joined in order, makes the same windows as one maker for all.
        let cutoffs = NormFormat::of(self.stat.name()).cutoffs(spec.cutoffs(norm_cutoffs));
        let per_chrom = per_panel(self.panels.len(), self.threads, |k| {
            let p = &self.panels[k];
            let mut maker = WindowMaker::new(*spec, cutoffs);
            // Windows on a region start at the first one that reaches it.
            let from = self
                .spec
                .regions()
                .iter()
                .find(|r| r.chrom == p.chrom && !r.is_whole())
                .map(|r| r.start);
            maker.chromosome(&p.chrom, from);
            let group = bins.of(&p.chrom);
            for (s, freq, x) in self.panel_sites(k) {
                // The loci the .norm file has: those in bins large enough.
                if let Some((z, true)) = group.and_then(|b| b.normalise(freq, x)) {
                    maker.push(p.pos[s], z);
                }
            }
            maker.finish()
        });
        let mut windows: Vec<_> = per_chrom.into_iter().flatten().collect();
        stages.mark("make windows");
        let ranking = rank(&mut windows, spec, self.stat.name());
        stages.mark("rank windows");
        let detail = self.out.layout == IhsLayout::Detail;
        write_windows(file, &windows, detail, self.stat.name())?;
        stages.mark("write windows");
        let report = WindowsReport::new(windows.iter(), spec, ranking, self.stat.name());
        log.report(&report);
        if self.spec.advice.ihh12_win_rank
            && matches!(self.stat, Stat::Ihh12(_))
            && let Some(hint) = report.tied_hint(spec.qbins)
        {
            log.hint(hint);
        }
        if self.spec.advice.ihh12_density
            && matches!(self.stat, Stat::Ihh12(_))
            && let Some(x) = sparse_excess(&windows).filter(|&x| x >= SPARSE_HINT)
        {
            log.hint(format!(
                "iHH12 loci in the sparsest tenth of the windows are extreme {x:.1} \
                 times as often as the others, and iHH12 is larger where markers \
                 are sparse.\n\
                 docs/setup.md recommends --density-norm (or --recommended)."
            ));
        }
        stages.mark("report windows");
        Ok(WindowsOutcome {
            top: report.top[0],
            what: report.what.clone(),
            best: report.best.clone(),
        })
    }
}

/// Everything `houki norm` needs, checked.
pub struct NormFilesSpec {
    /// The statistic the files hold, by the name of its option: "ihs",
    /// "nsl", "ihh12", "xpehh", "xpnsl" or "rsb".
    pub stat: &'static str,
    pub files: Vec<String>,
    pub bins: BinSpec,
    pub crit: Crit,
    pub windows: Option<WindowSpec>,
    /// iHH12 only: standardise with the local marker density.
    pub density: Option<DensitySpec>,
    /// Centre, scale and p-value columns.
    pub method: NormMethod,
    /// Which chromosomes share bins.
    pub grouping: Grouping,
    /// houki's window columns after selscan's.
    pub detail: bool,
    pub threads: usize,
    /// Named in the header.
    pub log_file: String,
}

/// `houki norm`: normalise iHS or nSL outputs jointly, write each file's `.norm`
/// and windows, and report. An error names its file.
pub fn norm_files(spec: &NormFilesSpec, log: &mut RunLog) -> Result<(), String> {
    let t0 = Instant::now();
    let mut done = normalise_files(
        &spec.files,
        spec.stat,
        spec.bins,
        spec.crit,
        spec.windows,
        spec.density,
        spec.method,
        spec.grouping.clone(),
        spec.threads,
    )
    .map_err(|e| e.to_string())?;
    let rows: usize = done.files.iter().map(|f| f.rows).sum();
    let written: usize = done.files.iter().map(|f| f.written).sum();
    let not_finite: usize = done.files.iter().map(|f| f.not_finite).sum();
    let binned: usize = done.bins.total();
    for f in &done.files {
        log.detail(format!(
            "{} -> {}: {} rows, {} written",
            f.input, f.output, f.rows, f.written
        ));
    }
    if let Some(f) = done.files.iter().find(|f| f.not_finite > 0) {
        log.warn(format!(
            "{} row{} with a score or frequency that is not a finite number (inf or nan) \
             {} left out (first: {}, line {}).",
            thousands(not_finite as u64),
            if not_finite == 1 { "" } else { "s" },
            if not_finite == 1 { "was" } else { "were" },
            f.input,
            f.first_not_finite
        ));
    }
    let nfiles = done.files.len();
    let s = if nfiles == 1 { "" } else { "s" };
    let name = match spec.stat {
        "ihs" => "iHS",
        "nsl" => "nSL",
        "xpehh" => "XP-EHH",
        "xpnsl" => "XP-nSL",
        "rsb" => "Rsb",
        _ => "iHH12",
    };
    log.section("Input");
    let mut b = Block::new();
    b.row(
        "files",
        thousands(nfiles as u64),
        format!("{name} output{s}"),
    );
    b.row("rows read", thousands(rows as u64), "");
    log.block(&b);

    let report = NormReport {
        source: name.to_string(),
        bins: &done.bins,
        crit: spec.crit,
        cutoffs: done.cutoffs,
        written,
        extreme: done.extreme,
        unbinned: rows - binned - not_finite,
        density: spec.density,
        scales: done.scales,
    };
    log.report(&report);
    let mut header = vec!["", "rows", "normalised", "extreme"];
    let mut cells = vec![
        name.to_string(),
        thousands(rows as u64),
        thousands(written as u64),
        thousands(done.extreme as u64),
    ];
    let mut notes = vec![
        format!(
            "normalised: {}{}. Loci in bins of fewer than 20 are left out",
            report.binning(),
            report.method()
        ),
        format!("extreme: {}", report.extreme_rule()),
    ];
    let mut best = None;
    if let Some(w) = &spec.windows {
        // Ranked across every file, as selscan does; one windows file each.
        let ranking = rank(
            done.files.iter_mut().flat_map(|f| f.windows.iter_mut()),
            w,
            spec.stat,
        );
        for f in &done.files {
            let file = windows_path(&f.output, w);
            write_windows(&file, &f.windows, spec.detail, spec.stat)
                .map_err(|e| format!("{file}: {e}"))?;
        }
        let all = done.files.iter().flat_map(|f| f.windows.iter());
        let wr = WindowsReport::new(all, w, ranking, spec.stat);
        log.report(&wr);
        header.push("top 1% windows");
        cells.push(thousands(wr.top[0] as u64));
        notes.push(format!("top 1% windows: {}", wr.what));
        best = wr.best.clone();
    }
    if let Some(d) = spec.density {
        notes.push(format!(
            "standardised as iHH12 x sqrt(loci within {} bp on each side) (--density-norm)",
            thousands(d.half_window)
        ));
    }
    log.section("Results");
    let mut g = Grid::new(&header);
    g.row(cells);
    log.grid(&g);
    let best: Vec<(String, String)> = best
        .map(|line| (name.to_string(), line))
        .into_iter()
        .collect();
    notes_and_best(log, notes, &best);
    log.checks();
    log.section("Time and memory");
    let mut b = Block::new();
    b.row("total", seconds(t0.elapsed().as_secs_f64()), "");
    if let Some(bytes) = peak_rss() {
        b.row("peak memory", human_bytes(bytes), "");
    }
    log.block(&b);
    log.footer(sign_note(&[spec.stat]));
    log.detail(format!("finished: {}", utc_now()));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A statistic that lost 1,204 of its 40,113 loci next to a gap.
    fn lost(name: &str, mean_gap: u64, site_limit: Option<usize>) -> Outcome {
        Outcome {
            name: name.into(),
            scored: Some(40_113),
            at_gap: 1_204,
            max_gap: Some(200_000),
            site_limit,
            mean_gap: Some(mean_gap),
            ..Outcome::default()
        }
    }

    fn gap_hint(o: Outcome) -> String {
        let hints = gap_hints([o].iter());
        assert_eq!(hints.len(), 1);
        hints[0].1.clone()
    }

    #[test]
    fn gap_hint_of_dense_loci_turns_the_bound_off() {
        // 20 times 10 kb is the bound itself, which is not over it.
        for gap in [41, 10_000] {
            assert_eq!(
                gap_hint(lost("nSL", gap, Some(200))),
                "1,204 of 40,113 nSL loci next to a gap over --max-gap \
                 were not written.\n\
                 A curve that crosses such a gap ends there, and a sweep can leave \
                 one. --max-gap 0 integrates across them instead."
            );
        }
    }

    #[test]
    fn gap_hint_of_sparse_loci_names_a_longer_bound() {
        assert_eq!(
            gap_hint(lost("iHS", 31_000, None)),
            "1,204 of 40,113 iHS loci next to a gap over --max-gap 200 kb \
             were not written.\n\
             Loci here are 31 kb apart on average, so such gaps are common. \
             --max-gap 620000 (20 times that) keeps more of these loci."
        );
    }

    #[test]
    fn gap_hint_of_sparse_loci_names_a_long_site_limit() {
        let sentence = "\nA longer site limit crosses more such gaps: on loci this \
                        sparse, nSL's default of 100 sites keeps more loci than 200.";
        let long = gap_hint(lost("nSL", 31_000, Some(200)));
        assert!(long.ends_with(sentence), "{long}");
        for limit in [Some(100), Some(20), None] {
            let text = gap_hint(lost("nSL", 31_000, limit));
            assert!(!text.contains("site limit"), "{text}");
        }
    }

    #[test]
    fn sparse_max_gap_is_twenty_gaps_to_two_figures() {
        assert_eq!(sparse_max_gap(30_883, 200_000), Some(620_000));
        assert_eq!(sparse_max_gap(100_002, 200_000), Some(2_000_000));
        assert_eq!(sparse_max_gap(10_122, 200_000), None);
        assert_eq!(sparse_max_gap(10_300, 200_000), Some(210_000));
        assert_eq!(sparse_max_gap(49_800, 200_000), Some(1_000_000));
        assert_eq!(sparse_max_gap(3, 50), Some(60));
        assert_eq!(sparse_max_gap(u64::MAX, 200_000).map(|x| x > 1), Some(true));
    }

    #[test]
    fn mean_gap_is_over_every_panels_gaps() {
        let panel = |pos: &[u64]| {
            let mut p = Panel::empty("1", 2);
            p.pos = pos.to_vec();
            p
        };
        // Gaps of 10, 20 and 600: none between the panels.
        let panels = [panel(&[5, 15, 35]), panel(&[100, 700]), panel(&[9])];
        assert_eq!(mean_gap(&panels), Some(210));
        assert_eq!(mean_gap(&panels[2..]), None);
        assert_eq!(mean_gap(&[]), None);
    }

    #[test]
    fn nsl_reach_of_any_number_of_sites() {
        assert_eq!(nsl_reach(100, 419), "42 kb");
        assert_eq!(nsl_reach(1_000_000_000_000_000, 419), "419000000000.0 Mb");
        // More than u64 holds: this once came out as 500.0 Mb.
        let end = "18446744073709.6 Mb";
        assert_eq!(nsl_reach(44_025_642_181_884_371, 419), end);
        assert_eq!(nsl_reach(usize::MAX, 419), end);
    }

    #[test]
    fn minor_floor_is_the_root_of_four_times_the_haplotypes_rounded_up() {
        for (m, c) in [
            (2, 3),
            (4, 4),
            (98, 20),
            (100, 20),
            (200, 29),
            (240, 31),
            (1_600, 80),
            (1_000_000_007, 63_246),
        ] {
            assert_eq!(minor_floor(m), c, "m {m}");
        }
    }

    #[test]
    fn maf_for_floor_is_the_shortest_decimal_that_drops_below_the_floor() {
        for (m, d) in [(98, 0.2), (100, 0.2), (200, 0.145), (240, 0.129)] {
            assert_eq!(maf_for_floor(m, minor_floor(m)), Some(d), "m {m}");
        }
        for m in 1..=5_000 {
            let c = minor_floor(m);
            let Some(d) = maf_for_floor(m, c) else {
                assert!(m < 16, "m {m}");
                continue;
            };
            assert_eq!(min_minor(m, d), c, "m {m} maf {d}");
            // Its digits after the point; none shorter qualifies.
            let digits = format!("{d}").len() as u32 - 2;
            let scale = 10u32.pow(digits - 1);
            for k in 0..=scale / 2 {
                let shorter = f64::from(k) / f64::from(scale);
                assert_ne!(min_minor(m, shorter), c, "m {m}: {shorter} before {d}");
            }
        }
    }
}
