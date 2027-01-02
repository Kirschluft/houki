//! houki's command line: the options, the checks clap makes on them, and
//! the run's spec built from them. What a run does is in the library's `run`
//! module.

use clap::parser::ValueSource;
use clap::{ArgGroup, ArgMatches, CommandFactory, FromArgMatches, Parser};
use houki::cores::Cores;
use houki::garud::{self, GarudParams};
use houki::post::norm::{BinSpec, Center, Crit, DensitySpec, Grouping, NormMethod, Scale};
use houki::post::pvalue::{Adjust, Tail};
use houki::post::windows::{Measure, WindowSpec};
use houki::run::{
    self, Advice, NormFilesSpec, NormSpec, OutputSpec, ReadSpec, ScanSpec, Stat, StatSpec,
};
use houki::runlog::{Block, RunLog, and, command_line, log_path, utc_now};
use houki::settings::{self, Normalisation, Value};
use houki::textio::Encoding;
use houki::{
    DEFAULT_GAP_SCALE_BP, DEFAULT_MAX_EXTEND_BP, DEFAULT_MAX_EXTEND_NSL, DEFAULT_MAX_GAP_BP, Gaps,
    Ihh12Params, IhsLayout, NslParams, Params, Populations, Reach, Region, RsbParams, Sites,
    UNLIMITED, UnphasedParams, VcfFilter, XpParams, density_norm_path, is_gzip_name, norm_path,
    output_paths, xp_norm_path,
};
use houki::{say, say_part};

/// PBWT-accelerated haplotype statistics: iHS, nSL, XP-EHH, XP-nSL, Rsb, iHH12, H12
///
/// Statistics are chosen by flag, and at least one is required. Each statistic
/// writes <PREFIX>.<statistic>.out, and every run writes its report to
/// <PREFIX>.log and its settings to <PREFIX>.settings.json, as JSON. houki
/// norm normalises the outputs of separate runs jointly.
#[derive(Parser)]
#[command(
    version,
    arg_required_else_help = true,
    subcommand_negates_reqs = true,
    args_conflicts_with_subcommands = true
)]
pub(crate) struct Args {
    #[command(subcommand)]
    command: Option<Command>,
    #[command(flatten)]
    input: Input,
    #[command(flatten)]
    output: Output,
    #[command(flatten)]
    run: RunOptions,
    #[command(flatten)]
    statistics: Statistics,
    #[command(flatten)]
    ehh: EhhOptions,
    #[command(flatten)]
    norm: NormChoice,
    /// What the command line gave; set after parsing.
    #[arg(skip)]
    given: Given,
}

/// What is read: the VCF, its samples and sites.
#[derive(clap::Args)]
struct Input {
    /// VCF, plain or bgzip, and phased unless --unphased
    ///
    /// One or more chromosomes. The rows of each must be contiguous and sorted
    /// by position. Genotypes must be 0|1-style (0/1 too with --unphased). See
    /// --strict.
    #[arg(value_name = "VCF", required = true)]
    vcf: Option<String>,
    /// The population studied, as a file with one sample name per line
    ///
    /// Blank lines and lines starting with # are skipped, and only the first
    /// word of a line is read. iHS and nSL are computed on these samples
    /// alone, as on a VCF cut down to them with bcftools view -S (a bad
    /// genotype of another sample does not matter, and the MAF is theirs).
    /// Without it, they are computed on every sample. XP-EHH compares it with
    /// --ref-pop.
    #[arg(long, value_name = "FILE")]
    pop: Option<String>,
    /// The reference population of XP-EHH, XP-nSL and Rsb, as --pop
    ///
    /// XP-EHH, XP-nSL and Rsb above 0 mean longer haplotypes in --pop than
    /// here. Its samples must not be in --pop.
    #[arg(long, value_name = "FILE", requires = "reference")]
    ref_pop: Option<String>,
    /// Several populations, each scanned as with --pop: a file of samples and populations
    ///
    /// One sample and its population per line, with no header. Blank lines and
    /// lines starting with # are skipped, and words after the second are not
    /// read. For each population P, in order of first appearance, the run
    /// writes what --pop with P's samples and --out <PREFIX>.P would, and its
    /// settings to <PREFIX>.P.settings.json. There is one log, <PREFIX>.log.
    /// The VCF is read once, for all of them. Not with XP-EHH, XP-nSL or
    /// Rsb, which compare two populations (--pop and --ref-pop).
    #[arg(long, value_name = "FILE", conflicts_with_all = ["pop", "ref_pop", "trace_chunks"])]
    pops: Option<String>,
    /// Of the populations of --pops, scan only these
    ///
    /// NAME,NAME,... or repeated. They are scanned in the file's order.
    #[arg(long, value_name = "NAME", value_delimiter = ',', requires = "pops")]
    only: Vec<String>,
    /// Minimum minor allele frequency, for iHS, nSL, iHH12 and H12 [default: 0.05]
    ///
    /// Sites below it are removed from the panel, after rows at duplicate
    /// positions are dropped. The four statistics read one site set. XP-EHH,
    /// XP-nSL and Rsb have no MAF filter and drop only the sites monomorphic
    /// in both populations together.
    #[arg(long, value_name = "MAF", value_parser = maf_value, requires = "one_population")]
    maf: Option<f64>,
    /// Keep sites below --maf for the curves, without scoring them
    ///
    /// They stay in the panel, so EHH decays across them and nSL counts
    /// them, but no locus is written at them. With --unphased, a core more
    /// than 1 - MAF heterozygous is still not scored. H12's windows count
    /// them too.
    #[arg(long, requires = "one_population")]
    keep_low_freq: bool,
    /// Genetic map: CHR ID CM BP per line
    ///
    /// iHH is then integrated over genetic distance (the map's units, cM),
    /// while --max-extend, --gap-scale, --max-gap, chunk overlaps and
    /// --region flanks stay physical (bp). A site the map
    /// lists takes its CM. Others are placed linearly between map positions,
    /// or beyond the ends at the rate of the nearest map interval. Without it,
    /// distance is physical, in Mb. nSL counts sites and does not use it.
    #[arg(long, value_name = "FILE")]
    map: Option<String>,
    /// Raise every map interval to at least F times its chromosome's mean rate
    ///
    /// Off by default. A map can hold intervals with almost no genetic
    /// distance, where EHH is integrated over nothing. iHS then becomes
    /// extreme there, and an XP-EHH integral can come out zero. With this,
    /// every interval of the map below F times its chromosome's mean rate (the
    /// cM between its first and last position over the base pairs between
    /// them) is raised to that rate, and the other intervals are scaled so
    /// that the chromosome keeps its length in cM. F is above 0 and below 1. A
    /// chromosome with fewer than two map positions or no span in cM is left
    /// as it is. The report says how many intervals were raised.
    #[arg(long, value_name = "F", value_parser = floor_value, requires = "map")]
    map_floor: Option<f64>,
    /// Polarise by INFO/AA, so that the ancestral allele is 0
    ///
    /// iHS takes allele 1 as derived. Without this flag that is ALT, which is
    /// right only where REF is ancestral. With it, a site whose AA is ALT has
    /// its alleles swapped (freq becomes 1 - freq, iHS changes sign), and a
    /// site whose AA is missing, unknown (., -, N) or neither REF nor ALT is
    /// skipped and counted. Case is ignored, and only the part before a | is
    /// read (1000 Genomes: AA=a|||).
    #[arg(long)]
    ancestral: bool,
    /// Read unphased genotypes, for unphased iHS, nSL, XP-EHH, XP-nSL (Szpiech 2024) and Rsb
    ///
    /// Genotypes may be 0/1 as well as 0|1, and their phase is not read.
    /// iHS and nSL are then Szpiech (2024)'s, computed on individuals
    /// grouped by their genotypes (0, 1, 2) from the core on. For each
    /// homozygous class, the EHH within it against the EHH of everyone else,
    /// integrated as iHS's, gives log10(iHH / ciHH), written in the ihh1
    /// (derived homozygotes) and ihh0 (ancestral) columns. The score is the
    /// first when it is the larger, otherwise minus the second. Normalised as
    /// iHS is. A core more than 1 - MAF heterozygous is not scored. XP-EHH and
    /// XP-nSL compare the EHH of each population's individuals, grouped the
    /// same way, over all its pairs, and Rsb over the pairs within the core's
    /// genotypes. Not with iHH12 or H12.
    #[arg(long, conflicts_with_all = ["ihh12", "h12"])]
    unphased: bool,
    /// Stop at the first site with bad genotypes
    ///
    /// Bad: missing, unphased, haploid, not 0 or 1, malformed, or a wrong
    /// number of genotype fields. Without --strict such sites are skipped and
    /// counted on stderr and in the log, with the first of each kind named.
    #[arg(long)]
    strict: bool,
    /// Read only these chromosomes
    ///
    /// Repeatable, or NAME,NAME,... Rows of other chromosomes are skipped
    /// without being parsed, and reading stops after the last selected one.
    #[arg(long, value_name = "NAME", value_delimiter = ',')]
    chrom: Vec<String>,
    /// Score only this region: CHR:START-END
    ///
    /// 1-based and inclusive, as samtools and bcftools. CHR:START- runs to the
    /// end, and a name with a colon goes in braces, {NAME}:START-END.
    /// Repeatable, one region per chromosome. Sites as far around the region
    /// as a decay curve can reach (--max-extend) are read too, so each locus
    /// in the region is exactly what a run over the whole chromosome gives.
    /// Reading stops past the last region. With --nsl, whose reach is counted
    /// in sites, the region's whole chromosome is read (and only the region
    /// scored).
    ///
    /// With an index beside a bgzip-compressed VCF (FILE.tbi or FILE.csi,
    /// from `bcftools index -t` or `tabix -p vcf`), reading also starts at
    /// the region instead of at the file's first row. The id column then
    /// counts from the first locus read, not over the whole chromosome (it
    /// does when the whole chromosome is read). Every other column is the
    /// same. See --no-index.
    #[arg(long, value_name = "REGION")]
    region: Vec<Region>,
    /// Do not use the VCF's index for --chrom and --region
    ///
    /// The file is then read from its first row, as without an index, and
    /// id is each locus's index over the whole chromosome.
    #[arg(long)]
    no_index: bool,
}

/// Where the results go.
#[derive(clap::Args)]
struct Output {
    /// Output prefix
    ///
    /// Writes <PREFIX>.<statistic>.out, <PREFIX>.log and
    /// <PREFIX>.settings.json. A name ending in .out is used as the output
    /// file while one statistic runs, and its log and settings are the same
    /// name with .log and .settings.json for .out. A special file such as
    /// /dev/null takes every output and gets neither.
    #[arg(long, value_name = "PREFIX", default_value = "houki")]
    out: String,
    /// Compress the output: <PREFIX>.<statistic>.out.gz
    ///
    /// BGZF, as bgzip writes it. zcat reads it, and tabix can index it (tabix
    /// -s1 -b3 -e3 -S1). A --out name ending in .out.gz is compressed without
    /// --gzip.
    #[arg(long)]
    gzip: bool,
    /// Output columns: detail (the standard ones, then the iHH of each side) or plain
    ///
    /// iHS and nSL plain: chr, id, pos, freq, ihh1, ihh0, ihs (nsl). Detail
    /// adds ihh1_left, ihh1_right, ihh0_left, ihh0_right. XP-EHH plain: chr,
    /// id, pos, gpos, p1, ihh1, p2, ihh2, xpehh. Detail adds ihh1_left,
    /// ihh1_right, ihh2_left, ihh2_right.
    #[arg(long, value_enum, default_value_t = Layout::Detail)]
    layout: Layout,
}

/// How the run is carried out; not what it computes.
#[derive(clap::Args)]
struct RunOptions {
    /// Threads [default: the physical cores]
    ///
    /// The output is the same at any count. Physical cores, because
    /// hyperthreads add little to the scan. Counted among the CPUs this
    /// process may use (affinity, cgroup limits), or half the logical CPUs
    /// where the topology cannot be read.
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u32).range(1..))]
    threads: Option<u32>,
    /// Print phase timings
    ///
    /// A machine-readable TIMING line on stderr, for the bench scripts.
    #[arg(long)]
    timing: bool,
    /// Write when and on which worker each chunk was scanned (development)
    #[arg(long, value_name = "FILE", hide = true)]
    trace_chunks: Option<String>,
    /// Threads per scan on panels of 100,000 haplotypes and more. 1 turns the
    /// split off, e.g. when other jobs keep every CPU busy [default: chosen
    /// per panel]
    #[arg(long, value_name = "K", value_parser = clap::value_parser!(u32).range(1..))]
    team: Option<u32>,
}

#[derive(clap::Args)]
#[command(next_help_heading = "Statistics")]
#[command(group(ArgGroup::new("one_population").args(["ihs", "nsl", "ihh12", "h12"]).multiple(true)))]
#[command(group(ArgGroup::new("two_populations").args(["xpehh", "xpnsl"]).multiple(true)))]
#[command(group(ArgGroup::new("reference").args(["xpehh", "xpnsl", "rsb"]).multiple(true)))]
#[command(group(ArgGroup::new("sites_reach").args(["nsl", "xpnsl"]).multiple(true)))]
#[command(group(ArgGroup::new("gapped").args(["ihs", "nsl", "xpehh", "xpnsl", "ihh12", "rsb"]).multiple(true)))]
struct Statistics {
    /// iHS, written to <PREFIX>.ihs.out
    #[arg(long)]
    ihs: bool,
    /// nSL, written to <PREFIX>.nsl.out
    ///
    /// iHS with each step counted as one site instead of its distance, so it
    /// needs no map. ihh1 and ihh0 are then mean shared lengths in sites.
    /// Normalised as iHS is (see --no-norm).
    #[arg(long)]
    nsl: bool,
    /// XP-EHH of --pop against --ref-pop, written to <PREFIX>.xpehh.out
    ///
    /// From one VCF holding both populations. The EHH of each population at a
    /// site is integrated as iHS's, until the EHH of both together decays.
    /// Sites monomorphic in both are dropped, and there is no MAF filter.
    /// Normalised genome-wide (see --no-norm).
    #[arg(long, requires_all = ["pop", "ref_pop"])]
    xpehh: bool,
    /// XP-nSL of --pop against --ref-pop, written to <PREFIX>.xpnsl.out
    ///
    /// XP-EHH with each step counted as one site instead
    /// of its distance (sL1 and sL2 are then mean shared lengths in sites),
    /// and curves ending --max-extend-nsl sites out. The same sites as
    /// XP-EHH. With it, both share one pass. Normalised genome-wide.
    #[arg(long, requires_all = ["pop", "ref_pop"])]
    xpnsl: bool,
    /// Rsb of --pop against --ref-pop, written to <PREFIX>.rsb.out
    ///
    /// Tang et al. (2007), by rehh's rules. In each population, nEHHS at a
    /// site is the share of the pairs within the core's alleles that agree
    /// from the core to that site. Its curve ends once nEHHS is at or below
    /// --cutoff, and INES is the area above --cutoff. Columns chr, id, pos,
    /// p1, p2, ines1, ines2 and rsb = ln(ines1 / ines2), written where both
    /// INES are positive. The sites of XP-EHH, and its --max-extend. With
    /// XP-EHH or XP-nSL, one pass. With --unphased, individuals by genotype,
    /// as unphased XP-EHH. Normalised genome-wide, as XP-EHH.
    #[arg(long, requires_all = ["pop", "ref_pop"], conflicts_with = "alt")]
    rsb: bool,
    /// iHH12, written to <PREFIX>.ihh12.out
    ///
    /// Torres et al. (2018): iHS's integral of a haplotype homozygosity in
    /// which the two most common haplotypes count as one (EHH12), over every
    /// haplotype, whatever its allele at the core. A curve ends once their
    /// EHH12 decays (--cutoff) or at --max-extend, and a locus whose curve
    /// crosses a gap over --max-gap is not written. On the sites iHS reads
    /// (--pop, --maf). Columns chr, id, pos, freq, ihh12. The detail layout
    /// adds its left and right parts. A pass of its own.
    #[arg(long)]
    ihh12: bool,
    /// H1, H12, H123 and H2/H1 in windows of sites, written to <PREFIX>.h12.out
    ///
    /// Garud et al. (2015), as scikit-allel's moving_garud_h. Haplotypes are
    /// grouped by their alleles over a window's sites, and f are the groups'
    /// frequencies, largest first. H1 = sum f^2, H12 = (f1 + f2)^2 + the
    /// rest's, H123 likewise with the top three, H2/H1 = (H1 - f1^2) / H1. On
    /// the sites iHS and nSL read (--pop, --maf). Pass --maf 0 for every
    /// polymorphic site. Each row: chr, the window's first and last position,
    /// its distinct haplotypes, then the four statistics. Windows start at
    /// each chromosome's (or region's) first site. A window cut short by the
    /// chromosome's end is not written. Not normalised.
    #[arg(long)]
    h12: bool,
    /// Sites per H12 window
    #[arg(long, value_name = "SITES", default_value_t = garud::DEFAULT_SIZE as u32,
          value_parser = clap::value_parser!(u32).range(1..), requires = "h12")]
    h12_window: u32,
    /// Sites from one H12 window's start to the next's
    #[arg(long, value_name = "SITES", default_value_t = garud::DEFAULT_STEP as u32,
          value_parser = clap::value_parser!(u32).range(1..), requires = "h12")]
    h12_step: u32,
    /// Scan each statistic on its own, which is slower but takes less memory
    ///
    /// iHS and nSL normally share one pass over the panel, which takes less
    /// time than two but holds both statistics at once, with their totals for
    /// normalisation (16 bytes a site each) and their scan state (a few MB a
    /// thread). On 11 million sites at 44 threads that is about 380 MB more.
    /// The output is the same either way. XP-EHH, XP-nSL and Rsb share one
    /// pass the same way, apart from iHS and nSL (other samples and sites).
    #[arg(long)]
    separate_passes: bool,
    /// Use the settings docs/setup.md recommends where they differ from the defaults
    ///
    /// Per statistic: iHS --cutoff 0.1, nSL --max-extend-nsl 200, iHH12
    /// --density-norm (so iHH12 keeps --cutoff 0.05 in the same run), iHH12
    /// and unphased iHS and nSL --win-rank mean. The other statistics keep
    /// the defaults. An option given on the command line overrides its
    /// entry, for every statistic. The report lists what was applied.
    #[arg(long)]
    recommended: bool,
}

/// A statistic as --recommended keys its settings.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Key {
    Ihs,
    Nsl,
    UnphasedIhs,
    UnphasedNsl,
    Ihh12,
    XpEhh,
    XpNsl,
    Rsb,
}

impl Key {
    fn label(self) -> &'static str {
        match self {
            Key::Ihs => "iHS",
            Key::Nsl => "nSL",
            Key::UnphasedIhs => "iHS (unphased)",
            Key::UnphasedNsl => "nSL (unphased)",
            Key::Ihh12 => "iHH12",
            Key::XpEhh => "XP-EHH",
            Key::XpNsl => "XP-nSL",
            Key::Rsb => "Rsb",
        }
    }

    /// Its curves end at a distance in sites (--max-extend-nsl), not in bp.
    fn counts_sites(self) -> bool {
        matches!(self, Key::Nsl | Key::UnphasedNsl | Key::XpNsl)
    }
}

/// One setting as its option would give it.
#[derive(Clone, Copy, Debug, PartialEq)]
#[allow(dead_code)] // every option can be listed; RECOMMENDED uses some
enum Setting {
    Cutoff(f64),
    MaxExtend(u64),
    GapScale(f64),
    MaxExtendNsl(u64),
    MaxGap(u64),
    DensityNorm,
    WinRank(Measure),
}

impl Setting {
    /// clap's id of the option.
    fn id(self) -> &'static str {
        match self {
            Setting::Cutoff(_) => "cutoff",
            Setting::MaxExtend(_) => "max_extend",
            Setting::GapScale(_) => "gap_scale",
            Setting::MaxExtendNsl(_) => "max_extend_nsl",
            Setting::MaxGap(_) => "max_gap",
            Setting::DensityNorm => "density_norm",
            Setting::WinRank(_) => "win_rank",
        }
    }

    /// Whether it sets something of the normalisation, where windows are
    /// written if `windows`.
    fn of_norm(self, windows: bool) -> bool {
        match self {
            Setting::DensityNorm => true,
            Setting::WinRank(_) => windows,
            _ => false,
        }
    }

    /// As typed: "--cutoff 0.1".
    fn flag(self) -> String {
        match self {
            Setting::Cutoff(x) => format!("--cutoff {x}"),
            Setting::MaxExtend(x) => format!("--max-extend {x}"),
            Setting::GapScale(x) => format!("--gap-scale {x}"),
            Setting::MaxExtendNsl(x) => format!("--max-extend-nsl {x}"),
            Setting::MaxGap(x) => format!("--max-gap {x}"),
            Setting::DensityNorm => "--density-norm".into(),
            Setting::WinRank(m) => format!("--win-rank {}", m.name()),
        }
    }
}

/// What --recommended sets, per statistic: docs/setup.md's table (keep the
/// two in step). A statistic not listed keeps the defaults; an option given
/// on the command line overrides its entry.
const RECOMMENDED: &[(Key, Setting)] = &[
    (Key::Ihs, Setting::Cutoff(0.1)),
    (Key::Nsl, Setting::MaxExtendNsl(200)),
    (Key::Ihh12, Setting::DensityNorm),
    (Key::Ihh12, Setting::WinRank(Measure::Mean)),
    (Key::UnphasedIhs, Setting::WinRank(Measure::Mean)),
    (Key::UnphasedNsl, Setting::WinRank(Measure::Mean)),
];

/// The report's `recommended` row: the entries applied, by statistic.
fn applied_row(applied: Vec<(Key, Setting)>) -> String {
    let applied: Vec<String> = applied
        .into_iter()
        .map(|(k, s)| format!("{} {}", k.label(), s.flag()))
        .collect();
    if applied.is_empty() {
        "nothing for these statistics and options".into()
    } else {
        applied.join(", ")
    }
}

/// Which options the command line gave, and whether --recommended is on.
#[derive(Clone, Debug, Default)]
struct Given {
    recommended: bool,
    ids: Vec<String>,
    /// The scoring options as they were given, to repeat the scan on other
    /// data (`REPEATED`).
    scan_args: Vec<String>,
}

/// The options that decide a scan's scores and can be given again on other
/// data, in the order of the help, and whether a value follows each. A
/// record's `scan_args` are those of them the command line gave.
const REPEATED: &[(&str, bool)] = &[
    ("maf", true),
    ("keep_low_freq", false),
    ("map_floor", true),
    ("unphased", false),
    ("h12_window", true),
    ("h12_step", true),
    ("recommended", false),
    ("cutoff", true),
    ("max_extend", true),
    ("gap_scale", true),
    ("max_extend_nsl", true),
    ("max_gap", true),
    ("trunc_ok", false),
    ("alt", false),
    ("wagh", false),
];

/// Every other option of a scan: the files and what is read from them, the
/// statistics, what is written and how the run is run, and the
/// normalisation and windows, which a record spells out for each statistic
/// (`norm_args`). A new option goes into one of the two lists.
#[cfg(test)]
const NOT_REPEATED: &[&str] = &[
    "vcf",
    "pop",
    "ref_pop",
    "pops",
    "only",
    "map",
    "ancestral",
    "strict",
    "chrom",
    "region",
    "no_index",
    "out",
    "gzip",
    "layout",
    "threads",
    "timing",
    "trace_chunks",
    "team",
    "ihs",
    "nsl",
    "xpehh",
    "xpnsl",
    "rsb",
    "ihh12",
    "h12",
    "separate_passes",
    "no_norm",
    "bins",
    "bin_width",
    "bin_mode",
    "crit_val",
    "crit_percent",
    "density_norm",
    "density_window",
    "norm_center",
    "norm_scale",
    "p_value",
    "p_adjust",
    "norm_by",
    "norm_groups",
    "no_windows",
    "winsize",
    "win_step",
    "win_offset",
    "min_snps",
    "qbins",
    "win_crit",
    "win_rank",
];

impl Given {
    fn new(m: &ArgMatches) -> Given {
        let ids: Vec<String> = m
            .ids()
            .map(|id| id.as_str().to_string())
            .filter(|id| m.value_source(id) == Some(ValueSource::CommandLine))
            .collect();
        let scan_args = REPEATED
            .iter()
            .filter(|(id, _)| ids.iter().any(|g| g == id))
            .flat_map(|&(id, takes)| {
                let value = takes
                    .then(|| m.get_raw(id).and_then(|mut v| v.next_back()))
                    .flatten()
                    .map(|v| v.to_string_lossy().into_owned());
                std::iter::once(format!("--{}", id.replace('_', "-"))).chain(value)
            })
            .collect();
        Given {
            recommended: ids.iter().any(|id| id == "recommended"),
            ids,
            scan_args,
        }
    }

    fn has(&self, id: &str) -> bool {
        self.ids.iter().any(|g| g == id)
    }

    /// The entries for `key` whose option was not given.
    fn open(&self, key: Key) -> impl Iterator<Item = Setting> + '_ {
        RECOMMENDED
            .iter()
            .filter(move |(k, s)| *k == key && !self.has(s.id()))
            .map(|&(_, s)| s)
    }

    /// The entries --recommended applies to `key`.
    fn applied(&self, key: Key) -> Vec<Setting> {
        if self.recommended {
            self.open(key).collect()
        } else {
            Vec::new()
        }
    }

    /// The entries of the normalisation --recommended applies to `key`, in
    /// a run or `houki norm` that ranks windows if `windows`.
    fn applied_norm(&self, key: Key, windows: bool) -> Vec<Setting> {
        let mut applied = self.applied(key);
        applied.retain(|s| s.of_norm(windows));
        applied
    }

    /// The entries left at the default for `key`, for the report's hints.
    fn advised(&self, key: Key) -> Vec<Setting> {
        if self.recommended {
            Vec::new()
        } else {
            self.open(key).collect()
        }
    }
}

impl Statistics {
    /// The statistics asked for, by name, in output order.
    fn names(&self) -> Vec<&'static str> {
        [
            (self.ihs, "ihs"),
            (self.nsl, "nsl"),
            (self.ihh12, "ihh12"),
            (self.h12, "h12"),
            (self.xpehh, "xpehh"),
            (self.xpnsl, "xpnsl"),
            (self.rsb, "rsb"),
        ]
        .into_iter()
        .filter_map(|(on, name)| on.then_some(name))
        .collect()
    }
}

/// How each decay curve is integrated and where it ends.
#[derive(clap::Args, Clone)]
#[command(next_help_heading = "EHH options")]
struct EhhOptions {
    /// EHH cutoff
    ///
    /// iHS: a core's EHH curve ends once the EHH of both alleles is at or
    /// below it, and an allele whose EHH is at or below it adds nothing
    /// more. XP-EHH: a curve ends once the EHH of both populations together
    /// is at or below it. iHH12: once EHH12 is. Rsb: each population's curve
    /// ends once its nEHHS is at or below it, and INES is the area above it.
    /// nSL has no cutoff (its curves end by --max-extend-nsl).
    #[arg(long, default_value_t = 0.05, value_parser = cutoff_value)]
    cutoff: f64,
    /// Max extension of iHS, XP-EHH, Rsb and iHH12 curves (0 = unlimited)
    ///
    /// Each curve is cut this far from its core. The locus is still reported.
    /// 0 removes the limit, and then houki runs on one thread.
    #[arg(long, value_name = "BP", default_value_t = DEFAULT_MAX_EXTEND_BP)]
    max_extend: u64,
    /// Count longer steps as this long (0 = off)
    ///
    /// A gap of g bp between neighbouring sites counts as this many bp when
    /// g is larger. For nSL, a step over it counts gap_scale / g of a site.
    #[arg(long, value_name = "BP", default_value_t = DEFAULT_GAP_SCALE_BP, value_parser = gap_scale_value)]
    gap_scale: f64,
    /// Max nSL and XP-nSL extension, in sites (0 = unlimited)
    ///
    /// Each nSL curve stops this many sites from
    /// its core, or earlier once every haplotype is unique (XP-nSL: once the
    /// EHH of both populations together decays). 0 removes the limit, and
    /// then houki runs on one thread.
    #[arg(
        long,
        value_name = "SITES",
        default_value_t = DEFAULT_MAX_EXTEND_NSL as u64,
        requires = "sites_reach"
    )]
    max_extend_nsl: u64,
    /// Skip a locus whose curve crosses a larger gap (0 = off)
    ///
    /// For every statistic but H12. The gap is tested
    /// after the cutoff, so a curve that has already ended is not affected.
    #[arg(
        long,
        value_name = "BP",
        default_value_t = DEFAULT_MAX_GAP_BP,
        requires = "gapped"
    )]
    max_gap: u64,
    /// Report loci whose curve reaches a chromosome's end
    ///
    /// Without it, a locus whose curve reaches the first or last site of its
    /// chromosome before it ends is not reported. With it, the curve is
    /// integrated up to that site and the locus is reported. A locus whose
    /// curve crosses a gap over --max-gap is still skipped.
    #[arg(long, requires = "gapped")]
    trunc_ok: bool,
    /// Homozygosity from squared haplotype frequencies
    ///
    /// EHH is then the sum of the squared frequencies of the haplotypes
    /// (genotype sequences, unphased) that agree from the core on, instead
    /// of the share of pairs that agree. A class whose haplotypes are all
    /// distinct keeps EHH 1/n rather than 0, so with fewer than 1/cutoff
    /// haplotypes in a class the cutoff never ends its curve.
    #[arg(long, requires = "gapped")]
    alt: bool,
    /// XP-EHH and XP-nSL: EHH over the pairs within the core's alleles
    ///
    /// Each population's EHH is the share of the pairs within its core
    /// alleles that agree, rather than of all its pairs, so it starts at 1
    /// (Wagh et al. 2012). The pooled EHH that ends a curve at --cutoff
    /// stays over all pairs. Phased data only, and not with --alt.
    #[arg(long, requires = "two_populations", conflicts_with_all = ["alt", "unphased"])]
    wagh: bool,
}

impl EhhOptions {
    /// These options with `settings` applied.
    fn with(&self, settings: &[Setting]) -> EhhOptions {
        let mut e = self.clone();
        for s in settings {
            match *s {
                Setting::Cutoff(x) => e.cutoff = x,
                Setting::MaxExtend(x) => e.max_extend = x,
                Setting::GapScale(x) => e.gap_scale = x,
                Setting::MaxExtendNsl(x) => e.max_extend_nsl = x,
                Setting::MaxGap(x) => e.max_gap = x,
                Setting::DensityNorm | Setting::WinRank(_) => {}
            }
        }
        e
    }

    /// --max-extend in bp; `UNLIMITED` for 0.
    fn max_extend_bp(&self) -> u64 {
        if self.max_extend == 0 {
            UNLIMITED
        } else {
            self.max_extend
        }
    }

    /// --gap-scale in bp; infinite for 0 (off).
    fn gap_scale_bp(&self) -> f64 {
        if self.gap_scale <= 0.0 {
            f64::INFINITY
        } else {
            self.gap_scale
        }
    }

    /// --gap-scale and --max-gap (0: off).
    fn gaps(&self) -> Gaps {
        Gaps::new(
            self.gap_scale_bp(),
            (self.max_gap > 0).then_some(self.max_gap),
        )
        .with_trunc_ok(self.trunc_ok)
    }

    fn ihs(&self) -> Params {
        Params {
            cutoff: self.cutoff,
            max_extend_bp: self.max_extend_bp(),
            gaps: self.gaps(),
            alt: self.alt,
        }
    }

    fn nsl(&self) -> NslParams {
        NslParams {
            max_extend_sites: (self.max_extend_nsl > 0).then_some(self.max_extend_nsl as usize),
            gaps: self.gaps(),
            alt: self.alt,
        }
    }

    fn xpehh(&self) -> XpParams {
        XpParams {
            cutoff: self.cutoff,
            extend: Reach::bp(self.max_extend_bp()),
            nsl: false,
            gaps: self.gaps(),
            alt: self.alt,
            wagh: self.wagh,
            unphased: false,
        }
    }

    /// Unphased iHS (`nsl` false) or nSL, with the MAF its het rule reads.
    fn unphased(&self, nsl: bool, maf: f64) -> UnphasedParams {
        let extend = if !nsl {
            Reach::bp(self.max_extend_bp())
        } else if self.max_extend_nsl > 0 {
            Reach::Sites(self.max_extend_nsl as usize)
        } else {
            Reach::Unbounded
        };
        UnphasedParams {
            cutoff: self.cutoff,
            nsl,
            extend,
            gaps: self.gaps(),
            alt: self.alt,
            maf,
        }
    }

    fn ihh12(&self) -> Ihh12Params {
        Ihh12Params {
            cutoff: self.cutoff,
            max_extend_bp: self.max_extend_bp(),
            gaps: self.gaps(),
            alt: self.alt,
        }
    }

    fn rsb(&self) -> RsbParams {
        RsbParams {
            cutoff: self.cutoff,
            extend: Reach::bp(self.max_extend_bp()),
            gaps: self.gaps(),
            unphased: false,
        }
    }

    fn xpnsl(&self) -> XpParams {
        XpParams {
            extend: if self.max_extend_nsl > 0 {
                Reach::Sites(self.max_extend_nsl as usize)
            } else {
                Reach::Unbounded
            },
            nsl: true,
            ..self.xpehh()
        }
    }
}

/// Normalisation and window summaries, after the scan.
#[derive(clap::Args)]
struct NormChoice {
    /// Do not normalise, and write only the unstandardised <PREFIX>.<statistic>.out
    ///
    /// By default the run also writes <output>.<BINS>bins.norm for iHS and
    /// nSL: the plain columns,
    /// norm_ihs or norm_nsl (the score standardised within its
    /// allele-frequency bin, over every chromosome of the run) and crit (1 if
    /// extreme, see --crit-val). Loci in bins of fewer than 20
    /// are left out. XP-EHH, XP-nSL and Rsb: <output>.norm, the
    /// score standardised over every locus at once (no frequency bins), and
    /// crit 1 above the top cutoff, -1 below the bottom one. iHH12 is the
    /// same, with crit 1 above the top cutoff only. To normalise separate runs
    /// jointly (one per chromosome, say), run them with --no-norm and then
    /// houki norm on their outputs.
    #[arg(long, help_heading = "Normalisation")]
    no_norm: bool,
    #[command(flatten)]
    options: NormOptions,
    #[command(flatten)]
    windows: WindowOptions,
}

/// How scores are normalised, in a scan and in houki norm.
#[derive(clap::Args)]
#[command(next_help_heading = "Normalisation")]
struct NormOptions {
    /// Frequency bins in [0, 1] for normalisation
    #[arg(long, value_name = "N", default_value_t = 100, value_parser = count_value)]
    bins: usize,
    /// Bins this wide instead of --bins (rehh: 0.025)
    ///
    /// The last bin reaches 1 or past it. The bin count, which names the .norm
    /// file, is 1/W rounded up.
    #[arg(long, value_name = "W", conflicts_with = "bins")]
    bin_width: Option<f64>,
    /// Bins of equal width or holding equal numbers of loci
    ///
    /// count: the --bins edges are quantiles of the loci's frequencies, so
    /// that each bin holds about as many loci. Loci of one frequency stay
    /// in one bin, so there can be fewer bins. iHS and nSL only.
    #[arg(long, value_enum, value_name = "MODE", default_value_t = BinModeArg::Width, conflicts_with = "bin_width")]
    bin_mode: BinModeArg,
    /// Mark normalised scores at least this far from 0 in the crit column
    #[arg(long, value_name = "X", default_value_t = 2.0, value_parser = above_zero)]
    crit_val: f64,
    /// Mark the most extreme fraction P instead (two tails, 0 < P < 1)
    ///
    /// The cutoffs are linear quantiles of all normalised scores.
    #[arg(long, value_name = "P")]
    crit_percent: Option<f64>,
    /// iHH12: standardise with the local marker density
    ///
    /// iHH12 is larger where markers are sparse, so one genome-wide mean and
    /// sd mark sparse regions as extreme. With this option the score
    /// standardised over every locus is iHH12 x sqrt(density), the density
    /// being the written loci within --density-window bp on each side of
    /// the locus, per bp of that window inside the chromosome. The output
    /// is <file>.density.norm, with the columns of the .norm. Only iHH12
    /// is affected.
    #[arg(long, requires = "ihh12")]
    density_norm: bool,
    /// --density-norm counts loci within this many bp on each side
    ///
    /// With --density-norm, or with --recommended and --ihh12, which turn it
    /// on.
    #[arg(long, value_name = "BP", default_value_t = DensitySpec::DEFAULT_HALF_WINDOW)]
    density_window: u64,
    /// Centre each bin's scores on their mean or their median
    ///
    /// For every statistic. The median is less moved by a few extreme
    /// scores (rehh centres XP-EHH and Rsb on it).
    #[arg(long, value_enum, value_name = "CENTER", default_value_t = CenterArg::Mean)]
    norm_center: CenterArg,
    /// Divide by the scores' SD or their MAD
    ///
    /// For every statistic. MAD is the median absolute deviation from the
    /// median, times 1.4826, which equals the SD of normal scores and is
    /// less moved by a few extreme ones.
    #[arg(long, value_enum, value_name = "SCALE", default_value_t = ScaleArg::Sd)]
    norm_scale: ScaleArg,
    /// Add logp, -log10 of the normal p-value of the normalised score
    ///
    /// As rehh: two-sided 2 P(Z >= |z|), right P(Z >= z) or left
    /// P(Z <= z). A column after crit in every .norm.
    #[arg(long, value_enum, value_name = "TAIL")]
    p_value: Option<TailArg>,
    /// Add logp_adj, logp adjusted for the number of loci written
    ///
    /// bonferroni is min(1, m p). bh is Benjamini and Hochberg (1995), as R's
    /// p.adjust. m is the number of loci in the .norm (in houki norm, in all
    /// files). A column after logp.
    #[arg(long, value_enum, value_name = "METHOD", requires = "p_value")]
    p_adjust: Option<AdjustArg>,
    /// Normalise the whole genome together or each chromosome alone
    ///
    /// chrom: each chromosome gets its own bins, centre and scale. The
    /// --crit-percent cutoffs, the window ranks and --p-adjust stay over
    /// every locus.
    #[arg(long, value_enum, value_name = "BY", default_value_t = NormByArg::Genome)]
    norm_by: NormByArg,
    /// Normalise groups of chromosomes, each group alone
    ///
    /// FILE has two columns, chromosome and group (e.g. macro and micro),
    /// so that small chromosomes share bins. Chromosomes it does not list
    /// form one more group, with a warning.
    #[arg(long, value_name = "FILE", conflicts_with = "norm_by")]
    norm_groups: Option<String>,
}

#[derive(Clone, Copy, PartialEq, clap::ValueEnum)]
enum BinModeArg {
    Width,
    Count,
}

#[derive(Clone, Copy, PartialEq, clap::ValueEnum)]
enum NormByArg {
    Genome,
    Chrom,
}

#[derive(Clone, Copy, clap::ValueEnum)]
enum CenterArg {
    Mean,
    Median,
}

#[derive(Clone, Copy, clap::ValueEnum)]
enum ScaleArg {
    Sd,
    Mad,
}

#[derive(Clone, Copy, clap::ValueEnum)]
enum TailArg {
    TwoSided,
    Right,
    Left,
}

#[derive(Clone, Copy, clap::ValueEnum)]
enum AdjustArg {
    Bonferroni,
    Bh,
}

impl NormOptions {
    /// The centre, scale and p-value columns.
    fn method(&self) -> NormMethod {
        NormMethod {
            center: match self.norm_center {
                CenterArg::Mean => Center::Mean,
                CenterArg::Median => Center::Median,
            },
            scale: match self.norm_scale {
                ScaleArg::Sd => Scale::Sd,
                ScaleArg::Mad => Scale::Mad,
            },
            p_value: self.p_value.map(|t| match t {
                TailArg::TwoSided => Tail::Both,
                TailArg::Right => Tail::Right,
                TailArg::Left => Tail::Left,
            }),
            adjust: self.p_adjust.map(|a| match a {
                AdjustArg::Bonferroni => Adjust::Bonferroni,
                AdjustArg::Bh => Adjust::Bh,
            }),
        }
    }

    /// Which chromosomes share bins; an error names the groups file.
    fn grouping(&self) -> Result<Grouping, String> {
        match (&self.norm_groups, self.norm_by) {
            (Some(file), _) => Grouping::read(file),
            (None, NormByArg::Chrom) => Ok(Grouping::Chrom),
            (None, NormByArg::Genome) => Ok(Grouping::Genome),
        }
    }

    /// --density-norm and its window.
    fn density(&self) -> Option<DensitySpec> {
        self.density_norm.then_some(DensitySpec {
            half_window: self.density_window,
        })
    }

    /// The bins and the crit rule; an error names the bad option.
    fn parse(&self) -> Result<(BinSpec, Crit), String> {
        let bins = match self.bin_width {
            // Not below one millionth: the bins are held in memory.
            Some(w) if (1e-6..=1.0).contains(&w) => BinSpec::Width(w),
            Some(w) => return Err(format!("--bin-width {w} is not between 0.000001 and 1")),
            None if self.bins == 0 => return Err("--bins must be at least 1".into()),
            None if self.bin_mode == BinModeArg::Count => BinSpec::Quantile(self.bins),
            None => BinSpec::Count(self.bins),
        };
        let crit = match self.crit_percent {
            Some(p) if p > 0.0 && p < 1.0 => Crit::Percent(p),
            Some(p) => return Err(format!("--crit-percent {p} is not between 0 and 1")),
            None => Crit::Value(self.crit_val),
        };
        Ok((bins, crit))
    }
}

/// Window summaries of the normalised scores.
#[derive(clap::Args)]
#[command(next_help_heading = "Windows")]
struct WindowOptions {
    /// Do not write window summaries
    ///
    /// By default every .norm gets <norm file>.<SIZE>kb.windows: per window,
    /// the loci, the fraction beyond the cutoffs (all, positive, negative)
    /// each ranked within windows of similar locus count (1 = top 1%, 5 =
    /// top 5%, 100 otherwise, -1 too few loci), and mean, sd, mean |x|, min,
    /// max and peak position of the normalised score.
    #[arg(long)]
    no_windows: bool,
    /// Window length
    #[arg(long, value_name = "BP", default_value_t = 100_000)]
    winsize: u64,
    /// Distance between window starts [default: --winsize, no overlap]
    #[arg(long, value_name = "BP")]
    win_step: Option<u64>,
    /// The first window starts at 1 + this
    #[arg(long, value_name = "BP", default_value_t = 0)]
    win_offset: u64,
    /// Windows with fewer loci are listed but not ranked
    #[arg(long, value_name = "N", default_value_t = 10)]
    min_snps: usize,
    /// Rank windows within this many bins of locus count
    #[arg(long, value_name = "N", default_value_t = 10, value_parser = count_value)]
    qbins: usize,
    /// In windows, a locus is extreme at a normalised score X from 0 [default: the crit cutoffs]
    ///
    /// Positive at a score >= X, negative at <= -X. Without it, the cutoffs
    /// of --crit-val or --crit-percent.
    #[arg(long, value_name = "X", value_parser = above_zero)]
    win_crit: Option<f64>,
    /// What ranks a window: share, mean or top
    ///
    /// share: the share of its loci beyond the cutoffs. mean: the mean of
    /// its normalised scores (of their sizes for iHS and nSL, signed for
    /// iHH12). top: its largest normalised score (its largest size for
    /// iHS and nSL). XP-EHH, XP-nSL and Rsb rank each tail apart, by the
    /// mean or the extreme of that tail's side. The columns of the windows
    /// file do not change, only which number perc ranks. For one run, and
    /// for every statistic in it: --recommended applies it per statistic.
    #[arg(long, value_enum, value_name = "MEASURE", default_value_t = WinRankArg::Share, conflicts_with = "no_windows")]
    win_rank: WinRankArg,
}

#[derive(Clone, Copy, PartialEq, clap::ValueEnum)]
enum WinRankArg {
    Share,
    Mean,
    Top,
}

impl From<WinRankArg> for Measure {
    fn from(m: WinRankArg) -> Measure {
        match m {
            WinRankArg::Share => Measure::Share,
            WinRankArg::Mean => Measure::Mean,
            WinRankArg::Top => Measure::Top,
        }
    }
}

impl WindowOptions {
    /// The window spec, or None with --no-windows; an error names the bad
    /// option.
    fn parse(&self) -> Result<Option<WindowSpec>, String> {
        if self.no_windows {
            return Ok(None);
        }
        let step = self.win_step.unwrap_or(self.winsize);
        if self.winsize == 0 {
            return Err("--winsize must be at least 1".into());
        }
        if step == 0 || step > self.winsize {
            return Err(format!(
                "--win-step {step} must be between 1 and --winsize {}",
                self.winsize
            ));
        }
        if self.qbins == 0 {
            return Err("--qbins must be at least 1".into());
        }
        if self.win_crit.is_some_and(|x| x.is_nan() || x <= 0.0) {
            return Err("--win-crit must be above 0".into());
        }
        Ok(Some(WindowSpec {
            size: self.winsize,
            step,
            offset: self.win_offset,
            min_snps: self.min_snps,
            qbins: self.qbins,
            crit: self.win_crit,
            rank: self.win_rank.into(),
        }))
    }
}

#[derive(clap::Subcommand)]
enum Command {
    Norm(NormCommand),
}

/// Normalise outputs of one statistic jointly
///
/// One set of frequency bins from every row of every file (XP-EHH, XP-nSL,
/// Rsb, iHH12: one bin of every row), then each file written as
/// <file>.<BINS>bins.norm (XP-EHH, XP-nSL, Rsb, iHH12: <file>.norm) beside it
/// (BGZF for a .gz input). For
/// runs split over machines, use houki --ihs --no-norm --chrom 1 ..., one per
/// chromosome, then houki norm --ihs --files on all of them. Reads houki's and
/// selscan's outputs, plain or detail layout, plain or gzip. Writes <first
/// normalised file>.settings.json, with the scan's settings carried over from
/// the records beside the inputs.
#[derive(clap::Args)]
#[command(group(ArgGroup::new("statistic").required(true).args(["ihs", "nsl", "xpehh", "xpnsl", "rsb", "ihh12"])))]
struct NormCommand {
    /// The files are iHS outputs
    #[arg(long)]
    ihs: bool,
    /// The files are nSL outputs
    #[arg(long)]
    nsl: bool,
    /// The files are XP-EHH outputs, normalised in one bin of every locus
    #[arg(long, conflicts_with_all = ["bins", "bin_width"])]
    xpehh: bool,
    /// The files are XP-nSL outputs, normalised in one bin of every locus
    #[arg(long, conflicts_with_all = ["bins", "bin_width"])]
    xpnsl: bool,
    /// The files are Rsb outputs, normalised in one bin of every locus
    #[arg(long, conflicts_with_all = ["bins", "bin_width"])]
    rsb: bool,
    /// The files are iHH12 outputs, normalised in one bin of every locus, with
    /// crit for the top tail only
    #[arg(long, conflicts_with_all = ["bins", "bin_width"])]
    ihh12: bool,
    /// Outputs of the one statistic to normalise together
    #[arg(long, value_name = "FILE", num_args = 1.., required = true)]
    files: Vec<String>,
    /// Window columns: detail (more statistics added) or plain
    #[arg(long, value_enum, default_value_t = Layout::Detail)]
    layout: Layout,
    /// Log file [default: <first normalised file>.log]
    #[arg(long, value_name = "FILE")]
    log: Option<String>,
    /// Files written at once [default: the physical cores]
    #[arg(long, value_name = "N")]
    threads: Option<usize>,
    /// Use the normalisation settings docs/setup.md recommends
    ///
    /// iHH12: --density-norm and --win-rank mean. Unphased iHS and nSL:
    /// --win-rank mean, where the settings records beside the inputs say the
    /// scan was unphased. The other statistics keep the defaults. An option
    /// given on the command line overrides its entry. The report lists what
    /// was applied. Give it where the scan had --recommended.
    #[arg(long)]
    recommended: bool,
    #[command(flatten)]
    norm: NormOptions,
    #[command(flatten)]
    windows: WindowOptions,
}

#[derive(Clone, Copy, clap::ValueEnum)]
enum Layout {
    Detail,
    Plain,
}

impl From<Layout> for IhsLayout {
    fn from(l: Layout) -> IhsLayout {
        match l {
            Layout::Detail => IhsLayout::Detail,
            Layout::Plain => IhsLayout::Plain,
        }
    }
}

/// --maf is a fraction in [0, 0.5].
fn maf_value(s: &str) -> Result<f64, String> {
    let maf: f64 = s.parse().map_err(|_| format!("{s:?} is not a number"))?;
    if (0.0..=0.5).contains(&maf) {
        Ok(maf)
    } else {
        Err(format!("{maf} is not between 0 and 0.5"))
    }
}

/// --map-floor is a share of the mean rate, above 0 and below 1.
fn floor_value(s: &str) -> Result<f64, String> {
    let f: f64 = s.parse().map_err(|_| format!("{s:?} is not a number"))?;
    if f > 0.0 && f < 1.0 {
        Ok(f)
    } else {
        Err(format!("{f} is not above 0 and below 1"))
    }
}

/// A number of bins: at least 1, and no more than can be held (--bins,
/// --qbins).
fn count_value(s: &str) -> Result<usize, String> {
    let n: usize = s
        .parse()
        .map_err(|_| format!("{s:?} is not a whole number"))?;
    if (1..=1_000_000).contains(&n) {
        Ok(n)
    } else {
        Err(format!("{n} is not between 1 and 1000000"))
    }
}

/// A cutoff on normalised scores: a number above 0 (--crit-val, --win-crit).
/// NaN would mark nothing and a negative value everything.
fn above_zero(s: &str) -> Result<f64, String> {
    let x: f64 = s.parse().map_err(|_| format!("{s:?} is not a number"))?;
    if x > 0.0 && x.is_finite() {
        Ok(x)
    } else {
        Err(format!("{x} is not a number above 0"))
    }
}

/// --gap-scale: 0 for off, or a length in bp. NaN and negative values
/// would turn it off without a word.
fn gap_scale_value(s: &str) -> Result<f64, String> {
    let x: f64 = s.parse().map_err(|_| format!("{s:?} is not a number"))?;
    if x >= 0.0 && x.is_finite() {
        Ok(x)
    } else {
        Err(format!("{x} is not 0 or a positive number"))
    }
}

fn cutoff_value(s: &str) -> Result<f64, String> {
    let c: f64 = s.parse().map_err(|_| format!("{s:?} is not a number"))?;
    if (0.0..1.0).contains(&c) {
        Ok(c)
    } else {
        Err(format!("{c} is not at least 0 and below 1"))
    }
}

/// Why a run cannot start: a usage error (exit 2, as clap's) or a file that
/// cannot be read or written (exit 1, as any input or output error).
enum StartError {
    Usage(String),
    File(String),
    /// clap's own, which prints itself.
    Clap(clap::Error),
    /// No statistic chosen: the help lists them.
    NoStatistic,
}

impl From<String> for StartError {
    fn from(msg: String) -> Self {
        StartError::Usage(msg)
    }
}

impl From<&str> for StartError {
    fn from(msg: &str) -> Self {
        StartError::Usage(msg.to_string())
    }
}

/// Say why the run cannot start and exit: 2 for usage, 1 for files.
fn start_error(e: StartError) -> ! {
    let (msg, code) = match e {
        StartError::Usage(m) => (m, 2),
        StartError::File(m) => (m, 1),
        StartError::Clap(e) => e.exit(),
        StartError::NoStatistic => {
            say!("error: choose at least one statistic\n");
            say_part!("{}", Args::command().render_help());
            std::process::exit(2);
        }
    };
    say!("error: {msg}");
    std::process::exit(code);
}

/// --density-window where no density normalisation reads it, in a scan and
/// in houki norm.
const DENSITY_WINDOW_OFF: &str = "--density-window sets the window of iHH12's density \
     normalisation, so it needs --density-norm, or --recommended with --ihh12";

/// The default --maf for iHS and nSL.
const DEFAULT_MAF: f64 = 0.05;

impl Input {
    /// --chrom and --region together; --chrom X is the region X, and a
    /// chromosome may be selected once.
    fn regions(&self) -> Result<Vec<Region>, String> {
        let mut regions: Vec<Region> = self.chrom.iter().map(|c| Region::chrom(c)).collect();
        regions.extend(self.region.iter().cloned());
        for (i, r) in regions.iter().enumerate() {
            if regions[..i].iter().any(|q| q.chrom == r.chrom) {
                return Err(format!(
                    "{} is selected more than once (--chrom, --region). \
                     Give at most one region per chromosome",
                    r.chrom
                ));
            }
        }
        Ok(regions)
    }

    /// The sample names of a population file.
    fn names(flag: &str, path: &str) -> Result<Vec<String>, StartError> {
        let names = Populations::read_names(path)
            .map_err(|e| StartError::File(format!("{flag} {path}: {e}")))?;
        if names.is_empty() {
            return Err(StartError::Usage(format!("{flag} {path} lists no samples")));
        }
        Ok(names)
    }

    /// The populations of a --pops file, each with its samples, in order of
    /// first appearance.
    fn populations(path: &str) -> Result<Vec<(String, Vec<String>)>, StartError> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| StartError::File(format!("--pops {path}: {e}")))?;
        let bad = |what: String| StartError::Usage(format!("--pops {path}{what}"));
        let mut populations: Vec<(String, Vec<String>)> = Vec::new();
        let mut index = std::collections::HashMap::new();
        let mut samples = std::collections::HashSet::new();
        for (i, line) in text.lines().enumerate() {
            let mut words = line.split_whitespace();
            let Some(sample) = words.next().filter(|w| !w.starts_with('#')) else {
                continue;
            };
            let line = i + 1;
            let Some(name) = words.next() else {
                return Err(bad(format!(
                    ", line {line}: {sample} has no population. Give a sample and its \
                     population on each line"
                )));
            };
            if !samples.insert(sample) {
                return Err(bad(format!(
                    ", line {line}: sample {sample} is listed twice"
                )));
            }
            let at = match index.get(name) {
                Some(&at) => at,
                None => {
                    check_population_name(name, &populations)
                        .map_err(|why| bad(format!(", line {line}: {why}")))?;
                    index.insert(name, populations.len());
                    populations.push((name.to_string(), Vec::new()));
                    populations.len() - 1
                }
            };
            populations[at].1.push(sample.to_string());
        }
        if populations.is_empty() {
            return Err(bad(" lists no populations".to_string()));
        }
        Ok(populations)
    }

    /// The populations of --pops that the run scans: all of them, or those
    /// --only names.
    fn chosen(&self, path: &str) -> Result<Vec<(String, Vec<String>)>, StartError> {
        let mut all = Input::populations(path)?;
        if self.only.is_empty() {
            return Ok(all);
        }
        if let Some(name) = self.only.iter().find(|n| all.iter().all(|(p, _)| p != *n)) {
            let names: Vec<&str> = all.iter().map(|(p, _)| p.as_str()).collect();
            return Err(StartError::Usage(format!(
                "--only {name}: --pops {path} has no such population. It has {}",
                names.join(", ")
            )));
        }
        all.retain(|(p, _)| self.only.contains(p));
        Ok(all)
    }
}

/// A population's name goes into file names, beside those of `seen`.
fn check_population_name(name: &str, seen: &[(String, Vec<String>)]) -> Result<(), String> {
    if name.contains(['/', '\\']) {
        return Err(format!(
            "population {name} goes into file names, so it cannot contain / or \\"
        ));
    }
    if name.starts_with('.') {
        return Err(format!(
            "population {name} goes into file names, so it cannot start with a dot"
        ));
    }
    // --out reads these endings, so two populations could share a record.
    let lower = name.to_ascii_lowercase();
    if lower.ends_with(".out") || lower.ends_with(".gz") {
        return Err(format!(
            "population {name} goes into file names, so it cannot end in .out or .gz"
        ));
    }
    if let Some((other, _)) = seen.iter().find(|(p, _)| p.eq_ignore_ascii_case(name)) {
        return Err(format!(
            "populations {other} and {name} differ only in case, and their files would \
             be the same where names ignore it. Rename one"
        ));
    }
    Ok(())
}

impl Args {
    /// The output prefix of the run, or of one population of --pops. A
    /// special file takes every output, whatever the population.
    fn prefix(&self, population: Option<&str>) -> String {
        let out = &self.output.out;
        match population {
            Some(p) if !houki::textio::is_special(out) => format!("{out}.{p}"),
            _ => out.clone(),
        }
    }

    /// What --pops cannot be combined with, beyond what clap checks.
    fn check_pops(&self) -> Result<(), StartError> {
        let (input, stats) = (&self.input, &self.statistics);
        if input.pops.is_none() {
            return Ok(());
        }
        if stats.xpehh || stats.xpnsl || stats.rsb {
            return Err(
                "--pops scans each population on its own, and --xpehh, --xpnsl and \
                        --rsb compare two. Run those with --pop and --ref-pop"
                    .into(),
            );
        }
        let out = &self.output.out;
        if out.ends_with(".out") || out.ends_with(".out.gz") {
            return Err(StartError::Usage(format!(
                "--out {out} names one file, but --pops writes files for each population. \
                 Give a prefix, e.g. --out {}",
                out.trim_end_matches(".gz").trim_end_matches(".out")
            )));
        }
        Ok(())
    }

    /// The statistics asked for, as --recommended keys them, in output order.
    fn keys(&self) -> Vec<Key> {
        let (s, unphased) = (&self.statistics, self.input.unphased);
        [
            (s.ihs && !unphased, Key::Ihs),
            (s.ihs && unphased, Key::UnphasedIhs),
            (s.nsl && !unphased, Key::Nsl),
            (s.nsl && unphased, Key::UnphasedNsl),
            (s.ihh12, Key::Ihh12),
            (s.xpehh, Key::XpEhh),
            (s.xpnsl, Key::XpNsl),
            (s.rsb, Key::Rsb),
        ]
        .into_iter()
        .filter_map(|(on, k)| on.then_some(k))
        .collect()
    }

    /// The EHH options of one statistic, --recommended applied.
    fn ehh(&self, key: Key) -> EhhOptions {
        self.ehh.with(&self.given.applied(key))
    }

    /// How a statistic's windows are ranked: --win-rank when given, else
    /// the preset's entry under --recommended, else the default.
    fn win_rank(&self, key: Key) -> Measure {
        self.given
            .applied(key)
            .iter()
            .find_map(|s| match s {
                Setting::WinRank(m) => Some(*m),
                _ => None,
            })
            .unwrap_or(self.norm.windows.win_rank.into())
    }

    /// iHH12's --density-norm, given or from --recommended.
    fn density(&self) -> Option<DensitySpec> {
        let opts = &self.norm.options;
        let preset = self
            .given
            .applied(Key::Ihh12)
            .contains(&Setting::DensityNorm);
        opts.density().or(preset.then_some(DensitySpec {
            half_window: opts.density_window,
        }))
    }

    /// The option whose 0 leaves a statistic asked for without a bound on
    /// how far a curve reaches (so on one thread), if any.
    fn unbounded(&self) -> Option<&'static str> {
        let keys = self.keys();
        let bp = keys
            .iter()
            .any(|&k| !k.counts_sites() && self.ehh(k).max_extend == 0);
        let sites = keys
            .iter()
            .any(|&k| k.counts_sites() && self.ehh(k).max_extend_nsl == 0);
        if bp {
            Some("--max-extend")
        } else if sites {
            Some("--max-extend-nsl")
        } else {
            None
        }
    }

    /// What extend_bounds reads around a region's sites for a read of
    /// `keys`, in bp; it adds the nearest site beyond. None reads the whole chromosome: no bound, or a reach
    /// in sites (nSL), which a bp flank cannot bound.
    fn flank_bp(&self, keys: &[Key]) -> Option<u64> {
        if self.unbounded().is_some() || keys.iter().any(|k| k.counts_sites()) {
            return None;
        }
        let reach = keys
            .iter()
            .map(|&k| self.ehh(k).max_extend)
            .max()
            .unwrap_or(0);
        Some(reach)
    }

    /// The defaults docs/setup.md advises changing that this run keeps,
    /// for the report's hints and warnings.
    fn advice(&self) -> Advice {
        let keys = self.keys();
        let advised = |k: Key| -> Vec<Setting> {
            if keys.contains(&k) {
                self.given.advised(k)
            } else {
                Vec::new()
            }
        };
        Advice {
            ihh12_density: !self.norm.no_norm
                && advised(Key::Ihh12).contains(&Setting::DensityNorm),
            unphased_maf: !self.given.has("maf"),
            ihh12_win_rank: !self.norm.no_norm
                && !self.norm.windows.no_windows
                && advised(Key::Ihh12)
                    .iter()
                    .any(|s| matches!(s, Setting::WinRank(_))),
        }
    }

    /// What --recommended changed, for the report: "iHS --cutoff 0.1, ...".
    fn recommended(&self) -> String {
        let windows = !self.norm.windows.no_windows;
        applied_row(
            self.keys()
                .into_iter()
                .flat_map(|k| {
                    self.given
                        .applied(k)
                        .into_iter()
                        .filter(|s| match s {
                            Setting::DensityNorm | Setting::WinRank(_) => {
                                !self.norm.no_norm && s.of_norm(windows)
                            }
                            _ => true,
                        })
                        .map(move |s| (k, s))
                })
                .collect(),
        )
    }

    /// The run's spec: its reads, statistics and outputs; an error is a
    /// usage error.
    fn scan_spec(&self, threads: usize) -> Result<ScanSpec, StartError> {
        self.check_pops()?;
        let (input, stats) = (&self.input, &self.statistics);
        let regions = input.regions()?;
        let (bins, crit) = self.norm.options.parse()?;
        let grouping = self.norm.options.grouping()?;
        let windows = self.norm.windows.parse()?;
        let names = stats.names();
        let mut files = output_paths(&self.output.out, &names, self.output.gzip)?.into_iter();
        // iHS and nSL by frequency bin; XP-EHH, XP-nSL, Rsb and iHH12 in one
        // genome-wide bin, as selscan norm --xpehh, named <file>.norm.
        if self.norm.options.density().is_some() && !stats.ihh12 {
            return Err("--density-norm standardises iHH12, so it needs --ihh12".into());
        }
        if self.given.has("density_window") && !(stats.ihh12 && self.density().is_some()) {
            return Err(DENSITY_WINDOW_OFF.into());
        }
        let output = |file: String, single: bool, density: Option<DensitySpec>, key: Key| {
            let encoding = if is_gzip_name(&file, self.output.gzip) {
                Encoding::Bgzf
            } else {
                Encoding::Plain
            };
            OutputSpec {
                norm: (!self.norm.no_norm).then(|| NormSpec {
                    file: if density.is_some() {
                        density_norm_path(&file)
                    } else if single {
                        xp_norm_path(&file)
                    } else {
                        norm_path(&file, bins.step_and_count().1)
                    },
                    bins: if single { BinSpec::Single } else { bins },
                    crit,
                    windows: windows.map(|w| WindowSpec {
                        rank: self.win_rank(key),
                        ..w
                    }),
                    density,
                    method: self.norm.options.method(),
                    grouping: grouping.clone(),
                }),
                file,
                layout: self.output.layout.into(),
                encoding,
            }
        };
        let pop = input
            .pop
            .as_deref()
            .map(|p| Input::names("--pop", p))
            .transpose()?;
        let filter = |sites, populations, flank_bp| VcfFilter {
            sites,
            strict: input.strict,
            regions: regions.clone(),
            ancestral: input.ancestral,
            populations,
            flank_bp,
            unphased: input.unphased,
            index: !input.no_index,
        };

        let mut reads = Vec::new();
        // iHS and nSL: the population studied (or every sample), MAF.
        // With --pops, one such read for each population.
        if stats.ihs || stats.nsl || stats.ihh12 || stats.h12 {
            let studied = match &input.pops {
                Some(path) => input
                    .chosen(path)?
                    .into_iter()
                    .map(|(name, samples)| (Some(name), Some(samples)))
                    .collect(),
                None => vec![(None, pop.clone())],
            };
            for (name, samples) in studied {
                if let Some(p) = &name {
                    let prefix = self.prefix(Some(p));
                    files = output_paths(&prefix, &names, self.output.gzip)?.into_iter();
                }
                let mut list = Vec::new();
                let maf = input.maf.unwrap_or(DEFAULT_MAF);
                let (ihs, nsl) = if input.unphased {
                    (
                        Stat::Unphased(self.ehh(Key::UnphasedIhs).unphased(false, maf)),
                        Stat::Unphased(self.ehh(Key::UnphasedNsl).unphased(true, maf)),
                    )
                } else {
                    (
                        Stat::Ihs(self.ehh(Key::Ihs).ihs()),
                        Stat::Nsl(self.ehh(Key::Nsl).nsl()),
                    )
                };
                let density = self.density();
                let (key_ihs, key_nsl) = if input.unphased {
                    (Key::UnphasedIhs, Key::UnphasedNsl)
                } else {
                    (Key::Ihs, Key::Nsl)
                };
                for (on, stat, key) in [
                    (stats.ihs, ihs, key_ihs),
                    (stats.nsl, nsl, key_nsl),
                    (
                        stats.ihh12,
                        Stat::Ihh12(self.ehh(Key::Ihh12).ihh12()),
                        Key::Ihh12,
                    ),
                ] {
                    if on {
                        // iHH12 in one genome-wide bin, as selscan norm --ihh12.
                        let single = matches!(stat, Stat::Ihh12(_));
                        list.push(StatSpec {
                            stat,
                            output: output(
                                files.next().unwrap(),
                                single,
                                density.filter(|_| single),
                                key,
                            ),
                        });
                    }
                }
                if stats.h12 {
                    let file = files.next().unwrap();
                    list.push(StatSpec {
                        stat: Stat::H12(GarudParams {
                            size: stats.h12_window as usize,
                            step: stats.h12_step as usize,
                        }),
                        output: OutputSpec {
                            encoding: if is_gzip_name(&file, self.output.gzip) {
                                Encoding::Bgzf
                            } else {
                                Encoding::Plain
                            },
                            file,
                            layout: self.output.layout.into(),
                            norm: None,
                        },
                    });
                }
                let populations = samples.map(|pop| Populations {
                    pop,
                    ref_pop: Vec::new(),
                    named: name.as_ref().map(|p| format!("population {p} of --pops")),
                });
                let maf = input.maf.unwrap_or(DEFAULT_MAF);
                let (sites, core_maf) = if input.keep_low_freq {
                    (Sites::Maf(0.0), maf)
                } else {
                    (Sites::Maf(maf), 0.0)
                };
                // A window reaches no further than its own sites.
                let keys: Vec<Key> = self
                    .keys()
                    .into_iter()
                    .filter(|k| !matches!(k, Key::XpEhh | Key::XpNsl | Key::Rsb))
                    .collect();
                let flank = if !keys.is_empty() {
                    self.flank_bp(&keys)
                } else {
                    Some(0)
                };
                reads.push(ReadSpec {
                    filter: filter(sites, populations, flank),
                    stats: list,
                    core_maf,
                    name,
                });
            }
        }
        // XP-EHH, XP-nSL and Rsb: both populations, their polymorphic sites.
        if stats.xpehh || stats.xpnsl || stats.rsb {
            let (Some(pop), Some(path)) = (pop, input.ref_pop.as_deref()) else {
                unreachable!("clap requires --pop and --ref-pop with --xpehh, --xpnsl, --rsb");
            };
            let populations = Populations {
                pop,
                ref_pop: Input::names("--ref-pop", path)?,
                named: None,
            };
            // Unphased, a population's EHH is over pairs of individuals:
            // one individual has none, and every score would be 0 / 0.
            if input.unphased {
                for (flag, list) in [
                    ("--pop", &populations.pop),
                    ("--ref-pop", &populations.ref_pop),
                ] {
                    if list.len() < 2 {
                        return Err(StartError::Usage(format!(
                            "{flag} lists one sample. With --unphased, XP-EHH, XP-nSL and Rsb \
                             compare pairs of individuals within each population, so each \
                             needs at least two"
                        )));
                    }
                }
            }
            let mut list = Vec::new();
            let unphased = |x: XpParams| XpParams {
                unphased: input.unphased,
                ..x
            };
            for (on, stat, key) in [
                (
                    stats.xpehh,
                    Stat::XpEhh(unphased(self.ehh(Key::XpEhh).xpehh())),
                    Key::XpEhh,
                ),
                (
                    stats.xpnsl,
                    Stat::XpNsl(unphased(self.ehh(Key::XpNsl).xpnsl())),
                    Key::XpNsl,
                ),
            ] {
                if on {
                    list.push(StatSpec {
                        stat,
                        output: output(files.next().unwrap(), true, None, key),
                    });
                }
            }
            if stats.rsb {
                list.push(StatSpec {
                    stat: Stat::Rsb(RsbParams {
                        unphased: input.unphased,
                        ..self.ehh(Key::Rsb).rsb()
                    }),
                    output: output(files.next().unwrap(), true, None, Key::Rsb),
                });
            }
            let keys: Vec<Key> = self
                .keys()
                .into_iter()
                .filter(|k| matches!(k, Key::XpEhh | Key::XpNsl | Key::Rsb))
                .collect();
            let flank = self.flank_bp(&keys);
            reads.push(ReadSpec {
                filter: filter(Sites::Polymorphic, Some(populations), flank),
                stats: list,
                core_maf: 0.0,
                name: None,
            });
        }
        let vcf = input.vcf.clone().expect("clap requires the VCF");
        // Each read opens the input anew, which standard input cannot be.
        if vcf == "-" && input.pops.is_none() && reads.len() > 1 {
            return Err(StartError::Usage(
                "standard input can be read once, and these statistics need two reads: \
                 XP-EHH, XP-nSL and Rsb read both populations' sites, the others one \
                 population's. Give a file, or run them apart"
                    .to_string(),
            ));
        }
        // Nothing the run writes may be a file it reads.
        let inputs = [
            Some(&vcf),
            input.map.as_ref(),
            input.pop.as_ref(),
            input.ref_pop.as_ref(),
            input.pops.as_ref(),
            self.norm.options.norm_groups.as_ref(),
        ];
        let mut outputs: Vec<&str> = Vec::new();
        for st in reads.iter().flat_map(|r| &r.stats) {
            outputs.push(&st.output.file);
            outputs.extend(st.output.norm.as_ref().map(|n| n.file.as_str()));
        }
        let log = log_path(&self.output.out);
        let records: Vec<String> = reads
            .iter()
            .filter(|r| r.name.is_some())
            .map(|r| r.name.as_deref())
            .chain(input.pops.is_none().then_some(None))
            .filter_map(|p| settings::settings_path(&self.prefix(p)))
            .collect();
        outputs.extend(log.as_deref());
        outputs.extend(records.iter().map(String::as_str));
        for i in inputs.into_iter().flatten() {
            if let Some(o) = outputs.iter().find(|o| same_file(o, i)) {
                return Err(StartError::Usage(format!(
                    "--out would write {o}, which is the input {i}"
                )));
            }
        }
        Ok(ScanSpec {
            vcf,
            map: input.map.clone(),
            map_floor: input.map_floor,
            reads,
            separate_passes: stats.separate_passes,
            threads,
            timing: self.run.timing,
            trace_chunks: self.run.trace_chunks.clone(),
            team: self.run.team.map(|k| k as usize),
            advice: self.advice(),
        })
    }

    /// The run's settings records: one, or with --pops one for each
    /// population.
    fn records(&self, spec: &ScanSpec) -> Vec<Record> {
        if self.input.pops.is_none() {
            return vec![Record {
                path: settings::settings_path(&self.output.out),
                value: self.record(spec, None),
                files: None,
            }];
        }
        spec.reads
            .iter()
            .map(|read| Record {
                path: settings::settings_path(&self.prefix(read.name.as_deref())),
                value: self.record(spec, Some(read)),
                files: Some(
                    read.stats
                        .iter()
                        .flat_map(|st| {
                            let norm = st.output.norm.as_ref().map(|n| n.file.clone());
                            std::iter::once(st.output.file.clone()).chain(norm)
                        })
                        .collect(),
                ),
            })
            .collect()
    }

    /// The log's parameter block: the run's record, or with --pops the first
    /// population's and the names of them all.
    fn parameters(&self, spec: &ScanSpec, records: &[Record]) -> String {
        let Some(first) = records.first() else {
            return String::new();
        };
        if self.input.pops.is_none() {
            return settings::text(&first.value, first.path.as_deref());
        }
        let pattern = settings::settings_path(&self.prefix(Some("<POP>")));
        format!(
            "{}populations: {}\n",
            settings::text(&first.value, pattern.as_deref()),
            population_names(spec)
        )
    }

    /// A settings record (src/settings.rs): every setting as used, defaults
    /// and --recommended applied, each statistic's own. Of the whole run, or
    /// of one population's read of --pops.
    fn record(&self, spec: &ScanSpec, read: Option<&ReadSpec>) -> Value {
        let (input, stats) = (&self.input, &self.statistics);
        let regions: Vec<String> = spec.regions().iter().map(|r| r.to_string()).collect();
        let mut statistics = Vec::new();
        let population = read.and_then(|r| r.name.as_deref());
        let scanned: Vec<&StatSpec> = match read {
            Some(r) => r.stats.iter().collect(),
            None => spec.stats().collect(),
        };
        for st in scanned {
            let out = &st.output;
            let normalisation = out.norm.as_ref().map(|n| {
                (
                    Normalisation {
                        bins: n.bins,
                        crit: n.crit,
                        method: n.method,
                        grouping: &n.grouping,
                        density: n.density,
                        windows: n.windows.as_ref(),
                    },
                    n.file.as_str(),
                )
            });
            let files = match &normalisation {
                Some((n, file)) => n.files(&out.file, Some(file)),
                None => settings::raw_files(&out.file),
            };
            statistics.push((
                st.stat.name().to_string(),
                settings::map([
                    ("scan", self.scan_settings(&st.stat)),
                    ("scan_args", self.given.scan_args.clone().into()),
                    ("norm", normalisation.as_ref().map(|(n, _)| n.norm()).into()),
                    (
                        "windows",
                        normalisation
                            .as_ref()
                            .map_or(Value::Null, |(n, _)| n.windows()),
                    ),
                    (
                        "norm_args",
                        normalisation.as_ref().map(|(n, _)| n.args()).into(),
                    ),
                    ("files", Value::List(vec![files])),
                ]),
            ));
        }
        let mut of_input = settings::map([
            ("vcf", spec.vcf.as_str().into()),
            ("pop", input.pop.clone().into()),
            ("ref_pop", input.ref_pop.clone().into()),
            ("map", input.map.clone().into()),
            ("regions", regions.into()),
            ("ancestral", input.ancestral.into()),
            ("strict", input.strict.into()),
            ("no_index", input.no_index.into()),
        ]);
        if let Some(p) = population {
            of_input.set("pops", input.pops.clone().into());
            of_input.set("population", p.into());
        }
        let mut record = settings::head("scan");
        record.extend([
            ("input".to_string(), of_input),
            (
                "output".to_string(),
                settings::map([
                    ("out", self.prefix(population).into()),
                    ("gzip", self.output.gzip.into()),
                    (
                        "layout",
                        match self.output.layout {
                            Layout::Detail => "detail",
                            Layout::Plain => "plain",
                        }
                        .into(),
                    ),
                ]),
            ),
            (
                "run".to_string(),
                settings::map([
                    ("threads", spec.threads.into()),
                    ("team", spec.team.into()),
                    ("separate_passes", stats.separate_passes.into()),
                ]),
            ),
            ("statistics".to_string(), Value::Map(statistics)),
        ]);
        Value::Map(record)
    }

    /// The settings that decide one statistic's scores, each under the name
    /// of its option and only where the statistic reads it.
    fn scan_settings(&self, stat: &Stat) -> Value {
        let (input, stats) = (&self.input, &self.statistics);
        let key = match stat {
            Stat::Ihs(_) => Some(Key::Ihs),
            Stat::Nsl(_) => Some(Key::Nsl),
            Stat::Unphased(u) if u.nsl => Some(Key::UnphasedNsl),
            Stat::Unphased(_) => Some(Key::UnphasedIhs),
            Stat::Ihh12(_) => Some(Key::Ihh12),
            Stat::XpEhh(_) => Some(Key::XpEhh),
            Stat::XpNsl(_) => Some(Key::XpNsl),
            Stat::Rsb(_) => Some(Key::Rsb),
            Stat::H12(_) => None,
        };
        let two = matches!(key, Some(Key::XpEhh | Key::XpNsl | Key::Rsb));
        let mut m: Vec<(&str, Value)> = Vec::new();
        if !two {
            m.push(("maf", input.maf.unwrap_or(DEFAULT_MAF).into()));
            m.push(("keep_low_freq", input.keep_low_freq.into()));
        }
        let Some(key) = key else {
            m.push(("h12_window", (stats.h12_window as u64).into()));
            m.push(("h12_step", (stats.h12_step as u64).into()));
            return Value::Map(m.into_iter().map(|(k, v)| (k.to_string(), v)).collect());
        };
        let e = self.ehh(key);
        m.push(("unphased", input.unphased.into()));
        // nSL has no cutoff: its curves end at the site limit.
        if !matches!(key, Key::Nsl | Key::UnphasedNsl) {
            m.push(("cutoff", e.cutoff.into()));
        }
        if key.counts_sites() {
            m.push(("max_extend_nsl", e.max_extend_nsl.into()));
        } else {
            m.push(("max_extend", e.max_extend.into()));
        }
        m.push(("gap_scale", e.gap_scale.into()));
        m.push(("max_gap", e.max_gap.into()));
        m.push(("trunc_ok", e.trunc_ok.into()));
        if key != Key::Rsb {
            m.push(("alt", e.alt.into()));
        }
        if matches!(key, Key::XpEhh | Key::XpNsl) {
            m.push(("wagh", e.wagh.into()));
        }
        // A statistic that counts sites is the same on a map and in base
        // pairs, so it has no distance to name.
        if !key.counts_sites() {
            let distance = if input.map.is_some() {
                "genetic"
            } else {
                "physical"
            };
            m.push(("distance", distance.into()));
            m.push(("map_floor", input.map_floor.into()));
        }
        Value::Map(m.into_iter().map(|(k, v)| (k.to_string(), v)).collect())
    }
}

/// A command line, checked and turned into what its run needs: everything
/// `main` does before it writes a file. The fuzz target `cli`
/// (`fuzz/fuzz_targets/cli.rs`) runs it on arbitrary command lines.
enum Start {
    Norm(Box<NormStart>),
    Scan(Box<ScanStart>),
}

/// `houki norm`: its spec, and what its command line gave.
struct NormStart {
    spec: NormFilesSpec,
    given: Given,
}

/// A scan: its options, its spec and the threads it was built for.
struct ScanStart {
    args: Args,
    spec: ScanSpec,
    threads: usize,
    /// --threads, if given.
    given: Option<usize>,
    /// The option whose 0 forces one thread, if any.
    unbounded: Option<&'static str>,
}

fn start(matches: &ArgMatches, found: &Cores) -> Result<Start, StartError> {
    let mut args = Args::from_arg_matches(matches).map_err(StartError::Clap)?;
    args.given = Given::new(matches);
    if let Some(Command::Norm(cmd)) = args.command {
        let threads = cmd.threads.unwrap_or(found.default_threads()).max(1);
        let given = matches
            .subcommand_matches("norm")
            .map(Given::new)
            .unwrap_or_default();
        return norm_spec(cmd, &given, threads)
            .map(|spec| Start::Norm(Box::new(NormStart { spec, given })))
            .map_err(StartError::Usage);
    }
    // Nothing is computed unless a statistic is asked for: the help lists them.
    if args.statistics.names().is_empty() {
        return Err(StartError::NoStatistic);
    }
    let given = args.run.threads.map(|t| t as usize);
    let unbounded = args.unbounded();
    let threads = if unbounded.is_some() {
        1
    } else {
        given.unwrap_or(found.default_threads()).max(1)
    };
    let spec = args.scan_spec(threads)?;
    Ok(Start::Scan(Box::new(ScanStart {
        args,
        spec,
        threads,
        given,
        unbounded,
    })))
}

/// `start` on a command line, then the log's parameter block: what the
/// fuzz target `cli` checks for panics. Returns how far the line got.
#[allow(dead_code)]
pub(crate) fn dry_start(argv: &[String], found: &Cores) -> &'static str {
    let Ok(matches) = Args::command().try_get_matches_from(argv) else {
        return "clap";
    };
    match start(&matches, found) {
        Ok(Start::Scan(s)) => {
            s.args.parameters(&s.spec, &s.args.records(&s.spec));
            if s.args.given.recommended {
                s.args.recommended();
            }
            "scan"
        }
        Ok(Start::Norm(_)) => "norm",
        Err(StartError::Clap(_)) => "clap",
        Err(StartError::NoStatistic) => "no statistic",
        Err(StartError::Usage(_)) => "usage",
        Err(StartError::File(_)) => "file",
    }
}

fn main() {
    // A panic on any thread ends the run with status 101 once its message
    // is printed. Left to unwind, a panicking scan worker takes only its
    // own thread down, and the rest can wait for it for ever.
    let report = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        report(info);
        std::process::exit(101);
    }));
    let matches = Args::command().get_matches();
    // A bad HOUKI_TEST_CACHE panics here, before any input is read.
    houki::cores::last_level_cache();
    // The physical cores (src/cores.rs): hyperthreads add little to the scan.
    let found = Cores::detect();
    let s = match start(&matches, &found) {
        Ok(Start::Norm(s)) => std::process::exit(norm_files(*s)),
        Ok(Start::Scan(s)) => s,
        Err(e) => start_error(e),
    };
    let (args, spec, threads, given, unbounded) = (s.args, s.spec, s.threads, s.given, s.unbounded);

    let mut log = RunLog::open(log_path(&args.output.out)).unwrap_or_else(|e| {
        say!(
            "error: cannot create the log for --out {}: {e}",
            args.output.out
        );
        std::process::exit(1);
    });
    let note = if given.is_some() {
        String::new()
    } else {
        format!(" (default: {})", found.default_reason())
    };
    log.title(format!("houki {}", env!("CARGO_PKG_VERSION")));
    let mut head = Block::new();
    // With --pops every population's read has the same statistics.
    let each = match args.input.pops {
        Some(_) => spec.reads.first().map_or(0, |r| r.stats.len()),
        None => spec.stats().count(),
    };
    let names: Vec<String> = spec.stats().take(each).map(|s| s.stat.display()).collect();
    head.row("statistics", "", names.join(", "));
    if args.input.pops.is_some() {
        head.row("populations", "", population_names(&spec));
    }
    head.row("input", "", spec.vcf.clone());
    let out = &args.output.out;
    head.row(
        "output",
        "",
        match log.path() {
            None => out.clone(),
            Some(l) if out.ends_with(".out") || out.ends_with(".out.gz") => {
                format!("{out}  (log: {l})")
            }
            Some(l) => format!("{out}.*  (log: {l})"),
        },
    );
    head.row("threads", "", format!("{threads}{note}"));
    if args.given.recommended {
        head.row("recommended", "", args.recommended());
    }
    log.block(&head);
    log.detail(format!(
        "\ncommand: {}\nstarted: {}\ncores available: {}\n",
        command_line(),
        utc_now(),
        found.describe()
    ));
    if let (Some(flag), true) = (unbounded, given.is_none_or(|t| t > 1)) {
        log.warn(format!(
            "{flag} 0 gives no bound on how far a decay curve reaches, so chunks \
             cannot be made independent.\n\
             Running on 1 thread."
        ));
    }
    if given.is_some_and(|t| t > found.logical) {
        log.warn(format!(
            "--threads {} is more than the {} cores available.\n\
             The extra threads only take turns.",
            given.unwrap(),
            found.logical
        ));
    }
    if args.statistics.nsl && args.input.map.is_some() {
        log.hint("nSL counts sites, so --map does not change it.");
    }
    let mut records = args.records(&spec);
    log.detail(args.parameters(&spec, &records));
    if let Err(e) = run::scan(&spec, &mut log) {
        log.error(e);
        // Outputs of this run now lie beside the record of an earlier one,
        // which no longer describes them: it goes. A run that failed before
        // it wrote anything leaves the earlier run as it was.
        let created = houki::textio::created();
        for record in &records {
            let wrote = match &record.files {
                Some(files) => files.iter().any(|f| created.contains(f)),
                None => !created.is_empty(),
            };
            if let Some(path) = record.path.as_deref()
                && wrote
                && std::fs::remove_file(path).is_ok()
            {
                say!(
                    "  {path} was removed: it described an earlier run, whose outputs this \
                     run has partly replaced"
                );
            }
        }
        std::process::exit(1);
    }
    // A record lists what this run wrote, not every file it could have.
    let created = houki::textio::created();
    for record in &mut records {
        settings::keep_written(&mut record.value, &created);
        write_record(record.path.as_deref(), &record.value);
    }
}

/// A settings record of a scan and where it goes.
struct Record {
    path: Option<String>,
    value: Value,
    /// The output files of this record's population, of --pops; None for the
    /// one record of a run, which describes every file the run writes.
    files: Option<Vec<String>>,
}

/// The populations of a --pops run, for a line of the report.
fn population_names(spec: &ScanSpec) -> String {
    let names: Vec<&str> = spec
        .reads
        .iter()
        .filter_map(|r| r.name.as_deref())
        .collect();
    names.join(", ")
}

/// Write a run's settings record once the run has succeeded. A record that
/// cannot be written costs the run nothing but the record, so it is said
/// and the run still ends well.
fn write_record(path: Option<&str>, record: &Value) {
    if let Some(path) = path
        && let Err(e) = std::fs::write(path, record.write())
    {
        say!("warning: cannot write the settings to {path}: {e}");
    }
}

/// houki norm's command line, checked: the spec of its run.
fn norm_spec(cmd: NormCommand, given: &Given, threads: usize) -> Result<NormFilesSpec, String> {
    let (bins, crit) = match cmd.norm.parse()? {
        (_, crit) if cmd.xpehh || cmd.xpnsl || cmd.rsb || cmd.ihh12 => (BinSpec::Single, crit),
        v => v,
    };
    let grouping = cmd.norm.grouping()?;
    let stat = if cmd.ihs {
        "ihs"
    } else if cmd.nsl {
        "nsl"
    } else if cmd.xpehh {
        "xpehh"
    } else if cmd.xpnsl {
        "xpnsl"
    } else if cmd.rsb {
        "rsb"
    } else {
        "ihh12"
    };
    let mut density = cmd.norm.density();
    if density.is_some() && !cmd.ihh12 {
        return Err("--density-norm standardises iHH12, so it needs --ihh12".to_string());
    }
    // --recommended's --density-norm, here because it names the outputs. Its
    // --win-rank waits for the records beside the inputs (`norm_files`).
    if cmd.ihh12 && given.applied(Key::Ihh12).contains(&Setting::DensityNorm) {
        density = Some(DensitySpec {
            half_window: cmd.norm.density_window,
        });
    }
    if given.has("density_window") && density.is_none() {
        return Err(DENSITY_WINDOW_OFF.to_string());
    }
    let windows = cmd.windows.parse()?;
    let norm_file = norm_file(&cmd.files[0], bins, density);
    let log_file = cmd
        .log
        .clone()
        .unwrap_or_else(|| format!("{}.log", norm_file.trim_end_matches(".gz")));
    check_norm_files(&cmd.files, &log_file)?;
    Ok(NormFilesSpec {
        stat,
        files: cmd.files,
        bins,
        crit,
        windows,
        density,
        method: cmd.norm.method(),
        grouping,
        detail: matches!(cmd.layout, Layout::Detail),
        threads,
        log_file,
    })
}

/// Whether two names are one existing file. A file that does not exist yet
/// is no input.
fn same_file(a: &str, b: &str) -> bool {
    match (std::fs::canonicalize(a), std::fs::canonicalize(b)) {
        (Ok(x), Ok(y)) => x == y,
        _ => false,
    }
}

/// houki norm's inputs, before anything is written: each file once, and none
/// of them the log. A file given twice would count every locus twice, and
/// the log is created before the inputs are read.
fn check_norm_files(files: &[String], log_file: &str) -> Result<(), String> {
    // A file by its resolved path, so that ./a and a are one; a file that
    // does not exist is reported when it is opened.
    let resolved = |f: &str| std::fs::canonicalize(f).unwrap_or_else(|_| f.into());
    let mut seen = std::collections::HashMap::new();
    for f in files {
        if let Some(first) = seen.insert(resolved(f), f) {
            return Err(if first == f {
                format!("{f} is given twice")
            } else {
                format!("{first} and {f} are the same file")
            });
        }
    }
    if let Some(f) = seen.get(&resolved(log_file)) {
        return Err(format!(
            "the log {log_file} is the input {f}, which it would replace"
        ));
    }
    Ok(())
}

/// The normalised file `houki norm` writes for one of its inputs
/// (`post::files`): named by the bins, or by the one bin or the density.
fn norm_file(file: &str, bins: BinSpec, density: Option<DensitySpec>) -> String {
    if density.is_some() {
        density_norm_path(file)
    } else if bins == BinSpec::Single {
        xp_norm_path(file)
    } else {
        norm_path(file, bins.step_and_count().1)
    }
}

/// houki norm's settings record: its own normalisation, and the scan
/// settings of its inputs carried over from their records.
fn norm_record(spec: &NormFilesSpec, carried: &settings::Carried) -> Value {
    let n = Normalisation {
        bins: spec.bins,
        crit: spec.crit,
        method: spec.method,
        grouping: &spec.grouping,
        density: spec.density,
        windows: spec.windows.as_ref(),
    };
    let files: Vec<Value> = spec
        .files
        .iter()
        .map(|f| n.files(f, Some(&norm_file(f, spec.bins, spec.density))))
        .collect();
    let mut record = settings::head("norm");
    record.extend([
        (
            "input".to_string(),
            settings::map([("files", spec.files.clone().into())]),
        ),
        (
            "output".to_string(),
            settings::map([
                (
                    "layout",
                    if spec.detail { "detail" } else { "plain" }.into(),
                ),
                ("log", spec.log_file.as_str().into()),
            ]),
        ),
        (
            "run".to_string(),
            settings::map([("threads", spec.threads.into())]),
        ),
        (
            "statistics".to_string(),
            settings::map([(
                spec.stat,
                settings::map([
                    ("scan", carried.scan.clone()),
                    ("scan_args", carried.scan_args.clone()),
                    ("norm", n.norm()),
                    ("windows", n.windows()),
                    ("norm_args", n.args().into()),
                    ("files", Value::List(files)),
                ]),
            )]),
        ),
    ]);
    Value::Map(record)
}

/// The statistic of `houki norm`'s files as --recommended keys it. The
/// outputs of unphased iHS and nSL look like the phased ones, so only the
/// scan's record says which they are: None where it does not.
fn norm_key(stat: &str, carried: &settings::Carried) -> Option<Key> {
    let unphased = || match carried.scan.get("unphased") {
        Some(&Value::Bool(b)) => Some(b),
        _ => None,
    };
    Some(match stat {
        "ihs" if unphased()? => Key::UnphasedIhs,
        "ihs" => Key::Ihs,
        "nsl" if unphased()? => Key::UnphasedNsl,
        "nsl" => Key::Nsl,
        "xpehh" => Key::XpEhh,
        "xpnsl" => Key::XpNsl,
        "rsb" => Key::Rsb,
        _ => Key::Ihh12,
    })
}

/// houki norm's hint on --recommended: the preset the scan had and this
/// normalisation lacks, or one that cannot be told apart for want of a
/// record.
fn norm_preset_hint(
    spec: &NormFilesSpec,
    given: &Given,
    carried: &settings::Carried,
    key: Option<Key>,
) -> Option<String> {
    let windows = spec.windows.is_some();
    let Some(key) = key else {
        // iHS or nSL without a record: what an unphased scan would get.
        let unphased = if spec.stat == "nsl" {
            Key::UnphasedNsl
        } else {
            Key::UnphasedIhs
        };
        let entries: Vec<String> = given
            .applied_norm(unphased, windows)
            .into_iter()
            .map(Setting::flag)
            .collect();
        return (!entries.is_empty()).then(|| {
            format!(
                "No settings record says whether these files are of an unphased scan, so \
                 --recommended set nothing for them.\n\
                 If they are, give {}.",
                entries.join(" and ")
            )
        });
    };
    let preset = carried
        .scan_args
        .as_list()
        .is_some_and(|a| a.iter().any(|v| v.as_str() == Some("--recommended")));
    let missing: Vec<String> = given
        .advised(key)
        .into_iter()
        .filter(|s| s.of_norm(windows))
        .map(Setting::flag)
        .collect();
    (preset && !missing.is_empty()).then(|| {
        format!(
            "The scan was made with --recommended, which also sets {} when {} is normalised.\n\
             houki norm --recommended applies {}.",
            missing.join(" and "),
            key.label(),
            if missing.len() == 1 { "it" } else { "them" }
        )
    })
}

/// houki norm: normalise outputs jointly. Returns the exit status.
fn norm_files(start: NormStart) -> i32 {
    let NormStart { mut spec, given } = start;
    let threads = spec.threads;
    let log_file = spec.log_file.clone();
    let mut log = match RunLog::open(Some(log_file.clone())) {
        Ok(log) => log,
        Err(e) => {
            say!("error: cannot create the log {log_file}: {e}");
            return 1;
        }
    };
    log.title(format!("houki {} norm", env!("CARGO_PKG_VERSION")));
    let mut head = Block::new();
    head.row(
        "files",
        "",
        if spec.files.len() > 3 {
            format!("{} ... ({} files)", spec.files[0], spec.files.len())
        } else {
            spec.files.join(" ")
        },
    );
    head.row("log", "", log_file.clone());
    head.row("threads", "", threads.to_string());
    let carried = settings::carried(&spec.files, spec.stat);
    let key = norm_key(spec.stat, &carried);
    if given.recommended {
        let windows = spec.windows.is_some();
        let applied = key.map_or_else(Vec::new, |k| given.applied_norm(k, windows));
        if let Some(w) = &mut spec.windows {
            for s in &applied {
                if let Setting::WinRank(m) = *s {
                    w.rank = m;
                }
            }
        }
        let applied = applied.into_iter().filter_map(|s| Some((key?, s)));
        head.row("recommended", "", applied_row(applied.collect()));
    }
    log.block(&head);
    let record = norm_record(&spec, &carried);
    let record_file =
        settings::norm_settings_path(&norm_file(&spec.files[0], spec.bins, spec.density));
    log.detail(format!(
        "\ncommand: {}\nstarted: {}\n{}",
        command_line(),
        utc_now(),
        settings::text(&record, Some(&record_file)),
    ));
    if let Some((first, other, setting, a, b)) = &carried.differ {
        let setting = setting.replace('_', "-");
        log.warn(format!(
            "{first} was scanned with {setting} {a} and {other} with {setting} {b}, so \
             their scores are not measured alike.\n\
             Scan them with the same settings before normalising them together."
        ));
    }
    if let Some((first, a, other, b)) = &carried.samples {
        log.warn(format!(
            "{first} was scanned on {a} and {other} on {b}.\n\
             They are normalised together anyway."
        ));
    }
    if !carried.unchecked.is_empty() {
        let (have, them, their) = if carried.unchecked.len() == 1 {
            ("has", "it", "its")
        } else {
            ("have", "them", "their")
        };
        log.hint(format!(
            "{} {have} no settings record beside {them}, so {their} settings and samples \
             were not compared with the other files'.",
            and(&carried.unchecked)
        ));
    }
    if let Some(hint) = norm_preset_hint(&spec, &given, &carried, key) {
        log.hint(hint);
    }
    match run::norm_files(&spec, &mut log) {
        Ok(()) => {
            write_record(Some(&record_file), &record);
            0
        }
        Err(e) => {
            log.error(e);
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_recommended_entry_is_a_row_of_the_setup_guides_table() {
        // docs/setup.md: | option | statistics | default | recommended |
        let doc = include_str!("../docs/setup.md");
        let rows: Vec<Vec<&str>> = doc
            .lines()
            .filter(|l| l.starts_with("| "))
            .map(|l| l.trim_matches('|').split('|').map(str::trim).collect())
            .collect();
        for (key, setting) in RECOMMENDED {
            let flag = setting.flag();
            let (flag, value) = flag.split_once(' ').unwrap_or((flag.as_str(), "on"));
            let (short, unphased) = match key {
                Key::Ihs => ("iHS", false),
                Key::Nsl => ("nSL", false),
                Key::UnphasedIhs => ("iHS", true),
                Key::UnphasedNsl => ("nSL", true),
                Key::Ihh12 => ("iHH12", false),
                _ => unreachable!("no entry for {key:?}"),
            };
            let found = rows.iter().any(|r| {
                r.len() == 4
                    && r[0].contains(&format!("`{flag}`"))
                    && r[1].contains(short)
                    && r[1].contains("unphased") == unphased
                    && r[3] == value
            });
            assert!(found, "no row {flag} / {key:?} / {value} in docs/setup.md");
        }
    }

    #[test]
    fn every_scan_option_is_repeated_or_not() {
        let repeated: Vec<&str> = REPEATED.iter().map(|(id, _)| *id).collect();
        let cmd = Args::command();
        for arg in cmd.get_arguments() {
            let id = arg.get_id().as_str();
            if matches!(id, "help" | "version") {
                continue;
            }
            assert!(
                repeated.contains(&id) != NOT_REPEATED.contains(&id),
                "--{id} must be in exactly one of REPEATED and NOT_REPEATED"
            );
            if let Some((_, takes)) = REPEATED.iter().find(|(r, _)| *r == id) {
                assert_eq!(*takes, arg.get_action().takes_values(), "--{id}");
            }
        }
    }
}
