//! houki's command line: the options, the checks clap makes on them, and
//! the run's spec built from them. What a run does is in the library's `run`
//! module.

use clap::parser::ValueSource;
use clap::{ArgGroup, ArgMatches, CommandFactory, FromArgMatches, Parser};
use houki::cores::Cores;
use houki::garud::{self, GarudParams};
use houki::post::norm::{BinSpec, Center, Crit, DensitySpec, Grouping, NormMethod, Scale};
use houki::post::pvalue::{Adjust, Tail};
use houki::post::windows::WindowSpec;
use houki::run::{
    self, Advice, NormFilesSpec, NormSpec, OutputSpec, ReadSpec, ScanSpec, Stat, StatSpec,
};
use houki::runlog::{Block, RunLog, command_line, log_path, utc_now};
use houki::textio::Encoding;
use houki::{
    DEFAULT_GAP_SCALE_BP, DEFAULT_MAX_EXTEND_BP, DEFAULT_MAX_EXTEND_NSL, DEFAULT_MAX_GAP_BP, Gaps,
    Ihh12Params, IhsLayout, NslParams, Params, Populations, Reach, Region, RsbParams, Sites,
    UNLIMITED, UnphasedParams, VcfFilter, XpParams, density_norm_path, is_gzip_name, norm_path,
    output_paths, xp_norm_path,
};

/// PBWT-accelerated haplotype statistics: iHS, nSL, XP-EHH, XP-nSL, Rsb, iHH12, H12
///
/// Statistics are chosen by flag; at least one is required. Each statistic
/// writes <PREFIX>.<statistic>.out, and every run writes <PREFIX>.log.
/// houki norm normalises the outputs of separate runs jointly.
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
    /// VCF, plain or bgzip; phased unless --unphased
    ///
    /// One or more chromosomes; the rows of each must be contiguous and
    /// sorted by position. Genotypes must be 0|1-style (0/1 too with
    /// --unphased); see --strict.
    #[arg(value_name = "VCF", required = true)]
    vcf: Option<String>,
    /// The population studied: a file with one sample name per line
    ///
    /// Blank lines and lines starting with # are skipped, and only the first
    /// word of a line is read. iHS and nSL are computed on these samples
    /// alone, as on a VCF cut down to them with bcftools view -S (a bad
    /// genotype of another sample does not matter, and the MAF is theirs);
    /// without it, on every sample. XP-EHH compares it with --ref-pop.
    #[arg(long, value_name = "FILE")]
    pop: Option<String>,
    /// The reference population of XP-EHH, XP-nSL and Rsb, as --pop
    ///
    /// XP-EHH, XP-nSL and Rsb above 0 mean longer haplotypes in --pop than
    /// here. Its samples must not be in --pop.
    #[arg(long, value_name = "FILE", requires = "reference")]
    ref_pop: Option<String>,
    /// Minimum minor allele frequency, for iHS, nSL, iHH12 and H12 [default: 0.05]
    ///
    /// Sites below it are removed from the panel, after rows at duplicate
    /// positions are dropped; the four read one site set. XP-EHH, XP-nSL and
    /// Rsb have no MAF filter: they drop only the sites monomorphic in both
    /// populations together.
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
    /// lists takes its CM; others are placed linearly between map
    /// positions, or beyond the ends at the rate of the nearest map
    /// interval. Without it, distance is physical, in Mb.
    /// nSL counts sites and does not use it.
    #[arg(long, value_name = "FILE")]
    map: Option<String>,
    /// Raise every map interval to at least F times its chromosome's mean rate
    ///
    /// Off by default. A map can hold intervals with almost no genetic
    /// distance, where EHH is integrated over nothing: iHS becomes extreme
    /// there and an XP-EHH integral can come out zero. With this, every
    /// interval of the map below F times its chromosome's mean rate (the cM
    /// between its first and last position over the base pairs between them)
    /// is raised to that rate, and the other intervals are scaled so that the
    /// chromosome keeps its length in cM. F is above 0 and below 1. A
    /// chromosome with fewer than two map positions or no span in cM is left
    /// as it is. The report says how many intervals were raised.
    #[arg(long, value_name = "F", value_parser = floor_value, requires = "map")]
    map_floor: Option<f64>,
    /// Polarise by INFO/AA: make the ancestral allele 0
    ///
    /// iHS takes allele 1 as derived; without this flag that is ALT, which is
    /// right only where REF is ancestral. With it, a
    /// site whose AA is ALT has its alleles swapped (freq becomes 1 - freq,
    /// iHS changes sign), and a site whose AA is missing, unknown (., -, N)
    /// or neither REF nor ALT is skipped and counted. Case is ignored, and
    /// only the part before a | is read (1000 Genomes: AA=a|||).
    #[arg(long)]
    ancestral: bool,
    /// Unphased genotypes: unphased iHS, nSL, XP-EHH, XP-nSL (Szpiech 2024) and Rsb
    ///
    /// Genotypes may be 0/1 as well as 0|1, and their phase is not read.
    /// iHS and nSL are then Szpiech (2024)'s, computed on individuals
    /// grouped by their genotypes (0, 1, 2) from the core on: for each
    /// homozygous class the EHH within it against the EHH of everyone else,
    /// integrated as iHS's, gives log10(iHH / ciHH), written in the ihh1
    /// (derived homozygotes) and ihh0 (ancestral) columns; the score is the
    /// first when it is the larger, otherwise minus the second. Normalised as
    /// iHS is. A core more than 1 - MAF heterozygous is not scored. XP-EHH
    /// and XP-nSL compare the EHH of each population's individuals, grouped
    /// the same way, over all its pairs; Rsb over the pairs within the core's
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
    /// 1-based and inclusive, as samtools and bcftools; CHR:START- runs to the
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
    /// does when the whole chromosome is read); every other column is the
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
    /// Writes <PREFIX>.<statistic>.out and <PREFIX>.log. A name ending in
    /// .out is used as the output file while one statistic runs, and its log
    /// is the same name with .log for .out; a special file such as /dev/null
    /// takes every output and gets no log.
    #[arg(long, value_name = "PREFIX", default_value = "houki")]
    out: String,
    /// Compress the output: <PREFIX>.<statistic>.out.gz
    ///
    /// BGZF, as bgzip writes it: zcat reads it, and tabix can index it
    /// (tabix -s1 -b3 -e3 -S1). A --out name ending in .out.gz is compressed
    /// without --gzip.
    #[arg(long)]
    gzip: bool,
    /// Output columns: detail (the standard ones, then the iHH of each side) or plain
    ///
    /// iHS and nSL plain: chr, id, pos, freq, ihh1, ihh0, ihs (nsl); detail
    /// adds ihh1_left, ihh1_right, ihh0_left, ihh0_right. XP-EHH plain: chr,
    /// id, pos, gpos, p1, ihh1, p2, ihh2, xpehh; detail adds ihh1_left,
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
    /// process may use (affinity, cgroup limits); half the logical CPUs where
    /// the topology cannot be read.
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
    /// Threads per scan on panels of 100,000 haplotypes and more (default:
    /// chosen per panel); 1 turns the split off, e.g. when other jobs keep
    /// every CPU busy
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
    /// needs no map; ihh1 and ihh0 are then mean shared lengths in sites.
    /// Normalised as iHS is (see --no-norm).
    #[arg(long)]
    nsl: bool,
    /// XP-EHH of --pop against --ref-pop, written to <PREFIX>.xpehh.out
    ///
    /// On one VCF holding both populations: the EHH of
    /// each population at a site, integrated as iHS's, until the EHH of
    /// both together decays. Sites monomorphic in both are dropped; there
    /// is no MAF filter. Normalised genome-wide (see --no-norm).
    #[arg(long, requires_all = ["pop", "ref_pop"])]
    xpehh: bool,
    /// XP-nSL of --pop against --ref-pop, written to <PREFIX>.xpnsl.out
    ///
    /// XP-EHH with each step counted as one site instead
    /// of its distance (sL1 and sL2 are then mean shared lengths in sites),
    /// and curves ending --max-extend-nsl sites out. The same sites as
    /// XP-EHH; with it, both share one pass. Normalised genome-wide.
    #[arg(long, requires_all = ["pop", "ref_pop"])]
    xpnsl: bool,
    /// Rsb of --pop against --ref-pop, written to <PREFIX>.rsb.out
    ///
    /// Tang et al. (2007), by rehh's rules. In each population, nEHHS at a
    /// site is the share of the pairs within the core's alleles that agree
    /// from the core to that site. Its curve ends once nEHHS is at or below
    /// --cutoff, and INES is the area above --cutoff. Columns chr, id, pos,
    /// p1, p2, ines1, ines2 and rsb = ln(ines1 / ines2), written where both
    /// INES are positive. The sites of XP-EHH, and its --max-extend; with
    /// XP-EHH or XP-nSL, one pass. With --unphased, individuals by genotype,
    /// as unphased XP-EHH. Normalised genome-wide, as XP-EHH.
    #[arg(long, requires_all = ["pop", "ref_pop"], conflicts_with = "alt")]
    rsb: bool,
    /// iHH12, written to <PREFIX>.ihh12.out
    ///
    /// Torres et al. (2018): iHS's integral of a haplotype homozygosity in
    /// which the two most common haplotypes count as one (EHH12), over every
    /// haplotype, whatever its allele at the core; a curve ends once their
    /// EHH12 decays (--cutoff), at --max-extend, and a locus whose curve
    /// crosses a gap over --max-gap is not written. On the
    /// sites iHS reads (--pop, --maf). Columns chr, id, pos, freq, ihh12;
    /// the detail layout adds its left and right parts. A pass of its own.
    #[arg(long)]
    ihh12: bool,
    /// H1, H12, H123 and H2/H1 in windows of sites, written to <PREFIX>.h12.out
    ///
    /// Garud et al. (2015), as scikit-allel's moving_garud_h: haplotypes
    /// grouped by their alleles over a window's sites, f the groups'
    /// frequencies, largest first; H1 = sum f^2, H12 = (f1 + f2)^2 + the
    /// rest's, H123 likewise with the top three, H2/H1 = (H1 - f1^2) / H1.
    /// On the sites iHS and nSL read (--pop, --maf: pass --maf 0 for every
    /// polymorphic site). Each row: chr, the window's first and last
    /// position, its distinct haplotypes, then the four statistics. Windows
    /// start at each chromosome's (or region's) first site; a window cut
    /// short by the chromosome's end is not written. Not normalised.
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
    /// Scan each statistic on its own: slower, less memory
    ///
    /// iHS and nSL normally share one pass over the panel, which takes less
    /// time than two but holds both statistics at once: their totals for
    /// normalisation (16 bytes a site each) and their scan state (a few MB a
    /// thread); on 11 million sites at 44 threads about 380 MB more. The
    /// output is the same either way. XP-EHH, XP-nSL and Rsb share one pass
    /// the same way, apart from iHS and nSL (other samples and sites).
    #[arg(long)]
    separate_passes: bool,
    /// Use the settings docs/setup.md recommends where they differ from the defaults
    ///
    /// Per statistic: iHS --cutoff 0.1, nSL --max-extend-nsl 200, iHH12
    /// --density-norm (so iHH12 keeps --cutoff 0.05 in the same run). The
    /// other statistics keep the defaults. An option given on the command
    /// line overrides its entry, for every statistic. The report lists
    /// what was applied.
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
];

/// Which options the command line gave, and whether --recommended is on.
#[derive(Clone, Debug, Default)]
struct Given {
    recommended: bool,
    ids: Vec<String>,
}

impl Given {
    fn new(m: &ArgMatches) -> Given {
        let ids: Vec<String> = m
            .ids()
            .map(|id| id.as_str().to_string())
            .filter(|id| m.value_source(id) == Some(ValueSource::CommandLine))
            .collect();
        Given {
            recommended: ids.iter().any(|id| id == "recommended"),
            ids,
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
    /// Max extension of iHS, XP-EHH, Rsb and iHH12 curves; 0 = unlimited
    ///
    /// Each curve is cut this far from its core; the locus
    /// is still reported. 0 removes the limit, and then houki runs on one
    /// thread.
    #[arg(long, value_name = "BP", default_value_t = DEFAULT_MAX_EXTEND_BP)]
    max_extend: u64,
    /// Count longer steps as this long; 0 = off
    ///
    /// A gap of g bp between neighbouring sites counts as this many bp when
    /// g is larger; for nSL, a step over it counts
    /// gap_scale / g of a site.
    #[arg(long, value_name = "BP", default_value_t = DEFAULT_GAP_SCALE_BP)]
    gap_scale: f64,
    /// Max nSL and XP-nSL extension, in sites; 0 = unlimited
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
    /// Skip a locus whose curve crosses a larger gap; 0 = off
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
                Setting::DensityNorm => {}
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
    /// Do not normalise; write only the unstandardised <PREFIX>.<statistic>.out
    ///
    /// By default the run also writes <output>.<BINS>bins.norm for iHS and
    /// nSL: the plain columns,
    /// norm_ihs or norm_nsl (the score standardised within its
    /// allele-frequency bin, over every chromosome of the run) and crit (1 if
    /// extreme, see --crit-val). Loci in bins of fewer than 20
    /// are left out. XP-EHH, XP-nSL and Rsb: <output>.norm, the
    /// score standardised over every locus at once (no frequency bins), and
    /// crit 1 above the top cutoff, -1 below the bottom one; iHH12 the same,
    /// crit 1 above the top cutoff only. To normalise separate runs jointly (one per chromosome,
    /// say), run them with --no-norm and then houki norm on their outputs.
    #[arg(long)]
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
    #[arg(long, value_name = "N", default_value_t = 100)]
    bins: usize,
    /// Bins this wide instead of --bins (rehh: 0.025)
    ///
    /// The last bin reaches 1 or past it; the bin count, which names the
    /// .norm file, is 1/W rounded up.
    #[arg(long, value_name = "W", conflicts_with = "bins")]
    bin_width: Option<f64>,
    /// Bins of equal width or holding equal numbers of loci
    ///
    /// count: the --bins edges are quantiles of the loci's frequencies, so
    /// that each bin holds about as many loci. Loci of one frequency stay
    /// in one bin, so there can be fewer bins. iHS and nSL only.
    #[arg(long, value_enum, value_name = "MODE", default_value_t = BinModeArg::Width, conflicts_with = "bin_width")]
    bin_mode: BinModeArg,
    /// Mark |norm_ihs| (|norm_nsl|) >= this in the crit column
    #[arg(long, value_name = "X", default_value_t = 2.0)]
    crit_val: f64,
    /// Mark the most extreme fraction P instead (two tails; 0 < P < 1)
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
    #[arg(long, value_name = "BP", default_value_t = DensitySpec::DEFAULT_HALF_WINDOW, requires = "density_norm")]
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
    /// bonferroni: min(1, m p); bh: Benjamini and Hochberg (1995), as R's
    /// p.adjust; m the loci in the .norm (in houki norm, in all files). A
    /// column after logp.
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
            Some(w) if w > 0.0 && w <= 1.0 => BinSpec::Width(w),
            Some(w) => return Err(format!("--bin-width {w} is not in (0, 1]")),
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
    #[arg(long, value_name = "N", default_value_t = 10)]
    qbins: usize,
    /// In windows, a locus is extreme at |norm_ihs| >= X [default: the crit cutoffs]
    ///
    /// Positive at norm_ihs >= X, negative at <= -X. Without it, the cutoffs
    /// of --crit-val or --crit-percent.
    #[arg(long, value_name = "X")]
    win_crit: Option<f64>,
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
/// runs split over machines: houki --ihs --no-norm --chrom 1 ..., one per
/// chromosome, then houki norm --ihs --files on all of them. Reads houki's
/// and selscan's outputs, plain or detail layout, plain or gzip.
#[derive(clap::Args)]
#[command(group(ArgGroup::new("statistic").required(true).args(["ihs", "nsl", "xpehh", "xpnsl", "rsb", "ihh12"])))]
struct NormCommand {
    /// The files are iHS outputs
    #[arg(long)]
    ihs: bool,
    /// The files are nSL outputs
    #[arg(long)]
    nsl: bool,
    /// The files are XP-EHH outputs: one bin of every locus
    #[arg(long, conflicts_with_all = ["bins", "bin_width"])]
    xpehh: bool,
    /// The files are XP-nSL outputs: one bin of every locus
    #[arg(long, conflicts_with_all = ["bins", "bin_width"])]
    xpnsl: bool,
    /// The files are Rsb outputs: one bin of every locus
    #[arg(long, conflicts_with_all = ["bins", "bin_width"])]
    rsb: bool,
    /// The files are iHH12 outputs: one bin of every locus, crit for the top
    /// tail only
    #[arg(long, conflicts_with_all = ["bins", "bin_width"])]
    ihh12: bool,
    /// Outputs of the one statistic to normalise together
    #[arg(long, value_name = "FILE", num_args = 1.., required = true)]
    files: Vec<String>,
    #[command(flatten)]
    norm: NormOptions,
    #[command(flatten)]
    windows: WindowOptions,
    /// Window columns: detail (more statistics added) or plain
    #[arg(long, value_enum, default_value_t = Layout::Detail)]
    layout: Layout,
    /// Log file [default: <first file>.<BINS>bins.norm.log]
    #[arg(long, value_name = "FILE")]
    log: Option<String>,
    /// Files written at once [default: the physical cores]
    #[arg(long, value_name = "N")]
    threads: Option<usize>,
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
            eprintln!("error: choose at least one statistic\n");
            eprint!("{}", Args::command().render_help());
            std::process::exit(2);
        }
    };
    eprintln!("error: {msg}");
    std::process::exit(code);
}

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
                    "{} is selected more than once (--chrom, --region); \
                     give at most one region per chromosome",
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
}

impl Args {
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
    /// for the report's hints.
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
            nsl_sites: advised(Key::Nsl).iter().find_map(|s| match s {
                Setting::MaxExtendNsl(x) => Some(*x as usize),
                _ => None,
            }),
            ihh12_density: !self.norm.no_norm
                && advised(Key::Ihh12).contains(&Setting::DensityNorm),
        }
    }

    /// What --recommended changed, for the report: "iHS --cutoff 0.1, ...".
    fn recommended(&self) -> String {
        let applied: Vec<String> = self
            .keys()
            .into_iter()
            .flat_map(|k| {
                self.given
                    .applied(k)
                    .into_iter()
                    .filter(|s| *s != Setting::DensityNorm || !self.norm.no_norm)
                    .map(move |s| format!("{} {}", k.label(), s.flag()))
            })
            .collect();
        if applied.is_empty() {
            "nothing for these statistics and options".into()
        } else {
            applied.join(", ")
        }
    }

    /// One parameter over the statistics in `keys` that this run has:
    /// one value when they agree, else each with its statistic. None when
    /// the run has none of them.
    fn per_key(&self, keys: &[Key], f: impl Fn(&EhhOptions) -> String) -> Option<String> {
        let vals: Vec<(Key, String)> = self
            .keys()
            .into_iter()
            .filter(|k| keys.contains(k))
            .map(|k| (k, f(&self.ehh(k))))
            .collect();
        let first = vals.first()?.1.clone();
        if vals.iter().all(|(_, v)| *v == first) {
            Some(first)
        } else {
            let each: Vec<String> = vals
                .iter()
                .map(|(k, v)| format!("{v} ({})", k.label()))
                .collect();
            Some(each.join(", "))
        }
    }

    /// The run's spec: its reads, statistics and outputs; an error is a
    /// usage error.
    fn scan_spec(&self, threads: usize) -> Result<ScanSpec, StartError> {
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
            return Err("--density-norm standardises iHH12: it needs --ihh12".into());
        }
        let output = |file: String, single: bool, density: Option<DensitySpec>| {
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
                    windows,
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
        if stats.ihs || stats.nsl || stats.ihh12 || stats.h12 {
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
            for (on, stat) in [
                (stats.ihs, ihs),
                (stats.nsl, nsl),
                (stats.ihh12, Stat::Ihh12(self.ehh(Key::Ihh12).ihh12())),
            ] {
                if on {
                    // iHH12 in one genome-wide bin, as selscan norm --ihh12.
                    let single = matches!(stat, Stat::Ihh12(_));
                    list.push(StatSpec {
                        stat,
                        output: output(files.next().unwrap(), single, density.filter(|_| single)),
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
            let populations = pop.clone().map(|pop| Populations {
                pop,
                ref_pop: Vec::new(),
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
            });
        }
        // XP-EHH, XP-nSL and Rsb: both populations, their polymorphic sites.
        if stats.xpehh || stats.xpnsl || stats.rsb {
            let (Some(pop), Some(path)) = (pop, input.ref_pop.as_deref()) else {
                unreachable!("clap requires --pop and --ref-pop with --xpehh, --xpnsl, --rsb");
            };
            let populations = Populations {
                pop,
                ref_pop: Input::names("--ref-pop", path)?,
            };
            let mut list = Vec::new();
            let unphased = |x: XpParams| XpParams {
                unphased: input.unphased,
                ..x
            };
            for (on, stat) in [
                (
                    stats.xpehh,
                    Stat::XpEhh(unphased(self.ehh(Key::XpEhh).xpehh())),
                ),
                (
                    stats.xpnsl,
                    Stat::XpNsl(unphased(self.ehh(Key::XpNsl).xpnsl())),
                ),
            ] {
                if on {
                    list.push(StatSpec {
                        stat,
                        output: output(files.next().unwrap(), true, None),
                    });
                }
            }
            if stats.rsb {
                list.push(StatSpec {
                    stat: Stat::Rsb(RsbParams {
                        unphased: input.unphased,
                        ..self.ehh(Key::Rsb).rsb()
                    }),
                    output: output(files.next().unwrap(), true, None),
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
            });
        }
        Ok(ScanSpec {
            vcf: input.vcf.clone().expect("clap requires the VCF"),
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

    /// The parameters as used, defaults included, for the log.
    fn parameters(&self, spec: &ScanSpec, threads_note: &str) -> String {
        let (input, ehh, stats) = (&self.input, &self.ehh, &self.statistics);
        let mut lines: Vec<(&str, String)> = Vec::new();
        let vcf = if spec.vcf == "-" {
            "- (standard input)".to_string()
        } else {
            spec.vcf.clone()
        };
        lines.push(("vcf", vcf));
        for st in spec.stats() {
            let out = &st.output;
            let gz = if out.encoding == Encoding::Bgzf {
                ", BGZF"
            } else {
                ""
            };
            lines.push((
                st.stat.name(),
                format!("{} ({:?} layout{gz})", out.file, out.layout),
            ));
        }
        let regions = if spec.regions().is_empty() {
            "all".to_string()
        } else {
            let r: Vec<String> = spec.regions().iter().map(|r| r.to_string()).collect();
            r.join(" ")
        };
        lines.push(("regions", regions));
        lines.push((
            "samples",
            match (&input.pop, &input.ref_pop) {
                (None, _) => "all".to_string(),
                (Some(p), None) => format!("--pop {p}"),
                (Some(p), Some(r)) => format!("--pop {p}, --ref-pop {r}"),
            },
        ));
        lines.push((
            "distance",
            match &input.map {
                Some(m) => format!(
                    "genetic, from {m} (iHH in its units); max-extend and gap scale physical"
                ),
                None => "physical, Mb".to_string(),
            },
        ));
        if let Some(f) = input.map_floor {
            lines.push((
                "map floor",
                format!(
                    "every map interval at least {f} of its chromosome's mean rate, \
                     the rest scaled to keep its cM"
                ),
            ));
        }
        if stats.ihs || stats.nsl || stats.ihh12 || stats.h12 {
            lines.push(("maf", format!("{}", input.maf.unwrap_or(DEFAULT_MAF))));
            if input.keep_low_freq {
                lines.push(("keep-low-freq", "true".to_string()));
            }
        }
        if stats.h12 {
            lines.push((
                "h12 windows",
                format!("{} sites, every {}", stats.h12_window, stats.h12_step),
            ));
        }
        if stats.xpehh || stats.xpnsl || stats.rsb {
            lines.push((
                "xp sites",
                "polymorphic in both populations (no MAF)".into(),
            ));
        }
        let derived = if input.ancestral {
            "the allele that is not INFO/AA (--ancestral)"
        } else {
            "ALT (1)"
        };
        lines.push(("derived", derived.into()));
        lines.push(("strict", input.strict.to_string()));
        lines.push(("threads", format!("{}{threads_note}", spec.threads)));
        if self.given.recommended {
            lines.push(("recommended", self.recommended()));
        }
        let off = |zero: bool, what: &str| {
            if zero {
                format!(" ({what})")
            } else {
                String::new()
            }
        };
        use Key::*;
        let all = [Ihs, Nsl, UnphasedIhs, UnphasedNsl, Ihh12, XpEhh, XpNsl, Rsb];
        let cutoff = [Ihs, UnphasedIhs, Ihh12, XpEhh, Rsb];
        lines.push((
            "cutoff",
            self.per_key(&cutoff, |e| e.cutoff.to_string())
                .unwrap_or_else(|| ehh.cutoff.to_string()),
        ));
        if let Some(v) = self.per_key(&cutoff, |e| {
            format!("{} bp{}", e.max_extend, off(e.max_extend == 0, "unlimited"))
        }) {
            lines.push(("max-extend", v));
        }
        lines.push((
            "gap-scale",
            self.per_key(&all, |e| {
                format!("{} bp{}", e.gap_scale, off(e.gap_scale <= 0.0, "off"))
            })
            .unwrap_or_else(|| format!("{} bp{}", ehh.gap_scale, off(ehh.gap_scale <= 0.0, "off"))),
        ));
        if let Some(v) = self.per_key(&[Nsl, UnphasedNsl, XpNsl], |e| {
            format!(
                "{} sites{}",
                e.max_extend_nsl,
                off(e.max_extend_nsl == 0, "unlimited")
            )
        }) {
            lines.push(("max-extend-nsl", v));
        }
        if input.unphased {
            lines.push(("genotypes", "unphased (--unphased)".into()));
        }
        // Every statistic but H12 (which has no key) drops a locus past a long gap.
        if let Some(v) = self.per_key(&all, |e| {
            format!("{} bp{}", e.max_gap, off(e.max_gap == 0, "off"))
        }) {
            lines.push(("max-gap", v));
        }
        if ehh.trunc_ok {
            lines.push((
                "trunc-ok",
                "curves that reach a chromosome's end reported".into(),
            ));
        }
        if ehh.alt {
            lines.push((
                "homozygosity",
                "squared haplotype frequencies (--alt)".into(),
            ));
        }
        if ehh.wagh {
            lines.push((
                "xp pairs",
                "within each population's core alleles (--wagh)".into(),
            ));
        }
        let xp = [stats.xpehh, stats.xpnsl, stats.rsb]
            .into_iter()
            .filter(|&b| b)
            .count();
        if (stats.ihs && stats.nsl) || xp > 1 {
            let passes = if stats.separate_passes {
                "one per statistic (--separate-passes)"
            } else {
                "iHS with nSL, XP-EHH and XP-nSL with Rsb"
            };
            lines.push(("passes", passes.into()));
        }
        let width = lines.iter().map(|(k, _)| k.len()).max().unwrap_or(0);
        let mut s = String::from("parameters:\n");
        for (k, v) in lines {
            s += &format!("  {k:<width$}  {v}\n");
        }
        s
    }
}

/// A command line, checked and turned into what its run needs: everything
/// `main` does before it writes a file. The fuzz target `cli`
/// (`fuzz/fuzz_targets/cli.rs`) runs it on arbitrary command lines.
enum Start {
    Norm(Box<NormFilesSpec>),
    Scan(Box<ScanStart>),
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
        return norm_spec(cmd, threads)
            .map(|s| Start::Norm(Box::new(s)))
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
            s.args.parameters(&s.spec, "");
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
    let matches = Args::command().get_matches();
    // The physical cores (src/cores.rs): hyperthreads add little to the scan.
    let found = Cores::detect();
    let s = match start(&matches, &found) {
        Ok(Start::Norm(spec)) => std::process::exit(norm_files(*spec)),
        Ok(Start::Scan(s)) => s,
        Err(e) => start_error(e),
    };
    let (args, spec, threads, given, unbounded) = (s.args, s.spec, s.threads, s.given, s.unbounded);

    let mut log = RunLog::open(log_path(&args.output.out)).unwrap_or_else(|e| {
        eprintln!(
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
    let names: Vec<String> = spec.stats().map(|s| s.stat.display()).collect();
    head.row("statistics", "", names.join(", "));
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
    log.detail(args.parameters(&spec, &note));
    if let Err(e) = run::scan(&spec, &mut log) {
        log.error(e);
        std::process::exit(1);
    }
}

/// houki norm's command line, checked: the spec of its run.
fn norm_spec(cmd: NormCommand, threads: usize) -> Result<NormFilesSpec, String> {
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
    let density = cmd.norm.density();
    if density.is_some() && !cmd.ihh12 {
        return Err("--density-norm standardises iHH12: it needs --ihh12".to_string());
    }
    let windows = cmd.windows.parse()?;
    let norm_file = if density.is_some() {
        density_norm_path(&cmd.files[0])
    } else if bins == BinSpec::Single {
        xp_norm_path(&cmd.files[0])
    } else {
        norm_path(&cmd.files[0], bins.step_and_count().1)
    };
    let log_file = cmd
        .log
        .clone()
        .unwrap_or_else(|| format!("{}.log", norm_file.trim_end_matches(".gz")));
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

/// houki norm: normalise outputs jointly. Returns the exit status.
fn norm_files(spec: NormFilesSpec) -> i32 {
    let (bins, crit, threads) = (spec.bins, spec.crit, spec.threads);
    let log_file = spec.log_file.clone();
    let nbins = bins.step_and_count().1;
    let mut log = match RunLog::open(Some(log_file.clone())) {
        Ok(log) => log,
        Err(e) => {
            eprintln!("error: cannot create the log {log_file}: {e}");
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
    log.block(&head);
    log.detail(format!(
        "\ncommand: {}\nstarted: {}\nparameters:\n  files       {}\n  \
         bins        {nbins}{}\n  crit        {}\n  threads     {threads}\n",
        command_line(),
        utc_now(),
        spec.files.join(" "),
        match bins {
            BinSpec::Width(w) => format!(" (width {w})"),
            BinSpec::Count(_) => String::new(),
            BinSpec::Quantile(_) => " (equal-count)".to_string(),
            BinSpec::Single => " (XP-EHH: one genome-wide bin)".to_string(),
        },
        crit,
    ));
    match run::norm_files(&spec, &mut log) {
        Ok(()) => 0,
        Err(e) => {
            log.error(e);
            1
        }
    }
}
