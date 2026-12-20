//! What the input filters dropped, per chromosome, and why.

use super::vcf::Sites;
use crate::runlog::{Block, Report, thousands};
use crate::textio::Table;
use std::fmt;

/// Why a row's genotypes were rejected. A row is counted under its first bad
/// genotype field, or under `FieldCount` when the number of fields is wrong.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Issue {
    /// Fewer or more genotype fields than samples in the header.
    FieldCount,
    /// An allele is `.`.
    Missing,
    /// Separator `/`.
    Unphased,
    /// One allele where two are expected.
    Haploid,
    /// An allele other than 0 or 1 (a multiallelic site).
    OtherAllele,
    /// Anything else: more than two alleles, text that is not an allele.
    Malformed,
}

impl Issue {
    pub const ALL: [Issue; 6] = [
        Issue::FieldCount,
        Issue::Missing,
        Issue::Unphased,
        Issue::Haploid,
        Issue::OtherAllele,
        Issue::Malformed,
    ];

    pub fn describe(self) -> &'static str {
        match self {
            Issue::FieldCount => "wrong number of genotype fields",
            Issue::Missing => "missing allele",
            Issue::Unphased => "unphased genotype",
            Issue::Haploid => "haploid genotype",
            Issue::OtherAllele => "allele other than 0 or 1",
            Issue::Malformed => "malformed genotype",
        }
    }
}

/// Classify a genotype field that failed the fast `0|1` check. Only the GT
/// subfield (up to the first `:`) is read.
pub(super) fn classify(field: &[u8]) -> Issue {
    let gt = field.split(|&b| b == b':').next().unwrap_or_default();
    let alleles: Vec<&[u8]> = gt.split(|&b| b == b'|' || b == b'/').collect();
    if alleles.iter().any(|a| *a == b".") {
        return Issue::Missing;
    }
    if alleles.len() > 2
        || alleles
            .iter()
            .any(|a| a.is_empty() || !a.iter().all(u8::is_ascii_digit))
    {
        return Issue::Malformed;
    }
    if alleles.len() == 1 {
        return Issue::Haploid;
    }
    if alleles.iter().any(|a| *a != b"0" && *a != b"1") {
        return Issue::OtherAllele;
    }
    // Two alleles, each 0 or 1: the separator was not `|`.
    Issue::Unphased
}

/// Row counts for one selected chromosome. Each row is counted once, under
/// the first filter that drops it, in this order: duplicate position, bad
/// genotypes, no usable ancestral allele (with `--ancestral`), minor allele
/// frequency, outside the region and its flank; the rest are kept. Rows of
/// chromosomes not selected are not counted.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ChromCounts {
    pub chrom: String,
    pub rows: u64,
    pub duplicate: u64,
    /// Indexed like `Issue::ALL`.
    pub bad: [u64; Issue::ALL.len()],
    /// With `--ancestral`: INFO/AA missing or unknown.
    pub aa_missing: u64,
    /// With `--ancestral`: INFO/AA neither REF nor ALT.
    pub aa_mismatch: u64,
    pub below_maf: u64,
    /// Beyond the region's flank (with `--region` only).
    pub outside_region: u64,
    /// In the panel: the region's sites, and with `--region` its flank.
    pub kept: u64,
    /// Not a filter: rows past the genotype and AA filters whose alleles
    /// were swapped because AA is ALT (kept or below MAF).
    pub flipped: u64,
}

impl ChromCounts {
    pub fn bad(&self, issue: Issue) -> u64 {
        self.bad[issue as usize]
    }

    pub fn bad_total(&self) -> u64 {
        self.bad.iter().sum()
    }
}

/// What the input filters did, per chromosome in file order.
#[derive(Clone, Debug, Default)]
pub struct FilterReport {
    pub sites: Sites,
    pub chroms: Vec<ChromCounts>,
    /// For each issue seen, where it was first seen: `chrom:pos, detail`.
    pub first: Vec<(Issue, String)>,
    /// Only some chromosomes, or stretches of them, were selected.
    pub regions: bool,
    /// Sites were polarised by INFO/AA.
    pub ancestral: bool,
    /// The header declares INFO/AA.
    pub aa_declared: bool,
    /// Where reading stopped, past everything selected; None if the whole
    /// input was read.
    pub stopped_at: Option<String>,
    /// Selected chromosomes that are not in the input.
    pub missing: Vec<String>,
    /// Every chromosome read, in file order, selected or not.
    pub in_file: Vec<String>,
    /// Whether an index was used to reach the regions.
    pub index: IndexUse,
    /// Read from an index's offset, the rows did not include a kept site
    /// before the region's flank: the caller reads again from further back.
    pub(crate) short_seek: bool,
}

/// How the regions were reached in the file.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum IndexUse {
    /// No index applies: no region, standard input, input that is not
    /// bgzip-compressed, or `--no-index`.
    #[default]
    None,
    /// Read from the offsets of this index file.
    Used(String),
    /// bgzip input and a region, but no index beside the file.
    Missing(String),
    /// The index file is older than the VCF, and was not used.
    Stale(String),
    /// The index file could not be read, and why.
    Unreadable(String, String),
}

impl FilterReport {
    /// Counts summed over every chromosome; `chrom` is empty.
    pub fn total(&self) -> ChromCounts {
        let mut t = ChromCounts::default();
        for c in &self.chroms {
            t.rows += c.rows;
            t.duplicate += c.duplicate;
            for (a, b) in t.bad.iter_mut().zip(c.bad) {
                *a += b;
            }
            t.aa_missing += c.aa_missing;
            t.aa_mismatch += c.aa_mismatch;
            t.below_maf += c.below_maf;
            t.outside_region += c.outside_region;
            t.kept += c.kept;
            t.flipped += c.flipped;
        }
        t
    }
}

impl FilterReport {
    /// Per-chromosome counts, tab-separated with a header and a total row,
    /// for the run log.
    pub fn table(&self) -> Table {
        // The bad-genotype columns in Issue::ALL's order.
        let mut t = Table::new(&[
            "chrom",
            "rows",
            "duplicate",
            "field_count",
            "missing",
            "unphased",
            "haploid",
            "other_allele",
            "malformed",
            "aa_missing",
            "aa_mismatch",
            "below_maf",
            "outside_region",
            "kept",
            "flipped",
        ]);
        let total = ChromCounts {
            chrom: "total".into(),
            ..self.total()
        };
        for c in self.chroms.iter().chain([&total]) {
            let counts = [c.rows, c.duplicate]
                .into_iter()
                .chain(c.bad)
                .chain([c.aa_missing, c.aa_mismatch, c.below_maf])
                .chain([c.outside_region, c.kept, c.flipped]);
            t.row(
                [c.chrom.clone()]
                    .into_iter()
                    .chain(counts.map(|n| n.to_string())),
            );
        }
        t
    }
}

impl FilterReport {
    /// The Input section's rows: rows read, each filter's drops (bad
    /// genotypes by kind, with the first of each), the loci kept with
    /// `kept_note`, and how the file was read.
    pub fn rows(&self, b: &mut Block, kept_note: String, in_region: Option<String>) {
        let t = self.total();
        let n = |x: u64| thousands(x);
        b.row(
            "rows read",
            n(t.rows),
            if self.regions {
                "on the selected chromosomes"
            } else {
                ""
            },
        );
        b.row("  duplicate position", n(t.duplicate), "dropped");
        b.row(
            "  bad genotype",
            n(t.bad_total()),
            if t.bad_total() > 0 {
                "dropped (--strict stops at the first instead)"
            } else {
                "dropped"
            },
        );
        for (issue, at) in &self.first {
            b.row(
                format!("    {}", issue.describe()),
                n(t.bad(*issue)),
                format!("first at {at}"),
            );
        }
        if self.ancestral {
            b.row(
                "  no usable INFO/AA",
                n(t.aa_missing + t.aa_mismatch),
                format!(
                    "dropped ({} missing or unknown, {} neither REF nor ALT)",
                    n(t.aa_missing),
                    n(t.aa_mismatch)
                ),
            );
        }
        let rule = match self.sites {
            Sites::Maf(maf) => format!("  MAF below {maf}"),
            Sites::Polymorphic => "  monomorphic".to_string(),
        };
        b.row(rule, n(t.below_maf), "dropped");
        if self.regions {
            b.row(
                "  outside region",
                n(t.outside_region),
                "dropped (beyond the region and its flank)",
            );
        }
        b.row("loci kept", n(t.kept), kept_note);
        if let Some(scored) = in_region {
            b.row("  in the region", scored, "scored (the rest is flank)");
        }
        if self.ancestral {
            b.row(
                "polarised",
                n(t.flipped),
                "flipped by INFO/AA (AA is ALT), so 1 is the derived allele",
            );
        }
        if let IndexUse::Used(index) = &self.index {
            b.row(
                "index",
                "",
                format!(
                    "{index}, used to start reading at each region. The id column counts \
                     from the first locus read \
                     (--no-index numbers it over the whole chromosome)"
                ),
            );
        }
        if let Some(at) = &self.stopped_at {
            b.row("stopped at", "", format!("{at}, past everything selected"));
        }
    }
}

/// The rows of `rows`, for tests.
impl fmt::Display for FilterReport {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let mut b = Block::new();
        self.rows(&mut b, String::new(), None);
        for line in b.lines() {
            writeln!(f, "{line}")?;
        }
        Ok(())
    }
}

impl Report for FilterReport {
    /// INFO/AA declared but not used; a region read without an index.
    fn hints(&self) -> Vec<String> {
        let mut h = Vec::new();
        if self.aa_declared && !self.ancestral {
            h.push(
                "the VCF has ancestral alleles (INFO/AA) but they are not used, so \
                 ALT is taken as derived.\n\
                 --ancestral polarises each site by AA."
                    .to_string(),
            );
        }
        if let IndexUse::Missing(vcf) = &self.index {
            h.push(format!(
                "no index beside the VCF, so it was read from its start.\n\
                 With one (bcftools index -t {vcf}), --region and --chrom start at \
                 the region."
            ));
        }
        h
    }

    fn warnings(&self) -> Vec<String> {
        let mut w = Vec::new();
        let t = self.total();
        let usable = t.rows - t.duplicate - t.bad_total();
        let no_aa = t.aa_missing + t.aa_mismatch;
        if self.ancestral && 2 * no_aa > usable {
            w.push(format!(
                "--ancestral skipped {no_aa} of {usable} sites for lack of a usable \
                 INFO/AA.{}",
                if self.aa_declared {
                    ""
                } else {
                    "\nThe header does not declare INFO/AA."
                }
            ));
        }
        match &self.index {
            IndexUse::Stale(index) => w.push(format!(
                "the index {index} is older than the VCF and was not used.\n\
                 Make it again (bcftools index -f) or pass --no-index."
            )),
            IndexUse::Unreadable(index, why) => {
                w.push(format!("the index {index} was not used: {why}"))
            }
            _ => {}
        }
        if !self.missing.is_empty() {
            // Most often chr1 against 1: show what the file calls them.
            let names = &self.in_file;
            let shown: Vec<&str> = names.iter().take(10).map(|s| s.as_str()).collect();
            w.push(format!(
                "not in the VCF: {}.\nIt has {} chromosome{}, named {}.",
                self.missing.join(", "),
                names.len(),
                if names.len() == 1 { "" } else { "s" },
                shown.join(", ") + if names.len() > 10 { ", ..." } else { "" },
            ));
            if self.missing.iter().any(|m| m.contains(':')) {
                w.push(
                    "a name with ':' is read as a chromosome name unless a range \
                     follows, as in CHR:START-END, CHR:START- or CHR:POS."
                        .into(),
                );
            }
        }
        w
    }

    fn detail(&self) -> Option<(String, Table)> {
        Some(("filters, per chromosome".into(), self.table()))
    }
}
