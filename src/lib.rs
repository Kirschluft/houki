//! houki -- PBWT-accelerated haplotype statistics: iHS, nSL, XP-EHH, XP-nSL,
//! Rsb, iHH12 and H12.
//!
//! One PBWT pass per direction serves every active core at once. At site k the
//! column (a_k, d_k) encodes the haplotype families for EVERY core c <= k: the
//! families are the maximal runs of d_k <= c. Each core keeps its pair sums
//! and loses only what the splits at a site take (`Incremental`), and its iHH
//! is integrated only where its EHH changes. See docs/algorithm.md.
//!
//! Distances are in Mb, matching selscan's --pmap (geneticPos = physicalPos/Mb),
//! or in cM along a genetic map (--map). iHS is log10(iHH1/iHH0), also
//! matching selscan v3. nSL counts each step as one site (selscan --nsl;
//! `integrate::nsl`). Duplicate positions are dropped before the MAF filter,
//! as selscan does, and each chromosome of a multi-chromosome VCF is scanned
//! on its own.
//!
//! Allele-frequency normalisation, as selscan norm --ihs, is in `post::norm`.
//!
//! Not implemented: see docs/compatibility.md, "Not implemented".

pub mod cores;
pub mod counters;
mod engine;
mod families;
mod fixed6;
pub mod garud;
mod incremental;
#[doc(hidden)]
pub mod inflate;
mod input;
pub mod integrate;
mod output;
mod panel;
#[cfg(target_arch = "x86_64")]
mod pass;
mod pbwt;
pub mod post;
pub mod run;
pub mod runlog;
mod scan;
mod schedule;
pub mod settings;
mod team;
#[cfg(test)]
mod testutil;
pub mod textio;
pub mod trace;

pub use engine::{FamilyWalk, PairEngine};
pub use incremental::{Incremental, IncrementalGeno, IncrementalPops, IncrementalTop, PairsTop};
pub use input::{
    ChromCounts, FilterReport, FloorCounts, FloorReport, GeneticMap, IndexUse, Issue, MapReport,
    Placement, Populations, Region, Sites, Vcf, VcfFilter, parse_vcf, parse_vcf_many,
    parse_vcf_parallel, read_vcf, read_vcf_many,
};
#[doc(hidden)]
pub use input::{Route, parse_bgzf};
pub use integrate::ihh12::{Ihh12, Ihh12Params};
pub use integrate::ihs::{Core, DEFAULT_GAP_SCALE_BP, DEFAULT_MAX_EXTEND_BP, Ihs, IhsNsl, Params};
pub use integrate::nsl::{DEFAULT_MAX_EXTEND_NSL, Nsl, NslParams};
pub use integrate::rsb::{DEFAULT_RSB_CUTOFF, Rsb, RsbParams, XpJointRsb, XpRsb};
pub use integrate::unphased::{Unphased, UnphasedParams};
pub use integrate::xpehh::{DEFAULT_MAX_GAP_BP, SiteSteps, XpEhh, XpJoint, XpParams};
pub use integrate::{Gaps, Integrator, LazyIntegrator, Reach, UNLIMITED};
pub use output::{
    BGZF_EOF, Cells, FloatFormat, IhsLayout, Ordered, Output, PIECE, Unwritten, bgzf,
    density_norm_path, format_norm_rows, format_rows, is_gzip_name, norm_header, norm_path,
    output_named, output_paths, write_ordered, write_ordered_within, xp_norm_path,
};
pub use panel::{MB, Panel};
pub use scan::{Direction, Ihh, Loci, Locus, Outputs, Part, Statistic, scan_direction};
pub use schedule::{
    Machine, Plan, Schedule, extend_bounds, plan_chunks, plan_panels, scan, scan_chunks,
    scan_panels,
};
