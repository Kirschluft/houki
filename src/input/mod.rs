//! Reading VCF input into one panel per chromosome.

mod ancestral;
mod blocks;
mod filter;
mod index;
mod map;
mod pipeline;
mod region;
mod report;
mod vcf;

#[doc(hidden)]
pub use blocks::Route;
pub use map::{FloorCounts, FloorReport, GeneticMap, MapReport, Placement};
pub use region::Region;
pub use report::{ChromCounts, FilterReport, IndexUse, Issue};
#[doc(hidden)]
pub use vcf::parse_bgzf;
pub use vcf::{
    Populations, Sites, Vcf, VcfFilter, parse_vcf, parse_vcf_many, parse_vcf_parallel, read_vcf,
    read_vcf_many,
};
