//! VCF text through the parser: the first byte picks the filter, the rest
//! is the file. One thread and three threads on small blocks must agree.
#![no_main]
use houki::{Populations, Region, Sites, VcfFilter, parse_vcf, parse_vcf_parallel};
use libfuzzer_sys::fuzz_target;
use std::io::Cursor;

fuzz_target!(|data: &[u8]| {
    let Some((&flags, text)) = data.split_first() else {
        return;
    };
    let mut filter = VcfFilter::maf(if flags & 1 != 0 { 0.05 } else { 0.0 });
    if flags & 2 != 0 {
        filter.sites = Sites::Polymorphic;
    }
    filter.strict = flags & 4 != 0;
    filter.unphased = flags & 8 != 0;
    filter.ancestral = flags & 16 != 0;
    if flags & 32 != 0 {
        filter.regions = vec![Region {
            chrom: "1".into(),
            start: 100,
            end: 5000,
        }];
        filter.flank_bp = Some(1000);
    }
    if flags & 64 != 0 {
        filter.populations = Some(Populations {
            pop: vec!["s0".into(), "s2".into()],
            ref_pop: if flags & 128 != 0 { vec!["s1".into()] } else { Vec::new() },
        });
    }
    let one = parse_vcf(Cursor::new(text), &filter);
    let many = parse_vcf_parallel(Cursor::new(text), &filter, 3, 64);
    match (one, many) {
        (Ok(a), Ok(b)) => {
            assert_eq!(a.panels.len(), b.panels.len());
            for (p, q) in a.panels.iter().zip(&b.panels) {
                assert_eq!((&p.chrom, &p.pos, &p.n1), (&q.chrom, &q.pos, &q.n1));
            }
        }
        (Err(_), Err(_)) => {}
        (a, b) => panic!(
            "one thread {:?}, three threads {:?}",
            a.map(|v| v.panels.len()),
            b.map(|v| v.panels.len())
        ),
    }
});
