//! `--region` strings. A region that parses is written and read back the
//! same, except for a contig name with a brace in it: the `{NAME}` form
//! that protects a colon has no way to quote a brace.
#![no_main]
use houki::Region;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &str| {
    if let Ok(r) = data.parse::<Region>() {
        if r.chrom.contains(['{', '}']) {
            return;
        }
        let again: Region = r.to_string().parse().expect("a region's display parses");
        assert_eq!((r.chrom, r.start, r.end), (again.chrom, again.start, again.end));
    }
});
