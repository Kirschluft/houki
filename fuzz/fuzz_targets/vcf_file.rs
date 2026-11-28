//! A file and the index beside it: gzip / BGZF decoding, the .tbi / .csi
//! parser and seeking. Input: two bytes of length (little-endian), that
//! many bytes of `x.vcf.gz`, the rest is `x.vcf.gz.tbi` (or `.csi` when the
//! first length byte is odd).
#![no_main]
use houki::{Region, VcfFilter, read_vcf};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if data.len() < 2 {
        return;
    }
    let n = (u16::from_le_bytes([data[0], data[1]]) as usize).min(data.len() - 2);
    let (vcf, index) = data[2..].split_at(n);
    let dir = format!("/dev/shm/houki-fuzz-{}", std::process::id());
    std::fs::create_dir_all(&dir).unwrap();
    let path = format!("{dir}/x.vcf.gz");
    let ext = if data[0] & 1 != 0 { "csi" } else { "tbi" };
    let other = if ext == "csi" { "tbi" } else { "csi" };
    std::fs::write(&path, vcf).unwrap();
    std::fs::write(format!("{path}.{ext}"), index).unwrap();
    let _ = std::fs::remove_file(format!("{path}.{other}"));
    let mut filter = VcfFilter::maf(0.0);
    let _ = read_vcf(&path, &filter, 2);
    filter.regions = vec![Region {
        chrom: "1".into(),
        start: 300,
        end: 900,
    }];
    filter.flank_bp = Some(100);
    let _ = read_vcf(&path, &filter, 2);
    filter.regions = vec![Region::chrom("2")];
    let _ = read_vcf(&path, &filter, 1);
});
