//! `houki norm` over a score file: the first byte picks the options, the
//! second the statistic, the rest is the file.
#![no_main]
use houki::post::files::normalise_files;
use houki::post::norm::{BinSpec, Center, Crit, DensitySpec, Grouping, NormMethod, Scale};
use houki::post::pvalue::{Adjust, Tail};
use houki::post::windows::{Measure, WindowSpec};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Some((&[flags, which], text)) = data.split_first_chunk::<2>() else {
        return;
    };
    let stat = ["ihs", "nsl", "xpehh", "xpnsl", "rsb", "ihh12"][which as usize % 6];
    let bins = match (stat, flags & 4 != 0) {
        ("xpehh" | "xpnsl" | "rsb" | "ihh12", _) => BinSpec::Single,
        (_, false) => BinSpec::Count(5),
        (_, true) => BinSpec::Width(0.3),
    };
    let crit = if flags & 8 != 0 { Crit::Percent(0.1) } else { Crit::Value(2.0) };
    let density = (stat == "ihh12" && flags & 16 != 0).then_some(DensitySpec { half_window: 1000 });
    // Windows read the positions and their order.
    let windows = (flags & 32 != 0).then_some(WindowSpec {
        size: 1000,
        step: 500,
        offset: 0,
        min_snps: 1,
        qbins: 2,
        crit: None,
        rank: [Measure::Share, Measure::Mean, Measure::Top][text.len() % 3],
    });
    // Median and MAD hold the scores, and the p-value columns read them back.
    let method = if flags & 64 != 0 {
        NormMethod {
            center: Center::Median,
            scale: Scale::Mad,
            p_value: Some(Tail::Both),
            adjust: Some(Adjust::Bh),
        }
    } else {
        NormMethod::default()
    };
    let grouping = if flags & 128 != 0 { Grouping::Chrom } else { Grouping::Genome };
    let dir = format!("/dev/shm/houki-fuzz-{}", std::process::id());
    std::fs::create_dir_all(&dir).unwrap();
    let path = format!("{dir}/x.{stat}.out");
    std::fs::write(&path, text).unwrap();
    let _ = normalise_files(&[path], stat, bins, crit, windows, density, method, grouping, 1);
});
