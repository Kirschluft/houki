//! `houki norm` over a score file: the first byte picks the statistic and
//! the options, the rest is the file.
#![no_main]
use houki::post::files::normalise_files;
use houki::post::norm::{BinSpec, Crit, DensitySpec};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Some((&flags, text)) = data.split_first() else {
        return;
    };
    let stat = ["ihs", "nsl", "xpehh", "ihh12"][(flags & 3) as usize];
    let bins = match (stat, flags & 4 != 0) {
        ("xpehh" | "ihh12", _) => BinSpec::Single,
        (_, false) => BinSpec::Count(5),
        (_, true) => BinSpec::Width(0.3),
    };
    let crit = if flags & 8 != 0 { Crit::Percent(0.1) } else { Crit::Value(2.0) };
    let density = (stat == "ihh12" && flags & 16 != 0).then_some(DensitySpec { half_window: 1000 });
    let dir = format!("/dev/shm/houki-fuzz-{}", std::process::id());
    std::fs::create_dir_all(&dir).unwrap();
    let path = format!("{dir}/x.{stat}.out");
    std::fs::write(&path, text).unwrap();
    let _ = normalise_files(&[path], stat, bins, crit, None, density, 1);
});
