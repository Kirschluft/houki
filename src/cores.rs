//! How many threads a run uses by default: the physical cores it may run on.
//!
//! Hyperthreads add nothing to the scan (it retires ~4.3
//! instructions per cycle from cache, so a sibling finds no idle slots:
//! genome 1.29 s on 44 threads, 1.31 s on 88). Half the logical CPUs, the earlier default, equals the
//! physical cores only where every core has two threads; on a machine without
//! hyperthreading it left half the cores idle.
//!
//! On Linux the physical cores are the distinct hyperthread sets
//! (`topology/core_cpus_list`) among the CPUs this process may use
//! (`Cpus_allowed_list`, so `taskset` counts), capped by
//! `available_parallelism` (cgroup quotas). Elsewhere, or if that cannot be
//! read: half the logical CPUs.

use std::collections::BTreeSet;

/// What the machine offers this process.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Cores {
    /// `available_parallelism`: CPUs usable at once, honouring affinity and
    /// cgroup quotas.
    pub logical: usize,
    /// Physical cores among the CPUs this process may use; None where the
    /// topology cannot be read.
    pub physical: Option<usize>,
}

impl Cores {
    pub fn detect() -> Cores {
        let logical = std::thread::available_parallelism().map_or(1, |n| n.get());
        Cores {
            logical,
            physical: physical_cores(),
        }
    }

    /// The default thread count: the physical cores, at most the logical
    /// CPUs available; half of those where the topology is unknown.
    pub fn default_threads(&self) -> usize {
        match self.physical {
            Some(p) => p.min(self.logical),
            None => self.logical / 2,
        }
        .max(1)
    }

    /// For the log: "88 logical, 44 physical".
    pub fn describe(&self) -> String {
        match self.physical {
            Some(p) => format!("{} logical, {p} physical", self.logical),
            None => format!("{} logical, physical unknown", self.logical),
        }
    }

    /// For the parameters: how the default was chosen.
    pub fn default_reason(&self) -> &'static str {
        if self.physical.is_some() {
            "the physical cores"
        } else {
            "half the logical CPUs"
        }
    }
}

/// `threads`, but at most one for each physical core (where they can be
/// counted): reading a VCF takes longer on both hyperthreads of every core
/// than on one (1M haplotypes, 44 cores: 0.21 s on 88 threads, 0.19 s on 44).
pub fn load_threads(threads: usize) -> usize {
    // Counting them reads a file per CPU: not for a count that is surely
    // below.
    let logical = std::thread::available_parallelism().map_or(1, |n| n.get());
    if threads <= logical / 2 {
        return threads;
    }
    physical_cores().map_or(threads, |cores| threads.min(cores.max(1)))
}

/// Bytes of the largest cache level CPU 0 reports (Linux sysfs: the last
/// `cache/index*` of the highest level, e.g. `99840K`); None if unreadable.
/// The scan's planner sizes its tasks' working sets against it.
///
/// `HOUKI_TEST_CACHE` (as sysfs writes a size: `99840K`, `36M` or plain bytes)
/// replaces it, for tests and benchmarks only; a normal run never sets it. It
/// changes what the plan believes, not the hardware.
pub fn last_level_cache() -> Option<usize> {
    static ENV: std::sync::OnceLock<Option<usize>> = std::sync::OnceLock::new();
    let set = *ENV.get_or_init(|| {
        let value = std::env::var("HOUKI_TEST_CACHE").ok();
        value.map(|s| test_cache_size(&s))
    });
    set.or_else(sysfs_cache)
}

/// The value of `HOUKI_TEST_CACHE`.
fn test_cache_size(s: &str) -> usize {
    parse_cache_size(s.trim()).unwrap_or_else(|| panic!("HOUKI_TEST_CACHE: 99840K, 36M or bytes"))
}

/// `last_level_cache` as sysfs has it.
fn sysfs_cache() -> Option<usize> {
    let mut best: Option<(u32, usize)> = None;
    for i in 0..8 {
        let dir = format!("/sys/devices/system/cpu/cpu0/cache/index{i}");
        let Ok(level) = std::fs::read_to_string(format!("{dir}/level")) else {
            break;
        };
        let level: u32 = level.trim().parse().ok()?;
        let size = parse_cache_size(std::fs::read_to_string(format!("{dir}/size")).ok()?.trim())?;
        if best.is_none_or(|(l, _)| level >= l) {
            best = Some((level, size));
        }
    }
    best.map(|(_, size)| size)
}

/// A sysfs cache size: `99840K`, `36M` or plain bytes.
fn parse_cache_size(s: &str) -> Option<usize> {
    let (num, unit) = match s.char_indices().find(|(_, c)| !c.is_ascii_digit()) {
        Some((i, _)) => s.split_at(i),
        None => (s, ""),
    };
    let n: usize = num.parse().ok()?;
    match unit {
        "" => Some(n),
        "K" => n.checked_mul(1 << 10),
        "M" => n.checked_mul(1 << 20),
        "G" => n.checked_mul(1 << 30),
        _ => None,
    }
}

/// Physical cores among the CPUs this process may run on (Linux).
fn physical_cores() -> Option<usize> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    let allowed = status
        .lines()
        .find_map(|l| l.strip_prefix("Cpus_allowed_list:"))?;
    let cpus = parse_cpu_list(allowed.trim())?;
    let mut cores = BTreeSet::new();
    for cpu in cpus {
        let dir = format!("/sys/devices/system/cpu/cpu{cpu}/topology");
        // core_cpus_list since Linux 5.3; thread_siblings_list before.
        let siblings = std::fs::read_to_string(format!("{dir}/core_cpus_list"))
            .or_else(|_| std::fs::read_to_string(format!("{dir}/thread_siblings_list")))
            .ok()?;
        cores.insert(parse_cpu_list(siblings.trim())?);
    }
    (!cores.is_empty()).then_some(cores.len())
}

/// A Linux CPU list, as in `0-3,8,10-11`; None if it is not one.
pub fn parse_cpu_list(s: &str) -> Option<Vec<usize>> {
    let mut cpus = Vec::new();
    for part in s.split(',').map(str::trim).filter(|p| !p.is_empty()) {
        match part.split_once('-') {
            Some((a, b)) => {
                let (a, b): (usize, usize) = (a.parse().ok()?, b.parse().ok()?);
                if a > b {
                    return None;
                }
                cpus.extend(a..=b);
            }
            None => cpus.push(part.parse().ok()?),
        }
    }
    (!cpus.is_empty()).then_some(cpus)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_load_runs_at_most_a_thread_per_core() {
        let cores = Cores::detect();
        let most = cores.physical.unwrap_or(1000);
        for threads in [1, 2, cores.logical, 1000] {
            let n = load_threads(threads);
            assert_eq!(n, threads.min(most), "{threads} on {cores:?}");
        }
    }

    #[test]
    fn cache_sizes_parse() {
        assert_eq!(super::parse_cache_size("99840K"), Some(99840 << 10));
        assert_eq!(super::parse_cache_size("36M"), Some(36 << 20));
        assert_eq!(super::parse_cache_size("512"), Some(512));
        assert_eq!(super::parse_cache_size("1X"), None);
        assert_eq!(super::parse_cache_size(""), None);
        let most = usize::MAX >> 10;
        assert_eq!(
            super::parse_cache_size(&format!("{most}K")),
            Some(most << 10)
        );
        for unit in ["K", "M", "G"] {
            let over = format!("{}{unit}", most + 1);
            assert_eq!(super::parse_cache_size(&over), None, "{over}");
        }
    }

    #[test]
    fn cpu_lists() {
        assert_eq!(
            parse_cpu_list("0-3,8,10-11"),
            Some(vec![0, 1, 2, 3, 8, 10, 11])
        );
        assert_eq!(parse_cpu_list("5"), Some(vec![5]));
        assert_eq!(parse_cpu_list("0,44"), Some(vec![0, 44]));
        assert_eq!(parse_cpu_list(""), None);
        assert_eq!(parse_cpu_list("3-1"), None);
        assert_eq!(parse_cpu_list("a"), None);
    }

    #[test]
    fn cache_override_parses() {
        assert_eq!(test_cache_size("32M"), 32 << 20);
        assert_eq!(test_cache_size("99840K"), 99840 << 10);
        assert_eq!(test_cache_size("4096"), 4096);
        assert_eq!(test_cache_size(" 36M\n"), 36 << 20);
    }

    #[test]
    #[should_panic(expected = "HOUKI_TEST_CACHE")]
    fn an_unparsable_cache_override_panics() {
        test_cache_size("32MB");
    }

    #[test]
    fn default_threads() {
        let c = |logical, physical| Cores { logical, physical }.default_threads();
        assert_eq!(c(88, Some(44)), 44); // two threads per core
        assert_eq!(c(16, Some(16)), 16); // no hyperthreading: every core
        assert_eq!(c(4, Some(44)), 4); // a cgroup quota of 4 CPUs
        assert_eq!(c(88, None), 44); // topology unknown: half
        assert_eq!(c(1, None), 1);
    }
}
