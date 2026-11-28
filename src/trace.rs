//! Work trace, compiled in only with `--features trace` (which implies
//! `counters`).
//!
//! The counters give totals; this gives distributions, to find structure an
//! exact algorithm or the scheduler can use: how far
//! cores extend and why they stop, how many of their families split, at how
//! many sites their pair counts change at all, how many cores a site carries.
//! Counts do not depend on code layout, so a feature build is a fair place to
//! take them; timings are not, and are not taken here.
//!
//! Each quantity is a histogram over log2 buckets (bucket 0 holds 0, bucket b
//! holds [2^(b-1), 2^b)), with its exact count, sum and maximum. Thread-local,
//! merged by `flush` as the counters are, and written by `write` as a long
//! table: `quantity  bucket_lo  bucket_hi  count`, then the exact moments.
//!
//! Without the feature every hook is an empty `#[inline(always)]`. Checked
//! when this was added: the default build's `scan_direction` is the same code
//! at the same address, and the only other change is one drop function moved
//! a few places in link order (normalised disassembly).

/// Log2 buckets, enough for any u64.
pub const BUCKETS: usize = 65;
/// Derived-allele frequency classes for the joint histogram.
pub const FREQ_BINS: usize = 10;

/// Why a core's extension in one direction ended.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Stop {
    /// Both EHH below the cutoff.
    Cutoff,
    /// `--max-extend` reached.
    MaxExtend,
    /// The scanned range ended first (the locus is truncated there, or the
    /// chunk's overlap ended, which cannot happen for a reported core).
    End,
}

/// Bucket of `v`: 0 for 0, else 1 + floor(log2 v).
#[inline]
pub fn bucket(v: u64) -> usize {
    (u64::BITS - v.leading_zeros()) as usize
}

/// One histogram with exact moments.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Hist {
    pub buckets: [u64; BUCKETS],
    pub n: u64,
    pub sum: u64,
    pub max: u64,
}

impl Hist {
    pub const ZERO: Hist = Hist {
        buckets: [0; BUCKETS],
        n: 0,
        sum: 0,
        max: 0,
    };

    #[inline]
    pub fn add(&mut self, v: u64) {
        self.buckets[bucket(v)] += 1;
        self.n += 1;
        self.sum += v;
        self.max = self.max.max(v);
    }

    #[cfg_attr(not(feature = "trace"), allow(dead_code))]
    fn merge(&mut self, o: &Hist) {
        for (a, b) in self.buckets.iter_mut().zip(&o.buckets) {
            *a += b;
        }
        self.n += o.n;
        self.sum += o.sum;
        self.max = self.max.max(o.max);
    }
}

/// The traced quantities, per site or per (core, direction).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Trace {
    // Per site.
    /// Cores in the window `lo..=step` (the descent's length).
    pub active_cores: Hist,
    /// Of those, cores already done that `lo` has not passed yet.
    pub done_unretired: Hist,
    /// Positions i of the previous order where the new allele differs
    /// between a[i-1] and a[i]: every split lies at one.
    pub change_boundaries: Hist,
    // Per evaluated (core, site).
    /// Non-singleton families walked (the counters' families_walked).
    pub families_walked: Hist,
    // Per core and direction, when its extension ends.
    /// Sites extended over.
    pub ext_sites: Hist,
    /// Distance extended, in kb.
    pub ext_kb: Hist,
    /// Families that split over the whole extension (singletons counted;
    /// at most m - 2).
    pub splits: Hist,
    /// Sites at which the core's pair counts changed (EHH moved); the rest
    /// is what lazy integration would skip.
    pub changed_sites: Hist,
    /// Extension in sites, by derived-allele frequency class of the core.
    pub ext_sites_by_freq: [Hist; FREQ_BINS],
    /// How extensions ended: cutoff, max-extend, end of range.
    pub stops: [u64; 3],
}

impl Trace {
    pub const ZERO: Trace = Trace {
        active_cores: Hist::ZERO,
        done_unretired: Hist::ZERO,
        change_boundaries: Hist::ZERO,
        families_walked: Hist::ZERO,
        ext_sites: Hist::ZERO,
        ext_kb: Hist::ZERO,
        splits: Hist::ZERO,
        changed_sites: Hist::ZERO,
        ext_sites_by_freq: [Hist::ZERO; FREQ_BINS],
        stops: [0; 3],
    };

    #[cfg_attr(not(feature = "trace"), allow(dead_code))]
    fn merge(&mut self, o: &Trace) {
        self.active_cores.merge(&o.active_cores);
        self.done_unretired.merge(&o.done_unretired);
        self.change_boundaries.merge(&o.change_boundaries);
        self.families_walked.merge(&o.families_walked);
        self.ext_sites.merge(&o.ext_sites);
        self.ext_kb.merge(&o.ext_kb);
        self.splits.merge(&o.splits);
        self.changed_sites.merge(&o.changed_sites);
        for (a, b) in self.ext_sites_by_freq.iter_mut().zip(&o.ext_sites_by_freq) {
            a.merge(b);
        }
        for (a, b) in self.stops.iter_mut().zip(&o.stops) {
            *a += b;
        }
    }

    /// Every histogram with its name, in output order.
    pub fn hists(&self) -> Vec<(String, &Hist)> {
        let mut v: Vec<(String, &Hist)> = vec![
            ("active_cores".into(), &self.active_cores),
            ("done_unretired".into(), &self.done_unretired),
            ("change_boundaries".into(), &self.change_boundaries),
            ("families_walked".into(), &self.families_walked),
            ("ext_sites".into(), &self.ext_sites),
            ("ext_kb".into(), &self.ext_kb),
            ("splits".into(), &self.splits),
            ("changed_sites".into(), &self.changed_sites),
        ];
        for (i, h) in self.ext_sites_by_freq.iter().enumerate() {
            v.push((format!("ext_sites_freq{i}"), h));
        }
        v
    }

    /// The trace as a table (see the module header).
    pub fn table(&self) -> String {
        use std::fmt::Write;
        let mut s = String::from("quantity\tbucket_lo\tbucket_hi\tcount\n");
        for (name, h) in self.hists() {
            for (b, &c) in h.buckets.iter().enumerate() {
                if c == 0 {
                    continue;
                }
                let (lo, hi) = if b == 0 {
                    (0u128, 0u128)
                } else {
                    (1u128 << (b - 1), (1u128 << b) - 1)
                };
                writeln!(s, "{name}\t{lo}\t{hi}\t{c}").unwrap();
            }
        }
        s.push_str("\nquantity\tn\tsum\tmax\n");
        for (name, h) in self.hists() {
            writeln!(s, "{name}\t{}\t{}\t{}", h.n, h.sum, h.max).unwrap();
        }
        let [c, x, e] = self.stops;
        write!(s, "\nstop\tcount\ncutoff\t{c}\nmax_extend\t{x}\nend\t{e}\n").unwrap();
        s
    }
}

/// Whether this build traces anything.
pub const ENABLED: bool = cfg!(feature = "trace");

#[cfg(feature = "trace")]
mod imp {
    use super::{FREQ_BINS, Stop, Trace};
    use std::cell::RefCell;
    use std::sync::Mutex;

    /// Per-thread state: the trace, and per core of the current scan its
    /// family count at the last site and how often that count grew.
    struct Local {
        t: Trace,
        families: Vec<u32>,
        changed: Vec<u32>,
        // Boundaries inserted so far in the current descent: the families at
        // the current threshold, singletons included, are 1 + this.
        live: u32,
    }

    thread_local! {
        static LOCAL: RefCell<Local> = const {
            RefCell::new(Local { t: Trace::ZERO, families: Vec::new(), changed: Vec::new(), live: 0 })
        };
    }
    static TOTAL: Mutex<Trace> = Mutex::new(Trace::ZERO);

    /// A scan of one direction begins, with `ncores` cores.
    pub fn scan_start(ncores: usize) {
        LOCAL.with_borrow_mut(|l| {
            l.families.clear();
            l.families.resize(ncores, 0);
            l.changed.clear();
            l.changed.resize(ncores, 0);
        });
    }

    /// Before the PBWT update at a site: count change boundaries in the
    /// previous order `a`.
    #[inline(always)]
    pub fn change_boundaries(a: &[u32], allele: impl Fn(usize) -> u8) {
        let n = a
            .windows(2)
            .filter(|w| allele(w[0] as usize) != allele(w[1] as usize))
            .count();
        LOCAL.with_borrow_mut(|l| l.t.change_boundaries.add(n as u64));
    }

    /// After the window is known at a site: its cores, and how many of them
    /// are done but not yet retired.
    #[inline(always)]
    pub fn window(active: usize, done_unretired: usize) {
        LOCAL.with_borrow_mut(|l| {
            l.t.active_cores.add(active as u64);
            l.t.done_unretired.add(done_unretired as u64);
        });
    }

    /// A descent begins: one family.
    #[inline(always)]
    pub fn descent_start() {
        LOCAL.with_borrow_mut(|l| l.live = 0);
    }

    /// The descent inserted one boundary (one family more).
    #[inline(always)]
    pub fn boundary() {
        LOCAL.with_borrow_mut(|l| l.live += 1);
    }

    /// Core `c` begins; at its own site it has two families, one per allele
    /// (one if the site is monomorphic, which the MAF filter excludes).
    #[inline(always)]
    pub fn core_start(c: usize) {
        LOCAL.with_borrow_mut(|l| l.families[c] = 2);
    }

    /// Core `c` was extended by one site, walking `walked` non-singleton
    /// families.
    #[inline(always)]
    pub fn core_site(c: usize, walked: u64) {
        LOCAL.with_borrow_mut(|l| {
            l.t.families_walked.add(walked);
            let f = 1 + l.live;
            if f > l.families[c] {
                l.changed[c] += 1;
            }
            l.families[c] = f;
        });
    }

    /// Core `c`'s extension ended after `sites` sites and `kb` kb, for
    /// `why`; `freq` is its derived-allele frequency.
    #[inline(always)]
    pub fn core_end(c: usize, sites: usize, kb: f64, freq: f64, why: Stop) {
        LOCAL.with_borrow_mut(|l| {
            let t = &mut l.t;
            t.ext_sites.add(sites as u64);
            t.ext_kb.add(kb as u64);
            t.splits.add(l.families[c].saturating_sub(2) as u64);
            t.changed_sites.add(l.changed[c] as u64);
            let fb = ((freq * FREQ_BINS as f64) as usize).min(FREQ_BINS - 1);
            t.ext_sites_by_freq[fb].add(sites as u64);
            t.stops[why as usize] += 1;
        });
    }

    /// Merge this thread's trace into the total and start again from zero.
    pub fn flush() {
        let mine = LOCAL.with_borrow_mut(|l| std::mem::replace(&mut l.t, Trace::ZERO));
        TOTAL.lock().expect("trace total poisoned").merge(&mine);
    }

    pub fn total() -> Trace {
        flush();
        TOTAL.lock().expect("trace total poisoned").clone()
    }
}

#[cfg(not(feature = "trace"))]
mod imp {
    use super::{Stop, Trace};

    #[inline(always)]
    pub fn scan_start(_ncores: usize) {}
    #[inline(always)]
    pub fn change_boundaries(_a: &[u32], _allele: impl Fn(usize) -> u8) {}
    #[inline(always)]
    pub fn window(_active: usize, _done_unretired: usize) {}
    #[inline(always)]
    pub fn descent_start() {}
    #[inline(always)]
    pub fn boundary() {}
    #[inline(always)]
    pub fn core_start(_c: usize) {}
    #[inline(always)]
    pub fn core_site(_c: usize, _walked: u64) {}
    #[inline(always)]
    pub fn core_end(_c: usize, _sites: usize, _kb: f64, _freq: f64, _why: Stop) {}
    #[inline(always)]
    pub fn flush() {}
    pub fn total() -> Trace {
        Trace::ZERO
    }
}

pub use imp::{
    boundary, change_boundaries, core_end, core_site, core_start, descent_start, flush, scan_start,
    total, window,
};

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn buckets_are_log2() {
        assert_eq!(bucket(0), 0);
        assert_eq!(bucket(1), 1);
        assert_eq!(bucket(2), 2);
        assert_eq!(bucket(3), 2);
        assert_eq!(bucket(4), 3);
        assert_eq!(bucket(u64::MAX), 64);
    }

    #[test]
    fn table_lists_buckets_and_moments() {
        let mut t = Trace::ZERO;
        t.splits.add(0);
        t.splits.add(5);
        t.splits.add(7);
        t.stops[Stop::Cutoff as usize] = 3;
        let s = t.table();
        assert!(s.contains("splits\t0\t0\t1\n"));
        assert!(s.contains("splits\t4\t7\t2\n"));
        assert!(s.contains("splits\t3\t12\t7\n"));
        assert!(s.contains("cutoff\t3\n"));
    }
}
