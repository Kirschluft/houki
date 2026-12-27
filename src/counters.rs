//! Work counters, compiled in only with `--features counters`.
//!
//! Wall time cannot separate "the scan got cheaper" from "the machine was
//! quieter", and it cannot say how much of the work was redundant at all.
//! These count the work itself:
//!
//! * `pbwt_updates` -- column updates, one per site per pass per chunk. Above
//!   twice the site count, the excess is overlap rescanned by another chunk,
//!   which is the price of threading.
//! * `core_site_evals` -- (core, site) pairs whose EHH was evaluated: every
//!   active core at every site with eager integration (the trace build),
//!   only where the core's pairs changed, and its first site, with lazy
//!   integration (the default).
//! * `families_walked` -- families the pair engine visited, summed over those
//!   pairs: every non-singleton family for the family walk (`FamilyWalk`, the
//!   engine of the trace build), only the families that split
//!   for the incremental engine (`Incremental`, the default).
//! * `core_reads` -- the times an integrator was given a core's pairs: at
//!   all of those pairs where its curves are summed stepwise, and where the
//!   engine sums them (`integrate::sums`) only at the core's first site and
//!   where a curve ends.
//!
//! The second and third decided whether an incremental engine would pay: the
//! incremental engine replaced a walk over every family with work proportional
//! to the families that actually split. On dense the walk made 3.42e9 visits;
//! the splits are 1.91e7.
//!
//! Counts are per process and summed across threads. A worker calls `flush`
//! when it finishes; `total` flushes the calling thread first, so a
//! single-threaded scan needs no flush of its own.
//!
//! Without the feature every function here is an empty `#[inline(always)]`,
//! `ENABLED` is false, and nothing is printed. That the default build pays
//! nothing is measured, not assumed.

/// The counted quantities. Zero-initialised, so `Counts::default()` is also
/// "nothing measured".
#[derive(Clone, Copy, Default, PartialEq, Eq, Debug)]
pub struct Counts {
    pub pbwt_updates: u64,
    pub core_site_evals: u64,
    pub families_walked: u64,
    pub core_reads: u64,
}

// Only the counting build accumulates; `Default` covers the rest.
#[cfg(feature = "counters")]
impl Counts {
    const ZERO: Counts = Counts {
        pbwt_updates: 0,
        core_site_evals: 0,
        families_walked: 0,
        core_reads: 0,
    };

    fn add(&mut self, other: &Counts) {
        self.pbwt_updates += other.pbwt_updates;
        self.core_site_evals += other.core_site_evals;
        self.families_walked += other.families_walked;
        self.core_reads += other.core_reads;
    }
}

impl Counts {
    /// The fields in reporting order, for one `key=value` line.
    pub fn fields(&self) -> [(&'static str, u64); 4] {
        [
            ("pbwt_updates", self.pbwt_updates),
            ("core_site_evals", self.core_site_evals),
            ("families_walked", self.families_walked),
            ("core_reads", self.core_reads),
        ]
    }
}

/// Whether this build counts anything.
pub const ENABLED: bool = cfg!(feature = "counters");

#[cfg(feature = "counters")]
mod imp {
    use super::Counts;
    use std::cell::Cell;
    use std::sync::Mutex;

    // Thread-local, because the hot path must not touch a shared cache line
    // once per family: that would change the very ratios being measured.
    thread_local! {
        static LOCAL: Cell<Counts> = const { Cell::new(Counts::ZERO) };
    }
    static TOTAL: Mutex<Counts> = Mutex::new(Counts::ZERO);

    #[inline(always)]
    pub fn pbwt_update() {
        LOCAL.with(|c| {
            let mut v = c.get();
            v.pbwt_updates += 1;
            c.set(v);
        });
    }

    /// `sites` evaluated (core, site) pairs that walked `families` in all.
    #[inline(always)]
    pub fn core_sites(sites: u64, families: u64) {
        LOCAL.with(|c| {
            let mut v = c.get();
            v.core_site_evals += sites;
            v.families_walked += families;
            c.set(v);
        });
    }

    /// An integrator reads a core.
    #[inline(always)]
    pub fn core_read() {
        LOCAL.with(|c| {
            let mut v = c.get();
            v.core_reads += 1;
            c.set(v);
        });
    }

    /// Merge this thread's counts into the total and start it again from zero.
    pub fn flush() {
        let mine = LOCAL.replace(Counts::ZERO);
        TOTAL.lock().expect("counter total poisoned").add(&mine);
    }

    pub fn total() -> Counts {
        flush();
        *TOTAL.lock().expect("counter total poisoned")
    }
}

#[cfg(not(feature = "counters"))]
mod imp {
    use super::Counts;

    #[inline(always)]
    pub fn pbwt_update() {}

    #[inline(always)]
    pub fn core_sites(_sites: u64, _families: u64) {}

    #[inline(always)]
    pub fn core_read() {}

    #[inline(always)]
    pub fn flush() {}

    pub fn total() -> Counts {
        Counts::default()
    }
}

pub use imp::{core_read, core_sites, flush, pbwt_update, total};
