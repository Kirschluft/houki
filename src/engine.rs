//! What a scan needs from a pair engine: at each step, for every active core,
//! the pairs of haplotypes, by class, that agree from the core's step on.
//!
//! The scan drives an engine through `advance` once per step, then
//! `descend_to` and `pairs` for each core, newest first. `FamilyWalk` is the
//! engine of phases 0-2: a PBWT column and a threshold descent over it that
//! walks every core's families (src/families.rs). An engine owns its PBWT,
//! because one that updates its sums incrementally needs the previous column
//! before the update.

use crate::families::Families;
use crate::pbwt::Pbwt;
use crate::trace;

/// What the lazy scan (`scan::drive`) needs of an engine: per core, pair
/// sums that change only where a split takes pairs, the cores they changed
/// for at the last step, and the sums. `Sums` is what an integrator reads:
/// pairs by core allele for iHS and nSL (`Incremental`), within each of two
/// populations and pooled for XP-EHH.
pub trait LazyEngine {
    type Sums: Copy;
    /// An engine for the haplotypes of `p`, before step 0.
    fn for_panel(p: &crate::panel::Panel) -> Self;
    /// Advance to step `step` of `order` (panel sites in step order), where
    /// cores before step `lo` are retired and steps from `ncores` on are not
    /// cores.
    fn advance(
        &mut self,
        p: &crate::panel::Panel,
        order: &[usize],
        step: usize,
        lo: usize,
        ncores: usize,
    );
    /// Cores whose sums changed at the last `advance`, each once.
    fn changed(&self) -> &[u32];
    /// Core `c` is done for good: no more splits are applied to it, later
    /// steps do not list it in `changed`, and its sums are not read again.
    fn retire(&mut self, c: usize);
    /// The sums of the core of step `c`, which is not retired, and the splits
    /// applied to it at the last step (counted only in a counters build).
    fn sums(&mut self, c: usize) -> (Self::Sums, u64);
    /// Scan with this engine on the calling thread: `scan::drive`, unless
    /// the engine has a cheaper equal for the panel.
    fn drive_alone<M: crate::scan::Members<Engine = Self, Pairs = Self::Sums>>(
        p: &crate::panel::Panel,
        order: &[usize],
        ncores: usize,
        members: &mut M,
    ) where
        Self: Sized,
    {
        crate::scan::drive(p, order, ncores, members)
    }
    /// `scan::drive` with this engine on a team of `k` threads that split
    /// the haplotypes (src/team.rs). An engine without a team step runs on
    /// the calling thread alone.
    fn drive_team<M: crate::scan::Members<Engine = Self, Pairs = Self::Sums>>(
        p: &crate::panel::Panel,
        order: &[usize],
        ncores: usize,
        members: &mut M,
        _k: usize,
    ) where
        Self: Sized,
    {
        crate::scan::drive(p, order, ncores, members)
    }
}

pub trait PairEngine {
    /// An engine for `m` haplotypes, before step 0.
    fn new(m: usize) -> Self;
    /// Advance to `step`, where haplotype `hap` has allele `allele(hap)` and
    /// `n1` haplotypes have allele 1.
    /// Cores before step `lo` are retired; steps from `ncores` on are not
    /// cores. `class(c, hap)` is the class of `hap` for the core of step `c`.
    fn advance(
        &mut self,
        step: usize,
        lo: usize,
        ncores: usize,
        allele: impl Fn(usize) -> u8,
        n1: usize,
        class: impl Fn(usize, usize) -> usize,
    );
    /// Move to the core of step `c`: one below the last, from the current
    /// step down to `lo`.
    fn descend_to(&mut self, c: usize);
    /// Pairs by class that agree from the current core's step through the
    /// current step, and the families visited to count them (the counters'
    /// `families_walked`). `class(hap)` is 0 or 1 and must be shared by
    /// haplotypes that agree from the core on.
    fn pairs(&mut self, class: impl Fn(usize) -> usize) -> ([u64; 2], u64);
}

/// Walk every family of every core at every step.
pub struct FamilyWalk {
    pbwt: Pbwt,
    fam: Families,
}

impl PairEngine for FamilyWalk {
    fn new(m: usize) -> FamilyWalk {
        FamilyWalk {
            pbwt: Pbwt::new(m),
            fam: Families::new(m),
        }
    }

    #[inline(always)]
    fn advance(
        &mut self,
        step: usize,
        lo: usize,
        _ncores: usize,
        allele: impl Fn(usize) -> u8,
        n1: usize,
        _class: impl Fn(usize, usize) -> usize,
    ) {
        trace::change_boundaries(self.pbwt.order(), &allele);
        self.pbwt.update(step, &allele, n1);
        self.fam.start(self.pbwt.divergences(), lo, step);
        trace::descent_start();
    }

    #[inline(always)]
    fn descend_to(&mut self, c: usize) {
        self.fam.descend_to(c);
    }

    #[inline(always)]
    fn pairs(&mut self, class: impl Fn(usize) -> usize) -> ([u64; 2], u64) {
        self.fam.pair_counts(self.pbwt.order(), class)
    }
}
