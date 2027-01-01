//! The scan: what a statistic is to the scheduler (`Statistic`), the lazy
//! scan of one direction (`drive.rs`), the eager scan kept for the trace
//! build and as an oracle (`eager.rs`), and the finished iHH of a locus.
//! Each statistic's `Statistic` impl sits with its integrator
//! (`integrate/*.rs`).

mod drive;
mod eager;

pub use drive::{Members, drive, drive_by_width, halves, pair_halves, triple_halves};
pub use eager::scan_direction;
pub(crate) use eager::trace_halves;

use crate::integrate::Reach;
use crate::panel::Panel;
use crate::schedule::Teams;

/// Finished iHH for one core, both directions.
#[derive(Clone, Copy, Debug, Default)]
pub struct Locus {
    pub ihh1_left: f64,
    pub ihh1_right: f64,
    pub ihh0_left: f64,
    pub ihh0_right: f64,
    /// Either direction hit a sequence end before the EHH decayed.
    pub truncated: bool,
}

impl Locus {
    pub fn ihh1(&self) -> f64 {
        self.ihh1_left + self.ihh1_right
    }
    pub fn ihh0(&self) -> f64 {
        self.ihh0_left + self.ihh0_right
    }
    /// Unstandardised iHS, log10(iHH1/iHH0).
    pub fn ihs(&self) -> f64 {
        (self.ihh1() / self.ihh0()).log10()
    }
    /// An unphased locus: (iHH, ciHH) of the homozygous-ancestral class
    /// (genotype 0) and of the homozygous-derived one (genotype 2).
    pub fn unphased(class0: [f64; 2], class2: [f64; 2], truncated: bool) -> Locus {
        Locus {
            ihh1_left: class2[0],
            ihh1_right: class2[1],
            ihh0_left: class0[0],
            ihh0_right: class0[1],
            truncated,
        }
    }

    /// Unphased: (ihs2, ihs0), log10(iHH / ciHH) of each homozygous class,
    /// written in selscan's ihh1 and ihh0 columns; None when not written
    /// (cut short, or an integral of 0).
    pub fn unphased_scores(&self) -> Option<(f64, f64)> {
        let all = [
            self.ihh1_left,
            self.ihh1_right,
            self.ihh0_left,
            self.ihh0_right,
        ];
        (!self.truncated && all.iter().all(|&x| x != 0.0)).then(|| {
            (
                (self.ihh1_left / self.ihh1_right).log10(),
                (self.ihh0_left / self.ihh0_right).log10(),
            )
        })
    }

    /// Unphased iHS (nSL) from (ihs2, ihs0), as selscan: ihs2 when it is the
    /// larger, otherwise -ihs0.
    pub fn unphased_score((ihs2, ihs0): (f64, f64)) -> f64 {
        if ihs2 > ihs0 { ihs2 } else { -ihs0 }
    }

    /// Written to the output: not truncated, and both iHH positive (so
    /// neither is NaN).
    pub fn reported(&self) -> bool {
        !self.truncated && self.ihh1() > 0.0 && self.ihh0() > 0.0
    }
}

/// Per-site results that writers read as loci: a statistic's own vector, one
/// statistic of a chunk's results (`Part`), or what is kept for
/// normalisation (`Ihh`).
pub trait Loci: Sync {
    fn locus(&self, site: usize) -> Locus;
}

impl Loci for [Locus] {
    #[inline]
    fn locus(&self, site: usize) -> Locus {
        self[site]
    }
}

impl Loci for Vec<Locus> {
    #[inline]
    fn locus(&self, site: usize) -> Locus {
        self[site]
    }
}

/// A core's result as the loci of the statistics it holds: one for a single
/// statistic, two or three for a joint scan (`IhsNsl`, `XpJointRsb`).
pub trait Outputs: Copy + Send + Sync {
    /// How many statistics.
    const N: usize;
    /// Statistic `i`'s locus.
    fn output(&self, i: usize) -> Locus;
}

impl Outputs for Locus {
    const N: usize = 1;
    #[inline]
    fn output(&self, _: usize) -> Locus {
        *self
    }
}

impl Outputs for (Locus, Locus) {
    const N: usize = 2;
    #[inline]
    fn output(&self, i: usize) -> Locus {
        if i == 0 { self.0 } else { self.1 }
    }
}

impl Outputs for (Locus, Locus, Locus) {
    const N: usize = 3;
    #[inline]
    fn output(&self, i: usize) -> Locus {
        [self.0, self.1, self.2][i]
    }
}

/// Statistic `i` of a chunk's results, which start at panel site `base`.
pub struct Part<'a, T> {
    pub base: usize,
    pub results: &'a [T],
    pub i: usize,
}

impl<T: Outputs> Loci for Part<'_, T> {
    #[inline]
    fn locus(&self, site: usize) -> Locus {
        self.results[site - self.base].output(self.i)
    }
}

/// What normalisation and windows need of a locus, 16 bytes instead of a
/// `Locus`'s 40: its iHH (or SL) of each allele, summed over both sides as
/// `Locus` sums them, NaN for a locus not written.
#[derive(Clone, Copy, Debug)]
pub struct Ihh {
    pub ihh1: f64,
    pub ihh0: f64,
}

impl Default for Ihh {
    fn default() -> Ihh {
        Ihh::NONE
    }
}

impl Ihh {
    pub const NONE: Ihh = Ihh {
        ihh1: f64::NAN,
        ihh0: f64::NAN,
    };

    /// Whether these are a written locus's values (not `NONE`).
    #[inline]
    pub fn written(&self) -> bool {
        !self.ihh1.is_nan()
    }
}

/// A kept total reads as a locus with everything on one side: `ihh1()`,
/// `ihh0()` and so `ihs()` are the same numbers (x + 0 is x), and a locus
/// not written reads as truncated.
impl Loci for Vec<Ihh> {
    #[inline]
    fn locus(&self, site: usize) -> Locus {
        let x = self[site];
        Locus {
            ihh1_left: x.ihh1,
            ihh1_right: 0.0,
            ihh0_left: x.ihh0,
            ihh0_right: 0.0,
            truncated: x.ihh1.is_nan(),
        }
    }
}

/// Which side of its cores a scan extends them. A chunk's two directions
/// share nothing until their results are joined, so each is a task of its
/// own (`Statistic::scan_side`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Direction {
    /// Forward from each core, to the right end of the scanned range.
    Right,
    /// Backward from each core, to the left end of the scanned range.
    Left,
}

impl Direction {
    /// The panel sites this direction visits, in step order, for the cores
    /// `[rep_start, rep_end)` within the scanned range `[lo_ext, hi_ext)`.
    /// Each direction needs only the overlap on its own side.
    pub fn order(
        self,
        lo_ext: usize,
        hi_ext: usize,
        rep_start: usize,
        rep_end: usize,
    ) -> Vec<usize> {
        match self {
            Direction::Right => (rep_start..hi_ext).collect(),
            Direction::Left => (lo_ext..rep_end).rev().collect(),
        }
    }
}

/// One direction's (allele 1, allele 0, truncated) of a core, as
/// `LazyIntegrator::result` gives it for iHS, nSL, XP-EHH and iHH12.
pub type Half = (f64, f64, bool);

/// What one direction yields of a core, joined with the other direction's
/// into the core's result. Only that is kept until the other direction is
/// done: 24 bytes a core for a `Half` instead of a whole lazy core (on a long
/// chromosome at one thread, a chunk is all of it).
pub trait Join: Copy + Send {
    /// The core's result.
    type Out;
    fn join(right: Self, left: Self) -> Self::Out;
}

impl Join for Half {
    type Out = Locus;
    #[inline]
    fn join(r: Half, l: Half) -> Locus {
        Locus {
            ihh1_left: l.0,
            ihh1_right: r.0,
            ihh0_left: l.1,
            ihh0_right: r.1,
            truncated: r.2 || l.2,
        }
    }
}

/// Two statistics scanned together (`IhsNsl`, `XpJoint`, `XpRsb`).
impl Join for (Half, Half) {
    type Out = (Locus, Locus);
    #[inline]
    fn join(r: (Half, Half), l: (Half, Half)) -> (Locus, Locus) {
        (Half::join(r.0, l.0), Half::join(r.1, l.1))
    }
}

/// Three statistics scanned together (`XpJointRsb`).
impl Join for (Half, Half, Half) {
    type Out = (Locus, Locus, Locus);
    #[inline]
    fn join(r: (Half, Half, Half), l: (Half, Half, Half)) -> (Locus, Locus, Locus) {
        (
            Half::join(r.0, l.0),
            Half::join(r.1, l.1),
            Half::join(r.2, l.2),
        )
    }
}

/// A statistic the scheduler can chunk and scan: how far its extensions
/// reach, and what one direction yields for the cores of a range (`side`).
/// The directions of a chunk are scanned apart (`scan_side`), maybe on two
/// threads, and joined (`join_sides`). iHS and nSL give a `Locus` per core
/// (two alleles, each side of the core); scanned together, a pair.
pub trait Statistic: Sync {
    /// One core's result.
    type Out: Copy + Default + Send + Sync;
    /// What one direction yields of one core.
    type Half: Join<Out = Self::Out>;
    /// When a team of threads shares one direction (src/team.rs), for
    /// statistics on an engine with `team::Split`; None: never.
    const TEAMS: Option<Teams> = None;
    /// Whether wide panels are scanned by groups of haplotypes
    /// (`incremental::Grouping`), one thread a task
    /// (`TEAMS_FOR_FEW_TASKS` says when teams are taken all the same).
    fn grouped(&self) -> bool {
        false
    }
    /// Whether a wide input is scanned by teams all the same where groups have
    /// too few tasks for the threads (`Schedule::of`): iHS, alone or with nSL,
    /// whose groups cost more (`GroupRule::CLASSES`). Not nSL alone: on teams
    /// it took 1.5 to 4.8 times the groups' time in the sequencing cases, all
    /// of 4 Mb, and 0.85 to 4.8 on arrays, where it was ahead only at
    /// 2,000,000 haplotypes on 44 threads (0.85 and 0.88).
    const TEAMS_FOR_FEW_TASKS: bool = false;
    /// The bound on any extension, which sets the chunk overlap.
    fn reach(&self) -> Reach;
    /// The sites a chunk `[start, end)` must scan: `extend_bounds` of its
    /// reach, unless a statistic's curves can pass it.
    fn bounds(&self, p: &Panel, start: usize, end: usize) -> (usize, usize) {
        crate::schedule::extend_bounds(p, start, end, self.reach())
    }
    /// Scan one direction: `order[j]` is the panel site of step j, and the
    /// first `ncores` steps are the cores. Their halves, in step order.
    fn side(&self, p: &Panel, order: &[usize], ncores: usize) -> Vec<Self::Half>;

    /// Scan `[lo_ext, hi_ext)` in direction `dir` for the cores of
    /// `[rep_start, rep_end)`.
    fn scan_side(
        &self,
        p: &Panel,
        lo_ext: usize,
        hi_ext: usize,
        rep_start: usize,
        rep_end: usize,
        dir: Direction,
    ) -> Vec<Self::Half> {
        let order = dir.order(lo_ext, hi_ext, rep_start, rep_end);
        self.side(p, &order, rep_end - rep_start)
    }
    /// The results of a range's cores from both directions' halves, each in
    /// its own step order (so the left one runs backwards).
    fn join_sides(&self, right: Vec<Self::Half>, left: Vec<Self::Half>) -> Vec<Self::Out> {
        debug_assert_eq!(right.len(), left.len());
        right
            .into_iter()
            .zip(left.into_iter().rev())
            .map(|(r, l)| Join::join(r, l))
            .collect()
    }
    /// Scan `[lo_ext, hi_ext)` and return the results of `[rep_start, rep_end)`.
    fn scan_range(
        &self,
        p: &Panel,
        lo_ext: usize,
        hi_ext: usize,
        rep_start: usize,
        rep_end: usize,
    ) -> Vec<Self::Out> {
        let (lo, hi, rs, re) = (lo_ext, hi_ext, rep_start, rep_end);
        let right = self.scan_side(p, lo, hi, rs, re, Direction::Right);
        let left = self.scan_side(p, lo, hi, rs, re, Direction::Left);
        self.join_sides(right, left)
    }
}
