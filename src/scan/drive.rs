//! The lazy scan of one direction (docs/algorithm.md): `drive` owns the
//! PBWT and the incremental engine and hands each member the pair counts of
//! a core where they change; a member (`Lazy`, one integrator's cores) owns
//! its cores, its step lengths and its stops.

use crate::counters;
use crate::engine::LazyEngine;
use crate::incremental::{Engine, GroupRule, Grouped, Grouping};
use crate::integrate::{LazyIntegrator, Steps};
use crate::panel::Panel;

/// What the lazy scan drives in one direction: one statistic's cores
/// (`Lazy`), or several statistics' sharing one PBWT and one engine (a pair
/// of them). Core `c` is the core opened at step `c`.
pub trait Members {
    /// What the engine counts and every member reads.
    type Pairs: Copy;
    /// The engine, shared by every member.
    type Engine: LazyEngine<Sums = Self::Pairs>;
    /// The scan reached panel `site`.
    fn site(&mut self, p: &Panel, site: usize);
    /// Open the core at panel `site`, step `step` of `nsteps`.
    fn open(&mut self, p: &Panel, site: usize, step: usize, nsteps: usize);
    /// Core `c` needs no more sites from any member.
    fn done(&self, c: usize) -> bool;
    /// Core `c` has new pair counts at `step` (panel `site`). Called only
    /// while `done(c)` is false; a member of several whose own core `c` is
    /// done ignores them.
    fn change(&mut self, p: &Panel, c: usize, step: usize, site: usize, pairs: Self::Pairs);
    /// After the changes at `step`: the stops that come without a change.
    fn after(&mut self, p: &Panel, step: usize, site: usize);
    /// The range ended at `last`; cores from `lo` on that are not done end
    /// there.
    fn finish(&mut self, lo: usize, last: usize);
}

/// One lazy integrator's cores in one direction, with its step lengths.
pub struct Lazy<'a, L: LazyIntegrator> {
    integ: &'a L,
    pub cores: Vec<L::Core>,
    steps: Steps,
    prev: Option<L::At>,
    /// Oldest core whose max-extend step may still come.
    reach: usize,
}

impl<'a, L: LazyIntegrator> Lazy<'a, L> {
    pub fn new(integ: &'a L, ncores: usize, nsteps: usize) -> Lazy<'a, L> {
        Lazy {
            integ,
            cores: Vec::with_capacity(ncores),
            steps: Steps::with_capacity(nsteps),
            prev: None,
            reach: 0,
        }
    }

    /// What a locus needs of each core, in step order.
    fn halves(&self) -> Vec<L::Half> {
        self.cores.iter().map(|c| self.integ.result(c)).collect()
    }
}

impl<L: LazyIntegrator> Members for Lazy<'_, L> {
    type Pairs = L::Pairs;
    type Engine = L::Engine;

    #[inline]
    fn site(&mut self, p: &Panel, site: usize) {
        let here = self.integ.at(p, site);
        let integ = self.integ;
        self.steps
            .push(self.prev.map_or(0.0, |prev| integ.step(prev, here)));
        if L::BARRIERS {
            let barrier = self.prev.is_some_and(|prev| integ.barrier(prev, here));
            self.steps.push_barrier(barrier);
        }
        self.prev = Some(here);
    }

    #[inline]
    fn open(&mut self, p: &Panel, site: usize, step: usize, _nsteps: usize) {
        self.cores.push(self.integ.begin(p, site, step));
    }

    #[inline]
    fn done(&self, c: usize) -> bool {
        self.integ.done(&self.cores[c])
    }

    // Inlined at both of `drive`'s call sites, as the integration was before
    // `Members`; left to the inliner it became a call (+8% instructions).
    #[inline(always)]
    fn change(&mut self, p: &Panel, c: usize, step: usize, site: usize, pairs: L::Pairs) {
        self.integ
            .change(p, &mut self.cores[c], step, site, pairs, &self.steps);
    }

    #[inline]
    fn after(&mut self, p: &Panel, step: usize, site: usize) {
        // Max-extend: cores sit in scan order, so they reach it in order.
        let integ = self.integ;
        while self.reach < self.cores.len() && self.reach < step {
            let core = &mut self.cores[self.reach];
            if !integ.done(core) {
                if !integ.reached(p, core, step, site) {
                    break;
                }
                integ.stop(core, step, &self.steps);
            }
            self.reach += 1;
        }
    }

    fn finish(&mut self, lo: usize, last: usize) {
        let integ = self.integ;
        for core in self.cores.iter_mut().skip(lo) {
            if !integ.done(core) {
                integ.finish(core, last, &self.steps);
            }
        }
    }
}

/// Two members on one scan: each sees every change, and a core is done once
/// it is done for both.
impl<A: Members, B: Members<Pairs = A::Pairs>> Members for (A, B) {
    type Pairs = A::Pairs;
    type Engine = A::Engine;

    #[inline]
    fn site(&mut self, p: &Panel, site: usize) {
        self.0.site(p, site);
        self.1.site(p, site);
    }

    #[inline]
    fn open(&mut self, p: &Panel, site: usize, step: usize, nsteps: usize) {
        self.0.open(p, site, step, nsteps);
        self.1.open(p, site, step, nsteps);
    }

    #[inline]
    fn done(&self, c: usize) -> bool {
        self.0.done(c) && self.1.done(c)
    }

    #[inline]
    fn change(&mut self, p: &Panel, c: usize, step: usize, site: usize, pairs: A::Pairs) {
        if !self.0.done(c) {
            self.0.change(p, c, step, site, pairs);
        }
        if !self.1.done(c) {
            self.1.change(p, c, step, site, pairs);
        }
    }

    #[inline]
    fn after(&mut self, p: &Panel, step: usize, site: usize) {
        self.0.after(p, step, site);
        self.1.after(p, step, site);
    }

    fn finish(&mut self, lo: usize, last: usize) {
        self.0.finish(lo, last);
        self.1.finish(lo, last);
    }
}

/// The lazy scan of one direction: the PBWT and the incremental engine,
/// feeding `members` the pair counts of each core where they change. Only
/// the first `ncores` steps are cores; the scan stops once every core is
/// done for every member. Out of line, once a task: inlined, its loop's
/// registers depended on what the caller does before it (iHS +0.6%
/// instructions).
#[inline(never)]
pub fn drive<M: Members>(p: &Panel, order: &[usize], ncores: usize, members: &mut M) {
    let mut at = Reached::default();
    let mut engine = M::Engine::for_panel(p);
    steps(&mut engine, p, order, ncores, members, &mut at, |_| false);
    members.finish(at.lo, at.last);
}

/// `drive`, over groups of haplotypes where `Grouping` takes the panel.
pub fn drive_by_width<R: GroupRule, M: Members<Engine = Engine<R>, Pairs = R::Sums>>(
    p: &Panel,
    order: &[usize],
    ncores: usize,
    members: &mut M,
) {
    if Grouping::current().takes(p.m) {
        drive_grouped(p, order, ncores, members)
    } else {
        drive(p, order, ncores, members)
    }
}

/// `drive` over groups of haplotypes, and without them from the step at
/// which they are too many (`Grouped`).
fn drive_grouped<R: GroupRule, M: Members<Engine = Engine<R>, Pairs = R::Sums>>(
    p: &Panel,
    order: &[usize],
    ncores: usize,
    members: &mut M,
) {
    let mut at = Reached::default();
    let mut engine = Grouped::<R>::for_panel(p);
    steps(&mut engine, p, order, ncores, members, &mut at, |e| {
        e.crowded()
    });
    let left = engine.crowded();
    engine.used(left).add();
    if left {
        let mut engine = engine.ungroup();
        steps(&mut engine, p, order, ncores, members, &mut at, |_| false);
    }
    members.finish(at.lo, at.last);
}

/// How far one direction's scan has come.
#[derive(Default)]
struct Reached {
    /// Its next step.
    step: usize,
    /// The oldest core not done.
    lo: usize,
    /// The last step taken.
    last: usize,
}

/// `drive`'s steps from `at` on, with `engine`: to the end, or up to the
/// step after which `stop(engine)` is true.
#[inline(always)]
fn steps<E: LazyEngine<Sums = M::Pairs>, M: Members>(
    engine: &mut E,
    p: &Panel,
    order: &[usize],
    ncores: usize,
    members: &mut M,
    at: &mut Reached,
    stop: impl Fn(&E) -> bool,
) {
    let nsites = order.len();
    let ncores = ncores.min(nsites);
    let mut lo = at.lo;
    let mut last = at.last;
    for step in at.step..nsites {
        while lo < ncores && lo < step && members.done(lo) {
            lo += 1;
        }
        if lo == ncores {
            break; // every core is done; the rest is overlap
        }
        let site = order[step];
        last = step;
        members.site(p, site);

        engine.advance(p, order, step, lo, ncores);
        counters::pbwt_update();
        if step < ncores {
            members.open(p, site, step, nsites);
        }

        // A core's first step counts as a change even without a split: an
        // allele with fewer than two copies goes from EHH 1 at the core to 0.
        let newest = step.wrapping_sub(1);
        if step > 0 && newest < ncores && !members.done(newest) {
            let (pairs, visited) = engine.sums(newest);
            counters::core_site(visited);
            members.change(p, newest, step, site, pairs);
        }
        for j in 0..engine.changed().len() {
            let c = engine.changed()[j] as usize;
            if c == newest {
                continue;
            }
            if members.done(c) {
                engine.retire(c);
                continue;
            }
            let (pairs, visited) = engine.sums(c);
            counters::core_site(visited);
            members.change(p, c, step, site, pairs);
        }
        members.after(p, step, site);
        if stop(engine) {
            at.step = step + 1;
            break;
        }
    }
    at.lo = lo;
    at.last = last;
}

/// `drive` on the team the scheduler set for this thread (`team::size`), or
/// alone.
fn drive_here<M: Members>(p: &Panel, order: &[usize], ncores: usize, members: &mut M) {
    let team = crate::team::size();
    if team > 1 {
        M::Engine::drive_team(p, order, ncores, members, team);
    } else {
        M::Engine::drive_alone(p, order, ncores, members);
    }
}

/// Scan one direction with a lazy integrator: each core's half, in step
/// order.
pub fn halves<L: LazyIntegrator>(
    p: &Panel,
    order: &[usize],
    ncores: usize,
    integ: &L,
) -> Vec<L::Half> {
    let mut lazy = Lazy::new(integ, ncores.min(order.len()), order.len());
    drive_here(p, order, ncores, &mut lazy);
    lazy.halves()
}

/// `halves` of two integrators sharing one direction's scan.
pub fn pair_halves<A: LazyIntegrator, B: LazyIntegrator<Pairs = A::Pairs>>(
    p: &Panel,
    order: &[usize],
    ncores: usize,
    a: &A,
    b: &B,
) -> Vec<(A::Half, B::Half)> {
    let mut both = (
        Lazy::new(a, ncores.min(order.len()), order.len()),
        Lazy::new(b, ncores.min(order.len()), order.len()),
    );
    drive_here(p, order, ncores, &mut both);
    let (x, y) = (&both.0.cores, &both.1.cores);
    x.iter()
        .zip(y)
        .map(|(x, y)| (a.result(x), b.result(y)))
        .collect()
}

/// `halves` of three integrators sharing one direction's scan.
pub fn triple_halves<A, B, C>(
    p: &Panel,
    order: &[usize],
    ncores: usize,
    a: &A,
    b: &B,
    c: &C,
) -> Vec<(A::Half, B::Half, C::Half)>
where
    A: LazyIntegrator,
    B: LazyIntegrator<Pairs = A::Pairs>,
    C: LazyIntegrator<Pairs = A::Pairs>,
{
    let n = ncores.min(order.len());
    let mut all = (
        Lazy::new(a, n, order.len()),
        (Lazy::new(b, n, order.len()), Lazy::new(c, n, order.len())),
    );
    drive_here(p, order, ncores, &mut all);
    let (x, (y, z)) = (&all.0.cores, (&all.1.0.cores, &all.1.1.cores));
    x.iter()
        .zip(y)
        .zip(z)
        .map(|((x, y), z)| (a.result(x), b.result(y), c.result(z)))
        .collect()
}
