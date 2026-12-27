//! The lazy scan of one direction (docs/algorithm.md): `drive` owns the
//! PBWT and the incremental engine and hands each member the pair counts of
//! a core where they change; a member (`Lazy`, one integrator's cores) owns
//! its cores, its step lengths and its stops.

use crate::counters;
use crate::engine::LazyEngine;
use crate::incremental::{Areas, Engine, GroupRule, Grouped, Grouping, Rule, sooner};
use crate::integrate::sums::Curve;
use crate::integrate::{LazyIntegrator, LengthOf, Now, StepsOf, SumsOf};
use crate::panel::Panel;
use crate::team::Split;

/// What a member reads of a core: the pairs that agree, and the sums of its
/// integrals (`incremental::Areas`).
pub type Read<M> = (<<M as Members>::Rule as Split>::Sums, <M as Members>::Areas);

/// What the lazy scan drives in one direction: one statistic's cores
/// (`Lazy`), or several statistics' sharing one PBWT and one engine (a pair
/// of them). Core `c` is the core opened at step `c`.
pub trait Members {
    /// What the engine counts and every member reads.
    type Rule: Rule;
    /// What it sums for the members' integrals.
    type Areas: Areas<Self::Rule>;
    /// The scan reached panel `site`.
    fn site(&mut self, p: &Panel, site: usize);
    /// What the sums need of that step.
    fn at(&self) -> <Self::Areas as Areas<Self::Rule>>::At;
    /// Open the core at panel `site`, step `step`.
    fn open(&mut self, p: &Panel, site: usize, step: usize);
    /// Core `c` needs no more sites from any member.
    fn done(&self, c: usize) -> bool;
    /// Core `c` at `step` (panel `site`), where its pairs changed or which is
    /// its first. Called only while `done(c)` is false; a member of several
    /// whose own core `c` is done ignores it.
    fn change(&mut self, p: &Panel, c: usize, step: usize, site: usize, read: Read<Self>);
    /// When core `c`, which has `pairs` and is not done, must be seen next.
    fn until(&self, c: usize, pairs: <Self::Rule as Split>::Sums) -> <Self::Rule as Rule>::Until;
    /// After the changes at `step`: the stops that come without a change, of
    /// cores read by `read` and then added to `stopped`.
    fn after(
        &mut self,
        p: &Panel,
        step: usize,
        site: usize,
        read: &mut impl FnMut(usize) -> Read<Self>,
        stopped: &mut Vec<u32>,
    );
    /// The range ended at `last`; cores from `lo` on that are not done end
    /// there.
    fn finish(&mut self, lo: usize, last: usize, read: &mut impl FnMut(usize) -> Read<Self>);
}

/// One lazy integrator's cores in one direction, with its step lengths.
pub struct Lazy<'a, L: LazyIntegrator> {
    integ: &'a L,
    cores: Vec<L::Core>,
    steps: StepsOf<L>,
    prev: Option<L::At>,
    /// Oldest core whose max-extend step may still come.
    reach: usize,
}

impl<'a, L: LazyIntegrator> Lazy<'a, L> {
    pub fn new(integ: &'a L, ncores: usize, nsteps: usize) -> Lazy<'a, L> {
        Lazy {
            integ,
            cores: Vec::with_capacity(ncores),
            steps: StepsOf::<L>::new(nsteps, L::UNIT),
            prev: None,
            reach: 0,
        }
    }

    /// What a locus needs of each core, in step order.
    fn halves(&self) -> impl Iterator<Item = L::Half> {
        self.cores.iter().map(|c| self.integ.result(c))
    }
}

impl<L: LazyIntegrator> Members for Lazy<'_, L> {
    type Rule = L::Rule;
    type Areas = SumsOf<L>;

    #[inline]
    fn site(&mut self, p: &Panel, site: usize) {
        let integ = self.integ;
        let here = integ.at(p, site);
        let step =
            |prev| -> (LengthOf<L>, bool) { (integ.length(prev, here), integ.barrier(prev, here)) };
        self.steps.push(self.prev.map(step));
        self.prev = Some(here);
    }

    #[inline(always)]
    fn at(&self) -> <SumsOf<L> as Areas<L::Rule>>::At {
        L::Curve::at::<L::Rule>(&self.steps.along)
    }

    #[inline]
    fn open(&mut self, p: &Panel, site: usize, step: usize) {
        self.cores.push(self.integ.begin(p, site, step));
    }

    #[inline]
    fn done(&self, c: usize) -> bool {
        self.integ.done(&self.cores[c])
    }

    // Inlined at both of `drive`'s call sites, as the integration was before
    // `Members`; left to the inliner it became a call (+8% instructions).
    #[inline(always)]
    fn change(&mut self, p: &Panel, c: usize, step: usize, site: usize, read: Read<Self>) {
        let now = now(&self.steps, step, read);
        self.integ.change(p, &mut self.cores[c], site, &now);
    }

    #[inline(always)]
    fn until(&self, c: usize, pairs: <L::Rule as Split>::Sums) -> <L::Rule as Rule>::Until {
        self.integ.until(&self.cores[c], pairs)
    }

    #[inline]
    fn after(
        &mut self,
        p: &Panel,
        step: usize,
        site: usize,
        read: &mut impl FnMut(usize) -> Read<Self>,
        stopped: &mut Vec<u32>,
    ) {
        // Max-extend: cores sit in scan order, so they reach it in order.
        let integ = self.integ;
        while self.reach < self.cores.len() && self.reach < step {
            let core = &mut self.cores[self.reach];
            if !integ.done(core) {
                if !integ.reached(p, core, step, site) {
                    break;
                }
                integ.stop(core, &now(&self.steps, step, read(self.reach)));
                stopped.push(self.reach as u32);
            }
            self.reach += 1;
        }
    }

    fn finish(&mut self, lo: usize, last: usize, read: &mut impl FnMut(usize) -> Read<Self>) {
        let integ = self.integ;
        for (c, core) in self.cores.iter_mut().enumerate().skip(lo) {
            if !integ.done(core) {
                integ.finish(core, &now(&self.steps, last, read(c)));
            }
        }
    }
}

/// `read` of a core at `step`, for its integrator.
#[inline(always)]
fn now<L: LazyIntegrator>(
    steps: &StepsOf<L>,
    step: usize,
    (pairs, sums): (<L::Rule as Split>::Sums, SumsOf<L>),
) -> Now<'_, L> {
    Now {
        step,
        pairs,
        sums,
        steps,
    }
}

/// Two members on one scan: each sees every change, and a core is done once
/// it is done for both.
impl<A: Members, B: Members<Rule = A::Rule>> Members for (A, B) {
    type Rule = A::Rule;
    type Areas = (A::Areas, B::Areas);

    #[inline]
    fn site(&mut self, p: &Panel, site: usize) {
        self.0.site(p, site);
        self.1.site(p, site);
    }

    #[inline(always)]
    fn at(&self) -> <Self::Areas as Areas<A::Rule>>::At {
        (self.0.at(), self.1.at())
    }

    #[inline]
    fn open(&mut self, p: &Panel, site: usize, step: usize) {
        self.0.open(p, site, step);
        self.1.open(p, site, step);
    }

    #[inline]
    fn done(&self, c: usize) -> bool {
        self.0.done(c) && self.1.done(c)
    }

    #[inline]
    fn change(&mut self, p: &Panel, c: usize, step: usize, site: usize, read: Read<Self>) {
        let (pairs, (a, b)) = read;
        if !self.0.done(c) {
            self.0.change(p, c, step, site, (pairs, a));
        }
        if !self.1.done(c) {
            self.1.change(p, c, step, site, (pairs, b));
        }
    }

    #[inline(always)]
    fn until(&self, c: usize, pairs: <A::Rule as Split>::Sums) -> <A::Rule as Rule>::Until {
        match (self.0.done(c), self.1.done(c)) {
            (true, _) => self.1.until(c, pairs),
            (_, true) => self.0.until(c, pairs),
            _ => sooner(self.0.until(c, pairs), self.1.until(c, pairs)),
        }
    }

    #[inline]
    fn after(
        &mut self,
        p: &Panel,
        step: usize,
        site: usize,
        read: &mut impl FnMut(usize) -> Read<Self>,
        stopped: &mut Vec<u32>,
    ) {
        let (a, b) = (&mut self.0, &mut self.1);
        a.after(p, step, site, &mut |c| first(read(c)), stopped);
        b.after(p, step, site, &mut |c| second(read(c)), stopped);
    }

    fn finish(&mut self, lo: usize, last: usize, read: &mut impl FnMut(usize) -> Read<Self>) {
        self.0.finish(lo, last, &mut |c| first(read(c)));
        self.1.finish(lo, last, &mut |c| second(read(c)));
    }
}

/// What the first or the second member reads of a core of both.
fn first<S, A, B>((pairs, (a, _)): (S, (A, B))) -> (S, A) {
    (pairs, a)
}
fn second<S, A, B>((pairs, (_, b)): (S, (A, B))) -> (S, B) {
    (pairs, b)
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
    let mut engine = Engine::<M::Rule, M::Areas>::for_panel(p);
    steps(&mut engine, p, order, ncores, members, &mut at, |_| false);
    members.finish(at.lo, at.last, &mut |c| read(&mut engine, c));
}

/// `drive`, over groups of haplotypes where `Grouping` takes the panel.
pub fn drive_by_width<M: Members<Rule: GroupRule>>(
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
fn drive_grouped<M: Members<Rule: GroupRule>>(
    p: &Panel,
    order: &[usize],
    ncores: usize,
    members: &mut M,
) {
    let mut at = Reached::default();
    let mut engine = Grouped::<M::Rule, M::Areas>::for_panel(p);
    steps(&mut engine, p, order, ncores, members, &mut at, |e| {
        e.crowded()
    });
    let left = engine.crowded();
    engine.used(left).add();
    if left {
        let mut engine = engine.ungroup();
        steps(&mut engine, p, order, ncores, members, &mut at, |_| false);
        members.finish(at.lo, at.last, &mut |c| read(&mut engine, c));
    } else {
        members.finish(at.lo, at.last, &mut |c| read(&mut engine, c));
    }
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

/// What a member reads of core `c`.
#[inline(always)]
fn read<E: LazyEngine>(engine: &mut E, c: usize) -> (E::Sums, E::Areas) {
    counters::core_read();
    engine.sums(c)
}

/// `drive`'s steps from `at` on, with `engine`: to the end, or up to the
/// step after which `stop(engine)` is true.
#[inline(always)]
fn steps<E, M: Members>(
    engine: &mut E,
    p: &Panel,
    order: &[usize],
    ncores: usize,
    members: &mut M,
    at: &mut Reached,
    stop: impl Fn(&E) -> bool,
) where
    E: LazyEngine<
            Sums = <M::Rule as Split>::Sums,
            Until = <M::Rule as Rule>::Until,
            Areas = M::Areas,
            At = <M::Areas as Areas<M::Rule>>::At,
        >,
{
    let nsites = order.len();
    let ncores = ncores.min(nsites);
    let mut lo = at.lo;
    let mut last = at.last;
    let mut stopped = Vec::new();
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

        engine.at(members.at());
        engine.advance(p, order, step, lo, ncores);
        counters::pbwt_update();
        if step < ncores {
            members.open(p, site, step);
            if members.done(step) {
                engine.retire(step);
            }
        }

        // A core's first step counts as a change even without a split: an
        // allele with fewer than two copies goes from EHH 1 at the core to 0.
        // Its own call and the loop's are written out: in one closure for
        // both, the compiler left them a call (iHH12 +25% instructions).
        let newest = step.wrapping_sub(1);
        let first = step > 0 && newest < ncores && !members.done(newest);
        engine.count(first.then_some(newest));
        if first {
            let read = read(engine, newest);
            members.change(p, newest, step, site, read);
            if members.done(newest) {
                engine.retire(newest);
            } else if !M::Areas::EVERY {
                engine.until(newest, members.until(newest, read.0));
            }
        }
        for j in 0..engine.changed().len() {
            let c = engine.changed()[j] as usize;
            if c == newest {
                continue;
            }
            let read = read(engine, c);
            members.change(p, c, step, site, read);
            if members.done(c) {
                engine.retire(c);
            } else if !M::Areas::EVERY {
                engine.until(c, members.until(c, read.0));
            }
        }
        members.after(p, step, site, &mut |c| read(engine, c), &mut stopped);
        for c in stopped.drain(..) {
            if members.done(c as usize) {
                engine.retire(c as usize);
            }
        }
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
        crate::team::drive_team(p, order, ncores, members, team);
    } else {
        M::Rule::drive_alone(p, order, ncores, members);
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
    lazy.halves().collect()
}

/// `halves` of two integrators sharing one direction's scan.
pub fn pair_halves<A: LazyIntegrator, B: LazyIntegrator<Rule = A::Rule>>(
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
    both.0.halves().zip(both.1.halves()).collect()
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
    B: LazyIntegrator<Rule = A::Rule>,
    C: LazyIntegrator<Rule = A::Rule>,
{
    let n = ncores.min(order.len());
    let mut all = (
        Lazy::new(a, n, order.len()),
        (Lazy::new(b, n, order.len()), Lazy::new(c, n, order.len())),
    );
    drive_here(p, order, ncores, &mut all);
    let (x, (y, z)) = (all.0.halves(), (all.1.0.halves(), all.1.1.halves()));
    x.zip(y).zip(z).map(|((x, y), z)| (x, y, z)).collect()
}
