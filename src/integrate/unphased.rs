//! selscan's unphased iHS and nSL (v3.2.0, `IHS::calc_ehh_unidirection_unphased`,
//! stats/ihs.cpp:73-428; Szpiech 2024).
//!
//! Individuals, not haplotypes: the panel's haplotypes 2i and 2i+1 are
//! individual i, whose genotype at a site is their alleles' sum (0, 1, 2;
//! their order is not read). A core's individuals fall into three classes by
//! genotype at the core; at each step they are grouped by their genotypes
//! from the core on (`IncrementalGeno` counts the pairs that agree, by
//! class). For the homozygous classes k = 0 (ancestral) and 2 (derived):
//! EHH_k is the pairs within class k that agree over its pairs, and the
//! complement cEHH_k the pairs that agree among the individuals not in class
//! k, over theirs. Each is integrated as iHS's EHH is (trapezoids, the
//! distance, the gap scale); iHH_k with iHS's per-class freeze (none for
//! nSL), ciHH_k always. The locus's scores are ihs_k = log10(iHH_k /
//! ciHH_k), written in selscan's ihh1 (k = 2) and ihh0 (k = 0) columns, and
//! the statistic ihs_2 when ihs_2 > ihs_0, otherwise -ihs_0.
//!
//! In order, from the core outwards:
//! - iHS: the EHH of both homozygous classes at or below the cutoff: stop,
//!   written. A class of fewer than two individuals has no pairs and no
//!   curve: it adds half of its first step, and its EHH is tested as its
//!   previous value, 1 before that step and 0 after (:234-246);
//! - the sequence end: not written (unless --trunc-ok);
//! - a gap of more than --max-gap before the next site: not written;
//! - the step (a site where every individual has one genotype splits no
//!   group and is otherwise a step like any other, :300-315): frozen classes
//!   add nothing; then every individual distinct, or iHS: --max-extend
//!   reached (nSL: --max-extend-nsl sites), stop, written.
//!
//! A core is not scored when every individual has one genotype there, or
//! when more than 1 - MAF of them are heterozygous; a locus is not written
//! when any of the four integrals is 0. The complements start at EHH 1,
//! although pairs across the other two classes never agree, and take their
//! value from the groups at the first step (the scan calls `change` there).
//!
//! With --alt every EHH is the squared group frequencies (`Norm`, normaliser
//! n_k² and (n - n_k)², :129-132): a class of one individual has a curve
//! (EHH 1 for ever), so "fewer than two" above becomes "none".
//!
//! A complement's pairs that agree are those of the other two classes, so
//! its integral is the sum of theirs through the core's end, and at the first
//! step the pairs across the two more (`Unphased::end_core`).
//!
//! Along a genetic map one step of selscan's loop is `step_exact`. The lazy
//! scan integrates constant stretches by spans instead, which is exact
//! whenever every complement has an EHH; a core with a complement of fewer
//! than two individuals (binomial; possible only in samples of at most 20
//! individuals at a MAF of 0.05), or of none (--alt), takes every step
//! through `step_exact`.

use super::ihs::{Distance, Genetic};
use super::steps::{Lengths, Whole};
use super::sums::{Exact, Stepwise, sites_fit};
use super::xpehh::SiteSteps;
use super::{
    Gaps, Homozygosity, LazyIntegrator, Limit, Norm, Now, Reach, Steps, decayed_pairs,
    with_distance, with_homozygosity,
};
use crate::families::choose2;
use crate::incremental::Genotypes;
use crate::panel::Panel;
use crate::scan::{Join, Locus, Statistic, halves};
use crate::schedule::Teams;

/// Unphased iHS and nSL scan parameters.
#[derive(Clone, Copy, Debug)]
pub struct UnphasedParams {
    /// iHS: stop once both homozygous classes' EHH is at or below it.
    pub cutoff: f64,
    /// nSL: steps of one site, no cutoff stop, no freeze; iHS otherwise.
    pub nsl: bool,
    /// How far a curve may extend: bp for iHS (`Reach::Bp`), sites for
    /// nSL (`Reach::Sites`), or `Reach::Unbounded`.
    pub extend: Reach,
    /// `--gap-scale` and `--max-gap`.
    pub gaps: Gaps,
    /// A core more than 1 - maf heterozygous is not scored.
    pub maf: f64,
    /// `--alt`: EHH from squared group frequencies (`Norm`).
    pub alt: bool,
}

/// Unphased iHS and nSL: one core's four integrals, each the sum of both
/// sides, in a `Locus`: iHH2 and ciHH2 in `ihh1_left` and `ihh1_right`,
/// iHH0 and ciHH0 in `ihh0_left` and `ihh0_right` (`Locus::unphased`). nSL
/// steps by sites; iHS by the panel's distance, one compiled scan for each.
impl Statistic for UnphasedParams {
    type Out = Locus;
    type Half = UnphasedHalf;
    const TEAMS: Option<Teams> = Some(Teams::ELEVEN);

    fn reach(&self) -> Reach {
        self.extend
    }

    fn side(&self, p: &Panel, order: &[usize], ncores: usize) -> Vec<UnphasedHalf> {
        let params = *self;
        with_homozygosity!(params.alt, |hom| {
            if params.nsl {
                assert!(sites_fit(p), "too many haplotypes and sites for nSL's sums");
                let distance = SiteSteps;
                return halves(
                    p,
                    order,
                    ncores,
                    &Unphased {
                        params,
                        limit: Limit::new(params.extend),
                        distance,
                        hom,
                    },
                );
            }
            with_distance!(p, |distance| {
                halves(
                    p,
                    order,
                    ncores,
                    &Unphased {
                        params,
                        limit: Limit::new(params.extend),
                        distance,
                        hom,
                    },
                )
            })
        })
    }
}

/// One direction of the unphased scan: (iHH, ciHH) of the two homozygous
/// classes, and whether the curve was truncated.
pub type UnphasedHalf = ([f64; 2], [f64; 2], bool);

/// Totals over both sides, right plus left as selscan adds them.
impl Join for UnphasedHalf {
    type Out = Locus;
    #[inline]
    fn join(r: UnphasedHalf, l: UnphasedHalf) -> Locus {
        Locus::unphased(
            [r.0[0] + l.0[0], r.1[0] + l.1[0]],
            [r.0[1] + l.0[1], r.1[1] + l.1[1]],
            r.2 || l.2,
        )
    }
}

/// Individual i's genotype at `site`: the sum of haplotypes 2i and 2i+1.
#[inline]
pub fn genotype(p: &Panel, site: usize, i: usize) -> u8 {
    p.allele(site, 2 * i) + p.allele(site, 2 * i + 1)
}

/// The individuals with genotype 0, 1, 2 at `site`.
pub fn genotype_counts(p: &Panel, site: usize) -> [u32; 3] {
    let n = p.m / 2;
    let het = p.hets(site);
    let two = (p.n1[site] - het) / 2;
    [n as u32 - het - two, het, two]
}

/// Whether every individual has one genotype at `site` (for tests). Allele
/// counts tell all but one case: n alleles 1 of 2n can be n heterozygotes.
pub fn one_genotype(p: &Panel, site: usize) -> bool {
    let (n1, n) = (p.n1[site], (p.m / 2) as u32);
    n1 == 0 || n1 == 2 * n || (n1 == n && genotype_counts(p, site)[1] == n)
}

/// The integrator; `D` is what a step measures (iHS: `Physical` or
/// `Genetic`; nSL: `SiteSteps`).
pub struct Unphased<D: Distance, H: Homozygosity> {
    pub params: UnphasedParams,
    /// The max-extend test from the parameters, built once per scan.
    limit: Limit<D>,
    pub distance: D,
    /// How EHH is formed from pairs (`--alt`: `Squared`).
    pub hom: H,
}

impl UnphasedParams {
    /// Whether a core with these individuals of each genotype is scored: not
    /// all of one, nor more than 1 - maf of them heterozygous.
    fn scores(&self, genotypes: [u64; 3]) -> bool {
        let n: u64 = genotypes.iter().sum();
        !genotypes.contains(&n) && genotypes[1] as f64 / n as f64 <= 1.0 - self.maf
    }
}

/// One core in one direction. Index 0 is the homozygous-ancestral class
/// (genotype 0), index 1 the homozygous-derived one (genotype 2).
pub struct UnphasedCore {
    /// iHH and complement iHH of each class, once its curve has ended.
    ihh: [f64; 2],
    cihh: [f64; 2],
    /// Individuals by genotype.
    genotypes: [u32; 3],
    /// The pairs at which each class's EHH is at or below the cutoff; 0
    /// for a class without an EHH, whose curve ends at its first step.
    decayed: [i64; 2],
    /// The max-extend cap's base (`Limit`).
    base: u64,
    first: u32,
    /// Whether each class's own curve goes on. Its pairs count for the
    /// other's complement until the core is done.
    open: [bool; 2],
    done: bool,
    /// The range ended before a stop (without --trunc-ok), a gap over
    /// --max-gap was crossed, or the core is not scored.
    truncated: bool,
}

/// How the pairs of a class of `n` individuals give its EHH.
fn whole<H: Homozygosity>(n: u32) -> Option<Whole> {
    Norm::new::<H>(n as u64).whole::<H>()
}

impl<D: Distance<Curve = Exact>, H: Homozygosity> Unphased<D, H> {
    /// Class `k`'s own curve ends at `now`.
    #[inline]
    fn end(&self, core: &mut UnphasedCore, k: usize, now: &Now<Self>) {
        let end = now.end(core.first, 2 * k, now.pairs[2 * k]);
        let along = &now.steps.along;
        core.ihh[k] = along.integral(whole::<H>(core.genotypes[2 * k]), end);
        core.open[k] = false;
    }

    /// The core ends at `now`, and with it the complements' curves. Twice a
    /// complement's integral over pairs is the sum of the other two classes';
    /// but its EHH starts at 1, as if the pairs across those agreed too, all
    /// of which are lost at the first step.
    fn end_core(&self, core: &mut UnphasedCore, now: &Now<Self>, at_end: bool) {
        for k in 0..2 {
            if core.open[k] {
                self.end(core, k, now);
            }
        }
        let first = core.first as usize;
        let along = &now.steps.along;
        let step = along.x((first + 1).min(now.step)) - along.x(first);
        for k in 0..2 {
            let others = [1, 2 - 2 * k];
            let [a, b] = others.map(|c| core.genotypes[c]);
            let mut end = now.end(core.first, 1, now.pairs[others[0]] + now.pairs[others[1]]);
            let across = (a as u128 * b as u128).wrapping_mul(step);
            end.area = others.iter().fold(across, |sum, &c| {
                sum.wrapping_add(now.end(core.first, c, 0).area)
            });
            core.cihh[k] = along.integral(whole::<H>(a + b), end);
        }
        core.done = true;
        let gaps = &self.params.gaps;
        core.truncated = gaps.cut(now.steps, first, now.step, at_end);
    }
}

impl<D: Distance<Curve = Exact>, H: Homozygosity> LazyIntegrator for Unphased<D, H> {
    type Core = UnphasedCore;
    type Half = UnphasedHalf;
    type Rule = Genotypes;
    type Curve = Exact;
    /// What the distance needs, and the position in bp (--max-gap).
    type At = (D::At, u64);
    const UNIT: u64 = D::UNIT;

    #[inline]
    fn at(&self, p: &Panel, site: usize) -> Self::At {
        self.distance.point(p, site)
    }

    #[inline]
    fn length(&self, prev: Self::At, here: Self::At) -> u128 {
        self.distance.length(prev, here, &self.params.gaps)
    }

    #[inline]
    fn barrier(&self, prev: Self::At, here: Self::At) -> bool {
        self.params.gaps.crosses(prev.1, here.1)
    }

    #[inline]
    fn done(&self, core: &UnphasedCore) -> bool {
        core.done
    }

    fn begin(&self, p: &Panel, site: usize, step: usize) -> UnphasedCore {
        let genotypes = genotype_counts(p, site);
        UnphasedCore {
            ihh: [0.0; 2],
            cihh: [0.0; 2],
            decayed: [genotypes[0], genotypes[2]].map(|n| {
                if whole::<H>(n).is_some() {
                    decayed_pairs::<H>(n as u64, self.params.cutoff)
                } else {
                    0
                }
            }),
            genotypes,
            base: self.limit.base(p, step, site),
            first: step as u32,
            open: [true; 2],
            done: !self.params.scores(genotypes.map(u64::from)),
            truncated: true,
        }
    }

    /// The stops, after integrating the step: iHS where both classes' EHH is
    /// at or below the cutoff, either where every individual is distinct.
    #[inline(always)]
    fn change(&self, p: &Panel, core: &mut UnphasedCore, site: usize, now: &Now<Self>) {
        for k in 0..2 {
            let below = now.pairs[2 * k] as i64 <= core.decayed[k];
            if !D::SITES && core.open[k] && below {
                self.end(core, k, now);
            }
        }
        if core.open == [false; 2]
            || now.pairs == [0; 3]
            || self.limit.reached(p, now.step, site, core.base)
        {
            self.end_core(core, now, false);
        }
    }

    /// iHS: where a class's curve falls to the cutoff. nSL, and iHS with
    /// --alt: where a class's last pair goes, which may be the core's.
    #[inline]
    fn until(&self, core: &UnphasedCore, _pairs: [u64; 3]) -> [u64; 3] {
        let last_pair = (D::SITES || H::SQUARED) as u64;
        let decayed = |k: usize| {
            if D::SITES || !core.open[k] {
                0
            } else {
                (core.decayed[k] + 1) as u64
            }
        };
        let [mut until, own] = [[last_pair; 3], [decayed(0), 0, decayed(1)]];
        for (until, own) in until.iter_mut().zip(own) {
            *until = own.max(*until);
        }
        until
    }

    #[inline]
    fn reached(&self, p: &Panel, core: &UnphasedCore, step: usize, site: usize) -> bool {
        self.limit.reached(p, step, site, core.base)
    }

    fn stop(&self, core: &mut UnphasedCore, now: &Now<Self>) {
        self.end_core(core, now, false);
    }

    fn finish(&self, core: &mut UnphasedCore, now: &Now<Self>) {
        self.end_core(core, now, true);
    }

    fn result(&self, core: &UnphasedCore) -> UnphasedHalf {
        (core.ihh, core.cihh, core.truncated)
    }
}

/// One core in one direction along a genetic map. Index 0 is the homozygous-ancestral class
/// (genotype 0), index 1 the homozygous-derived one (genotype 2).
pub struct MapCore {
    /// iHH and complement iHH of each class.
    pub ihh: [f64; 2],
    pub cihh: [f64; 2],
    /// selscan's curr_ehh / normalizer: each class's EHH as last updated
    /// (NaN for a class without one, binomial fewer than two), and prev_ehh,
    /// what the next step integrates from.
    v: [f64; 2],
    prev: [f64; 2],
    /// The complements' EHH (selscan's prev_cehh), 1 at the core.
    cv: [f64; 2],
    /// Each class's EHH from its pairs, and its complement's (`Norm`, of
    /// n_k and n - n_k individuals).
    norm: [Norm; 2],
    cnorm: [Norm; 2],
    /// The same as divisors (`step_binomial`): infinite for a class without
    /// an EHH.
    over: [f64; 2],
    cover: [f64; 2],
    /// The max-extend cap's base (`Limit`).
    base: u64,
    first: u32,
    last: u32,
    done: bool,
    /// Some complement has no EHH (binomial: fewer than two individuals):
    /// every step exact.
    exact: bool,
    /// The range ended before a stop (without --trunc-ok), a gap over
    /// --max-gap was crossed, or the core is not scored.
    pub truncated: bool,
}

impl<H: Homozygosity> Unphased<Genetic, H> {
    /// One step of selscan's loop at length `d`; `pairs` (by class 0, 1, 2)
    /// where the families changed, None where they did not.
    #[inline]
    fn step_exact(&self, c: &mut MapCore, d: f64, pairs: Option<[u64; 3]>) {
        let cutoff = self.params.cutoff;
        // The class EHH and the complements' after this step.
        let (new_v, new_cv) = match pairs {
            Some([p0, p1, p2]) => (
                // Read only where defined.
                [c.norm[0].ratio::<H>(p0), c.norm[1].ratio::<H>(p2)],
                [
                    c.cnorm[0].ratio::<H>(p1 + p2),
                    c.cnorm[1].ratio::<H>(p0 + p1),
                ],
            ),
            None => (c.v, c.cv),
        };
        for k in 0..2 {
            if c.prev[k] > cutoff {
                if c.norm[k].defined() {
                    c.v[k] = new_v[k];
                    c.ihh[k] += (c.v[k] + c.prev[k]) * 0.5 * d;
                    c.prev[k] = c.v[k];
                } else {
                    c.ihh[k] += c.prev[k] * 0.5 * d;
                    c.prev[k] = 0.0;
                }
            }
            if c.cnorm[k].defined() {
                c.cihh[k] += (new_cv[k] + c.cv[k]) * 0.5 * d;
                c.cv[k] = new_cv[k];
            } else {
                c.cihh[k] += c.cv[k] * 0.5 * d;
                c.cv[k] = 0.0;
            }
        }
    }

    /// `step_exact` with `pairs`, for a core whose complements both have an
    /// EHH (binomial). A class of fewer than two individuals has no pairs
    /// and an infinite normaliser here (`MapCore::over`), so its EHH is
    /// 0 from its first step on, as `step_exact` has it.
    #[inline(always)]
    fn step_binomial(&self, c: &mut MapCore, d: f64, [p0, p1, p2]: [u64; 3]) {
        // Counts are below 2^63, and a signed conversion is one instruction.
        let f = |pairs: u64| pairs as i64 as f64;
        let ehh = [f(p0) / c.over[0], f(p2) / c.over[1]];
        let cehh = [f(p1 + p2) / c.cover[0], f(p0 + p1) / c.cover[1]];
        for k in 0..2 {
            if c.prev[k] > self.params.cutoff {
                c.ihh[k] += (ehh[k] + c.prev[k]) * 0.5 * d;
                c.prev[k] = ehh[k];
            }
            c.cihh[k] += (cehh[k] + c.cv[k]) * 0.5 * d;
        }
        c.cv = cehh;
    }

    /// Steps `last+1 ..= b`, none of which changes the core's families (the
    /// first step always does: the scan calls `change` there).
    #[inline]
    fn run_to(&self, c: &mut MapCore, b: usize, steps: &Lengths) {
        let a = c.last as usize;
        if a >= b {
            return;
        }
        if c.exact {
            for k in a + 1..=b {
                self.step_exact(c, steps.step(k), None);
            }
        } else {
            // A curve not frozen adds its EHH over every step, a frozen one
            // nothing; a class of fewer than two (prev 0) nothing after its
            // first step.
            let span = steps.span(a, b);
            for k in 0..2 {
                if c.prev[k] > self.params.cutoff {
                    c.ihh[k] += c.prev[k] * span;
                }
                c.cihh[k] += c.cv[k] * span;
            }
        }
        c.last = b as u32;
    }

    /// Whether the core is at or past its reach at panel `site`, step
    /// `step`.
    #[inline]
    fn out_of_reach(&self, p: &Panel, c: &MapCore, step: usize, site: usize) -> bool {
        self.limit.reached(p, step, site, c.base)
    }

    /// iHS's stop: both classes' EHH at or below the cutoff; a class of
    /// fewer than two has none, and its previous value is tested (selscan
    /// 3.2.0, B11), 1 before its first step and 0 after.
    #[inline]
    fn decayed(&self, c: &MapCore) -> bool {
        let ehh = |k: usize| {
            if c.norm[k].defined() {
                c.v[k]
            } else {
                c.prev[k]
            }
        };
        (0..2).all(|k| ehh(k) <= self.params.cutoff)
    }

    #[inline]
    fn stop_at(&self, c: &mut MapCore, step: usize, steps: &Steps<Lengths>) {
        c.done = true;
        c.truncated = self.params.gaps.cut(steps, c.first as usize, step, false);
    }
}

impl<H: Homozygosity> LazyIntegrator for Unphased<Genetic, H> {
    type Core = MapCore;
    type Half = UnphasedHalf;
    type Rule = Genotypes;
    type Curve = Stepwise;
    /// What the distance needs, and the position in bp (--max-gap).
    type At = (<Genetic as Distance>::At, u64);

    #[inline]
    fn at(&self, p: &Panel, site: usize) -> Self::At {
        self.distance.point(p, site)
    }

    #[inline]
    fn length(&self, prev: Self::At, here: Self::At) -> f64 {
        self.distance.step(prev.0, here.0, &self.params.gaps)
    }

    #[inline]
    fn barrier(&self, prev: Self::At, here: Self::At) -> bool {
        self.params.gaps.crosses(prev.1, here.1)
    }

    #[inline]
    fn done(&self, c: &MapCore) -> bool {
        c.done
    }

    fn begin(&self, p: &Panel, site: usize, step: usize) -> MapCore {
        let [n0, het, n2] = genotype_counts(p, site).map(|x| x as u64);
        let n = n0 + het + n2;
        let norm = [Norm::new::<H>(n0), Norm::new::<H>(n2)];
        let cnorm = [Norm::new::<H>(n - n0), Norm::new::<H>(n - n2)];
        let over = |n: u64| {
            if n >= 2 {
                choose2(n) as f64
            } else {
                f64::INFINITY
            }
        };
        let mut c = MapCore {
            ihh: [0.0; 2],
            cihh: [0.0; 2],
            // 1, or 0/0 = NaN for a class without an EHH, as selscan's.
            v: norm.map(|x| if x.defined() { 1.0 } else { f64::NAN }),
            prev: [1.0; 2],
            cv: [1.0; 2],
            norm,
            cnorm,
            over: [n0, n2].map(over),
            cover: [n - n0, n - n2].map(over),
            base: self.limit.base(p, step, site),
            first: step as u32,
            last: step as u32,
            done: false,
            exact: cnorm.iter().any(|x| !x.defined()),
            truncated: true,
        };
        // (The decay test cannot stop a core before its first step: every EHH
        // is 1.)
        c.done = !self.params.scores([n0, het, n2]);
        c
    }

    #[inline(always)]
    fn change(&self, p: &Panel, c: &mut MapCore, site: usize, now: &Now<Self>) {
        let (step, steps) = (now.step, &now.steps.along);
        let pairs = now.pairs;
        self.run_to(c, step - 1, steps);
        let d = steps.step(step);
        let decayed = if H::SQUARED || c.exact {
            self.step_exact(c, d, Some(pairs));
            self.decayed(c)
        } else {
            self.step_binomial(c, d, pairs);
            let cutoff = self.params.cutoff;
            c.prev[0] <= cutoff && c.prev[1] <= cutoff
        };
        c.last = step as u32;
        let [p0, p1, p2] = pairs;
        if p0 | p1 | p2 == 0 || self.out_of_reach(p, c, step, site) || decayed {
            self.stop_at(c, step, now.steps);
        }
    }

    #[inline]
    fn reached(&self, p: &Panel, c: &MapCore, step: usize, site: usize) -> bool {
        self.out_of_reach(p, c, step, site)
    }

    fn stop(&self, c: &mut MapCore, now: &Now<Self>) {
        self.run_to(c, now.step, &now.steps.along);
        self.stop_at(c, now.step, now.steps);
    }

    fn finish(&self, c: &mut MapCore, now: &Now<Self>) {
        self.run_to(c, now.step, &now.steps.along);
        c.truncated = self
            .params
            .gaps
            .cut(now.steps, c.first as usize, now.step, true);
    }

    fn result(&self, c: &MapCore) -> UnphasedHalf {
        (c.ihh, c.cihh, c.truncated)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::{
        as_by_hand, brute_unphased, every_path_follows_the_map, many_threads, map_panels, on_a_map,
        random_panel,
    };

    /// Unphased iHS along a map: `MapCore`, by spans and step by step (the
    /// small panels have complements of one individual and of none).
    #[test]
    fn unphased_ihs_along_a_map_matches_brute_force() {
        let _serial = many_threads();
        let (mut written, mut exact) = (0, 0);
        for &(seed, m, nsites) in map_panels() {
            let p = on_a_map(random_panel(seed, m, nsites));
            exact += (0..p.nsites())
                .map(|s| genotype_counts(&p, s))
                .filter(|k| k[1] + k[2] == 1 || k[0] + k[1] == 1)
                .count();
            for (extend, scale, max_gap, trunc) in [
                (Reach::Unbounded, f64::INFINITY, None, true),
                (Reach::Bp(300_000), 20_000.0, None, false),
                (Reach::Bp(2_000_000), 20_000.0, Some(48_000), true),
            ] {
                for alt in [false, true] {
                    let prm = UnphasedParams {
                        cutoff: 0.05,
                        nsl: false,
                        extend,
                        gaps: Gaps::new(scale, max_gap).with_trunc_ok(trunc),
                        maf: 0.0,
                        alt,
                    };
                    let what = format!("m {m}, {extend:?}, scale {scale}, alt {alt}");
                    let want = brute_unphased(&p, &prm);
                    // Not written: what it holds is no one's.
                    let holds = |l: &Locus| {
                        let none = Locus {
                            truncated: true,
                            ..Locus::default()
                        };
                        if l.truncated { none } else { *l }
                    };
                    let want = (&want[..], &prm.gaps);
                    written += every_path_follows_the_map(&p, &prm, want, holds, &what);
                }
            }
        }
        assert!(written > 500 && exact > 10, "{written} {exact}");
    }

    #[test]
    fn unphased_scan_matches_selscans_loop() {
        // Small samples: complements of one individual (the exact path),
        // classes of fewer than two, one-genotype sites (MAF 0 keeps them).
        let mut seen = [0usize; 3];
        for (seed, m) in [(1, 8), (2, 12), (3, 30), (4, 40), (5, 70)] {
            let p = random_panel(seed, m, 80);
            // The last three with --trunc-ok.
            for ((nsl, extend, gap_scale_bp, max_gap_bp, maf, trunc), alt) in [
                (false, Reach::Unbounded, f64::INFINITY, None, 0.0, false),
                (false, Reach::Bp(300_000), 20_000.0, None, 0.05, false),
                (
                    false,
                    Reach::Bp(2_000_000),
                    20_000.0,
                    Some(48_000),
                    0.2,
                    false,
                ),
                (true, Reach::Sites(5), f64::INFINITY, None, 0.0, false),
                (true, Reach::Sites(20), 20_000.0, Some(48_000), 0.05, false),
                (false, Reach::Unbounded, f64::INFINITY, None, 0.0, true),
                (
                    false,
                    Reach::Bp(2_000_000),
                    20_000.0,
                    Some(48_000),
                    0.2,
                    true,
                ),
                (true, Reach::Unbounded, 20_000.0, Some(48_000), 0.05, true),
            ]
            .into_iter()
            .flat_map(|r| [(r, false), (r, true)])
            {
                let prm = UnphasedParams {
                    cutoff: 0.05,
                    nsl,
                    extend,
                    gaps: Gaps::new(gap_scale_bp, max_gap_bp).with_trunc_ok(trunc),
                    alt,
                    maf,
                };
                let n = p.nsites();
                let got = prm.scan_range(&p, 0, n, 0, n);
                let want = brute_unphased(&p, &prm);
                for (s, (g, w)) in got.iter().zip(&want).enumerate() {
                    let ok = match (g.unphased_scores(), w.truncated) {
                        (None, true) => true,
                        (Some(_), false) => as_by_hand(g, w, &prm.gaps),
                        // Not truncated, but an integral of 0: not written.
                        (None, false) => g.truncated == w.truncated,
                        _ => false,
                    };
                    assert!(
                        ok,
                        "seed {seed}, m {m}, nsl {nsl}, {extend:?}, gap {max_gap_bp:?}, trunc {trunc}, alt {alt}, \
                         site {s}: {:?} vs {:?}",
                        (
                            g.ihh1_left,
                            g.ihh1_right,
                            g.ihh0_left,
                            g.ihh0_right,
                            g.truncated
                        ),
                        (
                            w.ihh1_left,
                            w.ihh1_right,
                            w.ihh0_left,
                            w.ihh0_right,
                            w.truncated
                        )
                    );
                    if g.unphased_scores().is_some() {
                        seen[0] += 1;
                    }
                }
                let core_exact = (0..n).any(|c| {
                    let k = genotype_counts(&p, c);
                    let all = k.iter().sum::<u32>();
                    !k.contains(&all) && (all - k[0] < 2 || all - k[2] < 2)
                });
                seen[1] += core_exact as usize;
                seen[2] += (0..n).any(|s| one_genotype(&p, s)) as usize;
            }
        }
        assert!(
            seen.iter().all(|&x| x > 0),
            "written, exact cores, one-genotype sites: {seen:?}"
        );
    }
}
