//! selscan's iHH12 rules (v3.2.0, `IHH12::calc_ehh_unidirection`,
//! stats/ihh12.cpp:150-271), Torres et
//! al. (2018): iHS's integral of a haplotype homozygosity with the two most
//! common haplotypes joined, as H12 joins them in a window.
//!
//! At each step from the core, the haplotypes fall into families: those that
//! agree from the core through the step (so the core's two alleles at the
//! core itself). With c the family sizes, t1 and t2 the two largest, and n
//! the haplotypes, EHH = sum c(c-1) / n(n-1) and EHH12 = (sum c(c-1) +
//! 2 t1 t2) / n(n-1): 1 at the core. With --alt, EHH12 = (sum c² + 2 t1 t2)
//! / n² (`Norm`). EHH12 is integrated as iHS's EHH is
//! (trapezoids, `Distance`, the gap scale); iHH12 is the sum of both sides.
//!
//! In order, from the core outwards, as selscan:
//! - EHH12 at or below the cutoff: stop, the locus is written (:173-176;
//!   selscan 2.1-3.0.1 stopped on EHH of all haplotypes instead);
//! - the sequence end: the locus is not written (unless --trunc-ok);
//! - a gap of more than `max_gap_bp` before the next site: not written;
//! - integrate the site (the gap scale applied once); every haplotype
//!   distinct, or physical distance from the core at or beyond
//!   --max-extend: stop, written.

use super::ihs::Distance;
use super::steps::Lengths;
use super::sums::Stepwise;
use super::{
    Extent, Gaps, Homozygosity, LazyIntegrator, Norm, Now, Reach, Steps, with_distance,
    with_homozygosity,
};
use crate::incremental::{LargestFamilies, PairsTop};
use crate::panel::Panel;
use crate::scan::{Half, Locus, Statistic, halves};
use crate::schedule::Teams;

/// iHH12 scan parameters.
#[derive(Clone, Copy, Debug)]
pub struct Ihh12Params {
    /// Stop once EHH12 is at or below this.
    pub cutoff: f64,
    /// How far a curve may extend, in bp (as `Params::max_extend_bp`);
    /// `UNLIMITED`: no bound.
    pub max_extend_bp: u64,
    /// `--gap-scale` and `--max-gap`.
    pub gaps: Gaps,
    /// `--alt`: EHH from squared group frequencies (`Norm`).
    pub alt: bool,
}

/// iHH12: one curve per side, in `ihh1_left` and `ihh1_right` (`ihh0_*`
/// are 0); one compiled scan for each distance, as iHS.
impl Statistic for Ihh12Params {
    type Out = Locus;
    type Half = Half;
    const TEAMS: Option<Teams> = Some(Teams::ELEVEN);
    fn grouped(&self) -> bool {
        true
    }

    fn reach(&self) -> Reach {
        Reach::bp(self.max_extend_bp)
    }

    fn side(&self, p: &Panel, order: &[usize], ncores: usize) -> Vec<Half> {
        let params = *self;
        with_homozygosity!(params.alt, |hom| {
            with_distance!(p, |distance| {
                halves(
                    p,
                    order,
                    ncores,
                    &Ihh12 {
                        params,
                        extent: Extent::new(params.max_extend_bp),
                        distance,
                        hom,
                    },
                )
            })
        })
    }
}

/// iHH12's integrator; `D` is what a step measures and `H` how EHH12 is
/// formed from pairs, as for iHS.
pub struct Ihh12<D: Distance, H: Homozygosity> {
    pub params: Ihh12Params,
    /// The max-extend test from the parameters, built once per scan.
    pub extent: Extent,
    pub distance: D,
    pub hom: H,
}

/// One core in one direction.
pub struct Ihh12Core {
    pub ihh12: f64,
    /// EHH12 since the last change.
    ehh12: f64,
    /// EHH12 from its pairs (`Norm`, over every haplotype).
    norm: Norm,
    /// The max-extend cap's base (`Extent`).
    base: u64,
    first: u32,
    last: u32,
    done: bool,
    /// The range ended before a stop (without --trunc-ok), or a gap over
    /// --max-gap was crossed.
    pub truncated: bool,
}

impl<D: Distance, H: Homozygosity> Ihh12<D, H> {
    #[inline]
    fn run_to(&self, core: &mut Ihh12Core, b: usize, steps: &Lengths) {
        core.ihh12 += core.ehh12 * steps.span(core.last as usize, b);
        core.last = b as u32;
    }

    #[inline]
    fn out_of_reach(&self, p: &Panel, core: &Ihh12Core, site: usize) -> bool {
        self.extent.reached(p.pos[site], core.base)
    }

    /// The core stops at `step`, after integrating it: written, unless it
    /// crossed a gap over --max-gap on the way.
    #[inline]
    fn stop_at(&self, core: &mut Ihh12Core, step: usize, steps: &Steps<Lengths>) {
        core.done = true;
        core.truncated = self
            .params
            .gaps
            .cut(steps, core.first as usize, step, false);
    }
}

impl<D: Distance, H: Homozygosity> LazyIntegrator for Ihh12<D, H> {
    type Core = Ihh12Core;
    type Half = Half;
    type Rule = LargestFamilies;
    type Curve = Stepwise;
    /// What the distance needs, and the position in bp for --max-gap.
    type At = (D::At, u64);

    #[inline]
    fn at(&self, p: &Panel, site: usize) -> (D::At, u64) {
        self.distance.point(p, site)
    }

    #[inline]
    fn length(&self, prev: (D::At, u64), here: (D::At, u64)) -> f64 {
        self.distance.step(prev.0, here.0, &self.params.gaps)
    }

    #[inline]
    fn barrier(&self, prev: (D::At, u64), here: (D::At, u64)) -> bool {
        self.params.gaps.crosses(prev.1, here.1)
    }

    #[inline]
    fn done(&self, core: &Ihh12Core) -> bool {
        core.done
    }

    /// EHH12 is 1 at the core (its two alleles are the two families,
    /// joined), so the cutoff cannot stop a core there.
    fn begin(&self, p: &Panel, site: usize, step: usize) -> Ihh12Core {
        Ihh12Core {
            ihh12: 0.0,
            ehh12: 1.0,
            norm: Norm::new::<H>(p.m as u64),
            base: self.extent.base(p.pos[site]),
            first: step as u32,
            last: step as u32,
            done: false,
            truncated: true,
        }
    }

    /// New families at `step`: the constant stretch before it, then this
    /// step's trapezoid, then the stops.
    #[inline(always)]
    fn change(&self, p: &Panel, core: &mut Ihh12Core, site: usize, now: &Now<Self>) {
        let (step, steps) = (now.step, &now.steps.along);
        let PairsTop { pairs, top } = now.pairs;
        self.run_to(core, step - 1, steps);
        // Σc(c-1) + 2 t1 t2, or with --alt Σc² + 2 t1 t2 (selscan's
        // squared and binomial terms reduce to it, ihh12.cpp:100-142).
        let ehh12 = core.norm.ratio::<H>(pairs + top[0] as u64 * top[1] as u64);
        core.ihh12 += 0.5 * (core.ehh12 + ehh12) * steps.step(step);
        core.ehh12 = ehh12;
        core.last = step as u32;
        // No pair agrees any more: every haplotype is distinct.
        if ehh12 <= self.params.cutoff || pairs == 0 || self.out_of_reach(p, core, site) {
            self.stop_at(core, step, now.steps);
        }
    }

    #[inline]
    fn reached(&self, p: &Panel, core: &Ihh12Core, _step: usize, site: usize) -> bool {
        self.out_of_reach(p, core, site)
    }

    fn stop(&self, core: &mut Ihh12Core, now: &Now<Self>) {
        self.run_to(core, now.step, &now.steps.along);
        self.stop_at(core, now.step, now.steps);
    }

    fn finish(&self, core: &mut Ihh12Core, now: &Now<Self>) {
        self.run_to(core, now.step, &now.steps.along);
        core.truncated = self
            .params
            .gaps
            .cut(now.steps, core.first as usize, now.step, true);
    }

    /// (iHH12 of this side, 0, truncated): iHH12 has one curve.
    #[inline]
    fn result(&self, core: &Ihh12Core) -> Half {
        (core.ihh12, 0.0, core.truncated)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::integrate::UNLIMITED;
    use crate::testutil::{
        brute_ihh12, close, every_path_follows_the_map, many_threads, map_panels, on_a_map,
        over_groups, random_panel,
    };

    #[test]
    fn ihh12_scan_matches_brute_force() {
        scan_equals_brute_force();
    }

    #[test]
    fn ihh12_along_a_map_matches_brute_force() {
        let _serial = many_threads();
        let mut written = 0;
        for &(seed, m, nsites) in map_panels() {
            let p = on_a_map(random_panel(seed, m, nsites));
            for (max_extend_bp, scale, max_gap, trunc) in [
                (UNLIMITED, f64::INFINITY, None, true),
                (300_000, 20_000.0, None, false),
                (2_000_000, 20_000.0, Some(48_000), true),
            ] {
                for alt in [false, true] {
                    let prm = Ihh12Params {
                        cutoff: 0.05,
                        max_extend_bp,
                        gaps: Gaps::new(scale, max_gap).with_trunc_ok(trunc),
                        alt,
                    };
                    let what = format!("m {m}, reach {max_extend_bp}, scale {scale}, alt {alt}");
                    let want = brute_ihh12(&p, &prm);
                    let want = (&want[..], &prm.gaps);
                    written += every_path_follows_the_map(&p, &prm, want, |l| *l, &what);
                }
            }
        }
        assert!(written > 500, "{written}");
    }

    #[test]
    fn grouped_ihh12_scan_matches_brute_force() {
        over_groups(scan_equals_brute_force);
    }

    fn scan_equals_brute_force() {
        // As XP-EHH's: gaps up to 50 kb, so the gap scale and --max-gap bite.
        for (seed, m) in [(1, 8), (2, 12), (3, 30), (4, 70)] {
            let p = random_panel(seed, m, 80);
            // The last two with --trunc-ok.
            for ((max_extend_bp, gap_scale_bp, max_gap_bp, trunc), alt) in [
                (UNLIMITED, f64::INFINITY, None, false),
                (300_000, 20_000.0, None, false),
                (2_000_000, 20_000.0, Some(48_000), false),
                (UNLIMITED, f64::INFINITY, None, true),
                (2_000_000, 20_000.0, Some(48_000), true),
            ]
            .into_iter()
            .flat_map(|r| [(r, false), (r, true)])
            {
                let prm = Ihh12Params {
                    cutoff: 0.05,
                    max_extend_bp,
                    gaps: Gaps::new(gap_scale_bp, max_gap_bp).with_trunc_ok(trunc),
                    alt,
                };
                let n = p.nsites();
                let got = prm.scan_range(&p, 0, n, 0, n);
                let want = brute_ihh12(&p, &prm);
                for (s, (g, w)) in got.iter().zip(&want).enumerate() {
                    let ok = g.truncated == w.truncated
                        && (g.truncated
                            || close(g.ihh1_left, w.ihh1_left)
                                && close(g.ihh1_right, w.ihh1_right));
                    assert!(
                        ok,
                        "seed {seed}, m {m}, extend {max_extend_bp}, max_gap {max_gap_bp:?}, \
                         trunc {trunc}, alt {alt}, \
                         site {s}: {:?} vs {:?}",
                        (g.ihh1_left, g.ihh1_right, g.truncated),
                        (w.ihh1_left, w.ihh1_right, w.truncated)
                    );
                    assert_eq!((g.ihh0_left, g.ihh0_right), (0.0, 0.0));
                }
                // Something is written; with --alt EHH12 never falls below
                // (n + 2) / n², so on these small panels every curve may
                // reach a gap or an end first.
                assert!(
                    alt || got.iter().any(|l| !l.truncated),
                    "seed {seed}, m {m}, extend {max_extend_bp}, trunc {trunc}, alt {alt}"
                );
            }
        }
    }
}
