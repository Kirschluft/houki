//! selscan's nSL rules (v3.2.0, the phased loop `calc_ehh_unidirection`,
//! stats/ihs.cpp:470-768): iHS's integral with each step counted as one site
//! instead of its distance, and stopped by sites instead of by decay.
//!
//! What differs from iHS (`ihs.rs`):
//! - a step is one site, scaled by min(1, gap_scale / gap in bp) as iHS's
//!   steps are (:646-652); no genetic map;
//! - no EHH cutoff at all (:719-733): no joint stop, and no allele freezes,
//!   so both integrate until the curve ends (selscan 2.1-3.0.1 froze each
//!   allele at the cutoff, as iHS does);
//! - a core stops once every haplotype is unique (:750) or `max_extend`
//!   sites out (:758), both tested after the site is integrated; a core that
//!   reaches a sequence end first (unless --trunc-ok), or crosses a gap over
//!   --max-gap (:662-669), is not reported, as in iHS.
//!
//! With --alt each allele's EHH is its squared group frequencies (`Norm`).
//!
//! selscan's `--max-extend-nsl` of 0 or less means the chromosome's length in
//! bp, compared against a count of sites; positions are distinct and
//! sorted, so no extension reaches it, and houki's 0 = unlimited is the same.

use super::{Binomial, Gaps, Homozygosity, LazyIntegrator, Norm, Reach, Steps, with_homozygosity};
use crate::panel::Panel;
use crate::scan::{Half, Locus, Statistic, halves};
use crate::schedule::Teams;

/// selscan's --max-extend-nsl default, in sites.
pub const DEFAULT_MAX_EXTEND_NSL: usize = 100;

/// nSL scan parameters.
#[derive(Clone, Copy, Debug)]
pub struct NslParams {
    /// Sites a curve may extend from its core; None = unlimited.
    pub max_extend_sites: Option<usize>,
    /// `--gap-scale` and `--max-gap`.
    pub gaps: Gaps,
    /// `--alt`: EHH from squared group frequencies (`Norm`).
    pub alt: bool,
}

/// nSL: one compiled scan whatever the map, which nSL does not use.
impl Statistic for NslParams {
    type Out = Locus;
    type Half = Half;
    const TEAMS: Option<Teams> = Some(Teams::CACHE);
    const GROUPED: bool = true;

    fn reach(&self) -> Reach {
        match self.max_extend_sites {
            Some(k) => Reach::Sites(k),
            None => Reach::Unbounded,
        }
    }

    fn side(&self, p: &Panel, order: &[usize], ncores: usize) -> Vec<Half> {
        let params = *self;
        with_homozygosity!(params.alt, |hom| halves(
            p,
            order,
            ncores,
            &Nsl { params, hom }
        ))
    }
}

/// nSL's per-core integrator: class = allele at the core, as iHS. `H`
/// forms EHH from pairs (`--alt`: `Squared`).
pub struct Nsl<H: Homozygosity = Binomial> {
    pub params: NslParams,
    pub hom: H,
}

/// One core in one direction: the mean shared-haplotype length of each
/// allele so far, in sites (selscan names them ihh1 and ihh0 in its output).
pub struct NslCore {
    pub sl1: f64,
    pub sl0: f64,
    /// EHH since the last change.
    ehh1: f64,
    ehh0: f64,
    /// Each allele's EHH from its pairs (`Norm`).
    norm1: Norm,
    norm0: Norm,
    /// The core's own step, for the max-extend stop, and the step integrated
    /// through.
    first: u32,
    last: u32,
    done: bool,
    pub truncated: bool,
}

impl<H: Homozygosity> Nsl<H> {
    /// Integrate the constant EHH through step `b`.
    #[inline]
    fn run_to(&self, core: &mut NslCore, b: usize, steps: &Steps) {
        let span = steps.span(core.last as usize, b);
        core.sl1 += core.ehh1 * span;
        core.sl0 += core.ehh0 * span;
        core.last = b as u32;
    }

    /// The core stops at `step`: reported, unless its curve crossed a gap
    /// over --max-gap on the way.
    #[inline]
    fn stop_at(&self, core: &mut NslCore, step: usize, steps: &Steps) {
        core.done = true;
        core.truncated = self
            .params
            .gaps
            .cut(steps, core.first as usize, step, false);
    }

    #[inline]
    fn out_of_reach(&self, core: &NslCore, step: usize) -> bool {
        self.params
            .max_extend_sites
            .is_some_and(|k| step - core.first as usize >= k)
    }
}

impl<H: Homozygosity> LazyIntegrator for Nsl<H> {
    type Core = NslCore;
    type Half = Half;
    type Pairs = [u64; 2];
    type Engine = crate::incremental::Incremental;
    /// Position in bp: the gap scaling divides bp by bp, as selscan does.
    type At = u64;

    #[inline]
    fn at(&self, p: &Panel, site: usize) -> u64 {
        p.pos[site]
    }

    #[inline]
    fn step(&self, prev: u64, here: u64) -> f64 {
        self.params.gaps.site(prev, here)
    }

    const BARRIERS: bool = true;

    #[inline]
    fn barrier(&self, prev: u64, here: u64) -> bool {
        self.params.gaps.crosses(prev, here)
    }

    #[inline]
    fn done(&self, core: &NslCore) -> bool {
        core.done
    }

    fn begin(&self, p: &Panel, site: usize, step: usize) -> NslCore {
        let n1 = p.n1[site] as u64;
        let n0 = p.m as u64 - n1;
        NslCore {
            sl1: 0.0,
            sl0: 0.0,
            ehh1: 1.0,
            ehh0: 1.0,
            norm1: Norm::new::<H>(n1),
            norm0: Norm::new::<H>(n0),
            first: step as u32,
            last: step as u32,
            done: false,
            truncated: true,
        }
    }

    /// New pair counts at `step`: the constant stretch before it, this step's
    /// trapezoid, then the stops selscan tests after integrating a site.
    #[inline(always)]
    fn change(
        &self,
        _p: &Panel,
        core: &mut NslCore,
        step: usize,
        _site: usize,
        [s0, s1]: [u64; 2],
        steps: &Steps,
    ) {
        self.run_to(core, step - 1, steps);
        let (ehh1, ehh0) = (core.norm1.ehh::<H>(s1), core.norm0.ehh::<H>(s0));
        let dist = steps.step(step);
        core.sl1 += 0.5 * (core.ehh1 + ehh1) * dist;
        core.sl0 += 0.5 * (core.ehh0 + ehh0) * dist;
        core.ehh1 = ehh1;
        core.ehh0 = ehh0;
        core.last = step as u32;
        // No pair agrees any more: every haplotype is unique.
        if (s0 == 0 && s1 == 0) || self.out_of_reach(core, step) {
            self.stop_at(core, step, steps);
        }
    }

    #[inline]
    fn reached(&self, _p: &Panel, core: &NslCore, step: usize, _site: usize) -> bool {
        self.out_of_reach(core, step)
    }

    fn stop(&self, core: &mut NslCore, step: usize, steps: &Steps) {
        self.run_to(core, step, steps);
        self.stop_at(core, step, steps);
    }

    fn finish(&self, core: &mut NslCore, step: usize, steps: &Steps) {
        self.run_to(core, step, steps);
        core.truncated = self.params.gaps.cut(steps, core.first as usize, step, true);
    }

    #[inline]
    fn result(&self, core: &NslCore) -> Half {
        (core.sl1, core.sl0, core.truncated)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::incremental::{GroupedUse, Grouping};
    use crate::testutil::{brute_nsl, close, random_panel};

    #[test]
    fn nsl_core_stays_small() {
        assert_eq!(std::mem::size_of::<NslCore>(), 64);
    }

    #[test]
    fn a_step_is_one_site_scaled_over_gaps() {
        let nsl = Nsl {
            params: NslParams {
                max_extend_sites: Some(100),
                gaps: Gaps::new(20_000.0, None),
                alt: false,
            },
            hom: Binomial,
        };
        assert_eq!(nsl.step(1_000, 21_000), 1.0);
        assert_eq!(nsl.step(1_000, 41_000), 0.5);
        assert_eq!(nsl.step(41_000, 1_000), 0.5);
        let off = Nsl {
            params: NslParams {
                gaps: Gaps::off(),
                alt: false,
                ..nsl.params
            },
            hom: Binomial,
        };
        assert_eq!(off.step(0, 10_000_000), 1.0);
    }

    #[test]
    fn nsl_scan_matches_brute_force() {
        scan_equals_brute_force();
    }

    #[test]
    fn grouped_nsl_scan_matches_brute_force() {
        // Over groups of haplotypes to the end, and left on the way.
        for leave in [0, 3] {
            let grouping = Grouping {
                leave,
                ..Grouping::ON
            };
            grouping.with(scan_equals_brute_force);
            let used = GroupedUse::take();
            assert!(used.tasks > 0 && (used.left > 0) == (leave > 0));
        }
    }

    fn scan_equals_brute_force() {
        // Few haplotypes reach "all unique" within a few sites; many do not.
        for (seed, m) in [(1, 8), (2, 12), (3, 30), (4, 70)] {
            let p = random_panel(seed, m, 80);
            // Gaps are up to 50 kb, so a 20 kb scale shortens many steps.
            for gap_scale_bp in [f64::INFINITY, 20_000.0] {
                // The last two with --trunc-ok.
                for ((max_extend_sites, max_gap_bp, trunc), alt) in [
                    (None, None, false),
                    (Some(1), None, false),
                    (Some(5), None, false),
                    (Some(20), None, false),
                    (Some(5), Some(40_000), false),
                    (Some(20), Some(40_000), false),
                    (None, None, true),
                    (Some(20), Some(40_000), true),
                ]
                .into_iter()
                .flat_map(|r| [(r, false), (r, true)])
                {
                    let prm = NslParams {
                        max_extend_sites,
                        gaps: Gaps::new(gap_scale_bp, max_gap_bp).with_trunc_ok(trunc),
                        alt,
                    };
                    let n = p.nsites();
                    let got = prm.scan_range(&p, 0, n, 0, n);
                    let want = brute_nsl(&p, &prm);
                    for (s, (g, w)) in got.iter().zip(&want).enumerate() {
                        let ok = g.truncated == w.truncated
                            && (max_gap_bp.is_some() && g.truncated
                                || close(g.ihh1_left, w.ihh1_left)
                                    && close(g.ihh1_right, w.ihh1_right)
                                    && close(g.ihh0_left, w.ihh0_left)
                                    && close(g.ihh0_right, w.ihh0_right));
                        assert!(
                            ok,
                            "seed {seed}, m {m}, gap {gap_scale_bp}, \
                             max {max_extend_sites:?}, max_gap {max_gap_bp:?}, trunc {trunc}, alt {alt}, \
                             site {s}"
                        );
                    }
                    // Not every core may end at an edge, or the test is empty.
                    assert!(max_gap_bp.is_some() || got.iter().any(|l| !l.truncated));
                }
            }
        }
    }
}
