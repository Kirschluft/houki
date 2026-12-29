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

use super::sums::{Curve, Exact, sites_fit};
use super::{Binomial, Gaps, Homozygosity, LazyIntegrator, Norm, Now, Reach, with_homozygosity};
use crate::incremental::{Alleles, NONE};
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
    const TEAMS: Option<Teams> = Some(Teams::ELEVEN);
    const TEAMS_FOR_MANY_GROUPS: bool = true;
    fn grouped(&self) -> bool {
        true
    }

    fn reach(&self) -> Reach {
        match self.max_extend_sites {
            Some(k) => Reach::Sites(k),
            None => Reach::Unbounded,
        }
    }

    fn side(&self, p: &Panel, order: &[usize], ncores: usize) -> Vec<Half> {
        assert!(sites_fit(p), "too many haplotypes and sites for nSL's sums");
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
/// allele, in sites (selscan names them ihh1 and ihh0 in its output).
pub struct NslCore {
    /// By allele.
    curves: [Exact; 2],
    /// Each allele's EHH from its pairs (`Norm`).
    norm: [Norm; 2],
    /// The core's own step, for the max-extend stop.
    first: u32,
    done: bool,
    truncated: bool,
}

impl<H: Homozygosity> Nsl<H> {
    /// The core stops at `now`: reported, unless its curve crossed a gap
    /// over --max-gap on the way (or it is `at_end` of the range).
    fn stop_at(&self, core: &mut NslCore, now: &Now<Self>, at_end: bool) {
        for k in 0..2 {
            let end = now.end(core.first, k, now.pairs[k]);
            core.curves[k].end::<H>(&now.steps.along, core.norm[k], end);
        }
        core.done = true;
        let gaps = &self.params.gaps;
        core.truncated = gaps.cut(now.steps, core.first as usize, now.step, at_end);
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
    type Rule = Alleles;
    type Curve = Exact;
    /// Position in bp: the gap scaling divides bp by bp, as selscan does.
    type At = u64;

    #[inline]
    fn at(&self, p: &Panel, site: usize) -> u64 {
        p.pos[site]
    }

    #[inline]
    fn length(&self, prev: u64, here: u64) -> u128 {
        self.params.gaps.site_length(prev, here)
    }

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
        NslCore {
            curves: [Exact::new(1.0); 2],
            norm: [p.m as u64 - n1, n1].map(Norm::new::<H>),
            first: step as u32,
            done: false,
            truncated: true,
        }
    }

    /// The stops selscan tests after integrating a site.
    #[inline(always)]
    fn change(&self, _p: &Panel, core: &mut NslCore, _site: usize, now: &Now<Self>) {
        // No pair agrees any more: every haplotype is unique.
        if now.pairs == [0, 0] || self.out_of_reach(core, now.step) {
            self.stop_at(core, now, false);
        }
    }

    /// Where an allele's last pair goes.
    #[inline]
    fn until(&self, _core: &NslCore, pairs: [u64; 2]) -> [u64; 2] {
        pairs.map(|n| if n > 0 { 1 } else { NONE })
    }

    #[inline]
    fn reached(&self, _p: &Panel, core: &NslCore, step: usize, _site: usize) -> bool {
        self.out_of_reach(core, step)
    }

    fn stop(&self, core: &mut NslCore, now: &Now<Self>) {
        self.stop_at(core, now, false);
    }

    fn finish(&self, core: &mut NslCore, now: &Now<Self>) {
        self.stop_at(core, now, true);
    }

    #[inline]
    fn result(&self, core: &NslCore) -> Half {
        let [sl0, sl1] = core.curves.map(|c| c.integral());
        (sl1, sl0, core.truncated)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::integrate::sums::ONE;
    use crate::testutil::{as_by_hand, brute_nsl, over_groups, random_panel};

    #[test]
    fn nsl_core_stays_small() {
        assert_eq!(std::mem::size_of::<NslCore>(), 40);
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
        assert_eq!(nsl.length(1_000, 21_000), ONE);
        assert_eq!(nsl.length(1_000, 41_000), ONE / 2);
        assert_eq!(nsl.length(41_000, 1_000), ONE / 2);
        // 20,000 / 30,000, to the nearest 2^-52.
        assert_eq!(nsl.length(0, 30_000), (2 * ONE + 1) / 3);
        let off = Nsl {
            params: NslParams {
                gaps: Gaps::off(),
                alt: false,
                ..nsl.params
            },
            hom: Binomial,
        };
        assert_eq!(off.length(0, 10_000_000), ONE);
    }

    #[test]
    fn nsl_scan_matches_brute_force() {
        scan_equals_brute_force();
    }

    #[test]
    fn grouped_nsl_scan_matches_brute_force() {
        over_groups(scan_equals_brute_force);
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
                        let ok = as_by_hand(g, w, &prm.gaps);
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
