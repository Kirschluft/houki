//! The eager scan: every active core integrated at every step, from a
//! `PairEngine`'s pair counts. The lazy scan (`drive.rs`) gives the same to
//! rounding; this one stays for the trace build, whose work trace describes
//! the family walk, and as the oracle of the lazy one.

use super::Half;
use crate::counters;
use crate::engine::{FamilyWalk, PairEngine};
use crate::integrate::ihs::{Distance, Ihs};
use crate::integrate::{Homozygosity, Integrator};
use crate::panel::{Panel, row_allele};
use crate::trace::{self, Stop};

/// Scan one direction. `order[j]` is the panel site visited at step j, so
/// passing a reversed order gives the left extension, and passing a slice of
/// the panel scans just that range. Only the first `ncores` steps are cores;
/// later steps only extend them, and the scan stops once all are done.
/// The result is indexed by STEP, not by panel site, so the caller maps back
/// through `order`.
///
/// The scan may start at the first core: families for a core c depend only on
/// sites from c on, and a fresh PBWT sorts by those sites just as one started
/// earlier would. Block order can differ, but each pair count is a sum of
/// integers, so results are bit-identical.
///
/// `E` computes the pair counts (src/engine.rs); every engine gives the same.
pub fn scan_direction<I: Integrator, E: PairEngine>(
    p: &Panel,
    order: &[usize],
    ncores: usize,
    integ: &I,
) -> Vec<I::Core> {
    let m = p.m;
    let nsites = order.len();

    let ncores = ncores.min(nsites);
    // Core j is created at step j, so cores[j] exists whenever step > j.
    let mut cores: Vec<I::Core> = Vec::with_capacity(ncores);

    let mut engine = E::new(m);

    let mut lo = 0usize; // oldest still-integrating core, in step coordinates
    trace::scan_start(ncores);
    // Where an extension from `c_step` to `step` ended, for the trace.
    let end = |c_step: usize, step: usize, why: Stop| {
        let (c, s) = (order[c_step], order[step]);
        let kb = (p.pos[s].abs_diff(p.pos[c])) as f64 / 1000.0;
        trace::core_end(c_step, step - c_step, kb, p.n1[c] as f64 / m as f64, why);
    };
    let mut last = 0usize;

    for step in 0..nsites {
        // Retire cores that are done.
        while lo < ncores && lo < step && integ.done(&cores[lo]) {
            lo += 1;
        }
        if lo == ncores {
            break; // every core is done; the rest is overlap
        }
        let site = order[step];
        let row = p.row(site);
        last = step;

        engine.advance(
            step,
            lo,
            ncores,
            move |hap| row_allele(row, hap),
            p.n1[site] as usize,
            |c, hap| integ.class(p, order[c], hap),
        );
        counters::pbwt_update();

        if step < ncores {
            cores.push(integ.begin(p, site));
            trace::core_start(step);
        }

        if trace::ENABLED {
            let top = step.min(ncores);
            let done = (lo..top).filter(|&c| integ.done(&cores[c])).count();
            trace::window(step + 1 - lo, done);
        }

        // ---- Descend the threshold, extending each active core ----
        for c_step in (lo..=step).rev() {
            engine.descend_to(c_step);

            if c_step == step || c_step >= ncores {
                continue; // the core site itself (EHH = 1), or not a core
            }
            let core_site = order[c_step];
            if integ.done(&cores[c_step]) {
                continue;
            }

            // Every family shares its class at the core, so one lookup per
            // family splits the pairs by class.
            let (pairs, families) = engine.pairs(|hap| integ.class(p, core_site, hap));
            counters::core_sites(1, families);
            counters::core_read();
            trace::core_site(c_step, families);
            integ.extend(p, &mut cores[c_step], core_site, site, pairs);
            if trace::ENABLED && integ.done(&cores[c_step]) {
                let reached = p.pos[site].abs_diff(p.pos[core_site]) >= integ.reach();
                end(
                    c_step,
                    step,
                    if reached {
                        Stop::MaxExtend
                    } else {
                        Stop::Cutoff
                    },
                );
            }
        }
    }
    if trace::ENABLED {
        // Cores the range ended on before they were done.
        for (c_step, core) in cores.iter().enumerate().skip(lo) {
            if !integ.done(core) {
                end(c_step, last, Stop::End);
            }
        }
    }

    cores
}

/// One direction of iHS in the trace build (`trace::ENABLED`): the work
/// trace describes the family walk (its splits come from the walk's
/// boundary insertions), so a trace build keeps that engine, and with it
/// eager integration.
pub(crate) fn trace_halves<D: Distance, H: Homozygosity>(
    p: &Panel,
    order: &[usize],
    ncores: usize,
    ihs: &Ihs<D, H>,
) -> Vec<Half> {
    scan_direction::<_, FamilyWalk>(p, order, ncores, ihs)
        .iter()
        .map(|c| ihs.eager_half(c))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::incremental::Incremental;
    use crate::integrate::UNLIMITED;
    use crate::integrate::ihs::Params;
    use crate::integrate::with_distance;
    use crate::integrate::{Binomial, Gaps};
    use crate::scan::{Direction, Locus, Statistic};
    use crate::testutil::{ihs_params, random_panel};

    /// `Statistic::scan_range` of iHS, integrating every core at every step
    /// with engine `E`.
    fn scan_range_eager<D: Distance, E: PairEngine>(
        p: &Panel,
        lo_ext: usize,
        hi_ext: usize,
        rep_start: usize,
        rep_end: usize,
        params: Params,
        distance: D,
    ) -> Vec<Locus> {
        let ihs = Ihs {
            params,
            extent: crate::integrate::Extent::new(params.max_extend_bp),
            distance,
            hom: Binomial,
        };
        let side = |dir: Direction| -> Vec<Half> {
            let order = dir.order(lo_ext, hi_ext, rep_start, rep_end);
            scan_direction::<_, E>(p, &order, rep_end - rep_start, &ihs)
                .iter()
                .map(|c| ihs.eager_half(c))
                .collect()
        };
        params.join_sides(side(Direction::Right), side(Direction::Left))
    }

    /// Lazy integration sums each constant stretch as EHH times its length,
    /// so it differs from the eager sum only in rounding.
    #[test]
    fn lazy_integration_matches_eager_to_rounding() {
        let rel = |a: f64, b: f64| (a - b).abs() <= 1e-12 * a.abs().max(b.abs());
        for (seed, m, nsites) in [(11, 8, 300), (12, 30, 400), (13, 70, 400), (14, 200, 300)] {
            let mut p = random_panel(seed, m, nsites);
            for genetic in [false, true] {
                // An uneven map, so genetic steps differ from physical ones.
                p.genetic = genetic.then(|| {
                    let mut g = 0.0;
                    p.coord
                        .iter()
                        .enumerate()
                        .map(|(i, _)| {
                            g += 0.01 + 0.03 * ((i * 7919) % 13) as f64;
                            g
                        })
                        .collect()
                });
                for (max_extend_bp, gap_scale_bp, max_gap_bp) in [
                    (UNLIMITED, f64::INFINITY, None),
                    (300_000, 20_000.0, None),
                    (2_000_000, 50_000.0, Some(40_000)),
                ] {
                    let prm = Params {
                        gaps: Gaps::new(gap_scale_bp, max_gap_bp),
                        alt: false,
                        ..ihs_params(max_extend_bp)
                    };
                    let n = p.nsites();
                    // Chunk-like ranges too: cores in the middle, overlap around.
                    for (lo, hi, rs, re) in [(0, n, 0, n), (0, n, n / 3, 2 * n / 3)] {
                        let lazy = prm.scan_range(&p, lo, hi, rs, re);
                        let eager = with_distance!(p, |distance| {
                            scan_range_eager::<_, Incremental>(&p, lo, hi, rs, re, prm, distance)
                        });
                        // A locus past a gap over --max-gap is truncated, and
                        // its partial integrals are not used.
                        for (i, (a, b)) in lazy.iter().zip(&eager).enumerate() {
                            let ok = a.truncated == b.truncated
                                && (max_gap_bp.is_some() && a.truncated
                                    || rel(a.ihh1_left, b.ihh1_left)
                                        && rel(a.ihh1_right, b.ihh1_right)
                                        && rel(a.ihh0_left, b.ihh0_left)
                                        && rel(a.ihh0_right, b.ihh0_right));
                            assert!(
                                ok,
                                "seed {seed}, m {m}, map {genetic}, max_extend {max_extend_bp}, \
                                 gap {gap_scale_bp}, range {rs}..{re}, core {i}"
                            );
                        }
                    }
                }
            }
        }
    }
}
