//! XP-EHH and XP-nSL: pairs within each of two populations and pooled.

use super::{AtomicSums, Engine, GroupRule, Rule};
use crate::families::choose2;
use crate::panel::Panel;
use crate::pbwt::TwoPops;
use crate::scan::{Members, drive_by_width};
use crate::team::{Prefix, Split, Totals};

/// Haplotypes `0..split` are the first population (`Panel::split`), the
/// rest the second. A family can hold both, so a core keeps the pairs that
/// agree within the first population, within the second, and over both
/// pooled; a split takes z x o pairs of each, counted with prefix counts of
/// the first population along the new order. For XP-EHH, whose EHH of a
/// population is over all its haplotypes, whatever their allele at the core.
pub struct Pops;

impl Rule for Pops {
    type State = [u64; 3];

    /// A new core: pairs that agree at its own site, within the alleles.
    fn state(t: Totals) -> [u64; 3] {
        let within = |n: usize, ones: usize| choose2((n - ones) as u64) + choose2(ones as u64);
        [
            within(t.first, t.first_ones),
            within(t.n - t.first, t.ones - t.first_ones),
            within(t.n, t.ones),
        ]
    }

    #[inline(always)]
    fn apply(state: &mut [u64; 3], _class: impl FnOnce() -> usize, lost: [u64; 3]) {
        for (s, l) in state.iter_mut().zip(lost) {
            *s -= l;
        }
    }

    #[inline(always)]
    fn read_state(state: &mut [u64; 3], _c: usize, _d: &[u32]) -> [u64; 3] {
        *state
    }

    /// Over groups of haplotypes where the panel is wide enough.
    fn drive_alone<M: Members<Engine = Engine<Pops>, Pairs = [u64; 3]>>(
        p: &Panel,
        order: &[usize],
        ncores: usize,
        members: &mut M,
    ) {
        drive_by_width(p, order, ncores, members)
    }
}

impl GroupRule for Pops {
    const CLASSES: bool = false;

    #[inline(always)]
    fn lost_of(parts: [u32; 2], first: [u32; 2]) -> [u64; 3] {
        let ([z, o], [za, oa]) = (parts.map(u64::from), first.map(u64::from));
        [za * oa, (z - za) * (o - oa), z * o]
    }

    #[inline(always)]
    fn read_groups(
        state: &mut [u64; 3],
        _c: usize,
        _d: &[u32],
        _weight: impl Fn(usize) -> u32,
    ) -> [u64; 3] {
        *state
    }
}

impl Split for Pops {
    type Sums = [u64; 3];
    type Core = AtomicSums<3>;
    type Local = [u64; 3];
    type Part = ();
    type Alphabet = TwoPops;
    type Lost = [u64; 3];

    /// The pairs a split of `[left, right)` loses: [first, second, pooled].
    #[inline(always)]
    fn lost(left: usize, right: usize, pre: &Prefix) -> [u64; 3] {
        let (ol, or) = (pre.ones[left] as usize, pre.ones[right] as usize);
        let (zl, zr) = (left - ol, right - or);
        let (z, o) = ((zr - zl) as u64, (or - ol) as u64);
        let (za, oa) = (pre.first_of(0, zl, zr), pre.first_of(1, ol, or));
        [za * oa, (z - za) * (o - oa), z * o]
    }

    fn core() -> AtomicSums<3> {
        AtomicSums::new()
    }

    fn open(core: &AtomicSums<3>, t: Totals) {
        core.store(Pops::state(t));
    }

    #[inline(always)]
    fn split(_core: &AtomicSums<3>, local: &mut [u64; 3], _class: usize, lost: [u64; 3]) {
        for (s, l) in local.iter_mut().zip(lost) {
            *s += l;
        }
    }

    fn flush(core: &AtomicSums<3>, local: [u64; 3]) {
        core.subtract(local);
    }

    fn read(core: &AtomicSums<3>, _c: usize, _d: &[u32]) -> [u64; 3] {
        core.load()
    }
}

#[cfg(test)]
mod tests {
    use crate::engine::LazyEngine;
    use crate::incremental::IncrementalPops;
    use crate::testutil::columns;

    /// Pairs within each population and pooled, by definition: group the
    /// haplotypes by their alleles from the core's step through `k`.
    fn brute_pops(x: &[Vec<u8>], split: usize, c: usize, k: usize) -> [u64; 3] {
        let m = x[0].len();
        let mut groups: std::collections::HashMap<Vec<u8>, [u64; 2]> = Default::default();
        for h in 0..m {
            let key: Vec<u8> = x[c..=k].iter().map(|col| col[h]).collect();
            groups.entry(key).or_default()[(h >= split) as usize] += 1;
        }
        let c2 = |n: u64| n * n.saturating_sub(1) / 2;
        let mut s = [0; 3];
        for [a, b] in groups.values() {
            s[0] += c2(*a);
            s[1] += c2(*b);
            s[2] += c2(a + b);
        }
        s
    }

    #[test]
    fn population_pairs_equal_brute_force() {
        for (seed, m) in [(1, 4), (2, 12), (3, 40), (4, 70), (5, 130)] {
            let x = columns(seed, m, 40);
            let (mut p, order) = super::super::tests::panel_of(&x);
            for split in [1, m / 3, m / 2, m - 1] {
                p.split = Some(split);
                for (ncores, lag) in [(40, 40), (40, 6), (15, 40)] {
                    let mut e = IncrementalPops::for_panel(&p);
                    for k in 0..x.len() {
                        let lo = k.saturating_sub(lag);
                        e.advance(&p, &order, k, lo, ncores);
                        // Every live core, the one opened at k included.
                        for c in lo..(k + 1).min(ncores) {
                            let want = brute_pops(&x, split, c, k);
                            assert_eq!(
                                e.sums(c).0,
                                want,
                                "m {m}, split {split}, step {k}, core {c}"
                            );
                        }
                    }
                }
            }
        }
    }
}
