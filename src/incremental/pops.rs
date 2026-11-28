//! XP-EHH and XP-nSL: pairs within each of two populations and pooled.

use super::{AtomicSums, Rule};
use crate::families::choose2;
use crate::pbwt::TwoPops;
use crate::team::{Prefix, Split, Totals};

/// Haplotypes `0..split` are the first population (`Panel::split`), the
/// rest the second. A family can hold both, so a core keeps the pairs that
/// agree within the first population, within the second, and over both
/// pooled; a split takes z x o pairs of each, counted with prefix counts of
/// each population along the previous order. For XP-EHH, whose EHH of a
/// population is over all its haplotypes, whatever their allele at the core.
pub struct Pops;

impl Pops {
    /// The pairs a split of `[left, right)` loses: [first, second, pooled].
    #[inline(always)]
    fn lost(left: usize, right: usize, pre: &Prefix) -> [u64; 3] {
        let o = (pre.ones[right] - pre.ones[left]) as u64;
        let z = (right - left) as u64 - o;
        let oa = (pre.first_ones[right] - pre.first_ones[left]) as u64;
        let za = (pre.first[right] - pre.first[left]) as u64 - oa;
        [za * oa, (z - za) * (o - oa), z * o]
    }
}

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
    fn take(
        state: &mut [u64; 3],
        _class: impl FnOnce() -> usize,
        left: usize,
        right: usize,
        pre: &Prefix,
    ) {
        let lost = Pops::lost(left, right, pre);
        for (s, l) in state.iter_mut().zip(lost) {
            *s -= l;
        }
    }

    #[inline(always)]
    fn read_state(state: &mut [u64; 3], _c: usize, _d: &[u32]) -> [u64; 3] {
        *state
    }
}

impl Split for Pops {
    type Sums = [u64; 3];
    type Core = AtomicSums<3>;
    type Local = [u64; 3];
    type Part = ();
    type Alphabet = TwoPops;

    fn core() -> AtomicSums<3> {
        AtomicSums::new()
    }

    fn open(core: &AtomicSums<3>, t: Totals) {
        core.store(Pops::state(t));
    }

    #[inline(always)]
    fn split(
        _core: &AtomicSums<3>,
        local: &mut [u64; 3],
        _class: usize,
        left: usize,
        right: usize,
        pre: &Prefix,
    ) {
        for (s, l) in local.iter_mut().zip(Pops::lost(left, right, pre)) {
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
