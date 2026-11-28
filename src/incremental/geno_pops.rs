//! Unphased XP-EHH and XP-nSL: pairs of individuals within each of two
//! populations and pooled.

use super::{AtomicSums, Rule};
use crate::families::choose2;
use crate::pbwt::IndividualPops;
use crate::team::{Prefix, Split, Totals};

/// `Pops` over individuals (`Genotypes`' alphabet): individuals below half
/// of `Panel::split` are the first population, the rest the second. A core
/// keeps the pairs that agree in genotype from the core on within the first
/// population, within the second, and pooled, whatever their genotype at
/// the core; a family split into n0, n1, n2 individuals of each genotype
/// loses n0 n1 + n0 n2 + n1 n2 pairs of each.
pub struct GenotypePops;

impl GenotypePops {
    /// The pairs a split of `[left, right)` loses: [first, second, pooled].
    #[inline(always)]
    fn lost(left: usize, right: usize, pre: &Prefix) -> [u64; 3] {
        let diff = |v: &[u32]| (v[right] - v[left]) as u64;
        let (n, n1, n2) = ((right - left) as u64, diff(pre.ones), diff(pre.twos));
        let (a, a1, a2) = (diff(pre.first), diff(pre.first_ones), diff(pre.first_twos));
        let across = |n: u64, n1: u64, n2: u64| {
            let n0 = n - n1 - n2;
            n0 * n1 + n0 * n2 + n1 * n2
        };
        [
            across(a, a1, a2),
            across(n - a, n1 - a1, n2 - a2),
            across(n, n1, n2),
        ]
    }
}

impl Rule for GenotypePops {
    type State = [u64; 3];

    /// A new core: pairs that agree at its own site, within the genotypes.
    fn state(t: Totals) -> [u64; 3] {
        let within = |n: usize, n1: usize, n2: usize| {
            [n - n1 - n2, n1, n2]
                .map(|x| choose2(x as u64))
                .iter()
                .sum()
        };
        [
            within(t.first, t.first_ones, t.first_twos),
            within(t.n - t.first, t.ones - t.first_ones, t.twos - t.first_twos),
            within(t.n, t.ones, t.twos),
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
        let lost = GenotypePops::lost(left, right, pre);
        for (s, l) in state.iter_mut().zip(lost) {
            *s -= l;
        }
    }

    #[inline(always)]
    fn read_state(state: &mut [u64; 3], _c: usize, _d: &[u32]) -> [u64; 3] {
        *state
    }
}

impl Split for GenotypePops {
    type Sums = [u64; 3];
    type Core = AtomicSums<3>;
    type Local = [u64; 3];
    type Part = ();
    type Alphabet = IndividualPops;

    fn core() -> AtomicSums<3> {
        AtomicSums::new()
    }

    fn open(core: &AtomicSums<3>, t: Totals) {
        core.store(GenotypePops::state(t));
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
        for (s, l) in local.iter_mut().zip(GenotypePops::lost(left, right, pre)) {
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
    use crate::families::choose2;
    use crate::incremental::IncrementalGenoPops;
    use crate::testutil::columns;

    /// Pairs within each population and pooled, by definition: group the
    /// individuals (haplotypes 2i, 2i+1) by their genotypes from the core's
    /// step through `k`; `split` individuals are the first population.
    fn brute(x: &[Vec<u8>], split: usize, c: usize, k: usize) -> [u64; 3] {
        let n = x[0].len() / 2;
        let mut groups: std::collections::HashMap<Vec<u8>, [u64; 2]> = Default::default();
        for i in 0..n {
            let key: Vec<u8> = x[c..=k]
                .iter()
                .map(|col| col[2 * i] + col[2 * i + 1])
                .collect();
            groups.entry(key).or_default()[(i >= split) as usize] += 1;
        }
        let mut s = [0; 3];
        for [a, b] in groups.values() {
            s[0] += choose2(*a);
            s[1] += choose2(*b);
            s[2] += choose2(a + b);
        }
        s
    }

    #[test]
    fn genotype_population_pairs_equal_brute_force() {
        for (seed, n) in [(1, 2), (2, 6), (3, 20), (4, 35), (5, 65)] {
            let x = columns(seed, 2 * n, 40);
            let (mut p, order) = super::super::tests::panel_of(&x);
            for split in [1, n / 3, n / 2, n - 1] {
                let split = split.max(1);
                p.split = Some(2 * split);
                for (ncores, lag) in [(40, 40), (40, 6), (15, 40)] {
                    let mut e = IncrementalGenoPops::for_panel(&p);
                    for k in 0..x.len() {
                        let lo = k.saturating_sub(lag);
                        e.advance(&p, &order, k, lo, ncores);
                        for c in lo..(k + 1).min(ncores) {
                            assert_eq!(
                                e.sums(c).0,
                                brute(&x, split, c, k),
                                "n {n}, split {split}, step {k}, core {c}"
                            );
                        }
                    }
                }
            }
        }
    }
}
