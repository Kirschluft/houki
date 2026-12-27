//! Unphased iHS and nSL: pairs by the core's genotype, over individuals.

use super::{AtomicSums, Rule};
use crate::families::choose2;
use crate::panel::Panel;
use crate::pbwt::Individuals;
use crate::team::{Prefix, Split, Totals};

/// The PBWT runs over individuals (haplotypes 2i and 2i+1 of the panel are
/// individual i, their alleles' sum its genotype 0, 1 or 2), and a core's
/// classes are the genotypes at its own site. A family splits into up to
/// three parts at a step; with n0, n1, n2 the genotypes in it, it loses
/// n0 n1 + n0 n2 + n1 n2 pairs from its class. The split walk is the same:
/// a family is visited once, by its first change boundary, whatever the
/// alphabet.
///
/// A family's class is its first individual's two alleles as they lie in the
/// core's row (0 to 3), not their sum: a core counts both ways to be
/// heterozygous apart, each modulo 2^64, and `sums` joins them.
pub struct Genotypes;

/// The pairs by genotype of a core's four counts.
#[inline(always)]
fn sums([p0, a, b, p2]: [u64; 4]) -> [u64; 3] {
    [p0, a.wrapping_add(b), p2]
}

impl Rule for Genotypes {
    /// Pairs that agree within each class, all heterozygous ones at first
    /// in the second.
    type State = [u64; 4];

    fn state(t: Totals) -> [u64; 4] {
        [t.n - t.ones - t.twos, t.ones, 0, t.twos].map(|n| choose2(n as u64))
    }

    #[inline(always)]
    fn apply(state: &mut [u64; 4], class: impl FnOnce() -> usize, lost: u64) {
        let s = &mut state[class() & 3];
        *s = s.wrapping_sub(lost);
    }

    #[inline(always)]
    fn read_state(state: &mut [u64; 4], _c: usize, _d: &[u32]) -> [u64; 3] {
        sums(*state)
    }
}

impl Split for Genotypes {
    type Sums = [u64; 3];
    type Core = AtomicSums<4>;
    type Local = [u64; 4];
    type Part = ();
    type Alphabet = Individuals;
    type Lost = u64;

    /// n0 n1 + n0 n2 + n1 n2.
    #[inline(always)]
    fn lost(left: usize, right: usize, pre: &Prefix) -> u64 {
        let n1 = (pre.ones[right] - pre.ones[left]) as u64;
        let n2 = (pre.twos[right] - pre.twos[left]) as u64;
        let n0 = (right - left) as u64 - n1 - n2;
        n0 * n1 + n0 * n2 + n1 * n2
    }

    /// The two alleles of the family's first individual at the core.
    #[inline(always)]
    fn class(p: &Panel, core_site: usize, i: usize) -> usize {
        p.alleles_across(core_site, i) as usize
    }

    fn core() -> AtomicSums<4> {
        AtomicSums::new()
    }

    fn open(core: &AtomicSums<4>, t: Totals) {
        core.store(Genotypes::state(t));
    }

    #[inline(always)]
    fn split(_core: &AtomicSums<4>, local: &mut [u64; 4], class: usize, lost: u64) {
        local[class] += lost;
    }

    fn flush(core: &AtomicSums<4>, local: [u64; 4]) {
        core.subtract(local);
    }

    fn read(core: &AtomicSums<4>, _c: usize, _d: &[u32]) -> [u64; 3] {
        sums(core.load())
    }
}

#[cfg(test)]
mod tests {
    use crate::engine::LazyEngine;
    use crate::families::choose2;
    use crate::incremental::IncrementalGeno;
    use crate::testutil::columns;

    #[test]
    fn genotype_pairs_equal_brute_force() {
        // Individuals 2i, 2i+1; classes by the core's genotype.
        for (seed, n) in [(1, 1), (2, 3), (3, 20), (4, 35), (5, 65)] {
            let h = columns(seed, 2 * n, 40);
            let (p, order) = crate::incremental::tests::panel_of(&h);
            let g = |col: &Vec<u8>, i: usize| (col[2 * i] + col[2 * i + 1]) as usize;
            for (ncores, lag) in [(40, 40), (40, 6), (15, 40)] {
                let mut e = IncrementalGeno::for_panel(&p);
                for k in 0..h.len() {
                    let lo = k.saturating_sub(lag);
                    e.advance(&p, &order, k, lo, ncores);
                    for c in lo..(k + 1).min(ncores) {
                        let mut groups: std::collections::HashMap<Vec<usize>, u64> =
                            Default::default();
                        for i in 0..n {
                            let key: Vec<usize> = h[c..=k].iter().map(|col| g(col, i)).collect();
                            *groups.entry(key).or_default() += 1;
                        }
                        let mut want = [0u64; 3];
                        for (key, size) in groups {
                            want[key[0]] += choose2(size);
                        }
                        assert_eq!(e.sums(c).0, want, "n {n}, step {k}, core {c}");
                    }
                }
            }
        }
    }
}
