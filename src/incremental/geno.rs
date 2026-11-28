//! Unphased iHS and nSL: pairs by the core's genotype, over individuals.

use super::{AtomicSums, Rule};
use crate::families::choose2;
use crate::integrate::unphased::genotype;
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
pub struct Genotypes;

impl Genotypes {
    /// The pairs a split of `[left, right)` loses.
    #[inline(always)]
    fn lost(left: usize, right: usize, pre: &Prefix) -> u64 {
        let n1 = (pre.ones[right] - pre.ones[left]) as u64;
        let n2 = (pre.twos[right] - pre.twos[left]) as u64;
        let n0 = (right - left) as u64 - n1 - n2;
        n0 * n1 + n0 * n2 + n1 * n2
    }
}

impl Rule for Genotypes {
    /// Pairs that agree within each class (core genotype 0, 1, 2).
    type State = [u64; 3];

    fn state(t: Totals) -> [u64; 3] {
        [t.n - t.ones - t.twos, t.ones, t.twos].map(|n| choose2(n as u64))
    }

    #[inline(always)]
    fn take(
        state: &mut [u64; 3],
        class: impl FnOnce() -> usize,
        left: usize,
        right: usize,
        pre: &Prefix,
    ) {
        let k = class();
        state[k] -= Genotypes::lost(left, right, pre);
    }

    #[inline(always)]
    fn read_state(state: &mut [u64; 3], _c: usize, _d: &[u32]) -> [u64; 3] {
        *state
    }
}

impl Split for Genotypes {
    type Sums = [u64; 3];
    type Core = AtomicSums<3>;
    type Local = [u64; 3];
    type Part = ();
    type Alphabet = Individuals;

    /// The core's genotype of the family's first individual (the unphased
    /// integrator's class).
    #[inline(always)]
    fn class(p: &Panel, core_site: usize, i: usize) -> usize {
        genotype(p, core_site, i) as usize
    }

    fn core() -> AtomicSums<3> {
        AtomicSums::new()
    }

    fn open(core: &AtomicSums<3>, t: Totals) {
        core.store(Genotypes::state(t));
    }

    #[inline(always)]
    fn split(
        _core: &AtomicSums<3>,
        local: &mut [u64; 3],
        class: usize,
        left: usize,
        right: usize,
        pre: &Prefix,
    ) {
        local[class] += Genotypes::lost(left, right, pre);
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
