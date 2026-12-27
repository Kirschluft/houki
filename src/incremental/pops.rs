//! XP-EHH and XP-nSL: pairs within each of two populations and pooled.

use super::kept::{opened, term};
use super::{Areas, AtomicSums, Core, GroupRule, Rule, one_class};
use crate::families::choose2;
use crate::panel::Panel;
use crate::pbwt::TwoPops;
use crate::scan::{Members, drive_by_width};
use crate::team::{Prefix, Split, Totals};

/// `Rule` but for the pairs of a new core, for a rule that counts pairs
/// within a first and a second population and pooled. The curves summed are
/// the populations' own; the pooled pairs end them.
macro_rules! two_populations {
    () => {
        type State = [u64; 3];

        #[inline(always)]
        fn apply(state: &mut [u64; 3], _class: usize, lost: [u64; 3]) {
            let ([a, b, both], [x, y, z]) = (*state, lost);
            *state = [a - x, b - y, both - z];
        }

        #[inline(always)]
        fn read_state(state: &mut [u64; 3], _c: usize, _d: &[u32]) -> [u64; 3] {
            *state
        }

        type Sum = [u128; 2];
        type Terms = [u128; 2];
        const ZERO: [u128; 2] = [0; 2];

        fn open_sum(state: &[u64; 3], x: u128) -> [u128; 2] {
            [opened(state[0], x), opened(state[1], x)]
        }

        #[inline(always)]
        fn terms(lost: [u64; 3], twice_mid: u128) -> [u128; 2] {
            [term(lost[0], twice_mid), term(lost[1], twice_mid)]
        }

        #[inline(always)]
        fn add(sum: &mut [u128; 2], _class: usize, terms: [u128; 2]) {
            sum[0] = sum[0].wrapping_add(terms[0]);
            sum[1] = sum[1].wrapping_add(terms[1]);
        }

        type Until = [u64; 3];
        const NEVER: [u64; 3] = [0; 3];

        #[inline(always)]
        fn below(&[a, b, both]: &[u64; 3], until: &[u64; 3], _class: usize) -> bool {
            (a < until[0]) | (b < until[1]) | (both < until[2])
        }

        fn follow<A: Areas<Self>>(core: &mut Core<Self, A>, sums: [u64; 3], at: A::At) -> bool {
            let lost = std::array::from_fn(|k| core.state[k] - sums[k]);
            core.areas.remember(std::iter::once(lost));
            core.split(0, lost, A::terms(lost, at))
        }

        one_class!();
    };
}
pub(super) use two_populations;

/// Haplotypes `0..split` are the first population (`Panel::split`), the
/// rest the second. A family can hold both, so a core keeps the pairs that
/// agree within the first population, within the second, and over both
/// pooled; a split takes z x o pairs of each, counted with prefix counts of
/// the first population along the new order. For XP-EHH, whose EHH of a
/// population is over all its haplotypes, whatever their allele at the core.
pub struct Pops;

impl Rule for Pops {
    /// A new core: pairs that agree at its own site, within the alleles.
    fn state(t: Totals) -> [u64; 3] {
        let within = |n: usize, ones: usize| choose2((n - ones) as u64) + choose2(ones as u64);
        [
            within(t.first, t.first_ones),
            within(t.n - t.first, t.ones - t.first_ones),
            within(t.n, t.ones),
        ]
    }

    two_populations!();

    /// Over groups of haplotypes where the panel is wide enough.
    fn drive_alone<M: Members<Rule = Pops>>(
        p: &Panel,
        order: &[usize],
        ncores: usize,
        members: &mut M,
    ) {
        drive_by_width(p, order, ncores, members)
    }
}

impl GroupRule for Pops {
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
