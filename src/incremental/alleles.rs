//! iHS and nSL: pairs by the core's allele, over haplotypes.

use super::{AtomicSums, Columns, Engine, GroupRule, Rule};
use crate::engine::PairEngine;
use crate::families::choose2;
use crate::panel::Panel;
use crate::pbwt::Haplotypes;
use crate::scan::{Members, drive_by_width};
use crate::team::{Prefix, Split, Totals};

/// The pairs of a core's haplotypes that agree, by the core's allele
/// ([allele 0, allele 1]). A family splits into the haplotypes with the new
/// allele 0 (z) and 1 (o), and loses z x o pairs from its class: the core's
/// allele of its haplotypes.
pub struct Alleles;

impl Rule for Alleles {
    type State = [u64; 2];

    fn state(t: Totals) -> [u64; 2] {
        [choose2((t.n - t.ones) as u64), choose2(t.ones as u64)]
    }

    #[inline(always)]
    fn apply(state: &mut [u64; 2], class: impl FnOnce() -> usize, lost: u64) {
        state[class()] -= lost;
    }

    #[inline(always)]
    fn read_state(state: &mut [u64; 2], _c: usize, _d: &[u32]) -> [u64; 2] {
        *state
    }

    /// Over groups of haplotypes where the panel is wide enough.
    fn drive_alone<M: Members<Engine = Engine<Alleles>, Pairs = [u64; 2]>>(
        p: &Panel,
        order: &[usize],
        ncores: usize,
        members: &mut M,
    ) {
        drive_by_width(p, order, ncores, members)
    }
}

impl GroupRule for Alleles {
    const CLASSES: bool = true;

    #[inline(always)]
    fn lost_of([z, o]: [u32; 2], _first: [u32; 2]) -> u64 {
        z as u64 * o as u64
    }

    #[inline(always)]
    fn read_groups(
        state: &mut [u64; 2],
        _c: usize,
        _d: &[u32],
        _weight: impl Fn(usize) -> u32,
    ) -> [u64; 2] {
        *state
    }
}

impl Split for Alleles {
    type Sums = [u64; 2];
    type Core = AtomicSums<2>;
    type Local = [u64; 2];
    type Part = ();
    type Alphabet = Haplotypes;
    type Lost = u64;

    /// z x o.
    #[inline(always)]
    fn lost(left: usize, right: usize, pre: &Prefix) -> u64 {
        let o = (pre.ones[right] - pre.ones[left]) as u64;
        let z = (right - left) as u64 - o;
        z * o
    }

    /// The core's allele of the family's first haplotype.
    #[inline(always)]
    fn class(p: &Panel, core_site: usize, hap: usize) -> usize {
        p.allele_across(core_site, hap) as usize
    }

    fn core() -> AtomicSums<2> {
        AtomicSums::new()
    }

    fn open(core: &AtomicSums<2>, t: Totals) {
        core.store(Alleles::state(t));
    }

    #[inline(always)]
    fn split(_core: &AtomicSums<2>, local: &mut [u64; 2], class: usize, lost: u64) {
        local[class] += lost;
    }

    fn flush(core: &AtomicSums<2>, local: [u64; 2]) {
        core.subtract(local);
    }

    fn read(core: &AtomicSums<2>, _c: usize, _d: &[u32]) -> [u64; 2] {
        core.load()
    }
}

/// The eager scan's interface (`scan_direction`, kept as an oracle and for
/// the trace build's comparisons): the class of each haplotype comes from
/// the caller.
impl PairEngine for Engine<Alleles> {
    fn new(m: usize) -> Engine<Alleles> {
        Engine::with(Columns::sized(Haplotypes, m))
    }

    #[inline(always)]
    fn advance(
        &mut self,
        step: usize,
        lo: usize,
        ncores: usize,
        allele: impl Fn(usize) -> u8,
        n1: usize,
        class: impl Fn(usize, usize) -> usize,
    ) {
        let m = self.columns.pbwt.order().len();
        let n0 = m.checked_sub(n1).expect("more ones than haplotypes");
        self.advance_with(step, lo, ncores, allele, [n0, n1, 0], class)
    }

    #[inline(always)]
    fn descend_to(&mut self, c: usize) {
        self.cur = c;
    }

    #[inline(always)]
    fn pairs(&mut self, _class: impl Fn(usize) -> usize) -> ([u64; 2], u64) {
        let c = self.cur;
        (self.states[c], self.visited(c))
    }
}

#[cfg(test)]
mod tests {
    use crate::engine::{FamilyWalk, PairEngine};
    use crate::incremental::Incremental;
    use crate::testutil::columns;

    /// Drive both engines over the same columns, with a window `lo` that
    /// trails by `lag`, and compare every live core's pairs.
    fn same_pairs(x: &[Vec<u8>], ncores: usize, lag: usize) {
        let m = x[0].len();
        let mut walk = FamilyWalk::new(m);
        let mut inc = <Incremental as PairEngine>::new(m);
        for (k, col) in x.iter().enumerate() {
            let lo = k.saturating_sub(lag);
            let class = |c: usize, h: usize| x[c][h] as usize;
            let n1 = col.iter().filter(|&&v| v == 1).count();
            walk.advance(k, lo, ncores, |h| col[h], n1, class);
            PairEngine::advance(&mut inc, k, lo, ncores, |h| col[h], n1, class);
            for c in (lo..=k).rev() {
                walk.descend_to(c);
                inc.descend_to(c);
                if c == k || c >= ncores {
                    continue;
                }
                let want = walk.pairs(|h| x[c][h] as usize).0;
                let got = inc.pairs(|h| x[c][h] as usize).0;
                assert_eq!(got, want, "m {m}, step {k}, core {c}, lo {lo}");
            }
        }
    }

    #[test]
    fn incremental_pairs_equal_the_family_walk() {
        // m across a u64 word, and windows that do and do not reach step 0.
        for (seed, m) in [(1, 2), (2, 3), (3, 11), (4, 64), (5, 65), (6, 70), (7, 200)] {
            let x = columns(seed, m, 60);
            for (ncores, lag) in [(60, 60), (60, 7), (25, 60), (1, 3)] {
                same_pairs(&x, ncores, lag);
            }
        }
    }
}
