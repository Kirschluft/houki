//! iHS and nSL: pairs by the core's allele, over haplotypes.

use super::kept::{Kept, opened, term};
use super::{Areas, AtomicSums, Classes, Columns, Core, Engine, GroupRule, Rule};
use crate::engine::PairEngine;
use crate::families::choose2;
use crate::panel::Panel;
use crate::pbwt::Haplotypes;
use crate::scan::{Members, drive_by_width};
use crate::team::{Prefix, Split, Totals};

/// `Rule`'s sums for a rule that counts pairs by `$n` classes, each a curve.
macro_rules! by_class {
    ($n:literal) => {
        type Sum = [u128; $n];
        type Terms = u128;
        const ZERO: [u128; $n] = [0; $n];

        fn open_sum(state: &[u64; $n], x: u128) -> [u128; $n] {
            state.map(|pairs| opened(pairs, x))
        }

        #[inline(always)]
        fn terms(lost: u64, twice_mid: u128) -> u128 {
            term(lost, twice_mid)
        }

        #[inline(always)]
        fn add(sum: &mut [u128; $n], class: usize, term: u128) {
            sum[class] = sum[class].wrapping_add(term);
        }

        type Until = [u64; $n];
        const NEVER: [u64; $n] = [0; $n];

        #[inline(always)]
        fn below(state: &[u64; $n], until: &[u64; $n], class: usize) -> bool {
            state[class] < until[class]
        }

        fn follow<A: Areas<Self>>(core: &mut Core<Self, A>, sums: [u64; $n], at: A::At) -> bool {
            let mut below = false;
            for (class, pairs) in sums.into_iter().enumerate() {
                let lost = core.state[class] - pairs;
                if lost > 0 {
                    below |= core.split(class, lost, A::terms(lost, at));
                }
            }
            below
        }
    };
}
pub(super) use by_class;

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
    fn apply(state: &mut [u64; 2], class: usize, lost: u64) {
        state[class] -= lost;
    }

    #[inline(always)]
    fn read_state(state: &mut [u64; 2], _c: usize, _d: &[u32]) -> [u64; 2] {
        *state
    }

    by_class!(2);

    const CLASSES: usize = 2;
    type Words = u64;

    #[inline(always)]
    fn words(classes: &Classes, w: usize, hap: usize) -> u64 {
        classes.word(w, hap)
    }

    #[inline(always)]
    fn members(ones: impl Fn() -> u64, live: impl Fn(usize) -> u64) -> u64 {
        let ones = ones();
        (live(0) & !ones) | (live(1) & ones)
    }

    #[inline(always)]
    fn class_at(ones: u64, t: u32) -> usize {
        (ones >> t & 1) as usize
    }

    /// Over groups of haplotypes where the panel is wide enough.
    fn drive_alone<M: Members<Rule = Alleles>>(
        p: &Panel,
        order: &[usize],
        ncores: usize,
        members: &mut M,
    ) {
        drive_by_width(p, order, ncores, members)
    }
}

impl GroupRule for Alleles {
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
        Engine::with(Columns::sized(Haplotypes, m), Kept::new())
    }

    /// The class of a haplotype is its allele at the core.
    #[inline(always)]
    fn advance(
        &mut self,
        step: usize,
        lo: usize,
        ncores: usize,
        allele: impl Fn(usize) -> u8,
        n1: usize,
        _class: impl Fn(usize, usize) -> usize,
    ) {
        let m = self.columns.pbwt.order().len();
        let n0 = m.checked_sub(n1).expect("more ones than haplotypes");
        let classes = &mut self.kept.classes;
        if step.is_multiple_of(64) {
            classes.open(m);
        }
        for (h, word) in classes.last().iter_mut().enumerate() {
            *word |= (allele(h) as u64) << (step % 64);
        }
        self.columns
            .prepare(step, allele, [n0, n1, 0], &mut self.changes);
        self.columns.pbwt.list_links::<Haplotypes>(
            step,
            &self.columns.ones[1..],
            &self.changes,
            &mut self.links,
        );
        self.finish(step, lo, ncores);
    }

    #[inline(always)]
    fn descend_to(&mut self, c: usize) {
        self.cur = c;
    }

    #[inline(always)]
    fn pairs(&mut self, _class: impl Fn(usize) -> usize) -> ([u64; 2], u64) {
        (self.kept.core(self.cur).state, 0)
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
