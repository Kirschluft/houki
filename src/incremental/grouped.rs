//! iHS, nSL, iHH12, XP-EHH, XP-nSL and Rsb over groups of haplotypes that no
//! core still integrated can tell apart, for wide panels
//! (docs/algorithm.md).
//!
//! Neighbours in the PBWT order whose divergence is at most `lo`, the oldest
//! core not done, agree at every step from `lo` on, so every live core has
//! them in one family. `Grouped` keeps one entry for such a run: a slot,
//! with its weight (haplotypes), its divergence and its place in the order,
//! and per haplotype only the label of its slot. A step
//!
//! 1. counts the carriers of the rarer allele in each group, through their
//!    labels;
//! 2. cuts each group that holds both alleles in two and relabels its
//!    carriers (`cut`);
//! 3. partitions the entries as `Pbwt` does the haplotypes, a run of one
//!    allele at a time, with prefix sums of the weights in place of
//!    positions (`partition`);
//! 4. takes the splits through the walk every engine uses
//!    (`walk::for_each_segment`).
//!
//! Neighbours that fall to `lo` as it rises are merged once their entries
//! have cost as much as relabelling every haplotype (`merge`).
//!
//! The states equal `Engine<R>`'s at every step: a split takes
//! zeros x ones, which the weights give, and no live core has a family that
//! ends inside a group, so the order within one never matters. Their cost is
//! the rarer allele's count and the number of groups F, not the haplotypes.
//! F depends on the data. Where it is no small share of the haplotypes the
//! labels cost more than they save, so the scan leaves the groups for good
//! (`crowded`, `ungroup`) and the plain engine goes on from the same order.

use super::cores::{self, Changed, Live};
use super::{Alleles, Columns, Engine, Rule, walk};
use crate::counters;
use crate::engine::LazyEngine;
use crate::panel::Panel;
use crate::pbwt::{Alphabet, Pbwt};
use crate::team::Totals;
use std::cell::Cell;
use std::collections::VecDeque;
use std::ops::Range;

/// A rule over haplotypes (an alphabet of two symbols) that can be applied
/// to groups of them.
pub trait GroupRule: Rule {
    /// Whether a split needs its family's class (`Split::class`): the groups
    /// then keep their alleles at the live cores.
    const CLASSES: bool;
    /// A scan leaves its groups once they hold fewer haplotypes than this on
    /// average, unless `Grouping::leave` says otherwise. A group with
    /// classes costs more: when it is cut, its alleles at every live core are
    /// copied. (Evidence at `Grouping::AUTO`.)
    const LEAVE: usize = if Self::CLASSES { 6 } else { 3 };
    /// What a family loses to a split into `parts` haplotypes, `first` of
    /// them of the first population (where its alphabet keeps one), whichever
    /// allele is which (`Split::lost`).
    fn lost_of(parts: [u32; 2], first: [u32; 2]) -> Self::Lost;
    /// `Rule::read_state`, from the groups' divergences `d` and `weight(i)`,
    /// the haplotypes of the group at place `i`.
    fn read_groups(
        state: &mut Self::State,
        c: usize,
        d: &[u32],
        weight: impl Fn(usize) -> u32,
    ) -> Self::Sums;
}

/// When a scan groups haplotypes, and when it stops.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Grouping {
    /// Fewest haplotypes a panel is scanned by groups from.
    pub from: usize,
    /// In place of the rule's `GroupRule::LEAVE` (0: never).
    pub leave: Option<usize>,
    /// Slots up to which labels take 16 bits, at most `NARROW` (tests set
    /// fewer).
    pub narrow: usize,
}

/// Slots a 16-bit label can name.
const NARROW: usize = 1 << 16;

impl Grouping {
    /// What a run does. The evidence is scan times at one thread against
    /// the plain scan, medians of 5 to 11 runs, on real panels of up to
    /// 6,404 haplotypes (the first ones of one panel) and simulated ones,
    /// some with cells flipped at random.
    ///
    /// From 2,000 haplotypes. Simulated panels of 2,000 gain 30 to 46%. Real
    /// ones gain up to 14% for iHH12 and 48% for XP-nSL (4,800), and leave
    /// their groups early for iHS and nSL, where they lose at most 2%. Of
    /// 1,000, real ones gain nothing and lose up to 3%, and what simulated
    /// ones gain is a few milliseconds.
    ///
    /// Left at a sixth by iHS and nSL and at a third by the others
    /// (`GroupRule::LEAVE`). Staying to a third gains iHS nothing, and it was
    /// 6% slower on 100,000 haplotypes with one cell in 100 flipped. For the
    /// others leaving at a sixth is up to 45% slower (XP-nSL on 4,800 real
    /// haplotypes), and the two are equal on 1,000,000 with flipped cells.
    /// Staying to the end is slower than never grouping on narrow panels.
    pub const AUTO: Grouping = Grouping {
        from: 2_000,
        leave: None,
        narrow: NARROW,
    };
    /// Never by groups.
    pub const OFF: Grouping = Grouping {
        from: usize::MAX,
        ..Grouping::AUTO
    };
    /// Every panel by groups, left as `AUTO` leaves them.
    pub const ON: Grouping = Grouping {
        from: 0,
        ..Grouping::AUTO
    };

    /// Whether a panel of `m` haplotypes is scanned by groups.
    pub fn takes(self, m: usize) -> bool {
        m >= self.from
    }

    /// The grouping of scans started on this thread: `with`'s, or else the
    /// environment's `HOUKI_TEST_GROUPED` (`parse`; for tests and
    /// measurements), or else `AUTO`.
    pub fn current() -> Grouping {
        static ENV: std::sync::OnceLock<Grouping> = std::sync::OnceLock::new();
        CURRENT.get().unwrap_or_else(|| {
            *ENV.get_or_init(|| match std::env::var("HOUKI_TEST_GROUPED") {
                Ok(s) => Grouping::parse(&s)
                    .unwrap_or_else(|| panic!("HOUKI_TEST_GROUPED: on, off or FROM:LEAVE")),
                Err(_) => Grouping::AUTO,
            })
        })
    }

    /// `on`, `off`, or `FROM:LEAVE`, the two numbers.
    fn parse(s: &str) -> Option<Grouping> {
        match s {
            "on" => Some(Grouping::ON),
            "off" => Some(Grouping::OFF),
            _ => {
                let (from, leave) = s.split_once(':')?;
                Some(Grouping {
                    from: from.parse().ok()?,
                    leave: Some(leave.parse().ok()?),
                    ..Grouping::AUTO
                })
            }
        }
    }

    /// Run `f` with this grouping for the scans this thread starts.
    pub fn with<T>(self, f: impl FnOnce() -> T) -> T {
        let before = CURRENT.replace(Some(self));
        let out = f();
        CURRENT.set(before);
        out
    }
}

/// What scans by groups did, for the report.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GroupedUse {
    /// Tasks (a chunk's direction) scanned by groups, and those of them that
    /// left the groups before their end.
    pub tasks: usize,
    pub left: usize,
    /// The most groups a step had.
    pub most: usize,
}

impl GroupedUse {
    /// This one and `other` together.
    pub fn and(self, other: GroupedUse) -> GroupedUse {
        GroupedUse {
            tasks: self.tasks + other.tasks,
            left: self.left + other.left,
            most: self.most.max(other.most),
        }
    }

    /// What this thread's scans did since the last call.
    pub fn take() -> GroupedUse {
        USED.take()
    }

    /// Add a finished scan of this thread.
    pub(crate) fn add(self) {
        USED.set(USED.get().and(self));
    }
}

thread_local! {
    static CURRENT: Cell<Option<Grouping>> = const { Cell::new(None) };
    static USED: Cell<GroupedUse> = const {
        Cell::new(GroupedUse { tasks: 0, left: 0, most: 0 })
    };
}

/// Entries that stay unmerged for a step cost this share of a merge per
/// haplotype: about 40 instructions an entry and step, against 3 a
/// haplotype to relabel all of them.
const MERGE_SHARE: usize = 13;

/// Words of `Grouped::alleles` a haplotype, beyond which a scan leaves its
/// groups as when they are too many: 64 bytes, three times what the plain
/// engine works on. Only curves over tens of thousands of sites, or over
/// thousands with nearly a sixth of the haplotypes in groups, come to that.
const ALLELE_WORDS: usize = 8;

/// What a step reads of a group, by slot, in one record: the carriers of the
/// step in four counts (0 between steps), its haplotypes (`WEIGHT`), and
/// where its carriers' labels go (`TO`, itself between steps). An array, so
/// that a table of them starts as untouched zero pages.
type Slot = [u32; 8];
const WEIGHT: usize = 4;
const TO: usize = 5;
/// Its haplotypes of the first population (`Alphabet::FIRST`).
const FIRST: usize = 6;

/// The slot of each haplotype's group.
enum Labels {
    Narrow(Vec<u16>),
    Wide(Vec<u32>),
}

/// A label's width.
trait Label: Copy {
    /// Entries of a table that any label can index.
    const TABLE: usize;
    fn slot(self) -> usize;
    fn of(slot: u32) -> Self;
}

impl Label for u16 {
    const TABLE: usize = NARROW;
    #[inline(always)]
    fn slot(self) -> usize {
        self as usize
    }
    #[inline(always)]
    fn of(slot: u32) -> u16 {
        slot as u16
    }
}

impl Label for u32 {
    const TABLE: usize = 0;
    #[inline(always)]
    fn slot(self) -> usize {
        self as usize
    }
    #[inline(always)]
    fn of(slot: u32) -> u32 {
        slot
    }
}

/// `$f(label, args)` for the labels' width.
macro_rules! each_width {
    ($labels:expr, $f:ident($($arg:expr),*)) => {
        match $labels {
            Labels::Narrow(l) => $f(l, $($arg),*),
            Labels::Wide(l) => $f(l, $($arg),*),
        }
    };
}

/// `f(t, label)` for each haplotype whose bit in `row ^ flip` is set, `t`
/// being its number modulo 64.
#[inline(always)]
fn each_carrier<L>(label: &mut [L], row: &[u64], flip: u64, mut f: impl FnMut(usize, &mut L)) {
    let (words, rest) = label.as_chunks_mut::<64>();
    let last = row.get(words.len()).copied();
    for (label, &x) in words.iter_mut().zip(row) {
        let mut bits = x ^ flip;
        while bits != 0 {
            let t = bits.trailing_zeros() as usize % 64;
            bits &= bits - 1;
            f(t, &mut label[t]);
        }
    }
    if let (Some(x), false) = (last, rest.is_empty()) {
        let mut bits = (x ^ flip) & ((1 << rest.len()) - 1);
        while bits != 0 {
            let t = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            f(t, &mut rest[t]);
        }
    }
}

/// Add each carrier to its slot's count. Neighbouring haplotypes are often
/// of one group, and a count that is raised again at once waits for its own
/// store: four counts a slot, by the haplotype's number, keep them apart.
#[inline(never)]
fn count_carriers<L: Label>(label: &mut [L], row: &[u64], flip: u64, table: &mut [Slot]) {
    assert!(table.len() >= L::TABLE);
    each_carrier(label, row, flip, |t, l| table[l.slot()][t % 4] += 1);
}

/// `count_carriers`, two counts a slot, and in the other two the carriers
/// among the first `split` haplotypes again.
#[inline(never)]
fn count_both<L: Label>(label: &mut [L], row: &[u64], flip: u64, split: usize, table: &mut [Slot]) {
    assert!(table.len() >= L::TABLE);
    each_carrier(label, row, flip, |t, l| table[l.slot()][t % 2] += 1);
    each_carrier(&mut label[..split], row, flip, |t, l| {
        table[l.slot()][2 + t % 2] += 1
    });
}

/// Each carrier's label to where its slot sends it.
#[inline(never)]
fn relabel<L: Label>(label: &mut [L], row: &[u64], flip: u64, table: &[Slot]) {
    assert!(table.len() >= L::TABLE);
    each_carrier(label, row, flip, |_, l| *l = L::of(table[l.slot()][TO]));
}

/// Every label to where its slot sends it.
#[inline(never)]
fn relabel_all<L: Label>(label: &mut [L], table: &[Slot]) {
    assert!(table.len() >= L::TABLE);
    for l in label {
        *l = L::of(table[l.slot()][TO]);
    }
}

/// The haplotypes `a` of an order of groups, `at` being the position of each
/// slot's next one.
fn place_members<L: Label>(label: &mut [L], at: &mut [u32], a: &mut [u32]) {
    for (h, l) in label.iter().enumerate() {
        let k = &mut at[l.slot()];
        a[*k as usize] = h as u32;
        *k += 1;
    }
}

/// A group that a step cut in two.
struct Cut {
    /// Its place in the order.
    at: usize,
    /// Its slot, which the commoner allele keeps, and the carriers'.
    old: u32,
    new: u32,
    /// The carriers come first.
    new_first: bool,
}

/// The engine: `Engine<R>`'s state per core, over groups.
pub struct Grouped<R: GroupRule = Alleles> {
    m: usize,
    alphabet: R::Alphabet,
    /// The haplotypes of the first population (0 without one).
    split: usize,
    labels: Labels,
    grouping: Grouping,
    /// Every slot, with room beyond the `slots` used so far, and those of
    /// them free again.
    table: Vec<Slot>,
    slots: usize,
    free: Vec<u32>,
    /// Per word of 64 cores, from word `first_word` on, the alleles of each
    /// slot's haplotypes at those cores: the class of its families. `spare`
    /// are the words that every core has left.
    alleles: VecDeque<Vec<u64>>,
    first_word: usize,
    spare: Vec<Vec<u64>>,
    /// The groups in the PBWT order, and the divergence of each from the
    /// one before.
    a: Vec<u32>,
    d: Vec<u32>,
    next_a: Vec<u32>,
    next_d: Vec<u32>,
    /// Over the order with the groups of the step cut: haplotypes and
    /// carriers of the rarer allele before each entry; where runs of one
    /// allele start (the first `starts` of `runs`), the new divergence there
    /// (a change boundary's link), and the allele of the last run.
    sums: Vec<[u32; 2]>,
    /// The same of the first population's haplotypes.
    first: Vec<[u32; 2]>,
    runs: Vec<u32>,
    starts: usize,
    links: Vec<u32>,
    last: u8,
    cuts: Vec<Cut>,
    /// Entries that `lo` has reached, and their number summed over the steps
    /// since the last merge.
    mergeable: usize,
    waste: usize,
    /// The most groups a step had.
    most: usize,
    /// As in `Engine`.
    states: Vec<R::State>,
    splits: Vec<u32>,
    live: Live,
    hit: Changed,
    changed: Vec<u32>,
}

impl Grouped {
    /// The groups that the haplotypes of `p` fall into over the sites
    /// `sites`: its distinct haplotypes there.
    pub fn distinct(p: &Panel, sites: Range<usize>) -> usize {
        let mut engine = Grouped::<Alleles>::new(p, Grouping::ON);
        for (step, site) in sites.enumerate() {
            engine.step(p.row(site), p.n1[site] as usize, step, 0, 0);
        }
        engine.groups()
    }
}

impl<R: GroupRule> Grouped<R> {
    /// One group of all haplotypes of `p`, before step 0.
    pub fn new(p: &Panel, grouping: Grouping) -> Grouped<R> {
        const { assert!(R::Alphabet::SYMBOLS == 2) };
        let m = p.m;
        let split = if R::Alphabet::FIRST {
            p.split.expect("two populations (Panel::split)")
        } else {
            0
        };
        let mut table = vec![[0; 8]; NARROW];
        table[0][WEIGHT] = m as u32;
        table[0][FIRST] = split as u32;
        Grouped {
            m,
            alphabet: R::Alphabet::of(p),
            split,
            labels: Labels::Narrow(vec![0; m]),
            grouping,
            table,
            slots: 1,
            free: Vec::new(),
            alleles: VecDeque::new(),
            first_word: 0,
            spare: Vec::new(),
            a: vec![0],
            d: vec![0],
            next_a: Vec::new(),
            next_d: Vec::new(),
            sums: Vec::new(),
            first: Vec::new(),
            runs: Vec::new(),
            starts: 0,
            links: Vec::new(),
            last: 0,
            cuts: Vec::new(),
            mergeable: 0,
            waste: 0,
            most: 1,
            states: Vec::new(),
            splits: Vec::new(),
            live: Live::default(),
            hit: Changed::default(),
            changed: Vec::new(),
        }
    }

    /// Groups that some live core tells apart.
    fn groups(&self) -> usize {
        self.a.len() - self.mergeable
    }

    /// Whether the groups, or their alleles at the live cores, are too many
    /// to go on with: `ungroup` is due.
    #[inline(always)]
    pub fn crowded(&self) -> bool {
        let leave = self.grouping.leave.unwrap_or(R::LEAVE);
        self.groups() * leave > self.m
            || leave > 0 && self.alleles.len() * self.slots > ALLELE_WORDS * self.m
    }

    /// What this scan did, `left` if it goes on without groups.
    pub fn used(&self, left: bool) -> GroupedUse {
        GroupedUse {
            tasks: 1,
            left: left as usize,
            most: self.most,
        }
    }

    /// Step `step`, whose haplotypes with allele 1 are the `n1` bits of
    /// `row`; cores as in `LazyEngine::advance`.
    fn step(&mut self, row: &[u64], n1: usize, step: usize, lo: usize, ncores: usize) {
        self.changed.clear();
        if self.waste * MERGE_SHARE > self.m {
            self.merge(lo);
        }
        while self.first_word < lo / 64
            && let Some(word) = self.alleles.pop_front()
        {
            self.spare.push(word);
            self.first_word += 1;
        }
        // Every group could be cut.
        let room = self.slots + self.a.len();
        if self.table.len() < room {
            self.table.resize(room, [0; 8]);
        }
        let rarer = (2 * n1 <= self.m) as u8;
        let flip = if rarer == 1 { 0 } else { !0 };
        if R::Alphabet::FIRST {
            let split = self.split;
            each_width!(
                &mut self.labels,
                count_both(row, flip, split, &mut self.table)
            );
        } else {
            each_width!(&mut self.labels, count_carriers(row, flip, &mut self.table));
        }
        self.cut(rarer);
        if !self.cuts.is_empty() {
            self.relabel_cuts(row, flip);
        }
        let zeros = self.partition(step as u32 + 1);
        // Cores that can lose pairs at this step: lo ..= top.
        if let Some(top) = step.min(ncores).checked_sub(1)
            && lo <= top
        {
            self.take_splits(lo, top);
        }
        std::mem::swap(&mut self.a, &mut self.next_a);
        std::mem::swap(&mut self.d, &mut self.next_d);
        if step < ncores {
            let first_ones = if R::Alphabet::FIRST {
                let carried = self.first[self.a.len()][1] as usize;
                if rarer == 1 {
                    carried
                } else {
                    self.split - carried
                }
            } else {
                0
            };
            self.open(step, zeros, n1, first_ones);
        }
        let lo = lo as u32;
        self.mergeable = self.d.iter().map(|&d| (d <= lo) as u32).sum::<u32>() as usize;
        self.waste += self.mergeable;
        self.most = self.most.max(self.groups());
    }

    /// Read off the counts which groups carry the `rarer` allele, which the
    /// other and which both; cut those in two; and record over the entries
    /// `sums`, `runs` and the allele of the last run (`last`).
    #[inline(never)]
    fn cut(&mut self, rarer: u8) {
        let Grouped {
            a,
            runs,
            cuts,
            free,
            ..
        } = self;
        let room = 2 * a.len() + 1;
        if self.sums.len() < room {
            self.sums.resize(room, [0; 2]);
        }
        if R::Alphabet::FIRST && self.first.len() < room {
            self.first.resize(room, [0; 2]);
        }
        if runs.len() < room {
            runs.resize(room, 0);
        }
        let (table, sums) = (&mut self.table[..], &mut self.sums[..room]);
        let first = &mut self.first[..];
        // The first population's sums (`FIRST`).
        let [mut haps_first, mut carried_first] = [0u32; 2];
        cuts.clear();
        let mut starts = 0;
        // Whether the entry before carries the allele (2: there is none, so
        // the first starts a run either way), and the sums and number of
        // entries so far.
        let mut prev = 2;
        let ([mut haps, mut carried], mut e) = ([0u32; 2], 0usize);
        let mut from = 0;
        loop {
            // Whole groups, up to one that holds both alleles.
            let mut both = None;
            for (&s, sum) in a[from..].iter().zip(&mut sums[e + 1..]) {
                let slot = &mut table[s as usize];
                let [c0, c1, c2, c3, weight, _, weight_first, _] = *slot;
                slot[..WEIGHT].fill(0);
                let (carriers, of_first) = if R::Alphabet::FIRST {
                    (c0 + c1, c2 + c3)
                } else {
                    (c0 + c1 + c2 + c3, 0)
                };
                // Neither 0 nor all of them, in one comparison.
                if carriers.wrapping_sub(1) < weight - 1 {
                    both = Some((s, weight, carriers, of_first));
                    break;
                }
                let carries = (carriers != 0) as u8;
                if carries != prev {
                    runs[starts] = e as u32;
                    starts += 1;
                    prev = carries;
                }
                haps += weight;
                carried += carriers;
                *sum = [haps, carried];
                e += 1;
                if R::Alphabet::FIRST {
                    haps_first += weight_first;
                    carried_first += of_first;
                    first[e] = [haps_first, carried_first];
                }
            }
            let Some((old, weight, carriers, of_first)) = both else {
                break;
            };
            let new = free.pop().unwrap_or_else(|| {
                self.slots += 1;
                self.slots as u32 - 1
            });
            table[old as usize][WEIGHT] = weight - carriers;
            table[old as usize][TO] = new;
            table[new as usize][WEIGHT] = carriers;
            table[new as usize][TO] = new;
            let mut weight_first = 0;
            if R::Alphabet::FIRST {
                weight_first = table[old as usize][FIRST];
                table[old as usize][FIRST] = weight_first - of_first;
                table[new as usize][FIRST] = of_first;
            }
            // First the part that goes on the run before.
            let new_first = prev == 1;
            for carries in [new_first, !new_first] {
                if carries as u8 != prev {
                    runs[starts] = e as u32;
                    starts += 1;
                    prev = carries as u8;
                }
                e += 1;
                haps += if carries { carriers } else { weight - carriers };
                carried += if carries { carriers } else { 0 };
                sums[e] = [haps, carried];
                if R::Alphabet::FIRST {
                    haps_first += if carries {
                        of_first
                    } else {
                        weight_first - of_first
                    };
                    carried_first += if carries { of_first } else { 0 };
                    first[e] = [haps_first, carried_first];
                }
            }
            let at = e - 2 - cuts.len();
            cuts.push(Cut {
                at,
                old,
                new,
                new_first,
            });
            from = at + 1;
        }
        self.starts = starts;
        self.last = if prev == 1 { rarer } else { 1 - rarer };
    }

    /// After `cut`: the carriers of the groups cut move to their new slots,
    /// which have their old ones' alleles at every core so far, and the two
    /// parts take the group's place in the order, agreeing since before `lo`
    /// (divergence 0).
    #[inline(never)]
    fn relabel_cuts(&mut self, row: &[u64], flip: u64) {
        if self.slots > self.grouping.narrow
            && let Labels::Narrow(l) = &self.labels
        {
            self.labels = Labels::Wide(l.iter().map(|&l| l as u32).collect());
        }
        each_width!(&mut self.labels, relabel(row, flip, &self.table));
        for cut in &self.cuts {
            self.table[cut.old as usize][TO] = cut.old;
        }
        for word in &mut self.alleles {
            if word.len() < self.slots {
                word.resize(self.slots, 0);
            }
            for cut in &self.cuts {
                word[cut.new as usize] = word[cut.old as usize];
            }
        }
        let (a, d) = (&mut self.next_a, &mut self.next_d);
        a.clear();
        d.clear();
        let mut from = 0;
        for cut in &self.cuts {
            a.extend_from_slice(&self.a[from..cut.at]);
            a.extend(if cut.new_first {
                [cut.new, cut.old]
            } else {
                [cut.old, cut.new]
            });
            d.extend_from_slice(&self.d[from..=cut.at]);
            d.push(0);
            from = cut.at + 1;
        }
        a.extend_from_slice(&self.a[from..]);
        d.extend_from_slice(&self.d[from..]);
        std::mem::swap(&mut self.a, &mut self.next_a);
        std::mem::swap(&mut self.d, &mut self.next_d);
    }

    /// The new column (`pbwt::place`), a run of one allele at a time: its
    /// entries keep their divergences except the first, which takes the
    /// largest since the allele's last entry, or `start` at the allele's
    /// first. That is also the link of the change boundary where the run
    /// starts (`pbwt::link`). Returns how many entries have allele 0.
    #[inline(never)]
    fn partition(&mut self, start: u32) -> usize {
        let (a, d) = (&self.a[..], &self.d[..]);
        let runs = &self.runs[..self.starts];
        let n = a.len();
        let ends = || runs[1..].iter().copied().chain([n as u32]);
        // The first run's allele: they alternate.
        let first = (self.last as usize + runs.len() - 1) % 2;
        let mut len = [0; 2];
        for (r, (&from, to)) in runs.iter().zip(ends()).enumerate() {
            len[r % 2] += (to - from) as usize;
        }
        let zeros = len[first];
        self.next_a.resize(n, 0);
        self.next_d.resize(n, 0);
        self.links.clear();
        let mut at = [0, zeros];
        let mut v = first;
        // The largest divergence of the run before.
        let mut before = 0;
        for (r, (&from, to)) in runs.iter().zip(ends()).enumerate() {
            let (from, to) = (from as usize, to as usize);
            let k = at[v];
            let end = k + (to - from);
            self.next_a[k..end].copy_from_slice(&a[from..to]);
            let run = &d[from..to];
            let link = if r < 2 { start } else { before.max(run[0]) };
            self.next_d[k..end].copy_from_slice(run);
            self.next_d[k] = link;
            self.links.push(link);
            before = run.iter().copied().fold(0, u32::max);
            at[v] = end;
            v ^= 1;
        }
        zeros
    }

    /// `Engine::take_splits` over the entries: a family's haplotypes and
    /// carriers come from `sums`, and its classes at 64 cores are a word of
    /// its first group's `alleles`.
    #[inline(never)]
    fn take_splits(&mut self, lo: usize, top: usize) {
        let Grouped {
            a,
            d,
            sums,
            first,
            runs,
            starts,
            links,
            alleles,
            first_word,
            states,
            splits,
            live,
            hit,
            changed,
            ..
        } = self;
        let live = live.words();
        let mut links = links[1..].iter();
        walk::for_each_segment(
            d,
            d.len(),
            &runs[1..*starts],
            live,
            lo,
            top,
            #[inline(always)]
            |_, _| links.next().map_or(0, |&l| l as usize),
            #[inline(always)]
            |left, right, from, to| {
                let ([h0, c0], [h1, c1]) = (sums[left], sums[right]);
                let carriers = c1 - c0;
                let of_first = if R::Alphabet::FIRST {
                    let ([h0, c0], [h1, c1]) = (first[left], first[right]);
                    [h1 - h0 - (c1 - c0), c1 - c0]
                } else {
                    [0; 2]
                };
                let lost = R::lost_of([h1 - h0 - carriers, carriers], of_first);
                let slot = a[left] as usize;
                cores::words(
                    |w| live[w],
                    from,
                    to,
                    #[inline(always)]
                    |w, mut bits| {
                        hit.add(w, bits);
                        let class = if R::CLASSES {
                            alleles[w - *first_word][slot]
                        } else {
                            0
                        };
                        while bits != 0 {
                            let t = bits.trailing_zeros() as usize;
                            bits &= bits - 1;
                            R::apply(&mut states[w * 64 + t], || (class >> t & 1) as usize, lost);
                            if counters::ENABLED {
                                splits[w * 64 + t] += 1;
                            }
                        }
                    },
                );
            },
        );
        hit.drain(lo, top, changed);
    }

    /// The core of the step just taken, `c`: entries from `zeros` on carry
    /// allele 1, `n1` haplotypes, `first_ones` of the first population.
    #[inline(never)]
    fn open(&mut self, c: usize, zeros: usize, n1: usize, first_ones: usize) {
        if R::CLASSES && c.is_multiple_of(64) {
            let mut word = self.spare.pop().unwrap_or_default();
            word.clear();
            word.resize(self.slots, 0);
            self.alleles.push_back(word);
        }
        if R::CLASSES {
            let word = self.alleles.back_mut().expect("the core's word is open");
            for &s in &self.a[zeros..] {
                word[s as usize] |= 1 << (c % 64);
            }
        }
        self.live.open(c);
        self.hit.open(c);
        self.states.push(R::state(Totals {
            n: self.m,
            ones: n1,
            first: self.split,
            first_ones,
            ..Totals::default()
        }));
        if counters::ENABLED {
            self.splits.push(0);
        }
    }

    /// Merge each entry that agrees with the one before it from `lo` on into
    /// that one's group.
    #[inline(never)]
    fn merge(&mut self, lo: usize) {
        let mut kept = 0;
        for i in 0..self.a.len() {
            let (s, d) = (self.a[i], self.d[i]);
            if i > 0 && d as usize <= lo {
                let into = self.a[kept - 1];
                self.table[into as usize][WEIGHT] += self.table[s as usize][WEIGHT];
                self.table[into as usize][FIRST] += self.table[s as usize][FIRST];
                self.table[s as usize][TO] = into;
                self.free.push(s);
            } else {
                self.a[kept] = s;
                self.d[kept] = d;
                kept += 1;
            }
        }
        self.a.truncate(kept);
        self.d.truncate(kept);
        each_width!(&mut self.labels, relabel_all(&self.table));
        let known = self.free.len() + kept;
        debug_assert_eq!(known, self.slots, "every slot is a group's or free");
        self.mergeable = 0;
        self.waste = 0;
    }

    /// The plain engine in this one's place: the haplotypes in the order of
    /// their groups, agreeing since before `lo` within one (divergence 0),
    /// and the cores as they are.
    pub fn ungroup(mut self) -> Engine<R> {
        let (mut order, mut divergences) = (vec![0; self.m], vec![0; self.m]);
        let mut at = vec![0; self.slots.max(NARROW)];
        let mut k = 0;
        for (&s, &d) in self.a.iter().zip(&self.d) {
            at[s as usize] = k;
            divergences[k as usize] = d;
            k += self.table[s as usize][WEIGHT];
        }
        each_width!(&mut self.labels, place_members(&mut at, &mut order));
        let mut columns = Columns::sized(self.alphabet, self.m);
        columns.pbwt = Pbwt::with_column(order, divergences);
        Engine {
            columns,
            changes: Vec::new(),
            links: Vec::new(),
            states: self.states,
            splits: self.splits,
            live: self.live,
            hit: self.hit,
            changed: self.changed,
            cur: 0,
        }
    }
}

impl<R: GroupRule> LazyEngine for Grouped<R> {
    type Sums = R::Sums;

    fn for_panel(p: &Panel) -> Grouped<R> {
        Grouped::new(p, Grouping::current())
    }

    #[inline(always)]
    fn advance(&mut self, p: &Panel, order: &[usize], step: usize, lo: usize, ncores: usize) {
        let site = order[step];
        self.step(p.row(site), p.n1[site] as usize, step, lo, ncores);
    }

    #[inline(always)]
    fn changed(&self) -> &[u32] {
        &self.changed
    }

    #[inline(always)]
    fn retire(&mut self, c: usize) {
        self.live.retire(c);
    }

    #[inline(always)]
    fn sums(&mut self, c: usize) -> (R::Sums, u64) {
        debug_assert!(self.live.contains(c), "core {c} is retired");
        let visited = if counters::ENABLED {
            std::mem::take(&mut self.splits[c]) as u64
        } else {
            0
        };
        let (a, table) = (&self.a, &self.table);
        let sums = R::read_groups(&mut self.states[c], c, &self.d, |i| {
            table[a[i] as usize][WEIGHT]
        });
        (sums, visited)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::incremental::tests::panel_of;
    use crate::testutil::{Rng, columns};

    /// Grouped until some step, then plain, as `scan::drive_grouped`.
    enum Either<R: GroupRule> {
        Grouped(Grouped<R>),
        Plain(Engine<R>),
    }

    /// The panels: few distinct haplotypes, a few founders with mutations,
    /// and every haplotype random, so that no two agree for long.
    fn panels(seed: u64, m: usize, nsites: usize) -> [Vec<Vec<u8>>; 3] {
        let mutated = columns(seed, m, nsites);
        let copies = mutated
            .iter()
            .map(|col| (0..m).map(|h| col[h % 5 % m]).collect())
            .collect();
        let mut rng = Rng(seed + 100);
        let random = (0..nsites)
            .map(|_| (0..m).map(|_| (rng.next() >> 60 & 1) as u8).collect())
            .collect();
        [copies, mutated, random]
    }

    /// (haplotypes, sites, cores, the most `lo` trails by).
    const SHAPES: [(usize, usize, usize, usize); 8] = [
        (2, 80, 80, 80),
        (12, 300, 300, 7),
        (40, 300, 300, 300),
        (64, 300, 299, 90),
        (128, 300, 65, 200),
        (130, 200, 200, 30),
        (66, 200, 1, 3),
        (200, 400, 400, 129),
    ];

    /// What the comparisons below must have met, or they prove nothing.
    #[derive(Default)]
    struct Met {
        merges: usize,
        wide: usize,
        left_early: usize,
        left_late: usize,
        all_apart: usize,
    }

    /// Both engines over the columns `x`, `lo` trailing by a random lag and
    /// cores retired at random: the same cores change at every step, and
    /// every live core has the same pairs. With `leave`, the groups are left
    /// at a random step.
    fn same_as_plain<R: GroupRule>(
        x: &[Vec<u8>],
        (ncores, lag): (usize, usize),
        narrow: usize,
        leave: bool,
        rng: &mut Rng,
        met: &mut Met,
    ) where
        R::Sums: PartialEq + std::fmt::Debug,
    {
        let (mut p, order) = panel_of(x);
        p.split = Some(p.m / 3);
        let (m, nsites) = (p.m, order.len());
        let grouping = Grouping {
            narrow,
            leave: Some(0),
            ..Grouping::ON
        };
        let mut plain = Engine::<R>::for_panel(&p);
        let mut engine = Either::Grouped(Grouped::<R>::new(&p, grouping));
        let leave_at = if leave {
            rng.next() as usize % nsites
        } else {
            nsites
        };
        let mut live: Vec<bool> = Vec::new();
        let mut lo = 0;
        for step in 0..nsites {
            let what = format!("m {m}, ncores {ncores}, narrow {narrow}, step {step}, lo {lo}");
            lo = lo.max(step.saturating_sub(rng.next() as usize % (lag + 1)));
            plain.advance(&p, &order, step, lo, ncores);
            let changed = match &mut engine {
                Either::Grouped(g) => {
                    let free = g.free.len();
                    g.advance(&p, &order, step, lo, ncores);
                    met.merges += (g.free.len() > free) as usize;
                    met.wide += matches!(g.labels, Labels::Wide(_)) as usize;
                    met.all_apart += (g.groups() == m) as usize;
                    let used: u32 = g.a.iter().map(|&s| g.table[s as usize][WEIGHT]).sum();
                    assert_eq!(used as usize, m, "{what}: every haplotype in a group");
                    let apart = plain.columns.pbwt.divergences()[1..].iter();
                    let groups = 1 + apart.filter(|&&d| d as usize > lo).count();
                    assert_eq!(g.groups(), groups, "{what}: groups");
                    g.changed().to_vec()
                }
                Either::Plain(e) => {
                    e.advance(&p, &order, step, lo, ncores);
                    e.changed().to_vec()
                }
            };
            assert_eq!(changed, plain.changed(), "{what}: the cores changed");
            if step < ncores {
                live.push(true);
            }
            for c in (lo..live.len()).filter(|&c| live[c]) {
                let got = match &mut engine {
                    Either::Grouped(g) => g.sums(c),
                    Either::Plain(e) => e.sums(c),
                };
                assert_eq!(got, plain.sums(c), "{what}: core {c}");
            }
            for _ in 0..rng.next() % 3 {
                let c = rng.next() as usize % live.len();
                if std::mem::take(&mut live[c]) {
                    plain.retire(c);
                    match &mut engine {
                        Either::Grouped(g) => g.retire(c),
                        Either::Plain(e) => e.retire(c),
                    }
                }
            }
            if step == leave_at
                && let Either::Grouped(g) = engine
            {
                met.left_early += (step < ncores) as usize;
                met.left_late += (step >= ncores) as usize;
                engine = Either::Plain(g.ungroup());
            }
        }
    }

    #[test]
    fn groups_give_the_plain_engines_pairs() {
        groups_equal_plain::<Alleles>();
    }

    #[test]
    fn groups_give_the_plain_engines_largest_families() {
        groups_equal_plain::<crate::incremental::LargestFamilies>();
    }

    #[test]
    fn groups_give_the_plain_engines_pairs_of_populations() {
        groups_equal_plain::<crate::incremental::Pops>();
    }

    fn groups_equal_plain<R: GroupRule>()
    where
        R::Sums: PartialEq + std::fmt::Debug,
    {
        let mut rng = Rng(3);
        let mut met = Met::default();
        for (seed, (m, nsites, ncores, lag)) in SHAPES.into_iter().enumerate() {
            for x in panels(seed as u64 + 1, m, nsites) {
                // Labels of 16 bits, of 32 from the first cut or later on.
                for narrow in [NARROW, 1, 6] {
                    for leave in [false, true, true] {
                        same_as_plain::<R>(&x, (ncores, lag), narrow, leave, &mut rng, &mut met);
                    }
                }
            }
        }
        assert!(met.merges > 1000 && met.wide > 1000 && met.all_apart > 1000);
        assert!(met.left_early > 20 && met.left_late > 5);
    }

    #[test]
    fn a_label_counts_and_moves_with_its_haplotype() {
        // Whole words, a part of one, and the rarer allele being 0.
        let mut rng = Rng(9);
        for m in [1usize, 63, 64, 65, 200] {
            let row: Vec<u64> = (0..m.div_ceil(64)).map(|_| rng.next()).collect();
            let label: Vec<u32> = (0..m).map(|_| rng.next() as u32 % 7).collect();
            for flip in [0, !0] {
                let carries = |h: usize| (row[h / 64] ^ flip) >> (h % 64) & 1 == 1;
                let mut table: Vec<Slot> = (0..7).map(|s| [0, 0, 0, 0, 0, s + 10, 0, 0]).collect();
                count_carriers(&mut label.clone(), &row, flip, &mut table);
                for (s, c) in table.iter().enumerate() {
                    let want = (0..m).filter(|&h| carries(h) && label[h] as usize == s);
                    assert_eq!(c[..WEIGHT].iter().sum::<u32>() as usize, want.count());
                }
                let mut moved = label.clone();
                relabel(&mut moved, &row, flip, &table);
                for h in 0..m {
                    assert_eq!(moved[h], label[h] + if carries(h) { 10 } else { 0 });
                }
            }
        }
    }

    #[test]
    fn long_curves_leave_their_groups_for_the_memory() {
        // 40 haplotypes, every one its own after a few sites, and no core
        // done: 8 words a haplotype are full once a ninth word is open.
        let [_, _, random] = panels(4, 40, 600);
        let (p, order) = panel_of(&random);
        for (leave, at) in [(0, None), (1, Some(512))] {
            let grouping = Grouping {
                leave: Some(leave),
                ..Grouping::ON
            };
            let mut g = Grouped::<Alleles>::new(&p, grouping);
            let left = (0..order.len()).find(|&step| {
                g.advance(&p, &order, step, 0, order.len());
                g.crowded()
            });
            assert_eq!(left, at);
        }
    }

    #[test]
    fn a_rule_says_when_its_groups_are_left() {
        // The groups grow step by step, to one a haplotype.
        fn left_with<R: GroupRule>(p: &Panel, order: &[usize]) -> usize {
            let mut g = Grouped::<R>::new(p, Grouping::ON);
            for step in 0..order.len() {
                g.advance(p, order, step, 0, order.len());
                if g.crowded() {
                    return g.groups();
                }
            }
            unreachable!("every haplotype is its own");
        }
        let [_, _, random] = panels(9, 600, 60);
        let (p, order) = panel_of(&random);
        let (sixth, third) = (p.m / 6, p.m / 3);
        let alleles = left_with::<Alleles>(&p, &order);
        let top = left_with::<crate::incremental::LargestFamilies>(&p, &order);
        assert!(alleles > sixth && alleles <= 2 * sixth, "{alleles}");
        assert!(top > third && top <= 2 * third, "{top}");
    }

    #[test]
    fn the_environment_names_a_grouping() {
        assert_eq!(Grouping::parse("on"), Some(Grouping::ON));
        assert_eq!(Grouping::parse("off"), Some(Grouping::OFF));
        let some = Grouping::parse("5000:4").unwrap();
        assert_eq!(
            (some.from, some.leave, some.narrow),
            (5000, Some(4), NARROW)
        );
        assert!(some.takes(5000) && !some.takes(4999));
        assert!(!Grouping::OFF.takes(5_000_000) && Grouping::ON.takes(2));
        for bad in ["", "yes", "5", "5:", ":4", "-1:4"] {
            assert_eq!(Grouping::parse(bad), None, "{bad}");
        }
    }

    #[test]
    fn a_grouping_holds_for_its_closure_alone() {
        let before = Grouping::current();
        let inner =
            Grouping::ON.with(|| (Grouping::current(), Grouping::OFF.with(Grouping::current)));
        assert_eq!(inner, (Grouping::ON, Grouping::OFF));
        assert_eq!(Grouping::current(), before);
    }
}
