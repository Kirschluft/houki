//! Garud et al. (2015)'s haplotype homozygosity statistics in windows of
//! sites: H1, H12, H123 and H2/H1, as scikit-allel's `moving_garud_h`.
//!
//! A window is `size` consecutive sites, the next one `step` sites further;
//! a partial window at a chromosome's end is not made (scikit-allel's
//! `index_windows`). In it, haplotypes are grouped by their alleles over the
//! window's sites. With f the groups' frequencies in descending order:
//! H1 = sum f^2; H12 = (f1 + f2)^2 + sum over the rest of f^2; H123 the same
//! with the top three; H2/H1 = (H1 - f1^2) / H1.
//!
//! Where the windows' edges are far enough apart, as at the default step,
//! the groups come from labels: numbers that two haplotypes share exactly
//! when they agree over a run of sites, joined from block to block
//! (`scan_windows_labels`). Else they come from the PBWT: after the update to
//! step e, `a[i-1]` and `a[i]` agree over steps s..=e exactly when
//! `d[i] <= s`, so a window's groups are the runs of `a` that no `d[i] > s`
//! breaks: one pass over the column at the window's last site
//! (`scan_windows_pbwt`). The sums are of integer counts (H1 n^2 = sum c^2,
//! H12 n^2 = H1 n^2 + 2 c1 c2, ...), so the values do not depend on the order
//! of summation.

use crate::panel::Panel;
use crate::pbwt::Pbwt;
use crate::schedule::{Machine, Schedule};
use std::ops::Range;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Garud et al. (2015)'s windows: 400 sites, every 50.
pub const DEFAULT_SIZE: usize = 400;
pub const DEFAULT_STEP: usize = 50;

/// The window layout.
#[derive(Clone, Copy, Debug)]
pub struct GarudParams {
    /// Sites per window.
    pub size: usize,
    /// Sites from one window's start to the next's.
    pub step: usize,
}

/// One window's statistics.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GarudWindow {
    /// The panel's index of the window's first and last site.
    pub first: usize,
    pub last: usize,
    pub h1: f64,
    pub h12: f64,
    pub h123: f64,
    pub h2_h1: f64,
    /// Distinct haplotypes over the window.
    pub haplotypes: usize,
}

impl GarudWindow {
    /// The statistics of the group sizes `counts` (any order) of `n`
    /// haplotypes.
    pub fn from_counts(first: usize, last: usize, counts: &[u64], n: u64) -> GarudWindow {
        let mut g = Groups::default();
        for &c in counts {
            g.add(c);
        }
        g.window(first, last, n)
    }
}

/// What a window's statistics need of its group sizes: the sum of their
/// squares, the three largest, and how many there are. Integers, so groups
/// can be added in any order and parts of a column joined (`GroupPart`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Groups {
    squares: u64,
    top: [u64; 3],
    count: u64,
}

impl Groups {
    /// A group of `c` haplotypes.
    #[inline]
    fn add(&mut self, c: u64) {
        self.squares += c * c;
        self.count += 1;
        let top = &mut self.top;
        // Keep the three largest, in descending order.
        if c > top[2] {
            top[2] = c;
            if top[2] > top[1] {
                top.swap(1, 2);
            }
            if top[1] > top[0] {
                top.swap(0, 1);
            }
        }
    }

    /// The groups of `other` too.
    fn join(&mut self, other: &Groups) {
        self.squares += other.squares;
        self.count += other.count;
        for &c in other.top.iter().filter(|&&c| c > 0) {
            // As `add`, without counting the group again.
            let top = &mut self.top;
            if c > top[2] {
                top[2] = c;
                if top[2] > top[1] {
                    top.swap(1, 2);
                }
                if top[1] > top[0] {
                    top.swap(0, 1);
                }
            }
        }
    }

    /// The statistics of window `first..=last` of `n` haplotypes.
    fn window(&self, first: usize, last: usize, n: u64) -> GarudWindow {
        let (squares, top) = (self.squares, self.top);
        let nn = (n * n) as f64;
        let h1 = squares as f64 / nn;
        let h12 = (squares + 2 * top[0] * top[1]) as f64 / nn;
        let h123 =
            (squares + 2 * (top[0] * top[1] + top[0] * top[2] + top[1] * top[2])) as f64 / nn;
        let h2_h1 = (squares - top[0] * top[0]) as f64 / squares as f64;
        GarudWindow {
            first,
            last,
            h1,
            h12,
            h123,
            h2_h1,
            haplotypes: self.count as usize,
        }
    }
}

/// One team member's part of a window's groups (`team::columns`): its
/// block's first and last group boundary (`has`: any), and the groups
/// wholly inside the block.
#[derive(Clone, Copy, Debug, Default)]
pub struct GroupPart {
    has: bool,
    first: u32,
    last: u32,
    inside: Groups,
}

/// H12 on a team: the PBWT columns alone (no cores), and at each window's
/// last site a pass for the groups of the window (threshold: its first
/// step).
pub struct Columns;

impl crate::team::Split for Columns {
    type Sums = ();
    type Core = ();
    type Local = ();
    type Part = GroupPart;
    type Alphabet = crate::pbwt::Haplotypes;
    fn core() {}
    fn open(_core: &(), _t: crate::team::Totals) {}
    type Lost = ();
    fn lost(_left: usize, _right: usize, _pre: &crate::team::Prefix) {}
    fn split(_core: &(), _local: &mut (), _class: usize, _lost: ()) {
        unreachable!("H12's team has no cores")
    }

    fn flush(_core: &(), _local: ()) {}
    fn read(_core: &(), _c: usize, _d: &[u32]) {}

    /// The groups of threshold `s` in `d[lo..hi]`: boundaries where d > s.
    fn pass(s: usize, d: &[u32], lo: usize, hi: usize) -> GroupPart {
        let mut part = GroupPart::default();
        for (i, &x) in d.iter().enumerate().take(hi).skip(lo.max(1)) {
            if x as usize > s {
                if part.has {
                    part.inside.add((i - part.last as usize) as u64);
                } else {
                    part.has = true;
                    part.first = i as u32;
                }
                part.last = i as u32;
            }
        }
        part
    }
}

/// The groups of a column of `n` from its blocks' parts, in order: the
/// groups across block edges joined from the boundaries.
fn join_parts(n: usize, parts: &[GroupPart]) -> Groups {
    let mut g = Groups::default();
    let mut prev = 0usize;
    for p in parts {
        if p.has {
            g.add((p.first as usize - prev) as u64);
            prev = p.last as usize;
        }
        g.join(&p.inside);
    }
    g.add((n - prev) as u64);
    g
}

/// `scan_windows` on a team of `k` threads that split the haplotypes.
fn scan_windows_team(p: &Panel, wins: &[(usize, usize)], k: usize) -> Vec<GarudWindow> {
    let Some(&(start, _)) = wins.first() else {
        return Vec::new();
    };
    let end = wins.last().unwrap().1;
    let order: Vec<usize> = (start..=end).collect();
    // Windows end in the order they start (equal sizes).
    let at: Vec<(usize, usize)> = wins.iter().map(|&(f, l)| (l - start, f - start)).collect();
    let mut out = Vec::with_capacity(wins.len());
    crate::team::columns::<Columns>(p, &order, k, &at, |j, parts| {
        let (first, last) = wins[j];
        out.push(join_parts(p.m, parts).window(first, last, p.m as u64));
    });
    out
}

/// The windows of panel `p`'s scored sites, as (first site, last site).
pub fn windows(p: &Panel, prm: &GarudParams) -> Vec<(usize, usize)> {
    let (lo, hi) = (p.score.start, p.score.end);
    let mut out = Vec::new();
    let mut s = lo;
    while s + prm.size <= hi {
        out.push((s, s + prm.size - 1));
        s += prm.step;
    }
    out
}

/// Windows are grouped by labels (`scan_windows_labels`) where the blocks
/// that their starts and ends cut the sites into have this many sites on
/// average, and by the PBWT below it, whose cost is per site and not per
/// block. Even at about 30 on 240 and 6,404 haplotypes, and at 16 on 10,000
/// and more (scan times at steps of 5 to 150 sites, 2026-12-26).
const LABELS_FROM: usize = 30;

/// The statistics of consecutive windows `wins` (ascending starts, equal
/// sizes).
fn scan_windows(p: &Panel, wins: &[(usize, usize)]) -> Vec<GarudWindow> {
    if by_labels(wins) {
        scan_windows_labels(p, wins)
    } else {
        scan_windows_pbwt(p, wins)
    }
}

/// Whether `wins` are grouped by labels.
fn by_labels(wins: &[(usize, usize)]) -> bool {
    let Some(&(start, last)) = wins.first() else {
        return false;
    };
    labels(last + 1 - start, wins.get(1).map(|w| w.0 - start))
}

/// Whether windows of `size` sites, `step` sites from one start to the
/// next (none: a window alone), are grouped by labels. Where windows that
/// follow each other are, a window alone is too.
fn labels(size: usize, step: Option<usize>) -> bool {
    // From one start to the next, where the windows overlap: a block, or
    // two if a window ends between them.
    match step {
        Some(step) if step < size => {
            let blocks = if size.is_multiple_of(step) { 1 } else { 2 };
            step >= LABELS_FROM * blocks
        }
        _ => size >= LABELS_FROM,
    }
}

/// Dense labels of 64-bit keys, 0, 1, ... in the order they first occur: an
/// open-addressed table whose slots point into the list of distinct keys, so
/// that it is compared exactly and emptied at the cost of the distinct keys.
struct Labels {
    /// 1 + the label of the key in the slot, or 0.
    slots: Vec<u32>,
    shift: u32,
    /// By label: the key, its slot, and how many were given it.
    keys: Vec<u64>,
    at: Vec<u32>,
    count: Vec<u32>,
}

impl Labels {
    /// For up to `n` distinct keys.
    fn new(n: usize) -> Labels {
        let bits = (2 * n.max(1)).next_power_of_two().trailing_zeros().max(4);
        Labels {
            slots: vec![0; 1 << bits],
            shift: 64 - bits,
            keys: Vec::new(),
            at: Vec::new(),
            count: Vec::new(),
        }
    }

    fn clear(&mut self) {
        for &s in &self.at {
            self.slots[s as usize] = 0;
        }
        self.keys.clear();
        self.at.clear();
        self.count.clear();
    }

    /// The label of `key`, counted.
    #[inline(always)]
    fn label(&mut self, key: u64) -> u32 {
        let mask = self.slots.len() - 1;
        // Fibonacci hashing, the high half folded in first: a pair of labels
        // differs in both halves.
        let mixed = (key ^ (key >> 29)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let mut s = (mixed >> self.shift) as usize;
        loop {
            let slot = self.slots[s & mask];
            if slot == 0 {
                self.keys.push(key);
                self.at.push((s & mask) as u32);
                self.count.push(1);
                self.slots[s & mask] = self.keys.len() as u32;
                return self.keys.len() as u32 - 1;
            }
            let l = slot as usize - 1;
            if self.keys[l] == key {
                self.count[l] += 1;
                return slot - 1;
            }
            s += 1;
        }
    }
}

/// Bit `c` of `rows[r]` to bit `r` of the result's word `c` (Hacker's
/// Delight 7-3, for the lowest bit first).
fn transpose(x: &mut [u64; 64]) {
    let (mut j, mut mask) = (32, 0x0000_0000_FFFF_FFFFu64);
    while j != 0 {
        for block in x.chunks_exact_mut(2 * j) {
            let (low, high) = block.split_at_mut(j);
            for (l, h) in low.iter_mut().zip(high) {
                let t = ((*l >> j) ^ *h) & mask;
                *l ^= t << j;
                *h ^= t;
            }
        }
        j /= 2;
        mask ^= mask << j;
    }
}

/// Two labels as one key.
#[inline(always)]
fn pair(a: u32, b: u32) -> u64 {
    (a as u64) << 32 | b as u64
}

/// Each haplotype's alleles at the sites `sites` (at most 64) as one word.
fn keys_of(p: &Panel, sites: Range<usize>, keys: &mut [u64]) {
    for (w, out) in keys.chunks_mut(64).enumerate() {
        let mut x = [0u64; 64];
        for (r, site) in x.iter_mut().zip(sites.clone()) {
            *r = p.row(site)[w];
        }
        transpose(&mut x);
        out.copy_from_slice(&x[..out.len()]);
    }
}

/// Each haplotype's label over the sites `sites`, into `out`.
fn label_block(
    p: &Panel,
    sites: Range<usize>,
    out: &mut [u32],
    keys: &mut [u64],
    table: &mut Labels,
) {
    let mut from = sites.start;
    while from < sites.end {
        let to = sites.end.min(from + 64);
        keys_of(p, from..to, keys);
        table.clear();
        if from == sites.start {
            for (l, &k) in out.iter_mut().zip(&*keys) {
                *l = table.label(k);
            }
        } else {
            for k in keys.iter_mut() {
                *k = table.label(*k) as u64;
            }
            table.clear();
            for (l, &k) in out.iter_mut().zip(&*keys) {
                *l = table.label(pair(*l, k as u32));
            }
        }
        from = to;
    }
}

/// Each haplotype's label over the sites of `out` and of `with` together,
/// into `out`.
fn join(out: &mut [u32], with: &[u32], table: &mut Labels) {
    table.clear();
    for (l, &w) in out.iter_mut().zip(with) {
        *l = table.label(pair(*l, w));
    }
}

/// The statistics of `wins` from labels of the haplotypes: two haplotypes
/// have one label over a run of sites exactly when they agree there. The
/// starts and ends of the windows cut the sites into blocks. A block's
/// labels are those of its sites' bits, and the labels of two adjoining runs
/// give those of both, as the pairs of labels do. Every window is the run
/// from its first block to a middle (`front`, one for each start before the
/// middle, extended backwards) joined with the run from the middle to its
/// end (`back`, extended as the windows move on); a window that starts past
/// the middle sets the next one. So a window costs about three joins and the
/// blocks it adds, whatever its size, against a sort at each of its sites.
fn scan_windows_labels(p: &Panel, wins: &[(usize, usize)]) -> Vec<GarudWindow> {
    let mut cuts: Vec<usize> = wins.iter().flat_map(|&(f, l)| [f, l + 1]).collect();
    cuts.sort_unstable();
    cuts.dedup();
    let block_at = |site: usize| cuts.binary_search(&site).expect("a window's edge");
    let sites = |b: usize| cuts[b]..cuts[b + 1];
    let m = p.m;
    let (mut keys, mut table) = (vec![0u64; m], Labels::new(m));
    // `front[i]`: the labels of blocks `middle - 1 - i .. middle`; `spare`:
    // vectors that an earlier middle had.
    let mut front: Vec<Vec<u32>> = Vec::new();
    let mut spare: Vec<Vec<u32>> = Vec::new();
    // The labels of blocks `middle .. end`, if any, and of the last one.
    let (mut back, mut block) = (vec![0u32; m], vec![0u32; m]);
    let (mut middle, mut end) = (0, 0);
    let mut out = Vec::with_capacity(wins.len());
    for &(first, last) in wins {
        let (b0, b1) = (block_at(first), block_at(last + 1));
        if b0 >= middle {
            // The next middle: this window's end.
            (middle, end) = (b1, b1);
            spare.append(&mut front);
            for b in (b0..b1).rev() {
                let mut labels = spare.pop().unwrap_or_else(|| vec![0; m]);
                label_block(p, sites(b), &mut labels, &mut keys, &mut table);
                if let Some(after) = front.last() {
                    join(&mut labels, after, &mut table);
                }
                front.push(labels);
            }
        }
        while end < b1 {
            if end == middle {
                label_block(p, sites(end), &mut back, &mut keys, &mut table);
            } else {
                label_block(p, sites(end), &mut block, &mut keys, &mut table);
                join(&mut back, &block, &mut table);
            }
            end += 1;
        }
        let labels = &front[middle - 1 - b0];
        table.clear();
        if end == middle {
            for &l in labels {
                table.label(l as u64);
            }
        } else {
            for (&a, &b) in labels.iter().zip(&back) {
                table.label(pair(a, b));
            }
        }
        let mut groups = Groups::default();
        for &c in &table.count {
            groups.add(c as u64);
        }
        out.push(groups.window(first, last, m as u64));
    }
    out
}

/// The statistics of consecutive windows `wins` (ascending starts), from one
/// PBWT pass over their sites.
fn scan_windows_pbwt(p: &Panel, wins: &[(usize, usize)]) -> Vec<GarudWindow> {
    let Some(&(start, _)) = wins.first() else {
        return Vec::new();
    };
    let end = wins.last().unwrap().1;
    let mut pbwt = Pbwt::new(p.m);
    let mut counts = Vec::with_capacity(p.m);
    let mut out = Vec::with_capacity(wins.len());
    // Windows end in the order they start (equal sizes).
    let mut next = 0;
    for site in start..=end {
        let step = site - start;
        pbwt.update_row(step, p.row(site), p.n1[site] as usize);
        while next < wins.len() && wins[next].1 == site {
            let (first, last) = wins[next];
            let s = (first - start) as u32;
            counts.clear();
            let mut run = 1u64;
            for &d in &pbwt.divergences()[1..p.m] {
                if d <= s {
                    run += 1;
                } else {
                    counts.push(run);
                    run = 1;
                }
            }
            counts.push(run);
            out.push(GarudWindow::from_counts(first, last, &counts, p.m as u64));
            next += 1;
        }
    }
    out
}

/// Every window of every panel, on up to `threads` threads (teams of `team`
/// with `--team`, else `Schedule::columns` decides): one vector per
/// panel, in order, and the number of chunks. Windows are scanned in chunks of consecutive windows,
/// each from a fresh PBWT at its first window's start (the groups of a window
/// depend only on its own sites).
pub fn scan_panels(
    panels: &[Panel],
    prm: &GarudParams,
    threads: usize,
    team: Option<usize>,
) -> (Vec<Vec<GarudWindow>>, usize) {
    // (panel, windows) tasks: chunks sized so that every thread has a few,
    // and the sites rescanned between chunks (size - step each) stay small.
    let all: Vec<Vec<(usize, usize)>> = panels.iter().map(|p| windows(p, prm)).collect();
    // Tasks at once: each a team of threads where columns of many
    // haplotypes would crowd the cache (`Schedule::columns`). Only the PBWT
    // has work for a team: windows grouped by labels take a thread each.
    let schedule = if labels(prm.size, Some(prm.step)) {
        Schedule::singles(threads, Machine::detect())
    } else {
        Schedule::columns(panels, threads, team, Machine::detect())
    };
    let workers = schedule.workers;
    let total: usize = all.iter().map(Vec::len).sum();
    let most = total
        .div_ceil(4 * workers)
        .max(prm.size / prm.step.max(1) * 4)
        .max(1);
    // Fewer windows a chunk where that shortens the run: a chunk of c
    // windows scans (c - 1) step + size sites, and the chunks run in rounds
    // of `workers`. Short regions have too few windows for `most` to give
    // every thread one (1 Mb, 20 windows: one chunk of 1,350 sites, against
    // 20 of 400).
    let rounds = |c: usize| {
        let tasks: usize = all.iter().map(|w| w.len().div_ceil(c)).sum();
        tasks.div_ceil(workers) * ((c - 1) * prm.step + prm.size)
    };
    let per_chunk = (1..=most).rev().min_by_key(|&c| rounds(c)).unwrap_or(1);
    let tasks: Vec<(usize, &[(usize, usize)])> = all
        .iter()
        .enumerate()
        .flat_map(|(k, w)| w.chunks(per_chunk).map(move |c| (k, c)))
        .collect();
    let results: Vec<std::sync::Mutex<Vec<GarudWindow>>> =
        tasks.iter().map(|_| Default::default()).collect();
    let next = AtomicUsize::new(0);
    let schedule = schedule.fit(tasks.len());
    std::thread::scope(|sc| {
        for w in 0..schedule.workers {
            let team = schedule.team(w);
            let (next, tasks, results) = (&next, &tasks, &results);
            sc.spawn(move || {
                loop {
                    let t = next.fetch_add(1, Ordering::Relaxed);
                    let Some(&(k, wins)) = tasks.get(t) else {
                        break;
                    };
                    *results[t].lock().unwrap() = if team > 1 && !by_labels(wins) {
                        scan_windows_team(&panels[k], wins, team)
                    } else {
                        scan_windows(&panels[k], wins)
                    };
                }
            });
        }
    });
    let mut out: Vec<Vec<GarudWindow>> = panels.iter().map(|_| Vec::new()).collect();
    for ((k, _), r) in tasks.iter().zip(results) {
        out[*k].extend(r.into_inner().unwrap());
    }
    (out, tasks.len())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::{Rng, portable, random_panel};
    use std::collections::HashMap;

    /// By definition: hash each haplotype's alleles over the window.
    fn brute(p: &Panel, first: usize, last: usize) -> GarudWindow {
        let mut groups: HashMap<Vec<u8>, u64> = HashMap::new();
        for h in 0..p.m {
            let key: Vec<u8> = (first..=last).map(|s| p.allele(s, h)).collect();
            *groups.entry(key).or_default() += 1;
        }
        let counts: Vec<u64> = groups.into_values().collect();
        GarudWindow::from_counts(first, last, &counts, p.m as u64)
    }

    #[test]
    fn teams_equal_one_thread() {
        let _serial = crate::testutil::many_threads();
        // Teams that do not divide the haplotypes and teams larger than
        // them; windows of several sizes and steps; integer group sums, so
        // equal bit for bit.
        for (seed, m, nsites) in [(1, 40, 200), (2, 6, 120), (3, 130, 300), (4, 4, 60)] {
            let p = random_panel(seed, m, nsites);
            for (size, step) in [(10, 3), (40, 7), (25, 25)] {
                let prm = GarudParams { size, step };
                let wins = windows(&p, &prm);
                if wins.is_empty() {
                    continue;
                }
                let want = scan_windows(&p, &wins);
                let what = format!("seed {seed}, m {m}, size {size}, portable");
                assert_eq!(portable(|| scan_windows_pbwt(&p, &wins)), want, "{what}");
                assert_eq!(portable(|| scan_windows_team(&p, &wins, 3)), want, "{what}");
                for k in [2, 3, 5, 13, 64] {
                    for c in [1, 4, wins.len()] {
                        let got: Vec<GarudWindow> = wins
                            .chunks(c)
                            .flat_map(|w| scan_windows_team(&p, w, k))
                            .collect();
                        assert_eq!(
                            got, want,
                            "seed {seed}, m {m}, size {size}, team {k}, chunk {c}"
                        );
                    }
                }
            }
        }
    }

    /// Copies of few founders with rare flips, so that long windows have
    /// large groups as well as single haplotypes.
    fn panel_of_copies(seed: u64, m: usize, nsites: usize) -> Panel {
        let mut rng = Rng(seed);
        let parent: Vec<u64> = (0..m).map(|_| rng.next() % 6).collect();
        let rows: Vec<Vec<u8>> = (0..nsites)
            .map(|_| {
                let f = rng.next();
                let flipped = |rng: &mut Rng| rng.next().is_multiple_of(200) as u8;
                parent
                    .iter()
                    .map(|&q| (f >> q) as u8 & 1 ^ flipped(&mut rng))
                    .collect()
            })
            .collect();
        crate::testutil::panel(&rows.iter().map(|r| &r[..]).collect::<Vec<_>>())
    }

    #[test]
    fn labels_equal_the_pbwt() {
        // Steps that do and do not divide the size, blocks over 64 sites,
        // steps larger than the window, chunks of every length.
        let layouts = [(1, 1), (40, 10), (50, 8), (47, 9), (200, 70), (150, 150)];
        let more = [(20, 90), (400, 50), (130, 129), (65, 64)];
        for (seed, m) in [(1, 4), (2, 62), (3, 64), (4, 130), (5, 300), (6, 66)] {
            let p = panel_of_copies(seed, m, 500);
            let mut shared = 0;
            for (size, step) in layouts.into_iter().chain(more) {
                let wins = windows(&p, &GarudParams { size, step });
                for c in [1, 2, 7, wins.len()] {
                    for w in wins.chunks(c) {
                        let got = scan_windows_labels(&p, w);
                        let what = format!("m {m}, size {size}, step {step}, chunk {c}");
                        assert_eq!(got, scan_windows_pbwt(&p, w), "{what}");
                        let some = |g: &&GarudWindow| 2 < g.haplotypes && g.haplotypes < m;
                        shared += got.iter().filter(some).count();
                    }
                }
            }
            assert!(
                m < 60 || shared > 100,
                "m {m}: {shared} windows with groups"
            );
        }
    }

    #[test]
    fn labels_where_blocks_are_long() {
        let by = |size: usize, step: usize| {
            by_labels(&windows(
                &random_panel(1, 4, 900),
                &GarudParams { size, step },
            ))
        };
        assert!(by(DEFAULT_SIZE, DEFAULT_STEP));
        assert!(by(400, 40) && by(400, 60) && by(60, 60) && by(50, 200) && by(900, 1));
        assert!(!by(400, 20) && !by(400, 1) && !by(400, 45) && !by(20, 200));
        assert!(!by_labels(&[]));
        // Where the windows of a run go by labels, a chunk of one window
        // does too: such a run has no task for a team (`scan_panels`).
        for size in 1..200 {
            for step in 1..200 {
                assert!(!labels(size, Some(step)) || labels(size, None));
            }
        }
    }

    #[test]
    fn statistics_of_counts() {
        // 10 haplotypes: 5, 3, 1, 1. f = 0.5, 0.3, 0.1, 0.1.
        let w = GarudWindow::from_counts(0, 0, &[1, 3, 1, 5], 10);
        let close = |a: f64, b: f64| (a - b).abs() < 1e-15;
        assert!(close(w.h1, 0.25 + 0.09 + 0.01 + 0.01));
        assert!(close(w.h12, 0.64 + 0.02));
        assert!(close(w.h123, 0.81 + 0.01));
        assert!(close(w.h2_h1, 0.11 / 0.36));
        assert_eq!(w.haplotypes, 4);
    }

    #[test]
    fn pbwt_groups_equal_brute_force() {
        for (seed, m) in [(1, 4), (2, 18), (3, 64), (4, 66), (5, 150)] {
            let p = random_panel(seed, m, 300);
            for (size, step) in [(1, 1), (7, 3), (40, 40), (50, 7), (300, 1)] {
                let prm = GarudParams { size, step };
                let wins = windows(&p, &prm);
                assert_eq!(
                    wins.len(),
                    (300 - size) / step + 1,
                    "size {size}, step {step}"
                );
                for threads in [1, 3] {
                    let got = scan_panels(std::slice::from_ref(&p), &prm, threads, None)
                        .0
                        .remove(0);
                    assert_eq!(got.len(), wins.len());
                    for (g, &(first, last)) in got.iter().zip(&wins) {
                        assert_eq!(
                            *g,
                            brute(&p, first, last),
                            "m {m}, size {size}, step {step}"
                        );
                    }
                }
            }
        }
    }
}
