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
//! The groups come from the PBWT rather than from hashing: after the update
//! to step e, `a[i-1]` and `a[i]` agree over steps s..=e exactly when
//! `d[i] <= s`, so a window's groups are the runs of `a` that no `d[i] > s`
//! breaks: one pass over the column at the window's last site. The sums are
//! of integer counts (H1 n^2 = sum c^2, H12 n^2 = H1 n^2 + 2 c1 c2, ...), so
//! the values do not depend on the order of summation.

use crate::panel::Panel;
use crate::pbwt::Pbwt;
use crate::schedule::{Machine, Schedule};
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

/// The statistics of consecutive windows `wins` (ascending starts), from one
/// PBWT pass over their sites.
fn scan_windows(p: &Panel, wins: &[(usize, usize)]) -> Vec<GarudWindow> {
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
    // haplotypes would crowd the cache (`Schedule::columns`).
    let schedule = Schedule::columns(panels, threads, team, Machine::detect());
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
                    *results[t].lock().unwrap() = if team > 1 {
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
    use crate::testutil::{portable, random_panel};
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
                assert_eq!(portable(|| scan_windows(&p, &wins)), want, "{what}");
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
