//! How a scan runs (`Schedule`: tasks at once, teams, chunks) and the shared
//! work queue. How far a chunk must scan past its edges is the statistic's
//! `Reach`, so the plan follows the statistic.
//!
//! Every decision rests on constants measured on the Xeon (44 cores, 97.5 MB
//! cache), each documented with its grid; another machine refits them here:
//! - chunks: `GUIDED_DIV`, `MIN_CHUNK_OVERLAP_FRACTION`, `CORES_IN_FLIGHT`,
//!   `MAX_CHUNK_OVERLAPS`, `MIN_CHUNK`, `GROUPED_CHUNK_OVERLAP_FRACTION`;
//! - tasks at once and teams: `TASK_BYTES_PER_HAPLOTYPE`,
//!   `MIN_TEAM_HAPLOTYPES`, `Teams::ELEVEN`, `DEFAULT_CACHE`, and the
//!   physical-core cap in `Machine::scan_threads`;
//! - scans by groups of haplotypes: `GROUPED_BYTES_PER_HAPLOTYPE`,
//!   `TEAMS_BEFORE_GROUPS_FROM`, and `Grouping::AUTO`.

use crate::counters;
use crate::incremental::{GroupedUse, Grouping};
use crate::integrate::Reach;
use crate::panel::Panel;
use crate::scan::{Direction, Statistic};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

/// The sites a chunk `[start, end)` must scan. For a reach in bp: from the
/// first site at or after `pos - reach` to the first site strictly after
/// `pos + reach`, by binary search on the sorted positions; for a reach in
/// sites, that many sites; and one site more on each side.
pub fn extend_bounds(p: &Panel, start: usize, end: usize, reach: Reach) -> (usize, usize) {
    let span = match reach {
        Reach::Bp(bp) => bp,
        Reach::Sites(k) => {
            // A reach of usize::MAX sites is given for "all of them": k + 1
            // must not wrap to 0.
            let k = k.saturating_add(1);
            return (
                start.saturating_sub(k),
                end.saturating_add(k).min(p.nsites()),
            );
        }
        Reach::Both(bp, k) => {
            let (a, b) = extend_bounds(p, start, end, Reach::Bp(bp));
            let (c, d) = extend_bounds(p, start, end, Reach::Sites(k));
            return (a.min(c), b.max(d));
        }
        Reach::Unbounded => return (0, p.nsites()),
    };
    let pos = &p.pos;
    let want_lo = pos[start].saturating_sub(span);
    let want_hi = pos[end - 1].saturating_add(span);
    // One site beyond the span on EACH side, so the max-extend stop can
    // actually fire inside the window rather than being mistaken for a
    // sequence end. Omitting it on the left costs ~1 locus per chunk boundary.
    let lo = pos.partition_point(|&x| x < want_lo).saturating_sub(1);
    let hi = (pos.partition_point(|&x| x <= want_hi) + 1).min(pos.len());
    (lo, hi)
}

/// How the panel is divided among threads.
#[derive(Clone, Debug)]
pub struct Plan {
    /// Reported site ranges, `[start, end)`, in panel order.
    pub ranges: Vec<(usize, usize)>,
    /// Most sites a chunk may scan beyond its edge, in each direction.
    pub overlap_sites: usize,
}

impl Plan {
    /// Upper bound on sites scanned per site reported, per direction. Each
    /// direction scans past one edge only, and stops once its cores decay, so
    /// the real figure is usually far lower.
    pub fn redundancy(&self) -> f64 {
        let n: usize = self.ranges.iter().map(|r| r.1 - r.0).sum();
        if n == 0 {
            return 1.0;
        }
        let extra = self.overlap_sites * (self.ranges.len() - 1);
        (n + extra.min(n * self.ranges.len())) as f64 / n as f64
    }
}

/// Guided scheduling: each chunk takes this fraction 1/(DIV*T) of what is left.
/// With lazy integration the scan is cheap per site, so the overlap each chunk
/// rescans is what chunks cost, so fewer and larger chunks win until the tail
/// can no longer be balanced. Swept with the minimum below on the simulated
/// design genome at 44 threads: DIV 1 with 0.1-1
/// is flat within 1.4%, DIV 2 is 2-6% slower, 4 and 8 more.
const GUIDED_DIV: usize = 1;
/// Smallest chunk, as a fraction of the overlap. The middle of the flat
/// region; 4 (fewer, larger chunks) is slower again. Judged on the held-out
/// panels against DIV 2 with 0.1: 0.84-1.00 of the scan time, never slower.
const MIN_CHUNK_OVERLAP_FRACTION: f64 = 0.5;
/// Cores in flight, over all workers, that a chunk's size may assume. A chunk
/// holds ~150 bytes of scan state per core (a lazy core, the engine's sums,
/// the right direction's iHH, the results, the step prefix), and guided
/// sizes over a whole genome start at 1/T of it: 44 such chunks took the
/// chicken genome from 1.0 to 1.9 GiB. So a chunk is at most this over T
/// cores (~75 MB in flight in all); 2^20 left long (one 772 Mb chromosome) at
/// 8 threads 45% above the earlier scheduler, this 16% ...
const CORES_IN_FLIGHT: usize = 1 << 19;
/// ... but never below this many overlaps, which keeps the rescanned share
/// to a few percent; at 44 threads on the chicken genome it decides the cap
/// (981 MiB, scan 0.89 s against 0.93 s uncapped before the state shrank).
const MAX_CHUNK_OVERLAPS: f64 = 2.0;
/// Fewest scored sites a chunk takes where the input is too short for the
/// overlap's half (`plan_panels`): below, a task's start costs more than
/// its sites.
const MIN_CHUNK: usize = 32;
/// Smallest chunk of a short input scanned by groups of haplotypes
/// (`Fill::Grouped`), as a fraction of the overlap. Its tasks have no use
/// for smaller ones: a chunk's scan reaches up to an overlap past it, so
/// they only add tasks that compete for the memory (1M haplotypes x 1 Mb,
/// 44 threads, scan: 0.65 s at a quarter, 0.78 at an eighth, 0.89 at as
/// many tasks as threads; a half was slower at 8 threads).
const GROUPED_CHUNK_OVERLAP_FRACTION: f64 = 0.25;

/// Divide the panel's scored sites (`p.score`) into chunks for `threads`
/// workers, with the overlap the statistic's reach needs. An unbounded reach
/// gives no bound on the overlap, so the caller should pass `threads == 1`.
pub fn plan_chunks(p: &Panel, threads: usize, reach: Reach) -> Plan {
    plan_panels(std::slice::from_ref(p), threads, reach)
        .pop()
        .unwrap()
}

/// The overlap, in sites, that reach `reach` needs on panel `p`.
fn overlap_sites(p: &Panel, reach: Reach) -> usize {
    let n = p.nsites();
    let reach = match reach {
        Reach::Bp(bp) => bp as f64 / 1e6,
        Reach::Sites(k) => return k.min(n),
        Reach::Both(bp, k) => {
            return overlap_sites(p, Reach::Bp(bp)).max(overlap_sites(p, Reach::Sites(k)));
        }
        Reach::Unbounded => return n,
    };
    let span_mb = if n > 0 {
        p.coord[n - 1] - p.coord[0]
    } else {
        0.0
    };
    let density = if span_mb > 0.0 {
        n as f64 / span_mb
    } else {
        n as f64
    };
    (reach * density).ceil() as usize
}

/// `plan_chunks` for every panel at once, as their chunks share one queue
/// (`scan_panels`). Work per site varies along a chromosome (slow EHH decay
/// near a sweep keeps more cores active), so T equal chunks would leave
/// threads idle behind the slowest. Chunks therefore shrink as the work left
/// shrinks: each takes 1/(DIV*T) of what is left OF ALL PANELS, so the queue
/// holds large chunks first and small ones only to fill the tail. Each chunk
/// re-scans its cores' extensions past both edges, so few large chunks cost
/// least; sizing by each panel's own remainder, as an earlier version did, cut the
/// chicken genome into 4,639 chunks. None is larger than an equal split of
/// all cores or than the in-flight cap (`CORES_IN_FLIGHT`), or smaller than its panel's
/// minimum, and a sliver at a panel's end joins the chunk before it.
pub fn plan_panels(panels: &[Panel], threads: usize, reach: Reach) -> Vec<Plan> {
    plan(panels, threads, reach, Fill::Threads)
}

/// How small the chunks of a short input may be.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Fill {
    /// `MIN_CHUNK_OVERLAP_FRACTION` of the overlap, as for any input.
    No,
    /// Small enough to give every thread a task.
    Threads,
    /// The same, but no smaller than `GROUPED_CHUNK_OVERLAP_FRACTION`.
    Grouped,
}

/// `plan_panels`, with chunks as small as `fill` allows.
fn plan(panels: &[Panel], threads: usize, reach: Reach, fill: Fill) -> Vec<Plan> {
    let threads = threads.max(1);
    let total: usize = panels.iter().map(|p| p.score.len()).sum();
    let cap = total.div_ceil(threads);
    let mut left = total;
    panels
        .iter()
        .map(|p| {
            let overlap_sites = overlap_sites(p, reach);
            let (first, cores) = (p.score.start, p.score.len());
            // Sizes count scored sites; s and e are offsets into p.score.
            // An input too short to give every thread a task (each chunk is
            // two, one per direction) at that size takes smaller chunks: a
            // chunk's scan ends where its cores' curves do, mostly well
            // before the overlap, so the rest of the overlap costs nothing
            // (1 Mb, 100k haplotypes, iHS at 44 threads: 2 chunks of 700
            // loci at the overlap's half).
            let share = total.div_ceil(threads.div_ceil(2)).max(MIN_CHUNK);
            let fill = match fill {
                Fill::No => usize::MAX,
                Fill::Threads => share,
                Fill::Grouped => {
                    share.max((GROUPED_CHUNK_OVERLAP_FRACTION * overlap_sites as f64) as usize)
                }
            };
            let min_chunk = if threads == 1 {
                cores.max(1)
            } else {
                ((MIN_CHUNK_OVERLAP_FRACTION * overlap_sites as f64) as usize)
                    .min(fill)
                    .max(1)
            };
            let in_flight = (CORES_IN_FLIGHT / threads)
                .max((MAX_CHUNK_OVERLAPS * overlap_sites as f64) as usize);
            let cap = cap.min(in_flight).max(min_chunk);
            let mut ranges = Vec::new();
            let mut s = 0usize;
            while s < cores {
                let size = (left / (GUIDED_DIV * threads)).clamp(min_chunk, cap);
                let mut e = (s + size).min(cores);
                if cores - e < min_chunk / 2 {
                    e = cores; // fold a sliver into this chunk
                }
                ranges.push((first + s, first + e));
                left -= e - s;
                s = e;
            }
            Plan {
                ranges,
                overlap_sites,
            }
        })
        .collect()
}

/// Bytes a scan task works on per haplotype: the PBWT's `a`, `d` and the
/// next column's two, and the prefix counts, 4 bytes each.
const TASK_BYTES_PER_HAPLOTYPE: usize = 20;
/// Bytes a task that scans groups of haplotypes works on per haplotype: a
/// 16-bit label. What it keeps per group is small beside them.
const GROUPED_BYTES_PER_HAPLOTYPE: usize = 2;
/// Fewest haplotypes whose scan is planned for groups (`Schedule::grouped`).
/// Narrower panels are scanned by groups too (`Grouping::AUTO`), but real
/// ones leave them early, and at 20 bytes a haplotype all threads' tasks fit
/// the cache either way. So they keep the region split, whose chunks may be
/// small enough to give every thread a task.
const GROUPED_PLAN_FROM: usize = 10_000;
/// Fewest haplotypes at which a team pays: below, a step is too short for
/// its barriers. At 100k teams of 11 beat the region split where it leaves
/// threads idle (1 Mb) and lose where it does not (10 Mb: 1.7-3.5x for every
/// statistic); at 10,000 (cohort) they lose. It is `Teams::from`, for the
/// statistics the region split scans and for H12's columns. Those scanned by
/// groups of haplotypes take no teams unless the groups are off, and iHS from
/// `TEAMS_BEFORE_GROUPS_FROM` haplotypes.
const MIN_TEAM_HAPLOTYPES: usize = 100_000;
/// iHS, alone or with nSL, is scanned on teams rather than by groups of
/// haplotypes from this many haplotypes on, where the groups' plan leaves
/// threads idle (`Schedule::few_tasks`). Set with iHS and nSL together on
/// 524 timed cases of three simulated Quebec chromosomes (0.5 to 4 Mb and
/// longer, one cell in 33,000 to one in 1,000 flipped, 22 and 44 threads, 40
/// cases at 8 or 16) and confirmed on 548 of two others (22 and 44). Where
/// it takes teams, teams of 11 need 0.74 of the groups' time (0.67 to 0.82).
/// That averages three flip rates alike: 1.02 at one in 33,000, 0.82 at one
/// in 10,000, 0.49 at one in 1,000, and 0.91 (0.81 to 1.03) without the
/// last. The real rate at this width is not known. At 400,000 haplotypes
/// only one in 1,000 gains in every case, and the worst is 2 Mb at 44
/// threads with one in 33,000, 1.63 (1.45 to 1.83). At 280,000 the gain is
/// not sure.
///
/// With tasks for half to three quarters of the threads teams win where many
/// cells are flipped (0.6 to 1.0) and lose where few are (1.2 to 2.2). The
/// number of distinct haplotypes over 64 sites in four places does not tell
/// the two apart. Over 256 or 1,024 sites it seems to, but the counting is
/// estimated, not measured, to cost most of the gain or all of it.
///
/// These cases forced teams of 11. The plan this code makes for itself was
/// timed on 0.5 Mb of 1,000,000 haplotypes, where it takes one chunk and two
/// larger teams: 0.21 to 0.52 of the groups' time over twelve cases. On ten
/// windows of chr19 and chr22, 400,000 to 2,000,000 haplotypes, three rates,
/// 1 and 2 Mb, it takes 0.79 of the groups' time at 33 threads and 0.80 at 40
/// (iHS with nSL), and for iHS alone 0.75 where it takes teams at 22 and 44.
///
/// Known miss: 2 Mb with one in 33,000 at every thread count timed from 33 up,
/// 1.18 to 1.71 of the groups' time at 33 and 40, up to 265 ms; at 40 threads
/// and 400,000 haplotypes also 1.47 with one in 10,000, which is the one cell
/// of the eighteen on 2 Mb that is slower than 1.4.0 as well (1.10, 72 ms).
/// The rule keeps the miss because on 2 Mb over all three rates the two plans
/// are level at 33 and 40 threads, the loss on the cleanest panels being paid
/// for by the gain on the rest.
const TEAMS_BEFORE_GROUPS_FROM: usize = 400_000;
/// When a statistic's direction tasks may run on teams (src/team.rs): from
/// `from` haplotypes, where the region split would leave a team's worth of
/// threads idle (`choose_teams`), on teams of `size` threads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Teams {
    pub from: usize,
    pub size: usize,
}

impl Teams {
    /// Every statistic: teams of 11. For XP (`IncrementalPops`), iHH12
    /// (`IncrementalTop`) and unphased (`IncrementalGeno`) best or
    /// indistinguishable against 22 on 300k, 600k and 1M panels of 1 and 10
    /// Mb wherever teams beat the region split. For iHS and nSL
    /// (`Incremental`), on 1 Mb of 1M and 2M haplotypes at 44 threads, where
    /// both sizes plan the same two chunks, teams of 11 take 0.84 of 22's
    /// time on both chromosomes, and the program picks 11 itself. Forcing a
    /// size at another length or thread count changes the chunk plan with it,
    /// so those are untimed. On 0.5 Mb at 33 threads the two teams of 16 and
    /// 17 that the program plans took 0.75 to 0.87 of the time of teams of 11.
    pub const ELEVEN: Teams = Teams {
        from: MIN_TEAM_HAPLOTYPES,
        size: 11,
    };
}

/// Cache assumed where the machine does not report one.
const DEFAULT_CACHE: usize = 32 << 20;

/// What the machine offers a scan.
#[derive(Clone, Copy, Debug, Default)]
pub struct Machine {
    /// Physical cores; None where unknown.
    pub cores: Option<usize>,
    /// Last-level cache in bytes; None where unknown (`DEFAULT_CACHE`).
    pub cache: Option<usize>,
}

impl Machine {
    pub fn detect() -> Machine {
        Machine {
            cores: crate::cores::Cores::detect().physical,
            cache: crate::cores::last_level_cache(),
        }
    }

    /// Scan threads of `threads`: one per physical core. A sibling
    /// hyperthread finds no slots in the scan's loops (IPC ~4.5): 88
    /// threads on the Xeon's 44 cores scanned slower than 44 or as fast,
    /// never faster (region split, grid of 2026-11-19; H12, 2026-11-21: scan
    /// 0.25 against 0.35 s on m1-1, 0.20 against 0.33 s on m100k-10). The
    /// load has the same cap (`cores::load_threads`).
    pub fn scan_threads(&self, threads: usize) -> usize {
        match self.cores {
            Some(cores) => threads.min(cores.max(1)),
            None => threads,
        }
    }
}

/// How a scan runs, decided once before it: how many tasks at once, on how
/// many threads, and (region split) the chunks. `workers <= threads <=
/// available`; the workers share the threads out as teams (src/team.rs)
/// when `threads > workers`, else each works alone.
#[derive(Clone, Debug)]
pub struct Schedule {
    /// Scan threads the run may use.
    pub available: usize,
    /// Tasks at once, one per worker.
    pub workers: usize,
    /// Threads the workers share out among them.
    pub threads: usize,
    /// One per panel: its chunks (empty for H12, whose tasks are windows).
    pub plans: Vec<Plan>,
    /// Why fewer workers than `available`, for the report.
    why: String,
    /// When the workers scan by groups of haplotypes.
    grouping: Grouping,
}

impl Schedule {
    /// How `stat` is scanned over `panels`: by groups of haplotypes, one
    /// thread a task (`Schedule::grouped`), or by the region split, alone or on
    /// teams (`Schedule::regions`). `--team` always gives the region split.
    pub fn of<S: Statistic>(
        panels: &[Panel],
        stat: &S,
        threads: usize,
        team: Option<usize>,
        machine: Machine,
    ) -> Schedule {
        let grouping = Grouping::current();
        let m = panels.iter().map(|p| p.m).max().unwrap_or(0);
        let plain = || Schedule::regions(panels, stat.reach(), S::TEAMS, threads, team, machine);
        let by_groups = stat.grouped() && grouping.takes(m) && m >= GROUPED_PLAN_FROM;
        if !by_groups || team.is_some() {
            return plain();
        }
        let grouped = Schedule::grouped(panels, stat.reach(), threads, machine);
        if !S::TEAMS_FOR_FEW_TASKS {
            return grouped;
        }
        let mut plain = Grouping::OFF.with(plain);
        let few = m >= TEAMS_BEFORE_GROUPS_FROM
            && S::TEAMS.is_some_and(|teams| grouped.few_tasks(teams.size));
        if !(few && plain.teams()) {
            return grouped;
        }
        plain.why = format!(
            "groups of haplotypes would leave {} threads idle",
            grouped.available - grouped.tasks()
        );
        plain
    }

    /// Whether this plan by groups of haplotypes, one thread a task, has too
    /// few tasks for the threads: at most half as many, and a team's worth of
    /// threads without one. A short input has few, since a task reads up to
    /// an overlap past its chunk: on 1 Mb the longest takes as long at 44
    /// threads as at 8, however small the chunks. So has a long one on a
    /// small cache, as the chunks are planned for the workers it allows: at
    /// 44 threads 20 tasks for 5 Mb of 1,000,000 haplotypes with 32 MB, and
    /// for 250 Mb of 2,850,000 with 16 MB. Teams were not timed there.
    /// The count is the wrong proxy where few haplotypes differ, since a scan
    /// by groups then costs little: see the miss on 2 Mb at
    /// `TEAMS_BEFORE_GROUPS_FROM`.
    fn few_tasks(&self, team: usize) -> bool {
        let tasks = self.tasks();
        let idle = self.available.saturating_sub(tasks);
        tasks > 0 && 2 * tasks <= self.available && idle >= team
    }

    /// The direction tasks of the chunks: two each.
    fn tasks(&self) -> usize {
        2 * self.plans.iter().map(|p| p.ranges.len()).sum::<usize>()
    }

    /// The region split of tasks that scan groups of haplotypes
    /// (`incremental::Grouped`): each on one thread, no team, as such a task
    /// reads the labels of a few carriers rather than whole columns, and as
    /// many at once as the cache holds their labels.
    fn grouped(panels: &[Panel], reach: Reach, threads: usize, machine: Machine) -> Schedule {
        let m = panels.iter().map(|p| p.m).max().unwrap_or(0);
        let available = machine.scan_threads(threads).max(1);
        let cache = machine.cache.unwrap_or(DEFAULT_CACHE);
        let set = GROUPED_BYTES_PER_HAPLOTYPE * m.max(1);
        let workers = available.min((cache / set).max(1));
        let why = if workers < available {
            format!(
                "{m} haplotypes, {:.1} MB a task, {:.1} MB cache",
                set as f64 / 1e6,
                cache as f64 / 1e6
            )
        } else {
            String::new()
        };
        let plans = plan(panels, workers, reach, Fill::Grouped);
        Schedule::planned(plans, available, workers, workers, why)
    }

    /// The region split: chunks of every panel, each direction of a chunk a
    /// task, for a statistic of reach `reach` and teams `teams`, on
    /// `threads` threads (`--threads`) or teams of `team` (`--team`).
    pub fn regions(
        panels: &[Panel],
        reach: Reach,
        teams: Option<Teams>,
        threads: usize,
        team: Option<usize>,
        machine: Machine,
    ) -> Schedule {
        let available = machine.scan_threads(threads);
        let (workers, shared, why) = match team {
            Some(k) => {
                let w = (available / k.max(1)).max(1);
                (w, available, "set by --team".to_string())
            }
            None => at_once(panels, available, reach, teams, machine.cache),
        };
        let workers = workers.clamp(1, available.max(1));
        let shared = shared.clamp(workers, available.max(1));
        let plans = plan_panels(panels, workers, reach);
        Schedule::planned(plans, available, workers, shared, why)
    }

    /// `workers` on `threads` of the `available` threads, for the chunks
    /// `plans`.
    fn planned(
        plans: Vec<Plan>,
        available: usize,
        workers: usize,
        threads: usize,
        why: String,
    ) -> Schedule {
        let tasks = 2 * plans.iter().map(|plan| plan.ranges.len()).sum::<usize>();
        Schedule {
            available,
            workers,
            threads,
            plans,
            why,
            grouping: Grouping::current(),
        }
        .fit(tasks)
    }

    /// H12's windows (src/garud.rs), whose tasks are PBWT columns alone,
    /// on one thread per physical core (`Machine::scan_threads`): every
    /// thread a task, or teams of 11 where the cache holds a team's worth of
    /// working sets fewer than there are threads, as `choose_teams` (1M x
    /// 10 Mb: the scan at 44 threads was slower than at 22, 3.80 against
    /// 2.88 s, 44 columns of 20 MB at once), or teams of `team` (`--team`).
    /// The caller sizes its tasks by `workers`, then `fit`s them.
    pub fn columns(
        panels: &[Panel],
        threads: usize,
        team: Option<usize>,
        machine: Machine,
    ) -> Schedule {
        let m = panels.iter().map(|p| p.m).max().unwrap_or(0);
        let available = machine.scan_threads(threads).max(1);
        let cache = machine.cache.unwrap_or(DEFAULT_CACHE);
        let region = available.min((cache / (TASK_BYTES_PER_HAPLOTYPE * m.max(1))).max(1));
        let (workers, why) = match team {
            Some(k) => ((available / k.max(1)).max(1), "set by --team".to_string()),
            None => match choose_teams(m, available, region, Some(Teams::ELEVEN)) {
                Some(Teams { size, .. }) => (
                    (available / size).max(1),
                    format!(
                        "{m} haplotypes, {:.1} MB a column, {:.1} MB cache",
                        (TASK_BYTES_PER_HAPLOTYPE * m) as f64 / 1e6,
                        cache as f64 / 1e6
                    ),
                ),
                _ => (available, String::new()),
            },
        };
        Schedule {
            available,
            workers,
            threads: available,
            plans: Vec::new(),
            why,
            grouping: Grouping::current(),
        }
    }

    /// H12's windows where they are grouped by labels (src/garud.rs): every
    /// thread a task, on one thread per physical core. A task reads the
    /// panel's rows and keeps a label per haplotype, which a team cannot
    /// share, so the teams of `columns` left all but one thread of each
    /// idle (1M x 10 Mb, windows of 400 sites every 50: the scan took 0.97 s
    /// at 44 threads and 1.83 s at 22 on teams, 0.17 and 0.23 s without).
    pub fn singles(threads: usize, machine: Machine) -> Schedule {
        let available = machine.scan_threads(threads).max(1);
        Schedule {
            available,
            workers: available,
            threads: available,
            plans: Vec::new(),
            why: String::new(),
            grouping: Grouping::current(),
        }
    }

    /// Workers and threads given a fixed plan (tests, `scan`): `workers`
    /// tasks at once on `threads` threads, as teams where more.
    pub fn fixed(plans: Vec<Plan>, workers: usize, threads: usize) -> Schedule {
        let threads = threads.max(1);
        let workers = workers.clamp(1, threads);
        let tasks = 2 * plans.iter().map(|plan| plan.ranges.len()).sum::<usize>();
        Schedule {
            available: threads,
            workers,
            threads,
            plans,
            why: String::new(),
            grouping: Grouping::current(),
        }
        .fit(tasks)
    }

    /// No more workers than `tasks`. With teams, the workers still share
    /// every thread; without, the threads beyond the tasks stay idle:
    /// shared out, they made teams of 2-3 on 10,000 haplotypes, where teams
    /// lose (cohort, 20 tasks on 44 threads: scan 0.097 s against 0.059 at
    /// 22 threads).
    pub fn fit(mut self, tasks: usize) -> Schedule {
        let workers = self.workers.min(tasks.max(1));
        if workers < self.workers {
            if self.threads == self.workers {
                self.threads = workers;
            }
            self.workers = workers;
            let only = format!("{tasks} tasks");
            self.why = if self.why.is_empty() {
                only
            } else {
                format!("{}, only {only}", self.why)
            };
        }
        self
    }

    /// Whether workers share threads as teams.
    pub fn teams(&self) -> bool {
        self.threads > self.workers
    }

    /// The team of worker `w`: the threads shared out as evenly as they
    /// go; 1 without teams.
    pub fn team(&self, w: usize) -> usize {
        if self.teams() {
            self.threads / self.workers + usize::from(w < self.threads % self.workers)
        } else {
            1
        }
    }

    /// For the report: ", 4 at once on teams of 11 threads (why)", ", 20 at
    /// once, 24 threads idle (why)", or nothing when every thread runs a
    /// task of its own.
    pub fn describe(&self) -> String {
        if self.teams() {
            let (big, small) = (self.team(0), self.team(self.workers - 1));
            let size = if big == small {
                format!("{big}")
            } else {
                format!("{small}-{big}")
            };
            format!(
                ", {} at once on teams of {size} threads ({})",
                self.workers, self.why
            )
        } else if self.workers < self.available {
            format!(
                ", {} at once, {} threads idle ({})",
                self.workers,
                self.available - self.workers,
                self.why
            )
        } else {
            String::new()
        }
    }
}

/// How many tasks run at once, how many threads they share out among them as
/// teams (src/team.rs), and why (empty when every thread runs a task of its
/// own).
/// No more run at once than the last-level cache `cache` holds working sets
/// of (`TASK_BYTES_PER_HAPLOTYPE` a haplotype): beyond it they compete for
/// memory bandwidth, and more threads became slower (100k haplotypes on
/// 100 Mb: scan 3.6 s at 44 threads, 5.4 s at 88). Below
/// the statistic's `Teams::from` a team does not pay, so the threads beyond
/// that stay idle. From it on, teams of the statistic's size.
fn at_once(
    panels: &[Panel],
    threads: usize,
    reach: Reach,
    teams: Option<Teams>,
    cache: Option<usize>,
) -> (usize, usize, String) {
    let m = panels.iter().map(|p| p.m).max().unwrap_or(0);
    let threads = threads.max(1);
    if threads < 2 || m == 0 {
        return (threads, threads, String::new());
    }
    let cache = cache.unwrap_or(DEFAULT_CACHE);
    // The region split's tasks at chunks of the usual size (smaller chunks
    // only fill threads that would idle otherwise).
    let tasks: usize = 2 * plan(panels, threads, reach, Fill::No)
        .iter()
        .map(|plan| plan.ranges.len())
        .sum::<usize>();
    let region = threads
        .min((cache / (TASK_BYTES_PER_HAPLOTYPE * m)).max(1))
        .min(tasks.max(1));
    let chosen = choose_teams(m, threads, region, teams);
    let teams = chosen.is_some();
    let at_once = at_once_rule(m, tasks, threads, cache, chosen);
    // Without teams, as many as there are tasks or threads need no plan;
    // with them, the team size is the statistic's.
    if !teams && at_once >= threads.min(tasks) || at_once >= threads {
        return (threads, threads, String::new());
    }
    let why = format!(
        "{m} haplotypes, {:.1} MB a task, {:.1} MB cache",
        (TASK_BYTES_PER_HAPLOTYPE * m) as f64 / 1e6,
        cache as f64 / 1e6
    );
    (at_once, if teams { threads } else { at_once }, why)
}

/// The statistic's teams, if they apply: from `Teams::from` haplotypes, and
/// only where the region split, `region` tasks at once, would leave a
/// team's worth of `threads` idle, or at least half of them. Where it keeps
/// them busy it was faster for every statistic (100k x 10 Mb: 1.7-3.5x;
/// 300k x 10 Mb at 22 threads: 1.07-1.15x for XP, iHH12, unphased), and
/// where it leaves them idle teams were (300k x 10 Mb at 44 threads, 600k
/// and 1M panels, 100k x 1 Mb). A miss with groups off: iHS on 300k x 10 Mb
/// at 22 threads (teams of 11 1.14x faster), which is scanned by groups
/// otherwise (`Schedule::of`). The half: on fewer threads than a
/// team's worth, a small cache otherwise leaves all but one idle (a 36 MB
/// cache holds one 1M-haplotype task: on the 13900K, m1-10's scan took 42 s
/// at 2, 4 and 8 threads and 11.4 s at 16, 2026-11-27).
fn choose_teams(m: usize, threads: usize, region: usize, teams: Option<Teams>) -> Option<Teams> {
    let idle = threads - region.min(threads);
    teams.filter(|t| m >= t.from && (idle >= t.size || idle >= 1 && 2 * region <= threads))
}

/// `at_once`'s rule: `m` haplotypes, `tasks` direction tasks, `threads`
/// threads, a last-level cache of `cache` bytes, and the teams that
/// `choose_teams` chose.
fn at_once_rule(
    m: usize,
    tasks: usize,
    threads: usize,
    cache: usize,
    teams: Option<Teams>,
) -> usize {
    let set = TASK_BYTES_PER_HAPLOTYPE * m;
    match teams {
        Some(Teams { size, .. }) => tasks.min(threads / size).max(1),
        None => threads.min((cache / set).max(1)),
    }
}

/// Score every site in the panel, one result per site in panel order.
pub fn scan<S: Statistic>(p: &Panel, plan: &Plan, threads: usize, stat: &S) -> Vec<S::Out> {
    scan_panels(
        std::slice::from_ref(p),
        &Schedule::fixed(vec![plan.clone()], threads, threads),
        stat,
        &AtomicUsize::new(0),
        None,
    )
    .pop()
    .unwrap()
}

/// When and where one direction of one chunk was scanned
/// (`--trace-chunks`): seconds from the start of the scan, the worker that
/// took it, the cores it reports and the range it scans for them.
#[derive(Clone, Copy, Debug)]
pub struct ChunkTime {
    pub panel: usize,
    /// The chunk's position in the queue (output order).
    pub order: usize,
    pub side: Direction,
    pub thread: usize,
    pub start: f64,
    pub end: f64,
    /// Reported cores `[rs, re)` and the chunk's scanned sites `[lo, hi)`,
    /// of which this direction visits `[rs, hi)` (right) or `[lo, re)` (left).
    pub rs: usize,
    pub re: usize,
    pub lo: usize,
    pub hi: usize,
}

/// Scan every chunk of every panel, handing each chunk's results to
/// `chunk(seq, k, rs, re, results)` as soon as it is done, on a worker that
/// scanned it. `seq` is the chunk's place in output order (panel order,
/// then position), which is also the order chunks are taken in: a reader
/// writing in `seq` order then waits only for chunks already being scanned.
/// A chunk's two directions share nothing until they are joined, so each is
/// a task of its own, the longer one first; whichever finishes second joins
/// them. Before taking a task a worker calls `pace()`, which may wait
/// (back-pressure) and returns false to stop the scan (an error elsewhere).
/// `done` counts the sites scored so far; with `times`, every task's
/// `ChunkTime` is added to it. The schedule's chunks are scanned by its
/// workers, each on its team of threads that split the haplotypes
/// (src/team.rs), or alone. Returns what was scanned by groups of haplotypes.
pub fn scan_chunks<S, P, F>(
    panels: &[Panel],
    schedule: &Schedule,
    stat: &S,
    done: &AtomicUsize,
    times: Option<&Mutex<Vec<ChunkTime>>>,
    pace: P,
    chunk: F,
) -> GroupedUse
where
    S: Statistic,
    P: Fn() -> bool + Sync,
    F: Fn(usize, usize, usize, usize, Vec<S::Out>) + Sync,
{
    let t0 = Instant::now();
    let record = |panel, order, side, thread, start: f64, (rs, re), (lo, hi)| {
        if let Some(t) = times {
            let end = t0.elapsed().as_secs_f64();
            let c = ChunkTime {
                panel,
                order,
                side,
                thread,
                start,
                end,
                rs,
                re,
                lo,
                hi,
            };
            t.lock().unwrap().push(c);
        }
    };
    // In output order. Largest first, as an earlier version took them, made no difference to
    // the scan (0.99-1.01 on both genomes at 22-88 threads) and would make an
    // ordered writer hold most of the output.
    let chunks: Vec<(usize, usize, usize)> = schedule
        .plans
        .iter()
        .enumerate()
        .flat_map(|(k, plan)| plan.ranges.iter().map(move |&(rs, re)| (k, rs, re)))
        .collect();
    // The first direction of each chunk to finish waits here for the second.
    let halves: Vec<Mutex<Option<Vec<S::Half>>>> =
        chunks.iter().map(|_| Mutex::new(None)).collect();
    let tasks = 2 * chunks.len();
    // `Schedule::fit` keeps the workers to the tasks.
    let workers = schedule.workers;
    let next = AtomicUsize::new(0);
    let used = Mutex::new(GroupedUse::default());
    let work = |thread: usize| {
        while pace() {
            let t = next.fetch_add(1, Ordering::Relaxed);
            if t >= tasks {
                break;
            }
            let c = t / 2;
            let (k, rs, re) = chunks[c];
            let p = &panels[k];
            let start = t0.elapsed().as_secs_f64();
            let (lo, hi) = stat.bounds(p, rs, re);
            // The longer direction first: a chunk at a sequence end has one
            // short direction, and with few chunks taking the short one
            // first leaves both long ones to one worker (2 chunks on 2
            // threads: 2 units of work instead of 1.5).
            let right_first = hi - rs >= re - lo;
            let side = if t.is_multiple_of(2) == right_first {
                Direction::Right
            } else {
                Direction::Left
            };
            let team = schedule.team(thread);
            let scan = || stat.scan_side(p, lo, hi, rs, re, side);
            let half = schedule
                .grouping
                .with(|| crate::team::with_size(team, scan));
            record(k, c, side, thread, start, (rs, re), (lo, hi));
            let mut slot = halves[c].lock().unwrap();
            let Some(other) = slot.take() else {
                *slot = Some(half);
                continue;
            };
            drop(slot);
            let r = match side {
                Direction::Right => stat.join_sides(half, other),
                Direction::Left => stat.join_sides(other, half),
            };
            chunk(c, k, rs, re, r);
            done.fetch_add(re - rs, Ordering::Relaxed);
        }
        counters::flush();
        crate::trace::flush();
        let mut all = used.lock().unwrap();
        *all = all.and(GroupedUse::take());
    };
    if workers <= 1 {
        work(0);
    } else {
        std::thread::scope(|sc| {
            for thread in 0..workers {
                let work = &work;
                sc.spawn(move || work(thread));
            }
        });
    }
    used.into_inner().unwrap()
}

/// Score every site of every panel; `schedule.plans[k]` divides
/// `panels[k]`. One result vector per panel; sites outside the plans (outside `p.score`) are
/// left as the default result. A run writes chunks as they finish
/// (`scan_chunks`) instead of holding these.
pub fn scan_panels<S: Statistic>(
    panels: &[Panel],
    schedule: &Schedule,
    stat: &S,
    done: &AtomicUsize,
    times: Option<&Mutex<Vec<ChunkTime>>>,
) -> Vec<Vec<S::Out>> {
    let results: Vec<Mutex<Vec<S::Out>>> = panels
        .iter()
        .map(|p| Mutex::new(vec![S::Out::default(); p.nsites()]))
        .collect();
    scan_chunks(
        panels,
        schedule,
        stat,
        done,
        times,
        || true,
        |_, k, rs, re, r| results[k].lock().unwrap()[rs..re].copy_from_slice(&r),
    );
    results
        .into_iter()
        .map(|m| m.into_inner().unwrap())
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::integrate::Gaps;

    #[test]
    fn teams_follow_the_grid() {
        // Measured on the Xeon (97.5 MB cache): teams of 11.
        let cache = 99_840 << 10;
        let rule =
            |m, tasks, threads| super::at_once_rule(m, tasks, threads, cache, Some(Teams::ELEVEN));
        assert_eq!(rule(1_000_000, 40, 22), 2);
        assert_eq!(rule(1_000_000, 40, 44), 4);
        assert_eq!(rule(600_000, 40, 22), 2);
        // Few tasks, and few threads: one team of all.
        assert_eq!(rule(1_000_000, 2, 44), 2);
        assert_eq!(rule(1_000_000, 4, 4), 1);
        assert_eq!(rule(1_000_000, 4, 8), 1);
        // Without teams, at most as many tasks as the cache holds: 51 of 2 MB
        // at 100k haplotypes, 5 of 20 MB at 1M.
        assert_eq!(super::at_once_rule(100_000, 400, 44, cache, None), 44);
        assert_eq!(super::at_once_rule(100_000, 400, 88, cache, None), 51);
        assert_eq!(super::at_once_rule(1_000_000, 40, 44, cache, None), 5);
        // Teams where the region split idles a team's worth of threads
        // (grids of 2026-11-20): (haplotypes, threads, region tasks at once).
        let choose =
            |m, threads, region| super::choose_teams(m, threads, region, Some(Teams::ELEVEN));
        assert!(choose(300_000, 44, 17).is_some()); // m300k-10, 44 threads
        assert!(choose(300_000, 22, 17).is_none()); // ... 22 threads
        assert!(choose(600_000, 22, 8).is_some()); // m600k-10
        assert!(choose(100_000, 44, 4).is_some()); // 100k x 1 Mb: 4 tasks
        assert!(choose(100_000, 44, 40).is_none()); // 100k x 10 Mb
        assert!(choose(10_000, 44, 20).is_none()); // cohort
        assert!(super::choose_teams(1_000_000, 44, 5, None).is_none());
        // Fewer threads than a team's worth: teams once the region split
        // would idle at least half of them (a 36 MB cache, one 1M task at
        // once: 2, 4 or 8 threads), not where it keeps most busy.
        assert!(choose(1_000_000, 8, 1).is_some());
        assert!(choose(1_000_000, 2, 1).is_some());
        assert!(choose(1_000_000, 8, 5).is_none()); // the Xeon's cache: 5 at once
        assert!(choose(1_000_000, 1, 1).is_none());
        assert!(choose(10_000, 8, 1).is_none()); // below Teams::from
        // Teams share out every thread.
        let s = bare(5, 44).fit(10);
        let teams: Vec<usize> = (0..5).map(|w| s.team(w)).collect();
        assert_eq!(teams, [9, 9, 9, 9, 8]);
    }

    /// `workers` on `threads` threads, before `fit`.
    fn bare(workers: usize, threads: usize) -> Schedule {
        Schedule {
            available: threads,
            workers,
            threads,
            plans: Vec::new(),
            why: String::new(),
            grouping: Grouping::current(),
        }
    }

    /// A panel of `m` haplotypes and `sites` sites evenly over `mb` Mb,
    /// every site scored, without genotypes: all the planner reads.
    fn shape(m: usize, sites: usize, mb: f64) -> Panel {
        let mut p = Panel::empty("1", m);
        p.pos = (0..sites)
            .map(|i| 1 + (i as f64 * mb * 1e6 / sites as f64) as u64)
            .collect();
        p.coord = p.pos.iter().map(|&x| x as f64 / 1e6).collect();
        p.score = 0..sites;
        p
    }

    const XEON: Machine = Machine {
        cores: Some(44),
        cache: Some(99_840 << 10),
    };

    #[test]
    fn a_small_cache_gives_few_threads_one_team() {
        // m1-10 on a 13900K (36 MB cache, one 20 MB task at once): at 2-8
        // threads one team of all, not one task on one thread (2026-11-27).
        let i9 = Machine {
            cores: Some(24),
            cache: Some(36 << 20),
        };
        let p = [shape(1_000_000, 15_000, 10.0)];
        for t in [2, 4, 8, 16] {
            let s = Schedule::regions(&p, Reach::Bp(1_000_000), Some(Teams::ELEVEN), t, None, i9);
            assert_eq!((s.workers, s.threads), (1, t), "{t} threads");
        }
        // The Xeon's cache holds five: at 8 threads they run alone, as before.
        let s = Schedule::regions(&p, Reach::Bp(1_000_000), Some(Teams::ELEVEN), 8, None, XEON);
        assert_eq!((s.workers, s.threads), (5, 5));
    }

    #[test]
    fn scan_threads_stop_at_the_physical_cores() {
        // 88 threads on the Xeon's 44 cores scanned slower than 44 or as
        // fast (2026-11-19); the default is the physical cores.
        let p = [shape(1_000, 200_000, 100.0)];
        let s = Schedule::regions(&p, Reach::Bp(1_000_000), None, 88, None, XEON);
        assert_eq!((s.available, s.workers, s.threads), (44, 44, 44));
        let unknown = Machine {
            cores: None,
            ..XEON
        };
        let s = Schedule::regions(&p, Reach::Bp(1_000_000), None, 88, None, unknown);
        assert_eq!(s.available, 88);
    }

    #[test]
    fn workers_stop_at_the_tasks() {
        // Few tasks without teams: the threads beyond them stay idle, and
        // the report says so.
        let s = bare(44, 44).fit(20);
        assert_eq!((s.workers, s.threads, s.team(0)), (20, 20, 1));
        assert_eq!(s.describe(), ", 20 at once, 24 threads idle (20 tasks)");
        // With teams, the fewer workers share every thread.
        let s = bare(4, 44).fit(2);
        assert_eq!(
            (s.workers, s.threads, s.team(0), s.team(1)),
            (2, 44, 22, 22)
        );
        assert_eq!(s.describe(), ", 2 at once on teams of 22 threads (2 tasks)");
        // As many tasks as threads: nothing to report.
        let s = bare(8, 8).fit(8);
        assert_eq!(s.describe(), "");
    }

    #[test]
    fn team_flag_sets_the_team() {
        let p = [shape(10_000, 50_000, 30.0)];
        let s = Schedule::regions(&p, Reach::Bp(1_000_000), None, 44, Some(11), XEON);
        assert_eq!((s.workers, s.threads, s.team(0)), (4, 44, 11));
        assert_eq!(
            s.describe(),
            ", 4 at once on teams of 11 threads (set by --team)"
        );
    }

    #[test]
    fn columns_take_teams_of_eleven_from_a_million() {
        // H12, 1M haplotypes at 44 threads: 20 MB columns, 4 teams of 11.
        let s = Schedule::columns(&[shape(1_000_000, 10, 1.0)], 44, None, XEON).fit(100);
        assert_eq!((s.workers, s.threads, s.team(0)), (4, 44, 11));
        // 10,000 haplotypes: every thread a column of its own.
        let s = Schedule::columns(&[shape(10_000, 10, 1.0)], 44, None, XEON).fit(100);
        assert_eq!((s.workers, s.threads, s.team(0)), (44, 44, 1));
    }

    #[test]
    fn singles_give_every_core_a_task() {
        // H12 by labels, whatever the panel's width: 44 tasks at once.
        let s = Schedule::singles(88, XEON).fit(100);
        assert_eq!((s.available, s.workers, s.threads), (44, 44, 44));
        assert_eq!((s.team(0), s.describe()), (1, String::new()));
        let s = Schedule::singles(8, XEON).fit(3);
        assert_eq!((s.workers, s.team(0)), (3, 1));
    }

    #[test]
    fn columns_stay_on_the_physical_cores_and_take_the_team_flag() {
        // 88 threads on the Xeon's 44 cores: 44 columns at once, as at 44.
        let s = Schedule::columns(&[shape(10_000, 10, 1.0)], 88, None, XEON).fit(1000);
        assert_eq!((s.available, s.workers, s.threads), (44, 44, 44));
        let s = Schedule::columns(&[shape(1_000_000, 10, 1.0)], 88, None, XEON).fit(100);
        assert_eq!((s.workers, s.threads, s.team(0)), (4, 44, 11));
        // --team: teams of that size on the capped threads, whatever m.
        let s = Schedule::columns(&[shape(10_000, 10, 1.0)], 88, Some(11), XEON).fit(100);
        assert_eq!((s.workers, s.threads, s.team(0)), (4, 44, 11));
        assert_eq!(
            s.describe(),
            ", 4 at once on teams of 11 threads (set by --team)"
        );
    }

    use crate::integrate::ihs::Params;
    use crate::testutil::{close, identical, ihs_params, panel_at, random_panel};

    #[test]
    fn overlap_comes_from_the_reach() {
        // 101 sites 10 kb apart: 1 Mb, 100 sites per Mb.
        let pos: Vec<u64> = (0..=100).map(|i| 1_000_000 + 10_000 * i).collect();
        let p = panel_at(&pos, &[&[0, 1][..]; 101]);
        assert_eq!(plan_chunks(&p, 4, Reach::Bp(250_000)).overlap_sites, 26);
        assert_eq!(plan_chunks(&p, 4, Reach::Bp(500_000)).overlap_sites, 51);
        assert_eq!(plan_chunks(&p, 1, Reach::Unbounded).overlap_sites, 101);
        // A chunk's scanned window spans its reach on each side, plus one
        // site; 0.105 Mb puts both edges between sites.
        assert_eq!(extend_bounds(&p, 50, 51, Reach::Bp(105_000)), (39, 62));
    }

    #[test]
    fn a_reach_in_sites_extends_by_that_many_and_one() {
        let pos: Vec<u64> = (0..=100).map(|i| 1_000_000 + 10_000 * i).collect();
        let p = panel_at(&pos, &[&[0, 1][..]; 101]);
        assert_eq!(extend_bounds(&p, 50, 51, Reach::Sites(10)), (39, 62));
        assert_eq!(extend_bounds(&p, 5, 96, Reach::Sites(10)), (0, 101));
        assert_eq!(plan_chunks(&p, 4, Reach::Sites(10)).overlap_sites, 10);
        assert_eq!(extend_bounds(&p, 50, 51, Reach::Unbounded), (0, 101));
    }

    #[test]
    fn reaches_combine_to_the_further() {
        use Reach::*;
        assert_eq!(Bp(500_000).union(Sites(100)), Both(500_000, 100));
        assert_eq!(Bp(500_000).union(Bp(1_000_000)), Bp(1_000_000));
        assert_eq!(Sites(10).union(Both(200_000, 100)), Both(200_000, 100));
        assert_eq!(Sites(10).union(Unbounded), Unbounded);
        // The window of both covers each one's window.
        let pos: Vec<u64> = (0..=100).map(|i| 1_000_000 + 10_000 * i).collect();
        let p = panel_at(&pos, &[&[0, 1][..]; 101]);
        assert_eq!(extend_bounds(&p, 50, 51, Both(105_000, 3)), (39, 62));
        assert_eq!(extend_bounds(&p, 50, 51, Both(5_000, 20)), (29, 72));
        assert_eq!(plan_chunks(&p, 4, Both(250_000, 40)).overlap_sites, 40);
    }

    #[test]
    fn chunked_nsl_equals_whole_nsl() {
        use crate::integrate::nsl::NslParams;
        let p = random_panel(7, 40, 400);
        for max_extend_sites in [Some(10), Some(100)] {
            let prm = NslParams {
                max_extend_sites,
                gaps: Gaps::new(20_000.0, Some(40_000)),
                alt: false,
            };
            let whole = scan(&p, &plan_chunks(&p, 1, prm.reach()), 1, &prm);
            for threads in [2, 3, 8] {
                let plan = plan_chunks(&p, threads, prm.reach());
                assert!(plan.ranges.len() > 1);
                let got = scan(&p, &plan, threads, &prm);
                for (s, (g, w)) in got.iter().zip(&whole).enumerate() {
                    assert!(
                        identical(g, w),
                        "max {max_extend_sites:?}, threads {threads}, site {s}"
                    );
                }
            }
        }
    }

    #[test]
    fn chunked_xpehh_equals_whole_xpehh() {
        use crate::integrate::xpehh::XpParams;
        let mut p = random_panel(9, 40, 400);
        p.split = Some(14);
        // XP-EHH by Mb, XP-nSL by sites, phased and unphased.
        for (extend, max_gap_bp, unphased) in [
            (Reach::Bp(500_000), None, false),
            (Reach::Bp(500_000), Some(48_000), false),
            (Reach::Sites(30), Some(48_000), false),
            (Reach::Bp(500_000), Some(48_000), true),
            (Reach::Sites(30), Some(48_000), true),
        ] {
            let prm = XpParams {
                cutoff: 0.05,
                extend,
                nsl: matches!(extend, Reach::Sites(_)),
                gaps: Gaps::new(20_000.0, max_gap_bp),
                alt: false,
                wagh: false,
                unphased,
            };
            let whole = scan(&p, &plan_chunks(&p, 1, prm.reach()), 1, &prm);
            assert!(whole.iter().any(|l| l.reported()));
            for threads in [2, 3, 8] {
                let plan = plan_chunks(&p, threads, prm.reach());
                assert!(plan.ranges.len() > 1);
                let got = scan(&p, &plan, threads, &prm);
                for (s, (g, w)) in got.iter().zip(&whole).enumerate() {
                    assert!(
                        identical(g, w),
                        "{extend:?}, gap {max_gap_bp:?}, threads {threads}, site {s}"
                    );
                }
            }
        }
    }

    #[test]
    fn chunked_rsb_equals_whole_rsb() {
        use crate::integrate::rsb::RsbParams;
        let mut p = random_panel(9, 40, 400);
        for (split, max_gap_bp, trunc, unphased) in [
            (14, None, false, false),
            (14, Some(48_000), false, false),
            (20, Some(48_000), true, false),
            (2, None, false, false),
            (14, Some(48_000), false, true),
            (4, None, true, true),
        ] {
            p.split = Some(split);
            let prm = RsbParams {
                cutoff: 0.05,
                extend: Reach::Bp(500_000),
                gaps: Gaps::new(20_000.0, max_gap_bp).with_trunc_ok(trunc),
                unphased,
            };
            let whole = scan(&p, &plan_chunks(&p, 1, prm.reach()), 1, &prm);
            assert!(whole.iter().any(|l| l.reported()));
            chunked_equals_whole(
                &p,
                &prm,
                &format!("split {split}, gap {max_gap_bp:?}, trunc {trunc}, unphased {unphased}"),
            );
        }
    }

    #[test]
    fn chunked_unphased_equals_whole_unphased() {
        use crate::integrate::unphased::UnphasedParams;
        let p = random_panel(9, 40, 400);
        for (nsl, extend) in [(false, Reach::Bp(500_000)), (true, Reach::Sites(30))] {
            let prm = UnphasedParams {
                cutoff: 0.05,
                nsl,
                extend,
                gaps: Gaps::new(20_000.0, Some(48_000)),
                alt: false,
                maf: 0.05,
            };
            let whole = scan(&p, &plan_chunks(&p, 1, prm.reach()), 1, &prm);
            assert!(whole.iter().any(|l| l.unphased_scores().is_some()));
            for threads in [2, 3, 8] {
                let plan = plan_chunks(&p, threads, prm.reach());
                assert!(plan.ranges.len() > 1);
                let got = scan(&p, &plan, threads, &prm);
                for (s, (g, w)) in got.iter().zip(&whole).enumerate() {
                    assert!(identical(g, w), "nsl {nsl}, threads {threads}, site {s}");
                }
            }
        }
    }

    #[test]
    fn unphased_bounds_pass_one_genotype_sites() {
        // Runs of sites where every individual is heterozygous: a curve
        // that reaches its bound on one ends at the next site past the run,
        // so chunks must scan that far (chicken chr10 lost 2 nSL loci).
        use crate::integrate::unphased::{UnphasedParams, one_genotype};
        let q = random_panel(11, 30, 300);
        let het: Vec<u8> = (0..30).map(|h| (h % 2) as u8).collect();
        let mut rows: Vec<Vec<u8>> = Vec::new();
        let mut pos = Vec::new();
        for s in 0..q.nsites() {
            rows.push((0..30).map(|h| q.allele(s, h)).collect());
            pos.push(q.pos[s] * 10);
            if s % 7 == 3 {
                for r in 1..=(s % 4 + 1) {
                    rows.push(het.clone());
                    pos.push(q.pos[s] * 10 + r as u64);
                }
            }
        }
        let refs: Vec<&[u8]> = rows.iter().map(|r| r.as_slice()).collect();
        let p = crate::testutil::panel_at(&pos, &refs);
        assert!((0..p.nsites()).filter(|&s| one_genotype(&p, s)).count() > 50);
        for (nsl, extend) in [(true, Reach::Sites(6)), (false, Reach::Bp(400_000))] {
            let prm = UnphasedParams {
                cutoff: 0.05,
                nsl,
                extend,
                gaps: Gaps::new(f64::INFINITY, None),
                alt: false,
                maf: 0.0,
            };
            let whole = scan(&p, &plan_chunks(&p, 1, prm.reach()), 1, &prm);
            for threads in [3, 8, 20] {
                let got = scan(&p, &plan_chunks(&p, threads, prm.reach()), threads, &prm);
                for (s, (g, w)) in got.iter().zip(&whole).enumerate() {
                    assert!(identical(g, w), "nsl {nsl}, threads {threads}, site {s}");
                }
            }
        }
    }

    /// `stat` chunked on 2, 3 and 8 threads equals it scanned whole.
    fn chunked_equals_whole<S: Statistic<Out = crate::scan::Locus>>(
        p: &Panel,
        stat: &S,
        what: &str,
    ) {
        let whole = scan(p, &plan_chunks(p, 1, stat.reach()), 1, stat);
        for threads in [2, 3, 8] {
            let plan = plan_chunks(p, threads, stat.reach());
            assert!(plan.ranges.len() > 1, "{what}");
            let got = scan(p, &plan, threads, stat);
            for (s, (g, w)) in got.iter().zip(&whole).enumerate() {
                assert!(identical(g, w), "{what}, threads {threads}, site {s}");
            }
        }
    }

    #[test]
    fn chunked_equals_whole_with_trunc_ok_and_alt() {
        use crate::integrate::ihh12::Ihh12Params;
        // Curves that reach either end of the panel are reported: the chunks
        // at the ends must give them as the whole scan does, and the inner
        // chunks none.
        use crate::integrate::nsl::NslParams;
        use crate::integrate::unphased::UnphasedParams;
        use crate::integrate::xpehh::XpParams;
        let mut p = random_panel(9, 40, 400);
        let gaps = Gaps::new(20_000.0, Some(48_000)).with_trunc_ok(true);
        for alt in [false, true] {
            p.split = None;
            let ihs = Params {
                gaps,
                alt,
                ..ihs_params(500_000)
            };
            chunked_equals_whole(&p, &ihs, &format!("iHS, alt {alt}"));
            let nsl = NslParams {
                max_extend_sites: Some(30),
                gaps,
                alt,
            };
            chunked_equals_whole(&p, &nsl, &format!("nSL, alt {alt}"));
            let ihh12 = Ihh12Params {
                cutoff: 0.05,
                max_extend_bp: 500_000,
                gaps,
                alt,
            };
            chunked_equals_whole(&p, &ihh12, &format!("iHH12, alt {alt}"));
            for (nsl, extend) in [(false, Reach::Bp(500_000)), (true, Reach::Sites(30))] {
                let unphased = UnphasedParams {
                    cutoff: 0.05,
                    nsl,
                    extend,
                    gaps,
                    alt,
                    maf: 0.05,
                };
                chunked_equals_whole(&p, &unphased, &format!("unphased, nsl {nsl}, alt {alt}"));
            }
            p.split = Some(14);
            // --wagh is binomial only.
            for (unphased, wagh) in [(false, false), (true, false), (false, !alt)] {
                for extend in [Reach::Bp(500_000), Reach::Sites(30)] {
                    let xp = XpParams {
                        cutoff: 0.05,
                        extend,
                        nsl: matches!(extend, Reach::Sites(_)),
                        gaps,
                        alt,
                        wagh,
                        unphased,
                    };
                    chunked_equals_whole(
                        &p,
                        &xp,
                        &format!("XP {extend:?}, unphased {unphased}, alt {alt}, wagh {wagh}"),
                    );
                }
            }
        }
    }

    /// Sites every 10 kb from 336,453 bp: each core has a site exactly
    /// 50 kb away on either side, and for many the difference in Mb rounds
    /// below 0.05 (0.386453 - 0.336453 < 0.05 in f64).
    fn exact_limit_panel(seed: u64, m: usize) -> Panel {
        let pos: Vec<u64> = (0..120).map(|i| 336_453 + 10_000 * i).collect();
        let p = crate::testutil::random_panel_at(seed, m, &pos);
        assert!(p.coord[5] - p.coord[0] < 0.05);
        p
    }

    #[test]
    fn max_extend_stops_at_the_first_site_the_limit_away() {
        // selscan compares integer bp, physicalDistance >= max_extend: a site
        // exactly --max-extend from its core ends the curve there.
        // Sites 10 kb apart; the classes {h0, h1} and {h2, h3} stay whole
        // from the core (site 0) to site 5, exactly 50 kb out, and site 6
        // would split both.
        let pos: Vec<u64> = (0..7).map(|i| 336_453 + 10_000 * i).collect();
        let mut rows: Vec<&[u8]> = vec![&[1, 1, 0, 0]; 6];
        rows.push(&[1, 0, 1, 0]);
        let p = panel_at(&pos, &rows);
        assert!(p.coord[5] - p.coord[0] < 0.05);
        let r = ihs_params(50_000).scan_range(&p, 0, p.nsites(), 0, 1)[0];
        // EHH 1 over 50 kb, and the curve ends at site 5 (beyond it, the
        // split at site 6 would add 0.005).
        assert!(close(r.ihh1_right, 0.05) && close(r.ihh0_right, 0.05));
    }

    #[test]
    fn max_extend_in_bp_matches_brute_force_and_chunks() {
        max_extend_in_bp_equals_brute_force_and_chunks();
    }

    #[test]
    fn grouped_max_extend_in_bp_matches_brute_force_and_chunks() {
        let grouping = Grouping {
            leave: Some(0),
            ..Grouping::ON
        };
        grouping.with(max_extend_in_bp_equals_brute_force_and_chunks);
    }

    fn max_extend_in_bp_equals_brute_force_and_chunks() {
        use crate::integrate::ihh12::Ihh12Params;
        use crate::integrate::unphased::UnphasedParams;
        use crate::integrate::xpehh::XpParams;
        use crate::testutil::{brute_ihh12, brute_ihs, brute_unphased, brute_xpehh};
        for (seed, m) in [(1, 12), (2, 28)] {
            let mut p = exact_limit_panel(seed, m);
            let n = p.nsites();
            let gaps = Gaps::off().with_trunc_ok(true);
            let same = |got: &[crate::scan::Locus], want: &[crate::scan::Locus], what: &str| {
                for (s, (g, w)) in got.iter().zip(want).enumerate() {
                    assert!(
                        g.truncated == w.truncated
                            && close(g.ihh1_left, w.ihh1_left)
                            && close(g.ihh1_right, w.ihh1_right)
                            && close(g.ihh0_left, w.ihh0_left)
                            && close(g.ihh0_right, w.ihh0_right),
                        "{what}, seed {seed}, site {s}"
                    );
                }
            };
            let ihs = Params {
                gaps,
                ..ihs_params(50_000)
            };
            same(&ihs.scan_range(&p, 0, n, 0, n), &brute_ihs(&p, &ihs), "iHS");
            chunked_equals_whole(&p, &ihs, "iHS");
            let ihh12 = Ihh12Params {
                cutoff: 0.05,
                max_extend_bp: 50_000,
                gaps,
                alt: false,
            };
            same(
                &ihh12.scan_range(&p, 0, n, 0, n),
                &brute_ihh12(&p, &ihh12),
                "iHH12",
            );
            chunked_equals_whole(&p, &ihh12, "iHH12");
            let unphased = UnphasedParams {
                cutoff: 0.05,
                nsl: false,
                extend: Reach::Bp(50_000),
                gaps,
                alt: false,
                maf: 0.0,
            };
            let want = brute_unphased(&p, &unphased);
            same(&unphased.scan_range(&p, 0, n, 0, n), &want, "unphased iHS");
            chunked_equals_whole(&p, &unphased, "unphased iHS");
            p.split = Some(m / 2);
            for unphased in [false, true] {
                let xp = XpParams {
                    cutoff: 0.05,
                    extend: Reach::Bp(50_000),
                    nsl: false,
                    gaps,
                    alt: false,
                    wagh: false,
                    unphased,
                };
                let what = format!("XP, unphased {unphased}");
                same(&xp.scan_range(&p, 0, n, 0, n), &brute_xpehh(&p, &xp), &what);
                chunked_equals_whole(&p, &xp, &what);
            }
        }
    }

    #[test]
    fn chunked_ihh12_equals_whole_ihh12() {
        use crate::integrate::ihh12::Ihh12Params;
        let p = random_panel(9, 40, 400);
        for max_gap_bp in [None, Some(48_000)] {
            let prm = Ihh12Params {
                cutoff: 0.05,
                max_extend_bp: 500_000,
                gaps: Gaps::new(20_000.0, max_gap_bp),
                alt: false,
            };
            let whole = scan(&p, &plan_chunks(&p, 1, prm.reach()), 1, &prm);
            assert!(whole.iter().any(|l| !l.truncated && l.ihh1() > 0.0));
            for threads in [2, 3, 8] {
                let plan = plan_chunks(&p, threads, prm.reach());
                assert!(plan.ranges.len() > 1);
                let got = scan(&p, &plan, threads, &prm);
                for (s, (g, w)) in got.iter().zip(&whole).enumerate() {
                    assert!(
                        identical(g, w),
                        "gap {max_gap_bp:?}, threads {threads}, site {s}"
                    );
                }
            }
        }
    }

    #[test]
    fn chunked_scan_equals_whole_scan() {
        let p = random_panel(7, 40, 300);
        let prm = Params {
            gaps: Gaps::new(20_000.0, None),
            alt: false,
            ..ihs_params(500_000)
        };
        let whole = scan(&p, &plan_chunks(&p, 1, prm.reach()), 1, &prm);
        for threads in [2, 3, 8] {
            let plan = plan_chunks(&p, threads, prm.reach());
            assert!(plan.ranges.len() > 1);
            let got = scan(&p, &plan, threads, &prm);
            for (s, (g, w)) in got.iter().zip(&whole).enumerate() {
                assert!(identical(g, w), "threads {threads}, site {s}");
            }
        }
    }

    /// The panel with a genetic map: cM rising at a rate that changes along
    /// the chromosome (0.5 to 4 cM per Mb), so it is not a multiple of bp.
    fn with_map(mut p: Panel) -> Panel {
        let mut cm = 0.0;
        let genetic: Vec<f64> = (0..p.nsites())
            .map(|s| {
                if s > 0 {
                    let rate = 0.5 + 3.5 * ((s % 37) as f64 / 36.0);
                    cm += rate * (p.coord[s] - p.coord[s - 1]);
                }
                cm
            })
            .collect();
        p.genetic = Some(genetic);
        p
    }

    #[test]
    fn chunked_scan_equals_whole_scan_with_a_map() {
        // The overlap is physical, as the max-extend stop is, so chunks stay
        // exact when the steps are genetic.
        let p = with_map(random_panel(7, 40, 300));
        let prm = Params {
            gaps: Gaps::new(20_000.0, None),
            alt: false,
            ..ihs_params(500_000)
        };
        let whole = scan(&p, &plan_chunks(&p, 1, prm.reach()), 1, &prm);
        for threads in [2, 3, 8] {
            let got = scan(&p, &plan_chunks(&p, threads, prm.reach()), threads, &prm);
            for (s, (g, w)) in got.iter().zip(&whole).enumerate() {
                assert!(identical(g, w), "threads {threads}, site {s}");
            }
        }
    }

    #[test]
    fn a_map_changes_only_the_step() {
        let p = random_panel(11, 40, 200);
        let prm = Params {
            gaps: Gaps::new(20_000.0, None),
            alt: false,
            ..ihs_params(500_000)
        };
        let plain = scan(&p, &plan_chunks(&p, 1, prm.reach()), 1, &prm);
        // Gap scaling off: a map of exactly twice the physical positions
        // gives every iHH exactly twice that along a map of those positions
        // (the stop is physical, so the same sites). Without a map the
        // integrals are summed in integers instead of along the map
        // (`integrate::sums`), equal but for rounding.
        let off = Params {
            gaps: Gaps::off(),
            alt: false,
            ..prm
        };
        let base = scan(&p, &plan_chunks(&p, 1, off.reach()), 1, &off);
        let [once, twice] = [1.0, 2.0].map(|by| {
            let mut p = random_panel(11, 40, 200);
            p.genetic = Some(p.coord.iter().map(|x| by * x).collect());
            scan(&p, &plan_chunks(&p, 1, off.reach()), 1, &off)
        });
        for ((two, one), b) in twice.iter().zip(&once).zip(&base) {
            assert_eq!(
                (two.ihh1(), two.ihh0()),
                (2.0 * one.ihh1(), 2.0 * one.ihh0())
            );
            assert!(close(one.ihh1(), b.ihh1()) && close(one.ihh0(), b.ihh0()));
            assert_eq!([two.truncated, one.truncated], [b.truncated; 2]);
        }
        // A map equal to the physical positions, gap scaling on: selscan's
        // g * min(1, scale / g) against --pmap's min(g, scale), equal but for
        // rounding.
        let mut same = random_panel(11, 40, 200);
        same.genetic = Some(same.coord.clone());
        let got = scan(&same, &plan_chunks(&same, 1, prm.reach()), 1, &prm);
        for (g, b) in got.iter().zip(&plain) {
            assert!(close(g.ihh1(), b.ihh1()) && close(g.ihh0(), b.ihh0()));
        }
    }

    #[test]
    fn shared_queue_equals_separate_scans() {
        // Chromosomes of very different lengths, scanned through one queue.
        let panels = [
            random_panel(1, 40, 300),
            random_panel(2, 40, 40),
            random_panel(3, 40, 120),
        ];
        let prm = ihs_params(500_000);
        for threads in [1, 3, 8] {
            // Planned together, as a run plans them: every panel's scored
            // sites tiled in order, and the chunks shrink with the work left
            // of all panels, not of each.
            let plans = plan_panels(&panels, threads, prm.reach());
            for (p, plan) in panels.iter().zip(&plans) {
                assert_eq!(plan.ranges.first().unwrap().0, p.score.start);
                assert_eq!(plan.ranges.last().unwrap().1, p.score.end);
                assert!(plan.ranges.windows(2).all(|w| w[0].1 == w[1].0));
            }
            let done = AtomicUsize::new(0);
            let schedule = Schedule::fixed(plans, threads, threads);
            let got = scan_panels(&panels, &schedule, &prm, &done, None);
            let sites: usize = panels.iter().map(|p| p.nsites()).sum();
            assert_eq!(done.into_inner(), sites, "threads {threads}");
            assert_eq!(got.len(), panels.len());
            for (k, p) in panels.iter().enumerate() {
                let alone = scan(p, &plan_chunks(p, 1, prm.reach()), 1, &prm);
                assert_eq!(got[k].len(), alone.len());
                for (s, (g, w)) in got[k].iter().zip(&alone).enumerate() {
                    assert!(identical(g, w), "threads {threads}, panel {k}, site {s}");
                }
            }
        }
    }

    /// `stat` scanned over groups on 1 to 44 threads, planned as for a narrow
    /// panel and as for a wide one, equals the plain scan on one thread:
    /// every site is `same`.
    fn grouped_equals_plain<S: Statistic>(stat: &S, same: impl Fn(&S::Out, &S::Out) -> bool) {
        let mut left = 0;
        let check = |p: &Panel, whole: &[S::Out], grouping: Grouping, schedule: &Schedule| {
            let out = Mutex::new(vec![S::Out::default(); p.nsites()]);
            let used = grouping.with(|| {
                scan_chunks(
                    std::slice::from_ref(p),
                    schedule,
                    stat,
                    &AtomicUsize::new(0),
                    None,
                    || true,
                    |_, _, rs, re, r| out.lock().unwrap()[rs..re].copy_from_slice(&r),
                )
            });
            let what = format!("m {}, {grouping:?}, {} threads", p.m, schedule.threads);
            let tasks = 2 * schedule.plans[0].ranges.len();
            // The trace build scans iHS eagerly, without groups.
            let every = used.tasks == tasks || crate::trace::ENABLED;
            assert!(every, "{} of {tasks} tasks over groups, {what}", used.tasks);
            assert!(grouping.leave > Some(0) || used.left == 0);
            for (s, (g, w)) in out.into_inner().unwrap().iter().zip(whole).enumerate() {
                assert!(same(g, w), "{what}, site {s}");
            }
            used.left
        };
        for (seed, m) in [(7, 40), (8, 130)] {
            let mut p = random_panel(seed, m, 400);
            p.split = Some(m / 3);
            let whole = Grouping::OFF.with(|| scan(&p, &plan_chunks(&p, 1, stat.reach()), 1, stat));
            for (leave, narrow) in [(0, 1 << 16), (0, 5), (2, 1 << 16), (4, 5)] {
                let grouping = Grouping {
                    from: 0,
                    leave: Some(leave),
                    narrow,
                    ..Grouping::AUTO
                };
                for threads in [1, 2, 3, 8, 22, 44] {
                    let panels = std::slice::from_ref(&p);
                    let (narrow, wide) = grouping.with(|| {
                        (
                            Schedule::of(panels, stat, threads, None, XEON),
                            Schedule::grouped(panels, stat.reach(), threads, XEON),
                        )
                    });
                    for schedule in [narrow, wide] {
                        assert!(!schedule.teams());
                        assert!(2 * schedule.plans[0].ranges.len() > threads / 2);
                        left += check(&p, &whole, grouping, &schedule);
                    }
                }
            }
        }
        let some = left > 0 || crate::trace::ENABLED;
        assert!(some, "some tasks must have left their groups");
    }

    #[test]
    fn grouped_chunks_equal_the_plain_whole_scan() {
        use crate::integrate::ihh12::Ihh12Params;
        use crate::integrate::ihs::IhsNsl;
        use crate::integrate::nsl::NslParams;
        use crate::integrate::rsb::{RsbParams, XpJointRsb};
        use crate::integrate::xpehh::XpParams;
        let _serial = crate::testutil::many_threads();
        let gaps = Gaps::new(20_000.0, Some(48_000));
        let ihs = Params {
            gaps,
            alt: false,
            ..ihs_params(500_000)
        };
        let nsl = NslParams {
            max_extend_sites: Some(30),
            gaps: Gaps::new(20_000.0, None),
            alt: false,
        };
        let ihh12 = Ihh12Params {
            cutoff: 0.05,
            max_extend_bp: 500_000,
            gaps,
            alt: false,
        };
        let xpehh = XpParams {
            cutoff: 0.05,
            extend: Reach::Bp(500_000),
            nsl: false,
            gaps,
            alt: false,
            wagh: false,
            unphased: false,
        };
        let xpnsl = XpParams {
            extend: Reach::Sites(30),
            nsl: true,
            ..xpehh
        };
        let rsb = RsbParams {
            cutoff: 0.05,
            extend: Reach::Bp(500_000),
            gaps,
            unphased: false,
        };
        let all = XpJointRsb { xpehh, xpnsl, rsb };
        grouped_equals_plain(&ihs, identical);
        grouped_equals_plain(&nsl, identical);
        grouped_equals_plain(&IhsNsl { ihs, nsl }, |g, w| {
            identical(&g.0, &w.0) && identical(&g.1, &w.1)
        });
        grouped_equals_plain(&ihh12, identical);
        grouped_equals_plain(&xpehh, identical);
        grouped_equals_plain(&all, |g, w| {
            identical(&g.0, &w.0) && identical(&g.1, &w.1) && identical(&g.2, &w.2)
        });
    }

    #[test]
    fn grouped_scans_plan_no_teams() {
        use crate::integrate::unphased::UnphasedParams;
        let p = [shape(1_000_000, 150_000, 100.0)];
        let ihs = ihs_params(1_000_000);
        let plan = |threads, team| Schedule::of(&p, &ihs, threads, team, XEON);
        // iHH12, scanned by groups but never on teams, as it does not set
        // `TEAMS_FOR_FEW_TASKS`: every thread keeps a task of its own and
        // the report says nothing of the plan.
        let ihh12 = crate::integrate::ihh12::Ihh12Params {
            cutoff: 0.05,
            max_extend_bp: 1_000_000,
            gaps: Gaps::off(),
            alt: false,
        };
        for t in [1, 8, 22, 44] {
            let s = Grouping::AUTO.with(|| Schedule::of(&p, &ihh12, t, None, XEON));
            assert_eq!((s.workers, s.threads), (t, t), "{t} threads");
            assert_eq!(s.describe(), "");
        }
        // Teams: without groups, by --team, and for a statistic that has
        // none.
        let s = Grouping::OFF.with(|| plan(44, None));
        assert_eq!((s.workers, s.threads), (4, 44));
        let s = Grouping::AUTO.with(|| plan(44, Some(11)));
        assert_eq!((s.workers, s.threads), (4, 44));
        let unphased = UnphasedParams {
            cutoff: 0.05,
            nsl: false,
            extend: Reach::Bp(1_000_000),
            gaps: Gaps::off(),
            maf: 0.05,
            alt: false,
        };
        let s = Grouping::AUTO.with(|| Schedule::of(&p, &unphased, 44, None, XEON));
        assert_eq!((s.workers, s.threads), (4, 44));
        // Below the bound, the plain region split, by groups or not: a short
        // input has chunks for every thread, and not above it.
        for (m, plain) in [(1_000, true), (6_404, true), (9_998, true), (10_000, false)] {
            let short = [shape(m, 1_400, 1.0)];
            let ranges = |grouping: Grouping| {
                let s = grouping.with(|| Schedule::of(&short, &ihs, 44, None, XEON));
                assert!(!s.teams());
                s.plans[0].ranges.clone()
            };
            let same = ranges(Grouping::AUTO) == ranges(Grouping::OFF);
            assert_eq!(same, plain, "{m} haplotypes");
        }
        // No more at once than the cache holds labels of.
        let wide = [shape(4_000_000, 150_000, 100.0)];
        let s = Schedule::grouped(&wide, Reach::Bp(1_000_000), 44, XEON);
        assert_eq!((s.workers, s.threads), (12, 12));
    }

    #[test]
    fn team_chunks_equal_the_whole_scan() {
        let _serial = crate::testutil::many_threads();
        let stat = ihs_params(300_000);
        let panels = [random_panel(5, 60, 240), random_panel(6, 60, 90)];
        for (threads, team) in [(4, 2), (6, 2), (8, 2), (9, 3), (5, 5)] {
            let s = Schedule::regions(&panels, stat.reach(), None, threads, Some(team), XEON);
            assert!(s.teams());
            let got = scan_panels(&panels, &s, &stat, &AtomicUsize::new(0), None);
            for (p, got) in panels.iter().zip(&got) {
                let n = p.nsites();
                let whole = stat.scan_range(p, 0, n, 0, n);
                assert!(
                    got.iter().zip(&whole).all(|(g, w)| identical(g, w)),
                    "{threads} threads in teams of {team}"
                );
            }
        }
    }

    #[test]
    fn a_scan_without_tasks_takes_no_teams() {
        assert!(!bare(44, 44).few_tasks(11));
        let mut p = shape(1_000_000, 1_000, 1.0);
        p.score = 0..0;
        let ihs = ihs_params(1_000_000);
        let s = Grouping::AUTO.with(|| Schedule::of(&[p], &ihs, 44, None, XEON));
        assert!(!s.teams());
    }

    #[test]
    fn teams_for_few_tasks_say_why() {
        let p = [shape(1_000_000, 2_000, 1.0)];
        let ihs = ihs_params(1_000_000);
        let s = Grouping::AUTO.with(|| Schedule::of(&p, &ihs, 44, None, XEON));
        assert_eq!(
            s.describe(),
            ", 4 at once on teams of 11 threads (groups of haplotypes would leave 36 threads idle)"
        );
    }

    #[test]
    fn ihs_takes_teams_where_groups_have_few_tasks() {
        use crate::integrate::ihs::IhsNsl;
        use crate::integrate::nsl::NslParams;
        let ihs = ihs_params(1_000_000);
        let nsl = NslParams {
            max_extend_sites: Some(100),
            gaps: Gaps::off(),
            alt: false,
        };
        let both = IhsNsl {
            ihs: ihs_params(1_000_000),
            nsl,
        };
        // (haplotypes, Mb, threads, whether on teams).
        for (m, mb, threads, teams) in [
            (1_000_000, 1.0, 1, false),
            (1_000_000, 1.0, 8, false),
            (1_000_000, 0.25, 8, false), // 2 tasks: 6 idle are no team
            (1_000_000, 1.0, 16, false), // 8 tasks: 8 idle are no team
            (1_000_000, 0.5, 16, true),  // 4 tasks
            (1_000_000, 1.0, 22, true),
            (1_000_000, 1.0, 44, true),
            (1_000_000, 1.0, 88, true), // 44 cores
            // 4 tasks: teams from 11 idle threads.
            (1_000_000, 0.5, 14, false),
            (1_000_000, 0.5, 15, true),
            // 16 tasks: teams from at most half as many tasks as threads.
            (1_000_000, 2.0, 31, false),
            (1_000_000, 2.0, 32, true),
            (1_000_000, 2.0, 22, false),
            (1_000_000, 2.0, 44, true),
            (1_000_000, 4.0, 22, false),
            (1_000_000, 4.0, 44, false),
            (1_000_000, 40.0, 44, false),
            (2_000_000, 4.0, 44, false), // the cache holds 25 of 26 tasks
            (400_000, 1.0, 22, true),
            (399_998, 1.0, 22, false),
            (100_000, 1.0, 44, false),
        ] {
            let p = [shape(m, (mb * 2_000.0) as usize, mb)];
            let what = format!("{m} haplotypes, {mb} Mb, {threads} threads");
            Grouping::AUTO.with(|| {
                let s = Schedule::of(&p, &ihs, threads, None, XEON);
                assert_eq!(s.teams(), teams, "{what}");
                assert_eq!(s.grouping == Grouping::OFF, teams, "{what}");
                let s = Schedule::of(&p, &both, threads, None, XEON);
                assert_eq!(s.teams(), teams, "{what}, with nSL");
                let s = Schedule::of(&p, &nsl, threads, None, XEON);
                assert!(!s.teams(), "{what}, nSL alone");
            });
            // A short input's chunks by groups stay a quarter of the overlap.
            let s = Schedule::grouped(&p, Reach::Bp(1_000_000), threads, XEON);
            assert!(s.plans[0].ranges.len() <= (mb * 4.0) as usize + 1, "{what}");
        }
        // A small cache idles threads, but this input has the tasks for groups.
        let small = Machine {
            cores: Some(44),
            cache: Some(16 << 20),
        };
        let p = [shape(1_000_000, 80_000, 40.0)];
        let s = Grouping::AUTO.with(|| Schedule::of(&p, &ihs, 44, None, small));
        assert_eq!((s.teams(), s.workers), (false, 8));
    }
}
