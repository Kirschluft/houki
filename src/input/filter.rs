//! Filters that depend on neighbouring rows: duplicates, sort order,
//! chromosome runs, the MAF filter, and the region with its flank. Rows with
//! bad genotypes are dropped here too, so every row is counted in one place.

use super::ancestral::Polarity;
use super::region::Region;
use super::report::{ChromCounts, FilterReport, Issue};
use super::vcf::{Rows, Settled};
use super::vcf::{Sites, Vcf, VcfFilter};
use crate::panel::Panel;
use std::collections::HashSet;

/// What becomes of a row once its position is known not to repeat.
enum Fate {
    /// Kept, with this many `1` alleles; the bits are in `pending_bits`.
    Keep(u32, Polarity),
    /// Skipped for this issue; where, for the report.
    Bad(Issue, String),
    /// Skipped under --ancestral: AA missing (`Missing`) or neither REF nor
    /// ALT (`Mismatch`).
    NoAncestral(Polarity),
    BelowMaf(Polarity),
}

/// The stretch of the current chromosome to keep: the region and a flank on
/// each side, plus the nearest site beyond each end of that, which is what
/// `extend_bounds` reads for the region's sites. Loci in the region then come
/// out exactly as in a run over the whole chromosome.
struct Window {
    region: Region,
    lo: u64,
    hi: u64,
    /// The last site before `lo` so far, and its bits.
    before: Option<(u64, u32)>,
    /// Sites before `lo` that passed every filter and were let go.
    dropped_before: usize,
    before_bits: Vec<u64>,
    /// The first site after `hi` is kept; once it is, the rest are not.
    after_kept: bool,
    /// A site beyond that has been seen: nothing more of this chromosome is
    /// needed.
    past: bool,
}

/// The filters that depend on neighbouring rows, applied in file order.
pub(super) struct Merger {
    m: usize,
    /// Sites with fewer minor alleles are dropped by the site filter.
    min_minor: u32,
    split: Option<usize>,
    filter: VcfFilter,
    panels: Vec<Panel>,
    report: FilterReport,
    // selscan drops every row at a repeated position, before the MAF filter
    // (selscan-data.cpp), so a row's fate is settled only once the next row
    // shows a different position. Rows with bad genotypes take part too, as
    // in selscan's --filter-vcf.
    pending: Option<Fate>,
    pending_bits: Vec<u64>,
    /// Position of the previous row on this chromosome; None at its start.
    last_pos: Option<u64>,
    /// The selected stretch of the current chromosome; None if it is not
    /// selected.
    window: Option<Window>,
    /// Every chromosome met so far, in file order, selected or not.
    seen: Vec<String>,
    seen_set: HashSet<String>,
    /// The rows start at an index's offset (`seek`).
    indexed: bool,
    /// They start within a chromosome: the rows at their first position are
    /// let go, since whether that position repeats before them is unknown.
    guard: bool,
    guard_pos: Option<u64>,
    /// After `push` returned an error: the row of the block it arose at.
    failed_at: usize,
}

/// The mergers of one parse, one per target, fed block by block.
pub(super) struct Mergers {
    pub(super) each: Vec<Merger>,
    /// Whether each still needs rows.
    live: Vec<bool>,
}

impl Mergers {
    pub(super) fn new(each: Vec<Merger>) -> Mergers {
        let live = vec![true; each.len()];
        Mergers { each, live }
    }

    /// Take in a block of rows, `rows[t]` for target `t`; false once no
    /// target needs more. A target that needs no more is not pushed again.
    /// On errors, the one at the block's first row (of the lowest target on
    /// a tie) is returned, so that it does not depend on where the blocks
    /// are cut.
    pub(super) fn push(&mut self, rows: &[Rows]) -> std::io::Result<bool> {
        let mut first: Option<(usize, std::io::Error)> = None;
        for ((merge, live), rows) in self.each.iter_mut().zip(&mut self.live).zip(rows) {
            if !*live {
                continue;
            }
            match merge.push(rows) {
                Ok(more) => *live = more,
                Err(e) => {
                    if first.as_ref().is_none_or(|(at, _)| merge.failed_at < *at) {
                        first = Some((merge.failed_at, e));
                    }
                }
            }
        }
        match first {
            Some((_, e)) => Err(e),
            None => Ok(self.live.contains(&true)),
        }
    }
}

/// Who may settle a row that needs no look at its neighbours, for the tests
/// that hold the shortcuts against the rules of `Merger::row` and `fate`.
#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Shortcut {
    /// The workers (`Merger::presettle`), and the merger what they leave, as
    /// in a run.
    Workers,
    /// The merger alone (`settles_at_once`).
    Merger,
    /// No one: every row goes through `row`.
    None,
}

#[cfg(test)]
thread_local! {
    /// Of the parses this thread starts.
    pub(super) static SHORTCUT: std::cell::Cell<Shortcut> =
        const { std::cell::Cell::new(Shortcut::Workers) };
}

/// The input is malformed: `msg` says how.
fn invalid(msg: String) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::InvalidData, msg)
}

impl Merger {
    /// Whether the header declares INFO/AA, for the report.
    pub(super) fn aa_declared(&mut self, yes: bool) {
        self.report.aa_declared = yes;
    }

    /// `m` haplotypes; with `split`, those from it on are the second
    /// population (`Panel::split`).
    pub(super) fn new(m: usize, split: Option<usize>, filter: &VcfFilter) -> Merger {
        Merger {
            m,
            min_minor: match filter.sites {
                Sites::Maf(maf) => crate::panel::min_minor(m, maf),
                Sites::Polymorphic => 1,
            },
            split,
            filter: filter.clone(),
            panels: Vec::new(),
            report: FilterReport {
                sites: filter.sites,
                regions: !filter.regions.is_empty(),
                ancestral: filter.ancestral,
                ..FilterReport::default()
            },
            pending: None,
            pending_bits: vec![0; m.div_ceil(64)],
            last_pos: None,
            window: None,
            seen: Vec::new(),
            seen_set: HashSet::new(),
            indexed: false,
            guard: false,
            guard_pos: None,
            failed_at: 0,
        }
    }

    /// The rows start at an index's offset, not at the file's first row: the
    /// output's `id` then counts from the first site kept. With `within`,
    /// they start within the chromosome; then the rows at the first position
    /// are let go, and a kept site before the window is required
    /// (`FilterReport::short_seek` otherwise).
    pub(super) fn seek(&mut self, within: bool) {
        self.indexed = true;
        self.guard = within;
    }

    /// Whether a site with `ones` copies of allele 1 is dropped by the site
    /// filter (MAF, or monomorphic).
    #[inline]
    fn drops(&self, ones: u32) -> bool {
        ones.min(self.m as u32 - ones) < self.min_minor
    }

    /// The threshold for the workers to settle interior rows with
    /// (`RowSpec::presettle`): only where `push` takes them at once.
    pub(super) fn presettle(&self) -> Option<u32> {
        #[cfg(test)]
        if SHORTCUT.get() != Shortcut::Workers {
            return None;
        }
        self.fast().then_some(self.min_minor)
    }

    /// No region and no seek within a chromosome: the window is the whole
    /// chromosome and reading never stops early.
    fn fast(&self) -> bool {
        !self.guard && self.filter.regions.is_empty()
    }

    fn counts(&mut self) -> &mut ChromCounts {
        self.report.chroms.last_mut().unwrap()
    }

    /// The selected stretch of `chrom`, or None if it is not selected.
    fn select(&self, chrom: &str) -> Option<Region> {
        if self.filter.regions.is_empty() {
            return Some(Region::chrom(chrom));
        }
        self.filter
            .regions
            .iter()
            .find(|r| r.chrom == chrom)
            .cloned()
    }

    fn flush(&mut self) {
        let Some(fate) = self.pending.take() else {
            return;
        };
        let pos = self.last_pos.unwrap();
        let flipped = matches!(
            fate,
            Fate::Keep(_, Polarity::Flip) | Fate::BelowMaf(Polarity::Flip)
        );
        self.counts().flipped += flipped as u64;
        match fate {
            Fate::Keep(ones, _) => self.keep(pos, ones),
            Fate::Bad(issue, at) => {
                self.counts().bad[issue as usize] += 1;
                if !self.report.first.iter().any(|(i, _)| *i == issue) {
                    self.report.first.push((issue, at));
                }
            }
            Fate::NoAncestral(Polarity::Mismatch) => self.counts().aa_mismatch += 1,
            Fate::NoAncestral(_) => self.counts().aa_missing += 1,
            Fate::BelowMaf(_) => self.counts().below_maf += 1,
        }
    }

    /// A site that passed every filter, with its bits in `pending_bits`:
    /// into the panel if it is in the window or next to it.
    fn keep(&mut self, pos: u64, ones: u32) {
        let w = self.window.as_mut().unwrap();
        let panel = self.panels.last_mut().unwrap();
        let counts = self.report.chroms.last_mut().unwrap();
        if pos < w.lo {
            // Only the last one before the window is needed.
            if w.before.replace((pos, ones)).is_some() {
                counts.outside_region += 1;
                w.dropped_before += 1;
            }
            w.before_bits.copy_from_slice(&self.pending_bits);
            return;
        }
        if pos > w.hi {
            if w.after_kept {
                counts.outside_region += 1;
                w.past = true;
                return;
            }
            w.after_kept = true;
        }
        if panel.nsites() == 0 {
            panel.first_id = if self.indexed { 0 } else { w.dropped_before };
            // The site before the window is part of the panel; rows that
            // start within the chromosome must have shown one.
            self.report.short_seek |= self.guard && w.before.is_none();
        }
        if let Some((p, n)) = w.before.take() {
            panel.push(p, n, &w.before_bits);
            counts.kept += 1;
        }
        panel.push(pos, ones, &self.pending_bits);
        counts.kept += 1;
    }

    /// Settle the current chromosome: its last row, and which of its sites
    /// are scored.
    fn close(&mut self) {
        self.flush();
        if let Some(w) = self.window.take() {
            let panel = self.panels.last_mut().unwrap();
            let r = &w.region;
            panel.score = panel.pos.partition_point(|&p| p < r.start)
                ..panel.pos.partition_point(|&p| p <= r.end);
            if w.before.is_some() {
                // The region lies beyond the last site.
                self.counts().outside_region += 1;
            }
        }
    }

    /// Whether everything selected has been read, so reading can stop.
    fn done(&self) -> bool {
        !self.filter.regions.is_empty()
            && self.window.as_ref().is_none_or(|w| w.past)
            && self
                .filter
                .regions
                .iter()
                .all(|r| self.seen_set.contains(&r.chrom))
    }

    /// Take in a block of rows. Returns false once nothing more of the input
    /// is needed (every selected stretch has been read).
    pub(super) fn push(&mut self, rows: &Rows) -> std::io::Result<bool> {
        let mut details = rows.details.iter();
        let mut settled = rows.settled.iter().peekable();
        for (k, (chrom, first)) in rows.chroms.iter().enumerate() {
            let last = rows.chroms.get(k + 1).map_or(rows.pos.len(), |c| c.1);
            if self.seen.last() != Some(chrom)
                && !self.start(chrom).inspect_err(|_| self.failed_at = *first)?
            {
                return Ok(false);
            }
            if self.window.is_none() {
                continue; // not selected (parse_rows leaves no rows anyway)
            }
            let fast = self.fast();
            #[cfg(test)]
            let fast = fast && SHORTCUT.get() != Shortcut::None;
            let mut i = *first;
            while i < last {
                if let Some(run) = settled.next_if(|s| s.start == i) {
                    self.take_settled(rows, run);
                    i = run.end;
                    continue;
                }
                if fast && self.settles_at_once(rows, i, last) {
                    self.take_at_once(rows, i);
                } else if !self
                    .row(rows, i, chrom, &mut details)
                    .inspect_err(|_| self.failed_at = i)?
                {
                    return Ok(false);
                }
                i += 1;
            }
        }
        Ok(true)
    }

    /// A new chromosome begins: settle the one before, and open its panel if
    /// it is selected. False once nothing more is needed.
    fn start(&mut self, chrom: &str) -> std::io::Result<bool> {
        self.close();
        if self.done() {
            // Before the order checks: what follows is never read.
            self.report.stopped_at = Some(format!("the start of {chrom}"));
            return Ok(false);
        }
        if !self.seen_set.insert(chrom.to_string()) {
            return Err(invalid(format!(
                "chromosome {chrom} is split into separate runs of rows. Sort the VCF"
            )));
        }
        self.seen.push(chrom.to_string());
        self.last_pos = None;
        let Some(region) = self.select(chrom) else {
            return Ok(true);
        };
        let (lo, hi) = match self.filter.flank_bp {
            Some(f) if !region.is_whole() => {
                (region.start.saturating_sub(f), region.end.saturating_add(f))
            }
            _ => (0, u64::MAX),
        };
        self.window = Some(Window {
            region,
            lo,
            hi,
            before: None,
            dropped_before: 0,
            before_bits: vec![0; self.m.div_ceil(64)],
            after_kept: false,
            past: false,
        });
        let mut panel = Panel::empty(chrom, self.m);
        panel.split = self.split;
        self.panels.push(panel);
        self.report.chroms.push(ChromCounts {
            chrom: chrom.to_string(),
            ..ChromCounts::default()
        });
        Ok(true)
    }

    /// Whether row `i` (of a run ending at `last`) is one that `row` would
    /// settle at the next row anyway, so it can be settled at once: a row
    /// without issue and with a polarity, after the previous row's position
    /// and before the next one's (so no duplicate), in a panel that has a
    /// site. Asked only with no region (so the window is the whole
    /// chromosome and reading never stops early) and no seek. The per-row
    /// bookkeeping of `row` made the merger, on the reading thread, the
    /// load's ceiling for narrow rows (chicken, 98 haplotypes, 12.8M rows:
    /// ~30 ns a row, 0.39 s at 44 threads).
    #[inline]
    fn settles_at_once(&self, rows: &Rows, i: usize, last: usize) -> bool {
        let p = rows.pos[i];
        rows.issue[i].is_none()
            && i + 1 < last
            && rows.pos[i + 1] > p
            && self.last_pos.is_some_and(|prev| p > prev)
            && !matches!(rows.polarity[i], Polarity::Missing | Polarity::Mismatch)
            && self.panels.last().is_some_and(|panel| panel.nsites() > 0)
    }

    /// Settle row `i` at once (`settles_at_once`): kept, or below the MAF.
    #[inline]
    fn take_at_once(&mut self, rows: &Rows, i: usize) {
        let words = self.m.div_ceil(64);
        self.flush();
        let p = rows.pos[i];
        self.last_pos = Some(p);
        let (ones, pol) = (rows.ones[i], rows.polarity[i]);
        let drop = self.drops(ones);
        let counts = self.report.chroms.last_mut().unwrap();
        counts.rows += 1;
        counts.flipped += (pol == Polarity::Flip) as u64;
        if drop {
            counts.below_maf += 1;
        } else {
            counts.kept += 1;
            let bits = &rows.bits[i * words..(i + 1) * words];
            self.panels.last_mut().unwrap().push(p, ones, bits);
        }
    }

    /// A run the worker settled: its kept rows into the panel at once. The
    /// row before it, in the same block, has just been through `row` or
    /// `take_at_once`, so the run follows the previous position.
    fn take_settled(&mut self, rows: &Rows, run: &Settled) {
        debug_assert!(self.fast() && self.last_pos.is_some_and(|p| p < rows.pos[run.start]));
        let words = self.m.div_ceil(64);
        self.flush();
        self.last_pos = Some(run.last_pos);
        let n = (run.end - run.start) as u64;
        let counts = self.report.chroms.last_mut().unwrap();
        counts.rows += n;
        counts.flipped += run.flipped;
        counts.below_maf += n - run.kept as u64;
        counts.kept += run.kept as u64;
        let kept = run.start..run.start + run.kept;
        self.panels.last_mut().unwrap().extend(
            &rows.pos[kept.clone()],
            &rows.ones[kept.clone()],
            &rows.bits[kept.start * words..kept.end * words],
        );
    }

    /// Row `i` on `chrom`, through every check: the seek guard, --strict,
    /// duplicates and sort order, the end of what is selected; its fate is
    /// settled at the next row, once its position is known not to repeat.
    /// `details` holds the next rejected row's detail. False once nothing
    /// more is needed.
    fn row<'r>(
        &mut self,
        rows: &'r Rows,
        i: usize,
        chrom: &str,
        details: &mut impl Iterator<Item = &'r String>,
    ) -> std::io::Result<bool> {
        let p = rows.pos[i];
        self.counts().rows += 1;
        let issue = rows.issue[i].map(|issue| {
            let detail = details.next().unwrap();
            (issue, format!("{chrom}:{p}, {detail}"))
        });
        if self.guard && self.guarded(p) {
            return Ok(true);
        }
        if self.report.short_seek {
            return Ok(false);
        }
        if let (Some((issue, at)), true) = (&issue, self.filter.strict) {
            return Err(invalid(format!(
                "{at}: {}. --strict stops at the first site that would be skipped",
                issue.describe()
            )));
        }
        if let Some(prev) = self.last_pos {
            if p == prev {
                // The first row at this position, if not yet counted, and
                // this one.
                self.counts().duplicate += 1 + self.pending.take().is_some() as u64;
                return Ok(true);
            }
            if p < prev {
                return Err(invalid(format!(
                    "the positions are not sorted, since {chrom}:{p} follows {chrom}:{prev}. \
                     Sort the VCF"
                )));
            }
        }
        self.flush();
        if self.done() {
            // This row is not needed, nor any after it.
            self.counts().rows -= 1;
            self.report.stopped_at = Some(format!("{chrom}:{p}"));
            return Ok(false);
        }
        self.last_pos = Some(p);
        self.pending = Some(self.fate(rows, i, issue));
        Ok(true)
    }

    /// Rows that start within a chromosome: whether the row at `p` is at
    /// their first position, and so let go.
    fn guarded(&mut self, p: u64) -> bool {
        let first = *self.guard_pos.get_or_insert(p);
        if p != first {
            return false;
        }
        // Not counted: a run from the file's start would count it among the
        // rows before the window.
        self.counts().rows -= 1;
        let lo = self.window.as_ref().unwrap().lo;
        self.report.short_seek |= p >= lo;
        true
    }

    /// What becomes of row `i` once its position is known not to repeat;
    /// a kept row's bits go to `pending_bits`.
    fn fate(&mut self, rows: &Rows, i: usize, issue: Option<(Issue, String)>) -> Fate {
        if let Some((issue, at)) = issue {
            return Fate::Bad(issue, at);
        }
        let pol = rows.polarity[i];
        if matches!(pol, Polarity::Missing | Polarity::Mismatch) {
            return Fate::NoAncestral(pol);
        }
        // MAF filter: selscan drops these sites from the panel entirely.
        let ones = rows.ones[i];
        if self.drops(ones) {
            return Fate::BelowMaf(pol);
        }
        let words = self.m.div_ceil(64);
        self.pending_bits
            .copy_from_slice(&rows.bits[i * words..(i + 1) * words]);
        Fate::Keep(ones, pol)
    }

    /// The panels and the report, as the parsed VCF of a file with
    /// `samples_in_file` samples.
    pub(super) fn into_vcf(self, samples_in_file: usize) -> Vcf {
        let (panels, report) = self.finish();
        Vcf {
            panels,
            report,
            samples_in_file,
        }
    }

    pub(super) fn finish(mut self) -> (Vec<Panel>, FilterReport) {
        self.close();
        self.report.missing = self
            .filter
            .regions
            .iter()
            .filter(|r| !self.seen_set.contains(&r.chrom))
            .map(|r| r.chrom.clone())
            .collect();
        self.report.in_file = self.seen;
        (self.panels, self.report)
    }
}

#[cfg(test)]
mod tests {
    //! The filters, through the parser that feeds them.

    use crate::input::{Issue, VcfFilter, parse_vcf};
    use crate::testutil::rows_vcf;

    #[test]
    fn duplicate_positions_are_dropped() {
        // selscan drops every row at a repeated position, before the MAF
        // filter, so a pair is dropped even when one copy is monomorphic.
        let vcf = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n\
            1\t1000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
            1\t2000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
            1\t2000\t.\tA\tAT\t.\tPASS\t.\tGT\t0|1\t0|1\n\
            1\t2000\t.\tA\tG\t.\tPASS\t.\tGT\t1|1\t0|0\n\
            1\t3000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
            1\t4000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
            1\t4000\t.\tA\tC\t.\tPASS\t.\tGT\t0|0\t0|0\n\
            1\t5000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n";
        let p = parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.05))
            .unwrap()
            .panels
            .remove(0);
        assert_eq!(p.pos, vec![1000, 3000, 5000]);
        assert_eq!(p.coord, vec![0.001, 0.003, 0.005]);
    }

    #[test]
    fn chromosomes_become_separate_panels() {
        // The same position on two chromosomes is not a duplicate.
        let vcf = rows_vcf(&[("1", 1000), ("1", 2000), ("Z", 2000), ("Z", 3000)]);
        let panels = parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.05))
            .unwrap()
            .panels;
        let got: Vec<(&str, &[u64])> = panels
            .iter()
            .map(|p| (p.chrom.as_str(), &p.pos[..]))
            .collect();
        assert_eq!(got, [("1", &[1000, 2000][..]), ("Z", &[2000, 3000][..])]);
    }

    #[test]
    fn unsorted_or_split_input_is_rejected() {
        for rows in [
            &[("1", 2000), ("1", 1000)][..],
            &[("1", 1000), ("2", 1000), ("1", 2000)][..],
        ] {
            let err = parse_vcf(rows_vcf(rows).as_bytes(), &VcfFilter::maf(0.05)).err();
            assert_eq!(
                err.map(|e| e.kind()),
                Some(std::io::ErrorKind::InvalidData),
                "{rows:?}"
            );
        }
    }

    #[test]
    fn bad_genotypes_are_skipped_and_counted() {
        // One row per kind of bad genotype, between clean rows. The first bad
        // field decides a row's kind; a wrong field count overrides it.
        let vcf = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n\
            1\t1000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
            1\t2000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t.|1\n\
            1\t3000\t.\tA\tC\t.\tPASS\t.\tGT\t1/0\t.|1\n\
            1\t4000\t.\tA\tC\t.\tPASS\t.\tGT\t1\t0\n\
            1\t5000\t.\tA\tC,G\t.\tPASS\t.\tGT\t2|0\t0|1\n\
            1\t6000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0|1\t0|1\n\
            1\t7000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\n\
            1\t8000\t.\tA\tC\t.\tPASS\t.\tGT:DP\t1|0:3\t.:2\n\
            1\t9000\t.\tA\tC\t.\tPASS\t.\tGT:DP\t1|1:3\t0|1:2\n\
            1\t9500\t.\tA\tC\t.\tPASS\t.\tGT\t0|0\t0|0\n";
        let v = parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.05)).unwrap();
        assert_eq!(v.panels[0].pos, vec![1000, 9000]);
        let c = &v.report.chroms[0];
        assert_eq!((c.rows, c.kept, c.below_maf, c.duplicate), (10, 2, 1, 0));
        assert_eq!(
            Issue::ALL.map(|i| c.bad(i)),
            // field count, missing, unphased, haploid, other allele, malformed
            [1, 2, 1, 1, 1, 1]
        );
        assert_eq!(
            v.report.first[..2],
            [
                (Issue::Missing, "1:2000, sample b: .|1".to_string()),
                (Issue::Unphased, "1:3000, sample a: 1/0".to_string())
            ]
        );
        let text = v.report.to_string();
        assert!(
            text.lines()
                .any(|l| l.contains("bad genotype") && l.contains(" 7  dropped")),
            "{text}"
        );
        assert!(text.contains("--strict"), "{text}");
    }

    #[test]
    fn strict_stops_at_the_first_bad_genotype() {
        let vcf = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n\
            1\t1000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
            1\t2000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0/1\n\
            1\t3000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t.|1\n";
        let strict = VcfFilter {
            strict: true,
            ..VcfFilter::maf(0.05)
        };
        let err = parse_vcf(vcf.as_bytes(), &strict).err().unwrap();
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        assert!(
            err.to_string()
                .starts_with("1:2000, sample b: 0/1: unphased"),
            "{err}"
        );
        // Clean input passes either way, with the same result.
        let clean = rows_vcf(&[("1", 1000), ("1", 2000)]);
        let a = parse_vcf(clean.as_bytes(), &strict).unwrap();
        let b = parse_vcf(clean.as_bytes(), &VcfFilter::maf(0.05)).unwrap();
        assert_eq!(a.panels[0].bits, b.panels[0].bits);
        assert_eq!(a.report.total().bad_total(), 0);
    }

    #[test]
    fn rows_are_counted_once() {
        // A bad row still takes part in duplicate detection, as in selscan's
        // --filter-vcf, and is then counted as a duplicate. Every row lands
        // in exactly one count.
        let vcf = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n\
            1\t1000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
            1\t2000\t.\tA\tC\t.\tPASS\t.\tGT\t.|0\t0|1\n\
            1\t2000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
            1\t3000\t.\tA\tC\t.\tPASS\t.\tGT\t0|0\t0|0\n\
            1\t3000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
            1\t3000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n\
            1\t4000\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0/1\n\
            2\t4000\t.\tA\tC\t.\tPASS\t.\tGT\t0|0\t0|0\n";
        let v = parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.05)).unwrap();
        let [c1, c2] = &v.report.chroms[..] else {
            panic!("{:?}", v.report.chroms)
        };
        assert_eq!(
            (c1.rows, c1.duplicate, c1.bad_total(), c1.kept),
            (7, 5, 1, 1)
        );
        assert_eq!((c2.rows, c2.below_maf), (1, 1));
        // The missing allele was in a duplicate, so it is not reported.
        assert_eq!(
            v.report.first,
            [(Issue::Unphased, "1:4000, sample b: 0/1".into())]
        );
        let t = v.report.total();
        assert_eq!(t.rows, t.duplicate + t.bad_total() + t.below_maf + t.kept);
    }

    /// Rows at the given (chrom, pos), each with a polymorphic genotype.
    fn sites(rows: &[(&str, u32)]) -> String {
        rows_vcf(rows)
    }

    fn select(regions: &[&str], flank_bp: Option<u64>) -> VcfFilter {
        VcfFilter {
            regions: regions.iter().map(|r| r.parse().unwrap()).collect(),
            flank_bp,
            ..VcfFilter::maf(0.05)
        }
    }

    #[test]
    fn a_region_keeps_its_flank_and_one_site_beyond() {
        // Sites every 1 kb; region 8-10 kb with a 2.5 kb flank keeps 5.5-12.5
        // kb, so 6-12 kb, and the nearest site beyond each end: 5 and 13 kb.
        let rows: Vec<(&str, u32)> = (1..=20).map(|k| ("1", k * 1000)).collect();
        let v = parse_vcf(
            sites(&rows).as_bytes(),
            &select(&["1:8000-10000"], Some(2500)),
        )
        .unwrap();
        let p = &v.panels[0];
        assert_eq!(p.pos, (5..=13).map(|k| k * 1000).collect::<Vec<_>>());
        assert_eq!(&p.pos[p.score.clone()], [8000, 9000, 10000]);
        // 1-4 kb passed every filter before the panel: ids count them.
        assert_eq!(p.first_id, 4);
        let c = &v.report.chroms[0];
        // Reading stops at 15 kb: 14 kb is the first site not needed.
        assert_eq!((c.rows, c.kept, c.outside_region), (14, 9, 5));
        assert_eq!(v.report.stopped_at.as_deref(), Some("1:15000"));
        // No flank (unlimited reach): the whole chromosome, region scored.
        let v = parse_vcf(sites(&rows).as_bytes(), &select(&["1:8000-10000"], None)).unwrap();
        let p = &v.panels[0];
        assert_eq!((p.nsites(), p.first_id), (20, 0));
        assert_eq!(&p.pos[p.score.clone()], [8000, 9000, 10000]);
    }

    #[test]
    fn chromosomes_are_selected_and_reading_stops_after_them() {
        let rows = [
            ("1", 1000),
            ("1", 2000),
            ("2", 1000),
            ("2", 2000),
            ("3", 1000),
            ("1", 5000),
        ];
        // Chromosome 1 comes back after 3, which is an error, but reading has
        // stopped by then.
        let v = parse_vcf(sites(&rows).as_bytes(), &select(&["2"], Some(1000))).unwrap();
        let got: Vec<&str> = v.panels.iter().map(|p| p.chrom.as_str()).collect();
        assert_eq!(got, ["2"]);
        assert_eq!(v.panels[0].score, 0..2);
        assert_eq!(v.report.total().rows, 2);
        assert_eq!(v.report.stopped_at.as_deref(), Some("the start of 3"));
        // A chromosome not in the file is reported, with what is there.
        let v = parse_vcf(sites(&rows[..5]).as_bytes(), &select(&["2", "chr9"], None)).unwrap();
        assert_eq!(v.report.missing, ["chr9"]);
        assert_eq!(v.report.in_file, ["1", "2", "3"]);
        assert_eq!(v.report.stopped_at, None);
    }

    #[test]
    fn ancestral_alleles_polarise_or_drop_sites() {
        // a b: haplotypes a0 a1 b0 b1. AA=REF keeps the bits, AA=ALT swaps
        // them; missing or other AA drops the site, counted apart.
        let vcf = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n\
            1\t1000\t.\tA\tC\t.\tPASS\tAA=A\tGT\t1|0\t0|0\n\
            1\t2000\t.\tA\tC\t.\tPASS\tAA=c\tGT\t1|0\t0|0\n\
            1\t3000\t.\tA\tC\t.\tPASS\tDP=3\tGT\t1|0\t0|0\n\
            1\t4000\t.\tA\tC\t.\tPASS\tAA=G\tGT\t1|0\t0|0\n\
            1\t5000\t.\tA\tC\t.\tPASS\tAA=C|||\tGT\t1|1\t1|1\n";
        let filter = VcfFilter {
            ancestral: true,
            ..VcfFilter::maf(0.0)
        };
        let v = parse_vcf(vcf.as_bytes(), &filter).unwrap();
        let p = &v.panels[0];
        assert_eq!(p.pos, [1000, 2000, 5000]);
        assert_eq!(p.n1, [1, 3, 0]);
        let alleles = |s| (0..4).map(|h| p.allele(s, h)).collect::<Vec<_>>();
        assert_eq!(alleles(0), [1, 0, 0, 0]);
        assert_eq!(alleles(1), [0, 1, 1, 1]);
        assert_eq!(alleles(2), [0, 0, 0, 0]);
        let c = &v.report.chroms[0];
        assert_eq!(
            (c.flipped, c.aa_missing, c.aa_mismatch, c.kept),
            (2, 1, 1, 3)
        );
        // Without --ancestral, INFO is not read.
        let v = parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.0)).unwrap();
        assert_eq!(v.panels[0].n1, [1, 1, 1, 1, 4]);
    }
}
