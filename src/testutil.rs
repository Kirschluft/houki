//! Shared test support: deterministic random data, panels built through the
//! VCF parser, and brute-force definitions to check each layer against.
//! Compiled for tests only. A new statistic adds its brute-force definition
//! here, next to `brute_ihs`, and tests its integrator against it.

use crate::integrate::ihh12::Ihh12Params;
use crate::integrate::ihs::Params;
use crate::integrate::nsl::NslParams;
use crate::integrate::rsb::RsbParams;
use crate::integrate::unphased::{UnphasedParams, genotype, genotype_counts};
use crate::integrate::xpehh::XpParams;
use crate::integrate::{Gaps, Reach};
use crate::panel::Panel;
use crate::pbwt::{Alphabet, PrefixOut};
use crate::scan::{Locus, Statistic};
use std::collections::HashMap;
use std::sync::atomic::AtomicUsize;

/// Held by tests that start teams of many threads (up to 64), so that no
/// two run at once: the test harness runs tests in parallel, and several
/// such teams together oversubscribe the machine, which makes every one of
/// them slow, most of all when it is busy with other work.
pub fn many_threads() -> std::sync::MutexGuard<'static, ()> {
    static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
    // A failed test poisons the lock; the others still run.
    LOCK.lock().unwrap_or_else(|e| e.into_inner())
}

/// xorshift64*, so the tests need no dependency.
pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
}

/// `x[step][hap]`: haplotypes copying a few founders with rare mutations,
/// so long shared runs and ties both occur.
pub fn columns(seed: u64, m: usize, nsteps: usize) -> Vec<Vec<u8>> {
    let mut rng = Rng(seed);
    let founders: Vec<Vec<u8>> = (0..4)
        .map(|_| (0..nsteps).map(|_| (rng.next() & 1) as u8).collect())
        .collect();
    let copy: Vec<usize> = (0..m).map(|_| (rng.next() % 4) as usize).collect();
    (0..nsteps)
        .map(|k| {
            (0..m)
                .map(|h| founders[copy[h]][k] ^ rng.next().is_multiple_of(13) as u8)
                .collect()
        })
        .collect()
}

/// The packed row (`Panel::row`) of `col`: alleles, or with `symbols` = 3
/// genotypes, a heterozygote's allele 1 on either of its haplotypes.
pub fn packed_row(col: &[u8], symbols: usize) -> Vec<u64> {
    let mut row = vec![0u64; (col.len() * (symbols - 1)).div_ceil(64)];
    for (s, &v) in col.iter().enumerate() {
        if symbols == 2 {
            row[s / 64] |= (v as u64) << (s % 64);
        } else {
            let two = [0, 1 + s as u64 / 3 % 2, 3][v as usize];
            row[s / 32] |= two << (s % 32 * 2);
        }
    }
    row
}

/// How many of `col` are each symbol.
pub fn counts_of(col: &[u8]) -> [usize; 3] {
    [0, 1, 2].map(|v| col.iter().filter(|&&x| x == v).count())
}

/// The prefix counts of a pass, each as long as the alphabet keeps it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Counted {
    pub ones: Vec<u32>,
    pub twos: Vec<u32>,
}

impl Counted {
    /// For `n` positions, none counted: `u32::MAX`, which no count is.
    pub fn new<A: Alphabet>(n: usize) -> Counted {
        let new = |kept: bool| vec![u32::MAX; if kept { n } else { 0 }];
        Counted {
            ones: new(true),
            twos: new(A::SYMBOLS == 3),
        }
    }

    /// Positions `at` of each, for a pass to write.
    pub fn out(&mut self, at: std::ops::Range<usize>) -> PrefixOut<'_> {
        fn part(v: &mut [u32], at: std::ops::Range<usize>) -> &mut [u32] {
            if v.is_empty() { v } else { &mut v[at] }
        }
        PrefixOut {
            ones: part(&mut self.ones, at.clone()),
            twos: part(&mut self.twos, at),
        }
    }
}

/// Run `f` with the portable PBWT pass in the scans this thread starts, on
/// a CPU that has another.
pub fn portable<T>(f: impl FnOnce() -> T) -> T {
    #[cfg(target_arch = "x86_64")]
    {
        crate::pass::portable(f)
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        f()
    }
}

/// Run `f`, whose scans are on this thread, with every panel scanned over
/// groups of haplotypes: to the end, and with the groups left on the way.
pub fn over_groups(f: impl Fn()) {
    use crate::incremental::{GroupedUse, Grouping};
    for leave in [0, 3] {
        let grouping = Grouping {
            leave: Some(leave),
            ..Grouping::ON
        };
        GroupedUse::take();
        grouping.with(&f);
        let used = GroupedUse::take();
        assert!(used.tasks > 0 && (used.left > 0) == (leave > 0), "{used:?}");
    }
}

/// `stat` over the whole of `p` in every way a run can scan it: by whole
/// columns (with either pass), by groups of haplotypes, to the end or left on
/// the way, on teams, and each of them in chunks on several threads. `f` is
/// given each result and its name.
pub fn every_path<S: Statistic>(p: &Panel, stat: &S, f: impl Fn(&[S::Out], &str)) {
    use crate::incremental::Grouping;
    use crate::schedule::{Schedule, plan_panels, scan_panels};
    let n = p.nsites();
    let whole = || stat.scan_range(p, 0, n, 0, n);
    let chunks = |workers: usize, team: usize| {
        let panels = std::slice::from_ref(p);
        let plans = plan_panels(panels, workers, stat.reach());
        let schedule = Schedule::fixed(plans, workers, workers * team);
        scan_panels(panels, &schedule, stat, &AtomicUsize::new(0), None).remove(0)
    };
    let left = |leave| Grouping {
        leave: Some(leave),
        ..Grouping::ON
    };
    f(&whole(), "whole columns");
    f(&portable(whole), "whole columns, portable pass");
    f(&chunks(4, 1), "chunks");
    f(&left(0).with(whole), "groups");
    f(&left(3).with(whole), "groups, left on the way");
    f(&left(3).with(|| chunks(4, 1)), "groups in chunks");
    f(&crate::team::with_size(3, whole), "a team");
    f(&chunks(2, 3), "chunks on teams");
}

/// The panels (seed, haplotypes, sites) of the tests along a map; without
/// the widest in debug, where `make check` runs them a second time.
pub fn map_panels() -> &'static [(u64, usize, usize)] {
    let all = &[(1, 12, 90), (2, 34, 100), (3, 70, 110)];
    &all[..if cfg!(debug_assertions) { 2 } else { 3 }]
}

/// `stat` along `p`'s map, in every way a run can scan it, against what a
/// brute force gave for the locus that `pick` takes of its output. How many
/// loci are written, for the test to see that it compared some.
pub fn every_path_follows_the_map<S: Statistic>(
    p: &Panel,
    stat: &S,
    (want, gaps): (&[Locus], &Gaps),
    pick: impl Fn(&S::Out) -> Locus,
    what: &str,
) -> usize {
    assert!(p.genetic.is_some());
    every_path(p, stat, |got, path| {
        assert_eq!(got.len(), want.len());
        for (s, (g, w)) in got.iter().zip(want).enumerate() {
            let g = pick(g);
            let ok = near_by_hand(&g, w, gaps);
            assert!(ok, "{what}, {path}, site {s}: {g:?}, not {w:?}");
        }
    });
    want.iter().filter(|w| !w.truncated).count()
}

/// Whether `got` is what a brute force in fractions gave, to the bit. A locus
/// that crosses a gap over --max-gap (`gaps`) is not written, and the brute
/// force stops at the gap.
pub fn as_by_hand(got: &Locus, want: &Locus, gaps: &Gaps) -> bool {
    agrees_by_hand(got, want, gaps, same_integral)
}

/// `as_by_hand` for a scan that adds step by step (along a map, and iHH12):
/// equal but for rounding.
pub fn near_by_hand(got: &Locus, want: &Locus, gaps: &Gaps) -> bool {
    agrees_by_hand(got, want, gaps, close)
}

fn agrees_by_hand(got: &Locus, want: &Locus, gaps: &Gaps, same: fn(f64, f64) -> bool) -> bool {
    got.truncated == want.truncated
        && (gaps.max_gap().is_some() && got.truncated
            || same(got.ihh1_left, want.ihh1_left)
                && same(got.ihh1_right, want.ihh1_right)
                && same(got.ihh0_left, want.ihh0_left)
                && same(got.ihh0_right, want.ihh0_right))
}

/// Haplotypes `h` and `g` carry the same alleles at every step `from..=to`.
pub fn agree(x: &[Vec<u8>], h: usize, g: usize, from: usize, to: usize) -> bool {
    (from..=to).all(|j| x[j][h] == x[j][g])
}

/// The #CHROM line for two samples, a and b.
pub const HEADER: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n";

/// One row per (chrom, pos), all with the same polymorphic genotypes.
pub fn rows_vcf(rows: &[(&str, u32)]) -> String {
    let mut vcf = String::from(HEADER);
    for (chrom, pos) in rows {
        vcf += &format!("{chrom}\t{pos}\t.\tA\tC\t.\tPASS\t.\tGT\t1|0\t0|1\n");
    }
    vcf
}

/// Build a panel from site-major allele rows, one site per Mb.
pub fn panel(rows: &[&[u8]]) -> Panel {
    let pos: Vec<u64> = (1..=rows.len() as u64).map(|i| i * 1_000_000).collect();
    panel_at(&pos, rows)
}

/// Build a panel through the VCF parser, so the tests share its layout.
pub fn panel_at(pos_bp: &[u64], rows: &[&[u8]]) -> Panel {
    let m = rows[0].len();
    assert!(m.is_multiple_of(2));
    let mut vcf =
        String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for i in 0..m / 2 {
        vcf += &format!("\ts{i}");
    }
    vcf.push('\n');
    for (p, row) in pos_bp.iter().zip(rows) {
        vcf += &format!("1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT");
        for g in row.chunks(2) {
            vcf += &format!("\t{}|{}", g[0], g[1]);
        }
        vcf.push('\n');
    }
    crate::input::parse_vcf(vcf.as_bytes(), &crate::input::VcfFilter::maf(0.0))
        .unwrap()
        .panels
        .remove(0)
}

/// A panel with haplotype structure: each haplotype copies a random one of
/// a few founders, with occasional mutation, so EHH decays over several
/// sites rather than at once. Site gaps are up to 50 kb.
pub fn random_panel(seed: u64, m: usize, nsites: usize) -> Panel {
    let mut rng = Rng(seed);
    let founders = 4;
    let parent: Vec<usize> = (0..m).map(|_| (rng.next() % founders) as usize).collect();
    let mut pos = Vec::new();
    let mut rows: Vec<Vec<u8>> = Vec::new();
    let mut at = 0u64;
    for _ in 0..nsites {
        at += 1 + rng.next() % 50_000;
        let f: Vec<u8> = (0..founders).map(|_| (rng.next() & 1) as u8).collect();
        let row = (0..m)
            .map(|h| f[parent[h]] ^ rng.next().is_multiple_of(10) as u8)
            .collect();
        pos.push(at);
        rows.push(row);
    }
    let refs: Vec<&[u8]> = rows.iter().map(|r| r.as_slice()).collect();
    panel_at(&pos, &refs)
}

/// `random_panel`'s haplotype structure at the positions `pos_bp`.
pub fn random_panel_at(seed: u64, m: usize, pos_bp: &[u64]) -> Panel {
    let mut rng = Rng(seed);
    let founders = 4;
    let parent: Vec<usize> = (0..m).map(|_| (rng.next() % founders) as usize).collect();
    let rows: Vec<Vec<u8>> = pos_bp
        .iter()
        .map(|_| {
            let f: Vec<u8> = (0..founders).map(|_| (rng.next() & 1) as u8).collect();
            (0..m)
                .map(|h| f[parent[h]] ^ rng.next().is_multiple_of(10) as u8)
                .collect()
        })
        .collect();
    let refs: Vec<&[u8]> = rows.iter().map(|r| r.as_slice()).collect();
    panel_at(pos_bp, &refs)
}

/// `p` on a genetic map whose rate changes at every site, from 0.25 to 6 cM
/// per Mb, with a hotspot of 50 every 17 sites and no distance at all over
/// sites 8 to 14 of every 25. Its positions are multiples of 2^-20 cM, so
/// the brute forces read them exactly.
pub fn on_a_map(mut p: Panel) -> Panel {
    let (mut at, mut genetic) = (0, vec![0.0]);
    for s in 1..p.nsites() {
        let quarters = match s {
            _ if (9..15).contains(&(s % 25)) => 0,
            _ if s % 17 == 0 => 200,
            _ => 1 + s as u64 * 7 % 24,
        };
        // 1 cM per Mb is 1.05 / 2^20 cM per bp.
        at += (p.pos[s] - p.pos[s - 1]) * quarters / 4;
        genetic.push(at as f64 / (1 << 20) as f64);
    }
    p.genetic = Some(genetic);
    p
}

// Four haplotypes, five sites, core at site 2: derived {h0, h1}, ancestral
// {h2, h3}. Columns are haplotypes.
pub const HAND: [&[u8]; 5] = [
    &[1, 0, 0, 0],
    &[0, 0, 1, 1],
    &[1, 1, 0, 0], // core
    &[0, 0, 1, 0],
    &[1, 0, 1, 1],
];

/// iHS parameters: cutoff 0.05, no gap scaling.
pub fn ihs_params(max_extend_bp: u64) -> Params {
    Params {
        cutoff: 0.05,
        max_extend_bp,
        gaps: Gaps::off(),
        alt: false,
    }
}

pub fn close(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-12
}

/// Whether an integral summed in integers is `want`, the nearest `f64` to
/// it. In a trace build iHS is summed step by step, and is only near it.
pub fn same_integral(got: f64, want: f64) -> bool {
    got == want || crate::trace::ENABLED && close(got, want)
}

/// Every field of two loci, compared exactly.
pub fn identical(a: &Locus, b: &Locus) -> bool {
    a.ihh1_left == b.ihh1_left
        && a.ihh1_right == b.ihh1_right
        && a.ihh0_left == b.ihh0_left
        && a.ihh0_right == b.ihh0_right
        && a.truncated == b.truncated
}

/// A fraction, exact and in lowest terms: what the brute forces of the
/// statistics summed in integers (`integrate::sums::Exact`) count in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Frac {
    num: u128,
    den: u128,
}

impl Frac {
    pub const ZERO: Frac = Frac { num: 0, den: 1 };
    pub const ONE: Frac = Frac { num: 1, den: 1 };

    pub fn new(num: u128, den: u128) -> Frac {
        let (mut a, mut b) = (num, den);
        while b != 0 {
            (a, b) = (b, a % b);
        }
        assert!(den != 0, "{num} / 0");
        Frac {
            num: num / a,
            den: den / a,
        }
    }

    /// The nearest `f64`, to the even one of two: by long division, bit by
    /// bit, on paper as it were.
    pub fn nearest(self) -> f64 {
        if self.num == 0 {
            return 0.0;
        }
        // 2^e <= num / den < 2^(e + 1).
        let mut e = self.den.leading_zeros() as i32 - self.num.leading_zeros() as i32;
        let (mut rest, mut den) = (self.num, self.den);
        if e >= 0 {
            den <<= e
        } else {
            rest <<= -e
        }
        if rest < den {
            e -= 1;
            rest <<= 1;
        }
        let mut mantissa = 0u64;
        for _ in 0..53 {
            mantissa <<= 1;
            if rest >= den {
                rest -= den;
                mantissa += 1;
            }
            rest <<= 1;
        }
        // What is left, against half of the last bit.
        let up = rest > den || rest == den && mantissa % 2 == 1;
        (mantissa + up as u64) as f64 * 2f64.powi(e - 52)
    }
}

impl std::ops::Add for Frac {
    type Output = Frac;
    fn add(self, o: Frac) -> Frac {
        // Over the least common denominator, which fits.
        let den = Frac::new(self.den, o.den).num * o.den;
        Frac::new(self.num * (den / self.den) + o.num * (den / o.den), den)
    }
}

impl std::ops::Mul for Frac {
    type Output = Frac;
    fn mul(self, o: Frac) -> Frac {
        let (a, b) = (Frac::new(self.num, o.den), Frac::new(o.num, self.den));
        Frac::new(a.num * b.num, a.den * b.den)
    }
}

impl std::ops::Sub for Frac {
    type Output = Frac;
    fn sub(self, o: Frac) -> Frac {
        let den = Frac::new(self.den, o.den).num * o.den;
        Frac::new(self.num * (den / self.den) - o.num * (den / o.den), den)
    }
}

impl std::ops::Div for Frac {
    type Output = Frac;
    fn div(self, o: Frac) -> Frac {
        let (a, b) = (Frac::new(self.num, o.num), Frac::new(o.den, self.den));
        Frac::new(a.num * b.num, a.den * b.den)
    }
}

/// What a brute force counts in: `Frac`, or `f64` where the fractions
/// outgrow 128 bits.
pub trait Number:
    Copy
    + std::ops::Add<Output = Self>
    + std::ops::Sub<Output = Self>
    + std::ops::Mul<Output = Self>
    + std::ops::Div<Output = Self>
{
    fn over(num: u128, den: u128) -> Self;
    /// `x`, at least 0, a multiple of 2^-20 for `Frac`.
    fn of(x: f64) -> Self;
    fn nearest(self) -> f64;
}

impl Number for Frac {
    fn over(num: u128, den: u128) -> Frac {
        Frac::new(num, den)
    }
    fn of(x: f64) -> Frac {
        let parts = x * (1 << 20) as f64;
        assert_eq!(parts.fract(), 0.0);
        Frac::new(parts as u128, 1 << 20)
    }
    fn nearest(self) -> f64 {
        Frac::nearest(self)
    }
}

impl Number for f64 {
    fn over(num: u128, den: u128) -> f64 {
        num as f64 / den as f64
    }
    fn of(x: f64) -> f64 {
        x
    }
    fn nearest(self) -> f64 {
        self
    }
}

impl std::ops::AddAssign for Frac {
    fn add_assign(&mut self, o: Frac) {
        *self = *self + o;
    }
}

/// The trapezoid of a step of length `dist` from `from` to `to`.
fn trapezoid(from: Frac, to: Frac, dist: Frac) -> Frac {
    Frac::new(1, 2) * (from + to) * dist
}

/// A step from `a` to `b` of panel `p`, in Mb: bp capped at the gap scale.
fn step_in_mb(p: &Panel, gaps: &Gaps, a: usize, b: usize) -> Frac {
    let gap = p.pos[a].abs_diff(p.pos[b]) as u128;
    Frac::new(gap.min(gaps.scale_bp() as u128), 1_000_000)
}

/// The same in the panel's distance (`--map`): without a map in Mb; with one
/// its cM, times scale / gap over a gap longer than the gap scale, the gap in
/// bp (selscan 3.2.0 stats/ihs.cpp:275-282 and :645-652, xpihh.cpp:222-227
/// and :527-531, ihh12.cpp:210-213), to the nearest 2^-52. Nothing else reads
/// the map: --max-gap and --max-extend are in bp (ihs.cpp:662 and :754).
fn step_on_map(p: &Panel, gaps: &Gaps, a: usize, b: usize) -> Frac {
    let Some(map) = &p.genetic else {
        return step_in_mb(p, gaps, a, b);
    };
    let cm = Frac::of(map[a.max(b)]) - Frac::of(map[a.min(b)]);
    let gap = p.pos[a].abs_diff(p.pos[b]) as u128;
    let scale = gaps.scale_bp() as u128;
    if gap <= scale {
        return cm;
    }
    let (num, den) = (cm.num * scale, cm.den * gap);
    Frac::new(((num << 53) + den) / (2 * den), 1 << 52)
}

/// The same in sites: 1, or scale / gap over a longer gap, to the nearest
/// 2^-52, which is how nSL's step is defined (`integrate::sums`).
fn step_in_sites(p: &Panel, gaps: &Gaps, a: usize, b: usize) -> Frac {
    let gap = p.pos[a].abs_diff(p.pos[b]) as u128;
    let scale = gaps.scale_bp() as u128;
    if gap <= scale {
        return Frac::ONE;
    }
    Frac::new(((scale << 53) + gap) / (2 * gap), 1 << 52)
}

/// selscan's homozygosity term of a group of `g` (`twice_num_pair_or_square`):
/// g(g - 1), or g² with --alt. A class's EHH is the sum over its groups over
/// the term of its size.
fn hom_term(g: usize, alt: bool) -> f64 {
    whole_term(g, alt) as f64
}

fn whole_term(g: usize, alt: bool) -> u128 {
    let g = g as u128;
    if alt { g * g } else { g * g.saturating_sub(1) }
}

/// The EHH of a class of `n` whose groups' terms sum to `sum`: 0 where the
/// class has none (binomial n < 2).
fn exact_ehh(sum: u128, n: usize, alt: bool) -> Frac {
    match whole_term(n, alt) {
        0 => Frac::ZERO,
        den => Frac::new(sum, den),
    }
}

/// One haplotype's alleles from a core on, the core's first.
type Key = Vec<u8>;

/// The groups of equal `keys`: each one's key and size.
fn groups(keys: &[Key]) -> HashMap<&[u8], usize> {
    let mut groups: HashMap<&[u8], usize> = HashMap::new();
    for key in keys {
        *groups.entry(key.as_slice()).or_default() += 1;
    }
    groups
}

/// EHH0 and EHH1 of a core with `copies` of its alleles.
fn ehh_by_allele(keys: &[Key], copies: [usize; 2], alt: bool) -> [Frac; 2] {
    let mut sums = [0; 2];
    for (key, n) in groups(keys) {
        sums[key[0] as usize] += whole_term(n, alt);
    }
    [0, 1].map(|k| exact_ehh(sums[k], copies[k], alt))
}

/// Both sides of every core by `one_side(core, path)`, which gives the
/// integrals of allele 1 and allele 0 and whether the core is truncated.
fn both_sides(n: usize, one_side: impl Fn(usize, Vec<usize>) -> (Frac, Frac, bool)) -> Vec<Locus> {
    (0..n)
        .map(|c| {
            let (r1, r0, rt) = one_side(c, (c + 1..n).collect());
            let (l1, l0, lt) = one_side(c, (0..c).rev().collect());
            Locus {
                ihh1_left: l1.nearest(),
                ihh1_right: r1.nearest(),
                ihh0_left: l0.nearest(),
                ihh0_right: r0.nearest(),
                truncated: rt || lt,
            }
        })
        .collect()
}

/// iHS by definition, in fractions: group haplotypes by their alleles over
/// the core and every site out to `k`, then integrate with selscan's stopping
/// rules (v3.2.0: a gap over --max-gap before the stop drops the locus).
/// Quadratic, and independent of the PBWT. An EHH is compared with the
/// cutoff as the nearest `f64`, which its quotient is.
pub fn brute_ihs(p: &Panel, prm: &Params) -> Vec<Locus> {
    let Params {
        cutoff, gaps, alt, ..
    } = *prm;
    both_sides(p.nsites(), |core, path| {
        let n1 = p.n1[core] as usize;
        let mut ihh = [Frac::ZERO; 2];
        let mut before = [Frac::ONE; 2];
        let mut prev = core;
        let mut keys: Vec<Key> = (0..p.m).map(|h| vec![p.allele(core, h)]).collect();
        for site in path {
            if gaps.crosses(p.pos[prev], p.pos[site]) {
                return (ihh[1], ihh[0], true);
            }
            for (h, key) in keys.iter_mut().enumerate() {
                key.push(p.allele(site, h));
            }
            let ehh = ehh_by_allele(&keys, [p.m - n1, n1], alt);
            for k in 0..2 {
                if before[k].nearest() > cutoff {
                    ihh[k] += trapezoid(before[k], ehh[k], step_on_map(p, &gaps, prev, site));
                    before[k] = ehh[k];
                }
            }
            prev = site;
            // Every haplotype distinct (selscan :750).
            if ehh.iter().all(|e| e.nearest() <= cutoff)
                || groups(&keys).len() == p.m
                || p.pos[site].abs_diff(p.pos[core]) >= prm.max_extend_bp
            {
                return (ihh[1], ihh[0], false);
            }
        }
        (ihh[1], ihh[0], !gaps.trunc_ok())
    })
}

/// nSL by definition, in fractions, as selscan's phased loop (v3.2.0,
/// stats/ihs.cpp:470-768): group haplotypes by their alleles from the core
/// out, step one site (scaled over gaps), with no EHH cutoff, and stop once
/// every haplotype is unique or `max_extend_sites` out; a gap over --max-gap
/// before that drops the locus. A core that runs out of sites first
/// is truncated. Quadratic, and independent of the PBWT.
pub fn brute_nsl(p: &Panel, prm: &NslParams) -> Vec<Locus> {
    let NslParams {
        max_extend_sites,
        gaps,
        alt,
    } = *prm;
    both_sides(p.nsites(), |core, path| {
        let n1 = p.n1[core] as usize;
        let mut sl = [Frac::ZERO; 2];
        let mut before = [Frac::ONE; 2];
        let mut prev = core;
        let mut keys: Vec<Key> = (0..p.m).map(|h| vec![p.allele(core, h)]).collect();
        for (k, site) in path.into_iter().enumerate() {
            if gaps.crosses(p.pos[prev], p.pos[site]) {
                return (sl[1], sl[0], true);
            }
            for (h, key) in keys.iter_mut().enumerate() {
                key.push(p.allele(site, h));
            }
            let ehh = ehh_by_allele(&keys, [p.m - n1, n1], alt);
            for k in 0..2 {
                sl[k] += trapezoid(before[k], ehh[k], step_in_sites(p, &gaps, prev, site));
            }
            (before, prev) = (ehh, site);
            let all_unique = groups(&keys).len() == p.m;
            if all_unique || max_extend_sites.is_some_and(|x| k + 1 >= x) {
                return (sl[1], sl[0], false);
            }
        }
        (sl[1], sl[0], !gaps.trunc_ok())
    })
}

/// XP-EHH by definition, in fractions, as selscan's phased loop
/// (stats/xpihh.cpp:354-590): each population's EHH over all its haplotypes,
/// the pooled EHH for the stop, steps scaled over gaps, --max-gap
/// and max-extend. A core that reaches a sequence end or crosses a gap over
/// the limit is truncated. Quadratic, and independent of the PBWT.
pub fn brute_xpehh(p: &Panel, prm: &XpParams) -> Vec<Locus> {
    // Unphased (selscan 3.2.0 xpihh.cpp:74-349): the samples are
    // individuals, haplotypes 2i and 2i+1, and their symbol the genotype.
    let ploidy = if prm.unphased { 2 } else { 1 };
    let split = p.split.expect("two populations") / ploidy;
    let m = p.m / ploidy;
    let symbol =
        |site: usize, i: usize| -> u8 { (0..ploidy).map(|j| p.allele(site, ploidy * i + j)).sum() };
    let alt = prm.alt;
    // The terms summed over the groups of each population and of both, and
    // whether some pair of each population agrees.
    let sums = |keys: &[Key]| {
        let mut sizes: HashMap<&[u8], [usize; 2]> = HashMap::new();
        for (h, key) in keys.iter().enumerate() {
            sizes.entry(key.as_slice()).or_default()[(h >= split) as usize] += 1;
        }
        let (mut sums, mut open) = ([0; 3], [false; 2]);
        for [x, y] in sizes.into_values() {
            for (sum, n) in sums.iter_mut().zip([x, y, x + y]) {
                *sum += whole_term(n, alt);
            }
            open = [open[0] | (x >= 2), open[1] | (y >= 2)];
        }
        (sums, open)
    };
    both_sides(p.nsites(), |core, path| {
        let mut keys: Vec<Key> = (0..m).map(|h| vec![symbol(core, h)]).collect();
        // The denominators: all pairs of each population, or with --wagh
        // (Wagh et al. 2012) the pairs within its core alleles where it has
        // any; the pooled one all pairs either way.
        let (at_core, _) = sums(&keys);
        let mut over = [split, m - split, m].map(|n| whole_term(n, alt));
        for (over, &at_core) in over.iter_mut().zip(&at_core[..2]) {
            if prm.wagh && at_core > 0 {
                *over = at_core;
            }
        }
        let ehh = |keys: &[Key]| {
            let (sums, open) = sums(keys);
            ([0, 1, 2].map(|k| Frac::new(sums[k], over[k])), open)
        };
        let (mut before, mut open) = ehh(&keys);
        let mut ihh = [Frac::ZERO; 2];
        // No variation: every sample of both populations has one symbol
        // (:711-732); the locus is not written.
        if keys.iter().all(|k| *k == keys[0]) {
            return (Frac::ZERO, Frac::ZERO, false);
        }
        let mut prev = core;
        let mut path = path.into_iter().enumerate();
        loop {
            if before[2].nearest() <= prm.cutoff {
                return (ihh[0], ihh[1], false);
            }
            let Some((i, site)) = path.next() else {
                return (ihh[0], ihh[1], !prm.gaps.trunc_ok());
            };
            if prm.gaps.crosses(p.pos[prev], p.pos[site]) {
                return (ihh[0], ihh[1], true);
            }
            // XP-nSL: one site, scaled over gaps; XP-EHH: the panel's
            // distance.
            let dist = if prm.sites() {
                step_in_sites(p, &prm.gaps, prev, site)
            } else {
                step_on_map(p, &prm.gaps, prev, site)
            };
            for (h, key) in keys.iter_mut().enumerate() {
                key.push(symbol(site, h));
            }
            let (now, now_open) = ehh(&keys);
            // A population whose samples are all distinct is no longer
            // integrated (xpihh.cpp:329-336).
            for k in 0..2 {
                if open[k] {
                    ihh[k] += trapezoid(before[k], now[k], dist);
                }
            }
            (before, open, prev) = (now, now_open, site);
            let reached = match prm.extend {
                Reach::Bp(bp) => p.pos[site].abs_diff(p.pos[core]) >= bp,
                Reach::Sites(k) => i + 1 >= k,
                _ => false,
            };
            if reached {
                return (ihh[0], ihh[1], false);
            }
        }
    })
}

/// Rsb's INES by rehh 3.2.3's code (`integrate::rsb`), counted in `N`: for
/// each population and side, the groups of its haplotypes identical from the
/// core on, nEHHS, and integrate.c's interpolated area above the cutoff,
/// step by step; plus houki's reach. INES of the first population in
/// `ihh1_*`, of the second in `ihh0_*`. A locus whose curve crosses a gap
/// over --max-gap or reaches a sequence end above the cutoff is truncated.
/// Quadratic, and independent of the PBWT. nEHHS is compared with the cutoff
/// as calc_ehhs.c computes it.
pub fn brute_rsb<N: Number>(p: &Panel, prm: &RsbParams) -> Vec<Locus> {
    // Unphased: the samples are individuals, haplotypes 2i and 2i+1, and
    // their symbol the genotype (`integrate::rsb`).
    let ploidy = if prm.unphased { 2 } else { 1 };
    let split = p.split.expect("two populations") / ploidy;
    let m = p.m / ploidy;
    let symbol =
        |site: usize, i: usize| -> u8 { (0..ploidy).map(|j| p.allele(site, ploidy * i + j)).sum() };
    let (floor, zero) = (N::of(prm.cutoff), N::over(0, 1));
    let half = N::over(1, 2);
    // Twice the pairs that agree: the sum of g(g - 1).
    let agree = |keys: &[Key]| groups(keys).values().map(|&g| whole_term(g, false)).sum();
    // homozygosity.c:14-28, phased: sum g(g - 1) / (n (n - 1.0)).
    let homozygosity = |sum: u128, n: usize| -> f64 { sum as f64 / (n as f64 * (n as f64 - 1.0)) };
    // One side of one population's core: (area, cut).
    let one_side = |core: usize, haps: std::ops::Range<usize>, path: &[usize]| -> (N, bool) {
        let mut keys: Vec<Key> = haps.clone().map(|h| vec![symbol(core, h)]).collect();
        // None where no allele of the core occurs twice (calc_ehhs.c:113-116):
        // INES 0.
        let focal: u128 = agree(&keys);
        if focal == 0 {
            return (zero, false);
        }
        let (mut y0, mut area, mut prev) = (N::over(1, 1), zero, core);
        for (k, &site) in path.iter().enumerate() {
            // integrate.c:18-24: a gap over --max-gap in the support.
            if prm.gaps.crosses(p.pos[prev], p.pos[site]) {
                return (area, true);
            }
            // :25-27: the step capped at the gap scale (Mb, or along a map
            // scaled as selscan's: rehh has one kind of position).
            let dx = step_on_map(p, &prm.gaps, prev, site);
            let dx = N::over(dx.num, dx.den);
            for (key, h) in keys.iter_mut().zip(haps.clone()) {
                key.push(symbol(site, h));
            }
            // calc_ehhs.c:30 and :61-62, then the stop at :71-78.
            let sum = agree(&keys);
            let n = haps.len();
            if homozygosity(sum, n) / homozygosity(focal, n) <= prm.cutoff {
                // integrate.c:32: down to 0 from y0, the area above the floor.
                area = area + half * dx * (y0 - floor) * (y0 - floor) / y0;
                return (area, false);
            }
            let y = N::over(sum, focal);
            area = area + dx * (half * (y0 + y) - floor);
            (y0, prev) = (y, site);
            let reached = match prm.extend {
                Reach::Bp(bp) => p.pos[site].abs_diff(p.pos[core]) >= bp,
                Reach::Sites(s) => k + 1 >= s,
                _ => false,
            };
            if reached {
                return (area, false);
            }
        }
        // integrate.c:8-10: above the cutoff at the sequence end.
        (area, !prm.gaps.trunc_ok())
    };
    (0..p.nsites())
        .map(|c| {
            // Unphased, a core where every individual has one genotype is
            // not scored (xpihh.cpp:716-724).
            if prm.unphased && (0..m).all(|i| symbol(c, i) == symbol(c, 0)) {
                return Locus::default();
            }
            let right: Vec<usize> = (c + 1..p.nsites()).collect();
            let left: Vec<usize> = (0..c).rev().collect();
            let (r1, rt1) = one_side(c, 0..split, &right);
            let (l1, lt1) = one_side(c, 0..split, &left);
            let (r0, rt0) = one_side(c, split..m, &right);
            let (l0, lt0) = one_side(c, split..m, &left);
            Locus {
                ihh1_left: l1.nearest(),
                ihh1_right: r1.nearest(),
                ihh0_left: l0.nearest(),
                ihh0_right: r0.nearest(),
                truncated: rt1 || lt1 || rt0 || lt0,
            }
        })
        .collect()
}

/// iHH12 by its definition, in selscan 3.2.0's order (`integrate::ihh12`):
/// at each step the families of all haplotypes from the core on, EHH and EHH12 from
/// their sizes, trapezoids over the panel's distance; iHH12 in
/// `ihh1_*`.
pub fn brute_ihh12(p: &Panel, prm: &Ihh12Params) -> Vec<Locus> {
    let m = p.m;
    let alt = prm.alt;
    let one_side = |core: usize, path: Vec<usize>| -> (f64, bool) {
        let ehh = |keys: &[Vec<u8>]| {
            let mut groups: HashMap<&[u8], usize> = HashMap::new();
            for key in keys {
                *groups.entry(key.as_slice()).or_default() += 1;
            }
            let mut sizes: Vec<usize> = groups.into_values().collect();
            sizes.sort_unstable_by(|a, b| b.cmp(a));
            sizes.resize(sizes.len().max(2), 0);
            let sum: f64 = sizes.iter().map(|&n| hom_term(n, alt)).sum();
            let joined = sum + 2.0 * (sizes[0] * sizes[1]) as f64;
            (sum / hom_term(m, alt), joined / hom_term(m, alt))
        };
        let mut keys: Vec<Vec<u8>> = (0..m).map(|h| vec![p.allele(core, h)]).collect();
        let mut e12 = ehh(&keys).1;
        assert!((e12 - 1.0).abs() < 1e-12, "EHH12 is 1 at the core");
        let mut ihh12 = 0.0;
        let mut prev = core;
        let mut path = path.into_iter();
        loop {
            if e12 <= prm.cutoff {
                return (ihh12, false);
            }
            let Some(site) = path.next() else {
                return (ihh12, !prm.gaps.trunc_ok());
            };
            if prm.gaps.crosses(p.pos[prev], p.pos[site]) {
                return (ihh12, true);
            }
            let dist = step_on_map(p, &prm.gaps, prev, site).nearest();
            for (h, key) in keys.iter_mut().enumerate() {
                key.push(p.allele(site, h));
            }
            let (_, ne12) = ehh(&keys);
            ihh12 += 0.5 * (e12 + ne12) * dist;
            e12 = ne12;
            prev = site;
            // Every haplotype distinct (selscan's totgc == nhaps; binomial
            // EHH 0, --alt 1/n), or max-extend: stop, written.
            let distinct = keys.iter().collect::<std::collections::HashSet<_>>().len() == m;
            if distinct || p.pos[site].abs_diff(p.pos[core]) >= prm.max_extend_bp {
                return (ihh12, false);
            }
        }
    };
    (0..p.nsites())
        .map(|c| {
            let (r, rt) = one_side(c, (c + 1..p.nsites()).collect());
            let (l, lt) = one_side(c, (0..c).rev().collect());
            Locus {
                ihh1_left: l,
                ihh1_right: r,
                ihh0_left: 0.0,
                ihh0_right: 0.0,
                truncated: rt || lt,
            }
        })
        .collect()
}

/// Unphased iHS / nSL as selscan 3.2.0's loop reads (stats/ihs.cpp:73-428),
/// step by step and in fractions, groups by hashing each individual's
/// genotypes from the core on.
/// The locus as `scan` gives it: iHH2, ciHH2 in `ihh1_*`, iHH0, ciHH0 in
/// `ihh0_*`, each the sum of both sides (in `_left`; `_right` the
/// complement).
pub fn brute_unphased(p: &Panel, prm: &UnphasedParams) -> Vec<Locus> {
    let n = p.m / 2;
    // The sides' iHH0, ciHH0, iHH2, ciHH2, or None when not written.
    let one_side = |core: usize, path: Vec<usize>| -> Option<[f64; 4]> {
        let nc = genotype_counts(p, core).map(|x| x as usize);
        if nc.contains(&n) || nc[1] as f64 / n as f64 > 1.0 - prm.maf {
            return None;
        }
        // Classes 0 and 2 and their complements, as indices 0 to 3, and
        // selscan's twice_num_pair_or_square of each: 0 for one that has no
        // EHH.
        let of = |i: usize, genotype: u8| match i {
            0 | 2 => genotype as usize == i,
            _ => genotype as usize != i - 1,
        };
        let size = [nc[0], n - nc[0], nc[2], n - nc[2]];
        let norm = size.map(|n| whole_term(n, prm.alt));
        let mut prev = [Frac::ONE; 4];
        let mut ihh = [Frac::ZERO; 4];
        let mut keys: Vec<Key> = (0..n).map(|i| vec![genotype(p, core, i)]).collect();
        let mut last = core;
        for (k, site) in path.into_iter().enumerate() {
            let gaps = &prm.gaps;
            if gaps.crosses(p.pos[last], p.pos[site]) {
                return None;
            }
            let d = if prm.nsl {
                step_in_sites(p, gaps, last, site)
            } else {
                step_on_map(p, gaps, last, site)
            };
            last = site;
            // A site where every individual has one genotype splits no group
            // and is otherwise an ordinary step (selscan 3.2.0, B42).
            for (i, key) in keys.iter_mut().enumerate() {
                key.push(genotype(p, site, i));
            }
            let groups = groups(&keys);
            for i in 0..4 {
                // A class's own curve is frozen at the cutoff; one without an
                // EHH goes from 1 to 0 at its first step.
                let own = i % 2 == 0;
                if !own || prm.nsl || prev[i].nearest() > prm.cutoff {
                    let mine = groups.iter().filter(|(key, _)| of(i, key[0]));
                    let sum = mine.map(|(_, &g)| whole_term(g, prm.alt)).sum();
                    let now = if norm[i] > 0 {
                        Frac::new(sum, norm[i])
                    } else {
                        Frac::ZERO
                    };
                    ihh[i] += trapezoid(prev[i], now, d);
                    prev[i] = now;
                }
            }
            let reached = match prm.extend {
                Reach::Bp(bp) => p.pos[site].abs_diff(p.pos[core]) >= bp,
                Reach::Sites(sites) => k + 1 >= sites,
                _ => false,
            };
            // The last is tested at the top of selscan's loop: before the
            // sequence end and the next gap.
            let decayed = |i: usize| !prm.nsl && prev[i].nearest() <= prm.cutoff;
            if groups.len() == n || reached || decayed(0) && decayed(2) {
                return Some(ihh.map(Frac::nearest));
            }
        }
        prm.gaps.trunc_ok().then(|| ihh.map(Frac::nearest))
    };
    (0..p.nsites())
        .map(|c| {
            let r = one_side(c, (c + 1..p.nsites()).collect());
            let l = one_side(c, (0..c).rev().collect());
            match (r, l) {
                (Some(r), Some(l)) => Locus {
                    ihh1_left: r[2] + l[2],
                    ihh1_right: r[3] + l[3],
                    ihh0_left: r[0] + l[0],
                    ihh0_right: r[1] + l[1],
                    truncated: false,
                },
                _ => Locus {
                    truncated: true,
                    ..Locus::default()
                },
            }
        })
        .collect()
}

/// `--density-norm`'s score for each locus of one chromosome, by its
/// definition: score x sqrt(density), the density the loci within `half`
/// bp of the locus (itself included) per bp of the part of
/// [pos - half, pos + half] between the first and the last locus (at least
/// 1 bp).
pub fn brute_density_scores(pos: &[u64], score: &[f64], half: u64) -> Vec<f64> {
    let (first, last) = (pos[0] as i64, pos[pos.len() - 1] as i64);
    let half = half as i64;
    pos.iter()
        .zip(score)
        .map(|(&p, &x)| {
            let p = p as i64;
            let count = pos
                .iter()
                .filter(|&&q| (q as i64 - p).abs() <= half)
                .count();
            let span = (p + half).min(last) - (p - half).max(first);
            x * (count as f64 / span.max(1) as f64).sqrt()
        })
        .collect()
}

/// Which index `bgzf_indexed` builds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IndexKind {
    Tbi,
    Csi,
}

/// VCF `text` as BGZF in blocks of `block` bytes of text (so that small
/// tests have many blocks) with the end-of-file block, the virtual offset of
/// each data row, and an index of it, decompressed, as htslib builds one:
/// bins of the UCSC scheme with one chunk per row, the metadata pseudo-bin,
/// and tabix's linear index (windows without a row take the next window's
/// offset) or CSI's per-bin `loffset` (the linear entry at the bin's start,
/// 0 beyond the last row). `block` must be at most 64 KiB.
pub fn bgzf_indexed(text: &[u8], block: usize, kind: IndexKind) -> (Vec<u8>, Vec<u64>, Vec<u8>) {
    const SHIFT: u32 = 14;
    const DEPTH: u32 = 5;
    let mut z = Vec::new();
    let mut coffset = Vec::new();
    for chunk in text.chunks(block) {
        coffset.push(z.len() as u64);
        z.extend(crate::output::bgzf(chunk));
    }
    coffset.push(z.len() as u64); // the end-of-file block
    z.extend_from_slice(&crate::output::BGZF_EOF);
    let voff = |t: usize| (coffset[t / block] << 16) | (t % block) as u64;

    // (name, [(pos, offset, end offset)]) per chromosome, in file order.
    type Rows = Vec<(u64, u64, u64)>;
    let mut refs: Vec<(String, Rows)> = Vec::new();
    let mut offsets = Vec::new();
    let mut t = 0;
    for line in text.split_inclusive(|&b| b == b'\n') {
        if !line.starts_with(b"#") {
            let mut f = line.split(|&b| b == b'\t');
            let chrom = String::from_utf8(f.next().unwrap().to_vec()).unwrap();
            let pos: u64 = std::str::from_utf8(f.next().unwrap())
                .unwrap()
                .parse()
                .unwrap();
            if refs.last().is_none_or(|r| r.0 != chrom) {
                refs.push((chrom, Vec::new()));
            }
            let rec = (pos, voff(t), voff(t + line.len()));
            refs.last_mut().unwrap().1.push(rec);
            offsets.push(rec.1);
        }
        t += line.len();
    }

    let first_of = |level: u32| ((1u64 << (3 * level)) - 1) / 7;
    // The smallest bin that holds [beg, end), 0-based.
    let reg2bin = |beg: u64, end: u64| {
        let end = end - 1;
        (0..=DEPTH)
            .rev()
            .find(|l| beg >> (SHIFT + 3 * (DEPTH - l)) == end >> (SHIFT + 3 * (DEPTH - l)))
            .map(|l| first_of(l) + (beg >> (SHIFT + 3 * (DEPTH - l))))
            .unwrap() as u32
    };
    let meta_bin = (first_of(DEPTH + 1) + 1) as u32;
    let mut names = Vec::new();
    for (name, _) in &refs {
        names.extend(name.bytes());
        names.push(0);
    }
    let mut head = Vec::new(); // format .. names: tabix's header, CSI's aux
    for v in [2i32, 1, 2, 0, b'#' as i32, 0, names.len() as i32] {
        head.extend(v.to_le_bytes());
    }
    head.extend(&names);

    let mut out = Vec::new();
    match kind {
        IndexKind::Tbi => {
            out.extend(b"TBI\x01");
            out.extend((refs.len() as i32).to_le_bytes());
            out.extend(&head);
        }
        IndexKind::Csi => {
            out.extend(b"CSI\x01");
            out.extend((SHIFT as i32).to_le_bytes());
            out.extend((DEPTH as i32).to_le_bytes());
            out.extend((head.len() as i32).to_le_bytes());
            out.extend(&head);
            out.extend((refs.len() as i32).to_le_bytes());
        }
    }
    for (_, recs) in &refs {
        let mut bins: std::collections::BTreeMap<u32, Vec<(u64, u64)>> = Default::default();
        let windows = ((recs.last().unwrap().0 - 1) >> SHIFT) as usize + 1;
        let mut linear = vec![u64::MAX; windows];
        for &(pos, beg, end) in recs {
            bins.entry(reg2bin(pos - 1, pos))
                .or_default()
                .push((beg, end));
            let w = ((pos - 1) >> SHIFT) as usize;
            linear[w] = linear[w].min(beg);
        }
        for w in (0..windows - 1).rev() {
            if linear[w] == u64::MAX {
                linear[w] = linear[w + 1];
            }
        }
        // The pseudo-bin: (first offset, last offset), (rows, 0). A reader
        // that took its second "chunk" for one would start at offset ~0.
        bins.insert(
            meta_bin,
            vec![(recs[0].1, recs.last().unwrap().2), (recs.len() as u64, 0)],
        );
        out.extend((bins.len() as i32).to_le_bytes());
        for (bin, chunks) in &bins {
            out.extend(bin.to_le_bytes());
            if kind == IndexKind::Csi {
                // The level of the bin, and its first window.
                let level = (0..=DEPTH).rev().find(|&l| first_of(l) <= *bin as u64);
                let loffset = match level {
                    Some(l) if *bin != meta_bin => {
                        let w = (*bin as u64 - first_of(l)) << (3 * (DEPTH - l));
                        linear.get(w as usize).copied().unwrap_or(0)
                    }
                    _ => 0,
                };
                out.extend(loffset.to_le_bytes());
            }
            out.extend((chunks.len() as i32).to_le_bytes());
            for (beg, end) in chunks {
                out.extend(beg.to_le_bytes());
                out.extend(end.to_le_bytes());
            }
        }
        if kind == IndexKind::Tbi {
            out.extend((linear.len() as i32).to_le_bytes());
            for v in &linear {
                out.extend(v.to_le_bytes());
            }
        }
    }
    (z, offsets, out)
}
