//! Shared test support: deterministic random data, panels built through the
//! VCF parser, and brute-force definitions to check each layer against.
//! Compiled for tests only. A new statistic adds its brute-force definition
//! here, next to `brute_ihs`, and tests its integrator against it.

use crate::integrate::ihh12::Ihh12Params;
use crate::integrate::ihs::Params;
use crate::integrate::nsl::NslParams;
use crate::integrate::rsb::RsbParams;
use crate::integrate::xpehh::XpParams;
use crate::integrate::{Gaps, Reach};
use crate::panel::Panel;
use crate::pbwt::{Alphabet, PrefixOut};
use crate::scan::Locus;
use std::collections::HashMap;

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

/// Every field of two loci, compared exactly.
pub fn identical(a: &Locus, b: &Locus) -> bool {
    a.ihh1_left == b.ihh1_left
        && a.ihh1_right == b.ihh1_right
        && a.ihh0_left == b.ihh0_left
        && a.ihh0_right == b.ihh0_right
        && a.truncated == b.truncated
}

/// iHS by definition: group haplotypes by their alleles over the core and
/// every site out to `k`, then integrate with selscan's stopping rules
/// (v3.2.0: a gap over --max-gap before the stop drops the locus).
/// Quadratic, and independent of the PBWT.
/// selscan's homozygosity term of a group of `g` (`twice_num_pair_or_square`):
/// g(g - 1), or g² with --alt. A class's EHH is the sum over its groups over
/// the term of its size.
fn hom_term(g: usize, alt: bool) -> f64 {
    let g = g as f64;
    if alt { g * g } else { g * (g - 1.0).max(0.0) }
}

/// The EHH of a class of `n` whose groups' terms sum to `sum`: 0 where the
/// class has none (binomial n < 2).
fn hom_ehh(sum: f64, n: usize, alt: bool) -> f64 {
    let den = hom_term(n, alt);
    if den > 0.0 { sum / den } else { 0.0 }
}

pub fn brute_ihs(p: &Panel, prm: &Params) -> Vec<Locus> {
    let Params {
        cutoff,
        max_extend_bp,
        gaps,
        alt,
    } = *prm;
    let (gap_scale_mb, max_gap_bp) = (gaps.scale_bp() / 1e6, gaps.max_gap());
    let n = p.nsites();
    let m = p.m;
    let one_side = |core: usize, path: Vec<usize>| -> (f64, f64, bool) {
        let n1 = p.n1[core] as usize;
        let n0 = m - n1;
        let (mut ihh1, mut ihh0) = (0.0, 0.0);
        let (mut e1p, mut e0p) = (1.0, 1.0);
        let mut pos_prev = p.coord[core];
        let mut bp_prev = p.pos[core];
        let mut keys: Vec<Vec<u8>> = (0..m).map(|h| vec![p.allele(core, h)]).collect();
        for site in path {
            if max_gap_bp.is_some_and(|g| p.pos[site].abs_diff(bp_prev) > g) {
                return (ihh1, ihh0, true);
            }
            bp_prev = p.pos[site];
            let mut groups: HashMap<&[u8], usize> = HashMap::new();
            for (h, key) in keys.iter_mut().enumerate() {
                key.push(p.allele(site, h));
            }
            for key in &keys {
                *groups.entry(key.as_slice()).or_default() += 1;
            }
            let (mut s1, mut s0) = (0.0, 0.0);
            for (key, &cnt) in &groups {
                if key[0] == 1 {
                    s1 += hom_term(cnt, alt)
                } else {
                    s0 += hom_term(cnt, alt)
                }
            }
            let (e1, e0) = (hom_ehh(s1, n1, alt), hom_ehh(s0, n0, alt));
            let dist = (p.coord[site] - pos_prev).abs().min(gap_scale_mb);
            if e1p > cutoff {
                ihh1 += 0.5 * (e1p + e1) * dist;
                e1p = e1;
            }
            if e0p > cutoff {
                ihh0 += 0.5 * (e0p + e0) * dist;
                e0p = e0;
            }
            pos_prev = p.coord[site];
            // Every haplotype distinct (selscan :750).
            if (e1 <= cutoff && e0 <= cutoff)
                || groups.len() == m
                || p.pos[site].abs_diff(p.pos[core]) >= max_extend_bp
            {
                return (ihh1, ihh0, false);
            }
        }
        (ihh1, ihh0, !gaps.trunc_ok())
    };
    (0..n)
        .map(|c| {
            let (r1, r0, rt) = one_side(c, (c + 1..n).collect());
            let (l1, l0, lt) = one_side(c, (0..c).rev().collect());
            Locus {
                ihh1_left: l1,
                ihh1_right: r1,
                ihh0_left: l0,
                ihh0_right: r0,
                truncated: rt || lt,
            }
        })
        .collect()
}

/// nSL by definition, as selscan's phased loop (v3.2.0, stats/ihs.cpp:470-768):
/// group haplotypes by their alleles from the core out, step one site (scaled
/// over gaps), with no EHH cutoff, and stop once every haplotype
/// is unique or `max_extend_sites` out; a gap over --max-gap before that
/// drops the locus. A core that runs out of sites first
/// is truncated. Quadratic, and independent of the PBWT.
pub fn brute_nsl(p: &Panel, prm: &NslParams) -> Vec<Locus> {
    let NslParams {
        max_extend_sites,
        gaps,
        alt,
    } = *prm;
    let (gap_scale_bp, max_gap_bp) = (gaps.scale_bp(), gaps.max_gap());
    let n = p.nsites();
    let m = p.m;
    let one_side = |core: usize, path: Vec<usize>| -> (f64, f64, bool) {
        let n1 = p.n1[core] as usize;
        let n0 = m - n1;
        let (mut sl1, mut sl0) = (0.0, 0.0);
        let (mut e1p, mut e0p) = (1.0, 1.0);
        let mut prev = core;
        let mut keys: Vec<Vec<u8>> = (0..m).map(|h| vec![p.allele(core, h)]).collect();
        for (k, site) in path.into_iter().enumerate() {
            if max_gap_bp.is_some_and(|g| p.pos[site].abs_diff(p.pos[prev]) > g) {
                return (sl1, sl0, true);
            }
            let mut groups: HashMap<&[u8], usize> = HashMap::new();
            for (h, key) in keys.iter_mut().enumerate() {
                key.push(p.allele(site, h));
            }
            for key in &keys {
                *groups.entry(key.as_slice()).or_default() += 1;
            }
            let (mut s1, mut s0) = (0.0, 0.0);
            for (key, &cnt) in &groups {
                if key[0] == 1 {
                    s1 += hom_term(cnt, alt)
                } else {
                    s0 += hom_term(cnt, alt)
                }
            }
            let (e1, e0) = (hom_ehh(s1, n1, alt), hom_ehh(s0, n0, alt));
            let gap = p.pos[site].abs_diff(p.pos[prev]) as f64;
            let dist = (gap_scale_bp / gap).min(1.0);
            sl1 += 0.5 * (e1p + e1) * dist;
            sl0 += 0.5 * (e0p + e0) * dist;
            (e1p, e0p) = (e1, e0);
            prev = site;
            let all_unique = groups.len() == m;
            if all_unique || max_extend_sites.is_some_and(|x| k + 1 >= x) {
                return (sl1, sl0, false);
            }
        }
        (sl1, sl0, !gaps.trunc_ok())
    };
    (0..n)
        .map(|c| {
            let (r1, r0, rt) = one_side(c, (c + 1..n).collect());
            let (l1, l0, lt) = one_side(c, (0..c).rev().collect());
            Locus {
                ihh1_left: l1,
                ihh1_right: r1,
                ihh0_left: l0,
                ihh0_right: r0,
                truncated: rt || lt,
            }
        })
        .collect()
}

/// XP-EHH by definition, as selscan's phased loop (stats/xpihh.cpp:354-590):
/// each population's EHH over all its haplotypes, the pooled EHH for the
/// stop, physical steps scaled over gaps, --max-gap and max-extend. A core
/// that reaches a sequence end or crosses a gap over the limit is truncated.
/// Quadratic, and independent of the PBWT.
pub fn brute_xpehh(p: &Panel, prm: &XpParams) -> Vec<Locus> {
    // Unphased (selscan 3.2.0 xpihh.cpp:74-349): the samples are
    // individuals, haplotypes 2i and 2i+1, and their symbol the genotype.
    let ploidy = if prm.unphased { 2 } else { 1 };
    let split = p.split.expect("two populations") / ploidy;
    let m = p.m / ploidy;
    let symbol =
        |site: usize, i: usize| -> u8 { (0..ploidy).map(|j| p.allele(site, ploidy * i + j)).sum() };
    let alt = prm.alt;
    let one_side = |core: usize, path: Vec<usize>| -> (f64, f64, bool) {
        // Each population's terms summed over its groups and the pooled
        // ones, and whether some pair of each population agrees.
        let sums = |keys: &[Vec<u8>]| {
            let mut groups: HashMap<&[u8], [usize; 2]> = HashMap::new();
            for (h, key) in keys.iter().enumerate() {
                groups.entry(key.as_slice()).or_default()[(h >= split) as usize] += 1;
            }
            let (mut a, mut b, mut both) = (0.0, 0.0, 0.0);
            let mut open = [false; 2];
            for [x, y] in groups.values() {
                a += hom_term(*x, alt);
                b += hom_term(*y, alt);
                both += hom_term(x + y, alt);
                open[0] |= *x >= 2;
                open[1] |= *y >= 2;
            }
            (a, b, both, open)
        };
        let mut keys: Vec<Vec<u8>> = (0..m).map(|h| vec![symbol(core, h)]).collect();
        // The denominators: all pairs of each population, or with --wagh
        // (Wagh et al. 2012) the pairs within its core alleles where it has
        // any; the pooled one all pairs either way.
        let (core_a, core_b, _, _) = sums(&keys);
        let wagh = |core_sum: f64, n: usize| {
            if prm.wagh && core_sum > 0.0 {
                core_sum
            } else {
                hom_term(n, alt)
            }
        };
        let (den_a, den_b, den_p) = (
            wagh(core_a, split),
            wagh(core_b, m - split),
            hom_term(m, alt),
        );
        let ehh = |keys: &[Vec<u8>]| {
            let (a, b, both, open) = sums(keys);
            (a / den_a, b / den_b, both / den_p, open)
        };
        let (mut ea, mut eb, mut pooled, mut open) = ehh(&keys);
        let (mut ihh_a, mut ihh_b) = (0.0, 0.0);
        // No variation: every sample of both populations has one symbol
        // (:711-732); the locus is not written.
        if keys.iter().all(|k| *k == keys[0]) {
            return (0.0, 0.0, false);
        }
        let mut prev = core;
        let mut steps = 0usize;
        let mut path = path.into_iter();
        loop {
            if pooled <= prm.cutoff {
                return (ihh_a, ihh_b, false);
            }
            let Some(site) = path.next() else {
                return (ihh_a, ihh_b, !prm.gaps.trunc_ok());
            };
            if prm
                .gaps
                .max_gap()
                .is_some_and(|g| p.pos[site].abs_diff(p.pos[prev]) > g)
            {
                return (ihh_a, ihh_b, true);
            }
            // XP-nSL: one site, scaled over gaps; XP-EHH: Mb, capped at the
            // gap scale.
            let dist = if prm.sites() {
                (prm.gaps.scale_bp() / p.pos[site].abs_diff(p.pos[prev]) as f64).min(1.0)
            } else {
                (p.coord[site] - p.coord[prev])
                    .abs()
                    .min(prm.gaps.scale_bp() / 1e6)
            };
            steps += 1;
            for (h, key) in keys.iter_mut().enumerate() {
                key.push(symbol(site, h));
            }
            let (na, nb, np, now) = ehh(&keys);
            // A population whose samples are all distinct is no longer
            // integrated (xpihh.cpp:329-336).
            if open[0] {
                ihh_a += 0.5 * (ea + na) * dist;
            }
            if open[1] {
                ihh_b += 0.5 * (eb + nb) * dist;
            }
            (ea, eb, pooled, open) = (na, nb, np, now);
            prev = site;
            let reached = match prm.extend {
                crate::integrate::Reach::Bp(bp) => p.pos[site].abs_diff(p.pos[core]) >= bp,
                crate::integrate::Reach::Sites(k) => steps >= k,
                _ => false,
            };
            if reached {
                return (ihh_a, ihh_b, false);
            }
        }
    };
    (0..p.nsites())
        .map(|c| {
            let (r1, r0, rt) = one_side(c, (c + 1..p.nsites()).collect());
            let (l1, l0, lt) = one_side(c, (0..c).rev().collect());
            Locus {
                ihh1_left: l1,
                ihh1_right: r1,
                ihh0_left: l0,
                ihh0_right: r0,
                truncated: rt || lt,
            }
        })
        .collect()
}

/// Rsb's INES by rehh 3.2.3's code (`integrate::rsb`): for each population
/// and side, the groups of its haplotypes identical from the core on, nEHHS
/// as calc_ehhs.c computes it, and integrate.c's interpolated area above the
/// cutoff, step by step; plus houki's reach. INES of the first population in
/// `ihh1_*`, of the second in `ihh0_*`. A locus whose curve crosses a gap
/// over --max-gap or reaches a sequence end above the cutoff is truncated.
/// Quadratic, and independent of the PBWT.
pub fn brute_rsb(p: &Panel, prm: &RsbParams) -> Vec<Locus> {
    // Unphased: the samples are individuals, haplotypes 2i and 2i+1, and
    // their symbol the genotype (`integrate::rsb`).
    let ploidy = if prm.unphased { 2 } else { 1 };
    let split = p.split.expect("two populations") / ploidy;
    let m = p.m / ploidy;
    let symbol =
        |site: usize, i: usize| -> u8 { (0..ploidy).map(|j| p.allele(site, ploidy * i + j)).sum() };
    let floor = prm.cutoff;
    // homozygosity.c:14-28, phased: sum g(g - 1) / (n (n - 1.0)), 0 below
    // two haplotypes.
    let homozygosity = |keys: &[Vec<u8>]| -> f64 {
        let n = keys.len();
        if n < 2 {
            return 0.0;
        }
        let mut groups: HashMap<&[u8], usize> = HashMap::new();
        for key in keys {
            *groups.entry(key.as_slice()).or_default() += 1;
        }
        let sum: f64 = groups.values().map(|&g| g as f64 * (g as f64 - 1.0)).sum();
        sum / (n as f64 * (n as f64 - 1.0))
    };
    // One side of one population's core: (area, cut).
    let one_side = |core: usize, haps: std::ops::Range<usize>, path: &[usize]| -> (f64, bool) {
        let mut keys: Vec<Vec<u8>> = haps.clone().map(|h| vec![symbol(core, h)]).collect();
        // The homozygosity of the core's alleles; none where no allele
        // occurs twice (calc_ehhs.c:113-116): INES 0.
        let focal = homozygosity(&keys);
        if focal == 0.0 {
            return (0.0, false);
        }
        let (mut y0, mut area, mut prev) = (1.0, 0.0, core);
        for (k, &site) in path.iter().enumerate() {
            // integrate.c:18-24: a gap over --max-gap in the support.
            if prm.gaps.crosses(p.pos[prev], p.pos[site]) {
                return (area, true);
            }
            // :25-27: the step capped at the gap scale (Mb).
            let dx = (p.coord[site] - p.coord[prev])
                .abs()
                .min(prm.gaps.scale_bp() / 1e6);
            for (key, h) in keys.iter_mut().zip(haps.clone()) {
                key.push(symbol(site, h));
            }
            // calc_ehhs.c:30 and :61-62, then the stop at :71-78.
            let y = homozygosity(&keys) / focal;
            if y <= prm.cutoff {
                // integrate.c:32: down to 0 from y0, the area above the floor.
                area += dx * (y0 - floor) * (y0 - floor) / (2.0 * y0);
                return (area, false);
            }
            area += dx * ((y0 + y) / 2.0 - floor);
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
                return Locus {
                    ihh1_left: 0.0,
                    ihh1_right: 0.0,
                    ihh0_left: 0.0,
                    ihh0_right: 0.0,
                    truncated: false,
                };
            }
            let right: Vec<usize> = (c + 1..p.nsites()).collect();
            let left: Vec<usize> = (0..c).rev().collect();
            let (r1, rt1) = one_side(c, 0..split, &right);
            let (l1, lt1) = one_side(c, 0..split, &left);
            let (r0, rt0) = one_side(c, split..m, &right);
            let (l0, lt0) = one_side(c, split..m, &left);
            Locus {
                ihh1_left: l1,
                ihh1_right: r1,
                ihh0_left: l0,
                ihh0_right: r0,
                truncated: rt1 || lt1 || rt0 || lt0,
            }
        })
        .collect()
}

/// iHH12 by its definition, in selscan 3.2.0's order (`integrate::ihh12`):
/// at each step the families of all haplotypes from the core on, EHH and EHH12 from
/// their sizes, trapezoids over Mb capped at the gap scale; iHH12 in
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
            if prm
                .gaps
                .max_gap()
                .is_some_and(|g| p.pos[site].abs_diff(p.pos[prev]) > g)
            {
                return (ihh12, true);
            }
            let dist = (p.coord[site] - p.coord[prev])
                .abs()
                .min(prm.gaps.scale_bp() / 1e6);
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
/// step by step, groups by hashing each individual's genotypes from the core
/// on.
/// The locus as `scan` gives it: iHH2, ciHH2 in `ihh1_*`, iHH0, ciHH0 in
/// `ihh0_*`, each the sum of both sides (in `_left`; `_right` the
/// complement).
pub fn brute_unphased(p: &Panel, prm: &crate::integrate::unphased::UnphasedParams) -> Vec<Locus> {
    use crate::integrate::unphased::{genotype, genotype_counts};
    let n = p.m / 2;
    let tw = |x: u64| hom_term(x as usize, prm.alt); // selscan's twice_num_pair_or_square
    // -> (iHH0, ciHH0, iHH2, ciHH2), or None when not written.
    let one_side = |core: usize, path: Vec<usize>| -> Option<[f64; 4]> {
        let nc = genotype_counts(p, core).map(|x| x as u64);
        if nc.contains(&(n as u64)) || nc[1] as f64 / n as f64 > 1.0 - prm.maf {
            return None;
        }
        // Classes 0 and 2 as indices 0 and 1.
        let cls = [0usize, 2];
        let norm = cls.map(|k| tw(nc[k]));
        let norm_not = cls.map(|k| tw(n as u64 - nc[k]));
        let mut curr = norm;
        let mut prev = [1.0f64; 2];
        let mut prev_c = [1.0f64; 2];
        let (mut ihh, mut cihh) = ([0.0f64; 2], [0.0f64; 2]);
        let mut keys: Vec<Vec<u8>> = (0..n).map(|i| vec![genotype(p, core, i)]).collect();
        let mut last = core;
        let mut path = path.into_iter();
        loop {
            // A class of fewer than two has no EHH; selscan 3.2.0 tests its
            // prev_ehh, 1 before the first step and 0 after.
            let ehh = |j: usize| {
                if norm[j] == 0.0 {
                    prev[j]
                } else {
                    curr[j] / norm[j]
                }
            };
            if !prm.nsl && (0..2).all(|j| ehh(j) <= prm.cutoff) {
                break;
            }
            let Some(site) = path.next() else {
                if prm.gaps.trunc_ok() {
                    break;
                }
                return None;
            };
            let gap = p.pos[site].abs_diff(p.pos[last]);
            let scale = (prm.gaps.scale_bp() / gap as f64).min(1.0);
            let d = if prm.nsl {
                scale
            } else {
                (p.coord[site] - p.coord[last]).abs() * scale
            };
            if prm.gaps.max_gap().is_some_and(|g| gap > g) {
                return None;
            }
            last = site;
            // A site where every individual has one genotype splits no group
            // and is otherwise an ordinary step (selscan 3.2.0, B42).
            for (i, key) in keys.iter_mut().enumerate() {
                key.push(genotype(p, site, i));
            }
            let mut groups: HashMap<&[u8], u64> = HashMap::new();
            for key in &keys {
                *groups.entry(key.as_slice()).or_default() += 1;
            }
            let (mut e, mut ce) = ([0.0f64; 2], [0.0f64; 2]);
            for (key, &size) in &groups {
                let g = tw(size);
                match key[0] {
                    0 => {
                        e[0] += g;
                        ce[1] += g;
                    }
                    1 => {
                        ce[0] += g;
                        ce[1] += g;
                    }
                    _ => {
                        e[1] += g;
                        ce[0] += g;
                    }
                }
            }
            for j in 0..2 {
                if prev[j] > prm.cutoff || prm.nsl {
                    curr[j] = e[j];
                    if norm[j] != 0.0 {
                        ihh[j] += (curr[j] / norm[j] + prev[j]) * 0.5 * d;
                        prev[j] = curr[j] / norm[j];
                    } else {
                        ihh[j] += prev[j] * 0.5 * d;
                        prev[j] = 0.0;
                    }
                }
                if norm_not[j] != 0.0 {
                    cihh[j] += (ce[j] / norm_not[j] + prev_c[j]) * 0.5 * d;
                    prev_c[j] = ce[j] / norm_not[j];
                } else {
                    cihh[j] += prev_c[j] * 0.5 * d;
                    prev_c[j] = 0.0;
                }
            }
            if groups.len() == n {
                break;
            }
            let steps = path_len(core, site);
            let reached = match prm.extend {
                crate::integrate::Reach::Bp(bp) => p.pos[site].abs_diff(p.pos[core]) >= bp,
                crate::integrate::Reach::Sites(k) => steps >= k,
                _ => false,
            };
            if reached {
                break;
            }
        }
        Some([ihh[0], cihh[0], ihh[1], cihh[1]])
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

/// Sites from `core` to `site`, as selscan's |i - locus|.
fn path_len(core: usize, site: usize) -> usize {
    core.abs_diff(site)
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
