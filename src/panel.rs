//! The haplotype panel: one bitset row per site, positions in bp, and the
//! coordinate every distance is measured in.

pub const MB: f64 = 1_000_000.0;

/// Haplotype `hap`'s allele in a row from `Panel::row`.
#[inline(always)]
pub fn row_allele(row: &[u64], hap: usize) -> u8 {
    ((row[hap >> 6] >> (hap & 63)) & 1) as u8
}

pub struct Panel {
    pub chrom: String,
    pub m: usize,              // haplotypes
    words: usize,              // u64 words per site
    pub pos: Vec<u64>,         // physical position, bp, as in the VCF
    pub coord: Vec<f64>,       // distance coordinate: physical, Mb
    pub(crate) bits: Vec<u64>, // site-major bitset, site s at [s*words ..]
    pub n1: Vec<u32>,          // derived count per site
    /// The sites whose loci are scored and reported. With a region, the
    /// sites around it are in the panel only for the decay curves to reach.
    pub score: std::ops::Range<usize>,
    /// Sites of the chromosome that passed every filter but lie before this
    /// panel (before a region's flank): the output's `id` is the index in
    /// the whole chromosome, `first_id + site`, as selscan numbers loci.
    pub first_id: usize,
    /// Genetic position of each site (cM, from `--map`); None without a map,
    /// when iHH integrates the physical `coord`.
    pub genetic: Option<Vec<f64>>,
    /// Read by population (`--pop`): haplotypes `0..split` are the first
    /// population, `split..m` the second (none when `split == m`). None when
    /// every sample of the file was read.
    pub split: Option<usize>,
    /// Sites of `score` whose minor allele frequency is below this stay in
    /// the panel for the curves to cross but are not scored as cores
    /// (`--keep-low-freq`); 0 scores every site.
    pub core_maf: f64,
}

/// Whether a site with `minor` copies of its minor allele among `m`
/// haplotypes is below `maf`: the MAF filter's rule, and `Panel::is_core`'s.
#[inline]
pub fn below_maf(minor: u32, m: usize, maf: f64) -> bool {
    (minor as f64 / m as f64) < maf
}

/// The smallest `minor` that `below_maf` keeps among `m` haplotypes (`m + 1`
/// if it keeps none): `below_maf` falls as `minor` grows, so
/// `minor < min_minor(m, maf)` decides as it does with one integer compare.
pub fn min_minor(m: usize, maf: f64) -> u32 {
    let (mut lo, mut hi) = (0, m as u32 + 1);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if below_maf(mid, m, maf) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    lo
}

impl Panel {
    pub(crate) fn empty(chrom: &str, m: usize) -> Panel {
        Panel {
            chrom: chrom.to_string(),
            m,
            words: m.div_ceil(64),
            pos: Vec::new(),
            coord: Vec::new(),
            bits: Vec::new(),
            n1: Vec::new(),
            score: 0..0,
            first_id: 0,
            genetic: None,
            split: None,
            core_maf: 0.0,
        }
    }

    /// Whether site `s` is scored as a core: not below `core_maf`.
    #[inline]
    pub fn is_core(&self, s: usize) -> bool {
        let ones = self.n1[s];
        self.core_maf == 0.0 || !below_maf(ones.min(self.m as u32 - ones), self.m, self.core_maf)
    }

    /// The sites of `score` that are scored as cores (`is_core`).
    pub fn cores(&self) -> usize {
        if self.core_maf == 0.0 {
            self.score.len()
        } else {
            self.score.clone().filter(|&s| self.is_core(s)).count()
        }
    }
    #[inline]
    pub(crate) fn push(&mut self, pos_bp: u64, ones: u32, row: &[u64]) {
        self.pos.push(pos_bp);
        // selscan's --pmap: geneticPos = physicalPos / Mb.
        self.coord.push(pos_bp as f64 / MB);
        self.n1.push(ones);
        self.bits.extend_from_slice(row);
    }
    /// `push` for each site of `pos`, `ones` and `rows` (site-major).
    pub(crate) fn extend(&mut self, pos_bp: &[u64], ones: &[u32], rows: &[u64]) {
        debug_assert!(pos_bp.len() == ones.len() && rows.len() == pos_bp.len() * self.words);
        self.pos.extend_from_slice(pos_bp);
        self.coord.extend(pos_bp.iter().map(|&p| p as f64 / MB));
        self.n1.extend_from_slice(ones);
        self.bits.extend_from_slice(rows);
    }
    #[inline]
    pub fn allele(&self, site: usize, hap: usize) -> u8 {
        row_allele(self.row(site), hap)
    }
    /// `allele`, reading its word alone, for loops over sites (the splits'
    /// class of each core): the row's two bounds checks showed there. In a
    /// loop over haplotypes `allele` is the one to use, as its row is taken
    /// once (with this one H12's column pass grew by 6%).
    #[inline]
    pub(crate) fn allele_across(&self, site: usize, hap: usize) -> u8 {
        debug_assert!(hap < self.words * 64);
        ((self.bits[site * self.words + (hap >> 6)] >> (hap & 63)) & 1) as u8
    }
    /// Individual `i`'s two alleles at `site`, haplotype 2i's in bit 0 and
    /// 2i + 1's in bit 1: they share a word. As `allele_across`.
    #[inline]
    pub(crate) fn alleles_across(&self, site: usize, i: usize) -> u8 {
        debug_assert!(i < self.words * 32);
        (self.bits[site * self.words + (i >> 5)] >> ((2 * i) & 63)) as u8 & 3
    }
    /// The bitset row of `site`, for many lookups at one site
    /// (`row_allele`): a scan's per-haplotype loop then reads the row
    /// directly instead of the panel's fields through a closure.
    #[inline]
    pub fn row(&self, site: usize) -> &[u64] {
        &self.bits[site * self.words..(site + 1) * self.words]
    }
    /// Individuals heterozygous at `site`, haplotypes 2i and 2i+1 being
    /// individual i's (`m` even): pairs of bits that differ, by popcount.
    pub fn hets(&self, site: usize) -> u32 {
        self.hets_below(site, self.m)
    }
    /// Individuals heterozygous at `site` among haplotypes `0..n` (`n`
    /// even): the first population's when `n` is `split`.
    pub fn hets_below(&self, site: usize, n: usize) -> u32 {
        debug_assert!(n.is_multiple_of(2) && n <= self.m);
        const EVEN: u64 = 0x5555_5555_5555_5555;
        let row = self.row(site);
        let (full, rest) = (n / 64, n % 64);
        let mut het: u32 = row[..full]
            .iter()
            .map(|&w| ((w ^ (w >> 1)) & EVEN).count_ones())
            .sum();
        if rest != 0 {
            let w = row[full] & ((1u64 << rest) - 1);
            het += ((w ^ (w >> 1)) & EVEN).count_ones();
        }
        het
    }
    /// Ones among haplotypes `0..n` at `site`: the first population's
    /// derived count when `n` is `split`.
    pub fn ones_below(&self, site: usize, n: usize) -> u32 {
        let row = &self.bits[site * self.words..];
        let full = n / 64;
        let mut ones: u32 = row[..full].iter().map(|w| w.count_ones()).sum();
        if !n.is_multiple_of(64) {
            ones += (row[full] & ((1u64 << (n % 64)) - 1)).count_ones();
        }
        ones
    }

    pub fn nsites(&self) -> usize {
        self.pos.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::columns;

    /// The threshold decides every `minor` as `below_maf` does, at MAFs that
    /// fall exactly on a count (0.05 of 100, 0.25 of 4), between counts, at
    /// 0, above 0.5, negative and NaN, for small and odd panels.
    #[test]
    fn min_minor_agrees_with_below_maf() {
        let mafs = [
            0.0,
            1e-9,
            0.01,
            0.05,
            0.1,
            0.2,
            0.25,
            1.0 / 3.0,
            0.3,
            0.5,
            0.7,
            1.0,
            1.5,
            -0.1,
            f64::NAN,
        ];
        for m in (1..=300).chain([997, 1000, 6404, 100_000]) {
            for &maf in &mafs {
                let t = min_minor(m, maf);
                for minor in 0..=m as u32 {
                    assert_eq!(
                        minor < t,
                        below_maf(minor, m, maf),
                        "m {m} maf {maf} {minor}"
                    );
                }
            }
        }
        assert_eq!(min_minor(100, 0.05), 5);
        assert_eq!(min_minor(10, 0.0), 0);
        assert_eq!((min_minor(10, 0.7), min_minor(10, 1.5)), (7, 11));
    }

    /// `--keep-low-freq`'s cores: a site at exactly the MAF is a core,
    /// whichever allele is minor; one copy fewer is not; 0 makes every site
    /// one, monomorphic ones included.
    #[test]
    fn cores_are_the_sites_at_or_above_core_maf() {
        let m = 40;
        let mut p = Panel::empty("1", m);
        for (i, ones) in [0u32, 3, 4, 20, 36, 37, 40].into_iter().enumerate() {
            p.push(i as u64 + 1, ones, &[0]);
        }
        p.score = 0..7;
        assert_eq!(p.cores(), 7);
        p.core_maf = 0.1;
        let cores: Vec<bool> = (0..7).map(|s| p.is_core(s)).collect();
        assert_eq!(cores, [false, false, true, true, true, false, false]);
        assert_eq!(p.cores(), 3);
        p.score = 2..4;
        assert_eq!(p.cores(), 2);
    }

    #[test]
    fn hets_counts_pairs_that_differ() {
        for (seed, m) in [(1, 2), (2, 64), (3, 66), (4, 130), (5, 200)] {
            let x = columns(seed, m, 20);
            let mut p = Panel::empty("1", m);
            for (k, col) in x.iter().enumerate() {
                let mut row = vec![0u64; m.div_ceil(64)];
                for (h, &v) in col.iter().enumerate() {
                    row[h / 64] |= (v as u64) << (h % 64);
                }
                let ones = col.iter().map(|&v| v as u32).sum();
                p.push(k as u64 + 1, ones, &row);
            }
            for (k, col) in x.iter().enumerate() {
                let want = (0..m / 2).filter(|&i| col[2 * i] != col[2 * i + 1]).count();
                assert_eq!(p.hets(k) as usize, want, "m {m}, site {k}");
                // The first n haplotypes, at and around word boundaries.
                for n in [0, 2, 62, 64, 66, 128, m / 2 * 2 / 4 * 2].map(|n| n.min(m)) {
                    let want = (0..n / 2).filter(|&i| col[2 * i] != col[2 * i + 1]).count();
                    assert_eq!(p.hets_below(k, n) as usize, want, "m {m}, n {n}, site {k}");
                }
            }
        }
    }
}
