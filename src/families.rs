//! Threshold descent over a PBWT column: the haplotype families of every
//! core at once.
//!
//! At step k, the haplotypes that agree from step c through k are the maximal
//! runs of `a` with `d <= c` between neighbours. Lowering c from k to the
//! oldest core splits these runs one boundary at a time, so every core's
//! families come out of one pass over the column.

const NIL: u32 = u32::MAX;

/// The family list during one descent. Only families of two or more
/// haplotypes are kept: a singleton contributes no pair.
pub struct Families {
    m: usize,
    // Parent interval of each boundary, from one monotonic-stack pass per site.
    // Boundaries are inserted in DESCENDING d order, so when boundary i appears
    // the live boundaries are exactly those with d > d[i]; hence the block being
    // split runs from the nearest j < i with d[j] > d[i] to the nearest j > i
    // with d[j] >= d[i]. Ties cannot share a parent (a block splits at most once
    // per threshold), so >= on the right is correct.
    par_start: Vec<u32>,
    par_end: Vec<u32>,
    stack: Vec<u32>,

    // Non-singleton blocks, as a doubly linked list keyed by block start, in
    // index order. Singletons are omitted: they contribute 0 to sum C(n,2).
    ns_next: Vec<u32>,
    ns_prev: Vec<u32>,
    ns_size: Vec<u32>,
    in_ns: Vec<bool>,
    ns_head: u32,

    // Boundary indices bucketed by d value, over the active window only.
    bucket_head: Vec<u32>,
    bucket_next: Vec<u32>,
    lo: usize,
    nbuckets: usize,
}

impl Families {
    pub fn new(m: usize) -> Families {
        Families {
            m,
            par_start: vec![0u32; m],
            par_end: vec![0u32; m],
            stack: Vec::with_capacity(m),
            ns_next: vec![NIL; m + 1],
            ns_prev: vec![NIL; m + 1],
            ns_size: vec![0u32; m + 1],
            in_ns: vec![false; m + 1],
            ns_head: NIL,
            bucket_head: Vec::new(),
            bucket_next: vec![NIL; m],
            lo: 0,
            nbuckets: 0,
        }
    }

    /// Begin a descent over the divergence array `d` of step `step`, for
    /// thresholds down to `lo`. Afterwards the list holds one family of every
    /// haplotype, the families at threshold `step + 1`.
    #[inline]
    pub fn start(&mut self, d: &[u32], lo: usize, step: usize) {
        let m = self.m;
        // ---- Bucket boundaries; only d > lo can ever bound an active core ----
        let lo_thr = lo as u32;
        let nbuckets = step + 2 - lo;
        self.lo = lo;
        self.nbuckets = nbuckets;
        self.bucket_head.clear();
        self.bucket_head.resize(nbuckets, NIL);
        for (i, &dv) in d.iter().enumerate().skip(1) {
            if dv > lo_thr {
                let b = (dv as usize) - lo;
                self.bucket_next[i] = self.bucket_head[b];
                self.bucket_head[b] = i as u32;
            }
        }

        // ---- Parent intervals: previous-greater / next-greater-or-equal ----
        self.stack.clear();
        for i in 1..m {
            while let Some(&t) = self.stack.last() {
                if d[t as usize] <= d[i] {
                    self.par_end[t as usize] = i as u32;
                    self.stack.pop();
                } else {
                    break;
                }
            }
            self.par_start[i] = self.stack.last().copied().unwrap_or(0);
            self.stack.push(i as u32);
        }
        for &t in self.stack.iter() {
            self.par_end[t as usize] = m as u32;
        }

        // ---- Threshold step+1: one block spanning everything ----
        for v in self.in_ns.iter_mut().take(m) {
            *v = false;
        }
        self.ns_head = NIL;
        if m >= 2 {
            self.ns_head = 0;
            self.ns_next[0] = NIL;
            self.ns_prev[0] = NIL;
            self.ns_size[0] = m as u32;
            self.in_ns[0] = true;
        }
    }

    /// Lower the threshold to `c`, which must be the previous threshold minus
    /// one and at least `lo`: afterwards the families are the haplotypes that
    /// agree from step `c` on.
    #[inline]
    pub fn descend_to(&mut self, c: usize) {
        let Families {
            par_start,
            par_end,
            ns_next,
            ns_prev,
            ns_size,
            in_ns,
            ns_head,
            bucket_head,
            bucket_next,
            lo,
            nbuckets,
            ..
        } = self;
        // Insert boundaries with d == c + 1: these split blocks by the
        // allele at step c, which is exactly the iHH1/iHH0 partition.
        let bidx = c + 1 - *lo;
        if bidx < *nbuckets {
            let mut i = bucket_head[bidx];
            while i != NIL {
                let iu = i as usize;
                crate::trace::boundary();
                let ps = par_start[iu];
                let pe = par_end[iu];
                let lsz = i - ps;
                let rsz = pe - i;

                // The parent must be a live non-singleton block: it has size
                // lsz + rsz >= 2 because it is being split in two.
                let (nprev, nnext) = if in_ns[ps as usize] {
                    let pr = ns_prev[ps as usize];
                    let nx = ns_next[ps as usize];
                    if pr == NIL {
                        *ns_head = nx;
                    } else {
                        ns_next[pr as usize] = nx;
                    }
                    if nx != NIL {
                        ns_prev[nx as usize] = pr;
                    }
                    in_ns[ps as usize] = false;
                    (pr, nx)
                } else {
                    (NIL, NIL)
                };

                // Re-insert the children, in index order, at the parent slot.
                let mut cursor_prev = nprev;
                let mut first_new = NIL;
                for (st, sz) in [(ps, lsz), (i, rsz)] {
                    if sz < 2 {
                        continue;
                    }
                    let s = st as usize;
                    ns_size[s] = sz;
                    in_ns[s] = true;
                    ns_prev[s] = cursor_prev;
                    if cursor_prev == NIL {
                        *ns_head = st;
                    } else {
                        ns_next[cursor_prev as usize] = st;
                    }
                    if first_new == NIL {
                        first_new = st;
                    }
                    cursor_prev = st;
                }
                if cursor_prev == NIL {
                    // Both children are singletons; stitch the gap shut.
                    if nprev == NIL {
                        *ns_head = nnext;
                    } else {
                        ns_next[nprev as usize] = nnext;
                    }
                    if nnext != NIL {
                        ns_prev[nnext as usize] = nprev;
                    }
                } else {
                    ns_next[cursor_prev as usize] = nnext;
                    if nnext != NIL {
                        ns_prev[nnext as usize] = cursor_prev;
                    }
                }

                i = bucket_next[iu];
            }
        }
    }

    /// The current families of two or more, in index order, as
    /// `(first index into a, size)`.
    #[inline]
    pub fn iter(&self) -> Iter<'_> {
        Iter {
            f: self,
            s: self.ns_head,
        }
    }

    /// Pairs of haplotypes in the same family, by class, and the number of
    /// families walked. `a` is the PBWT order the families index into, and
    /// `class(hap)` is 0 or 1; a family is counted under the class of its
    /// first haplotype, so the class must be shared within each family (as
    /// the allele at the threshold step is).
    ///
    /// The class selects by mask, not by branch: it is the allele of the
    /// family's first haplotype, as good as random, and as a branch it was
    /// mispredicted on a quarter of the visits. The sums are integers, so they are exact.
    #[inline]
    pub fn pair_counts(&self, a: &[u32], class: impl Fn(usize) -> usize) -> ([u64; 2], u64) {
        let mut all = 0u64;
        let mut s1 = 0u64;
        let mut families = 0u64;
        for (start, n) in self.iter() {
            let pairs = choose2(n as u64);
            let one = (class(a[start] as usize) as u64).wrapping_neg(); // all ones for class 1
            all += pairs;
            s1 += pairs & one;
            families += 1;
        }
        ([all - s1, s1], families)
    }
}

/// Pairs among `n`.
#[inline]
pub fn choose2(n: u64) -> u64 {
    n * n.wrapping_sub(1) / 2
}

pub struct Iter<'a> {
    f: &'a Families,
    s: u32,
}

impl Iterator for Iter<'_> {
    type Item = (usize, u32);
    #[inline]
    fn next(&mut self) -> Option<(usize, u32)> {
        if self.s == NIL {
            return None;
        }
        let su = self.s as usize;
        self.s = self.f.ns_next[su];
        Some((su, self.f.ns_size[su]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pbwt::Pbwt;
    use crate::testutil::{agree, columns};

    #[test]
    fn families_match_grouping_by_alleles() {
        for (seed, m) in [(4, 2), (5, 11), (6, 70)] {
            let x = columns(seed, m, 30);
            let mut pb = Pbwt::new(m);
            let mut fam = Families::new(m);
            for k in 0..x.len() {
                pb.update(k, |h| x[k][h], x[k].iter().filter(|&&v| v == 1).count());
                // A window that does not reach back to step 0 as well.
                for lo in [0, k / 2] {
                    fam.start(pb.divergences(), lo, k);
                    for c in (lo..=k).rev() {
                        fam.descend_to(c);
                        // Groups of haplotypes sharing steps c..=k, size >= 2,
                        // each a contiguous run of a, listed in index order.
                        let key = |h: u32| (c..=k).map(|j| x[j][h as usize]).collect::<Vec<u8>>();
                        let mut want = Vec::new();
                        let mut keys = Vec::new();
                        let mut s = 0;
                        while s < m {
                            let mut e = s + 1;
                            while e < m && key(pb.order()[e]) == key(pb.order()[s]) {
                                e += 1;
                            }
                            if e - s >= 2 {
                                want.push((s, (e - s) as u32));
                            }
                            keys.push(key(pb.order()[s]));
                            s = e;
                        }
                        let got: Vec<(usize, u32)> = fam.iter().collect();
                        assert_eq!(got, want, "m = {m}, step {k}, lo {lo}, threshold {c}");
                        // Each run of equal keys is a whole group: no key
                        // starts two runs.
                        let runs = keys.len();
                        keys.sort();
                        keys.dedup();
                        assert_eq!(keys.len(), runs);
                    }
                }
            }
        }
    }

    #[test]
    fn pair_counts_match_counting_pairs() {
        for (seed, m) in [(7, 2), (8, 13), (9, 70)] {
            let x = columns(seed, m, 25);
            let mut pb = Pbwt::new(m);
            let mut fam = Families::new(m);
            for k in 0..x.len() {
                pb.update(k, |h| x[k][h], x[k].iter().filter(|&&v| v == 1).count());
                fam.start(pb.divergences(), 0, k);
                for c in (0..=k).rev() {
                    fam.descend_to(c);
                    // Class = allele at step c, which every family shares.
                    let (got, families) = fam.pair_counts(pb.order(), |h| x[c][h] as usize);
                    let mut want = [0u64; 2];
                    for h in 0..m {
                        for g in h + 1..m {
                            if agree(&x, h, g, c, k) {
                                want[x[c][h] as usize] += 1;
                            }
                        }
                    }
                    assert_eq!(got, want, "m = {m}, step {k}, threshold {c}");
                    assert_eq!(families, fam.iter().count() as u64);
                }
            }
        }
    }

    #[test]
    fn pair_counts_do_not_overflow_at_large_m() {
        // C(100000, 2) = 4,999,950,000 does not fit a u32, so a narrow type
        // anywhere on the path would show here. Step 0 splits the panel in
        // half by allele; step 1 is the same for everyone.
        let m = 100_000;
        let x: Vec<Vec<u8>> = vec![(0..m).map(|h| (h % 2) as u8).collect(), vec![0; m]];
        let mut pb = Pbwt::new(m);
        let mut fam = Families::new(m);
        for (k, col) in x.iter().enumerate() {
            pb.update(k, |h| col[h], col.iter().filter(|&&v| v == 1).count());
        }
        fam.start(pb.divergences(), 0, 1);
        fam.descend_to(1);
        assert_eq!(fam.pair_counts(pb.order(), |_| 0), ([4_999_950_000, 0], 1));
        fam.descend_to(0);
        let half = 1_249_975_000; // C(50000, 2)
        assert_eq!(
            fam.pair_counts(pb.order(), |h| x[0][h] as usize),
            ([half, half], 2)
        );
    }
}
