//! Sets of cores as bits, by core step: the live cores a split is applied
//! to, and the cores a step changed. The split walk takes a segment of cores
//! from them a word at a time.

/// The first core `>= c` in the words read by `word`, or `end` if none is
/// below `end`. `word` is read only for words with a core below `end`.
#[inline(always)]
pub(crate) fn next(word: impl Fn(usize) -> u64, c: usize, end: usize) -> usize {
    if c >= end {
        return end;
    }
    let mut w = c / 64;
    let mut x = word(w) & (!0 << (c % 64));
    while x == 0 {
        w += 1;
        if w * 64 >= end {
            return end;
        }
        x = word(w);
    }
    (w * 64 + x.trailing_zeros() as usize).min(end)
}

/// `f(w, bits)` for each word `w` of the cores `from .. to` (`from < to`):
/// its bits of `word` within that range (which may be none).
#[inline(always)]
pub(crate) fn words(
    word: impl Fn(usize) -> u64,
    from: usize,
    to: usize,
    mut f: impl FnMut(usize, u64),
) {
    let (first, last) = (from / 64, (to - 1) / 64);
    let mut head = !0u64 << (from % 64);
    for w in first..=last {
        let mut x = word(w) & head;
        head = !0;
        if w == last {
            x &= !0 >> (63 - (to - 1) % 64);
        }
        f(w, x);
    }
}

/// The live cores: opened and not retired.
#[derive(Default)]
pub(crate) struct Live(Vec<u64>);

impl Live {
    /// Core `c`, the next one, is live.
    pub(crate) fn open(&mut self, c: usize) {
        if c / 64 == self.0.len() {
            self.0.push(0);
        }
        self.0[c / 64] |= 1 << (c % 64);
    }

    /// Core `c` needs no more splits.
    #[inline(always)]
    pub(crate) fn retire(&mut self, c: usize) {
        self.0[c / 64] &= !(1 << (c % 64));
    }

    pub(crate) fn contains(&self, c: usize) -> bool {
        self.0[c / 64] & (1 << (c % 64)) != 0
    }

    /// The words, core `c` at bit `c % 64` of word `c / 64`.
    #[inline(always)]
    pub(crate) fn words(&self) -> &[u64] {
        &self.0
    }
}

/// The cores changed at a step, each once: their bits, and a summary bit per
/// word of them, so that draining costs the words used rather than the whole
/// window.
#[derive(Default)]
pub(crate) struct Changed {
    bits: Vec<u64>,
    summary: Vec<u64>,
}

impl Changed {
    /// Room for core `c`, the next one.
    pub(crate) fn open(&mut self, c: usize) {
        if c / 64 == self.bits.len() {
            self.bits.push(0);
        }
        if c / 4096 == self.summary.len() {
            self.summary.push(0);
        }
    }

    /// Add the cores `bits` of word `w`.
    #[inline(always)]
    pub(crate) fn add(&mut self, w: usize, bits: u64) {
        self.bits[w] |= bits;
        self.summary[w / 64] |= 1 << (w % 64);
    }

    /// Move the cores, all within `lo ..= top`, to `out`, ascending.
    #[inline(always)]
    pub(crate) fn drain(&mut self, lo: usize, top: usize, out: &mut Vec<u32>) {
        for s in lo / 4096..=top / 4096 {
            let mut used = std::mem::take(&mut self.summary[s]);
            while used != 0 {
                let w = s * 64 + used.trailing_zeros() as usize;
                used &= used - 1;
                let mut x = std::mem::take(&mut self.bits[w]);
                while x != 0 {
                    out.push((w * 64) as u32 + x.trailing_zeros());
                    x &= x - 1;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bits_match_a_plain_set() {
        let mut rng = crate::testutil::Rng(5);
        for n in [1usize, 63, 64, 65, 200, 4095, 4097, 9000] {
            let (mut live, mut changed) = (Live::default(), Changed::default());
            let mut set = vec![true; n];
            for c in 0..n {
                live.open(c);
                changed.open(c);
            }
            for (c, on) in set.iter_mut().enumerate() {
                if !rng.next().is_multiple_of(3) {
                    *on = false;
                    live.retire(c);
                }
            }
            for _ in 0..300 {
                let from = rng.next() as usize % n;
                let to = from + 1 + rng.next() as usize % (n - from).min(300);
                let want: Vec<usize> = (from..to).filter(|&c| set[c]).collect();
                let word = |w: usize| live.words()[w];
                assert_eq!(next(word, from, to), want.first().copied().unwrap_or(to));
                let mut got = Vec::new();
                words(word, from, to, |w, mut x| {
                    changed.add(w, x);
                    while x != 0 {
                        got.push(w * 64 + x.trailing_zeros() as usize);
                        x &= x - 1;
                    }
                });
                assert_eq!(got, want, "n {n}, {from}..{to}");
                let mut out = Vec::new();
                changed.drain(from, to - 1, &mut out);
                assert_eq!(
                    out.iter().map(|&c| c as usize).collect::<Vec<_>>(),
                    want,
                    "drain, n {n}, {from}..{to}"
                );
                assert!(want.iter().all(|&c| live.contains(c)));
            }
        }
    }
}
