//! The alleles at the cores by sequence: for each word of 64 cores and each
//! sequence (or group of them that no core tells apart) one word of its
//! alleles there. A family's class is its allele at the core, so one load
//! gives the class of a family for 64 cores.

use crate::panel::Panel;
use std::collections::VecDeque;

/// The words of the cores in use.
#[derive(Default)]
pub struct Classes {
    words: VecDeque<Vec<u64>>,
    /// The first word of cores held.
    first: usize,
    /// Words that every core has left.
    spare: Vec<Vec<u64>>,
}

impl Classes {
    /// Sequence `seq`'s alleles at the cores of word `w`.
    #[inline(always)]
    pub fn word(&self, w: usize, seq: usize) -> u64 {
        self.words[w - self.first][seq]
    }

    /// Words of cores held.
    pub fn len(&self) -> usize {
        self.words.len()
    }

    /// Core `lo` is the oldest in use.
    #[inline(always)]
    pub fn leave(&mut self, lo: usize) {
        while self.first < lo / 64
            && let Some(word) = self.words.pop_front()
        {
            self.spare.push(word);
            self.first += 1;
        }
    }

    /// The next word of cores, no alleles 1 among its `n` sequences yet.
    pub fn open(&mut self, n: usize) -> &mut Vec<u64> {
        let mut word = self.spare.pop().unwrap_or_default();
        word.clear();
        word.resize(n, 0);
        self.words.push_back(word);
        self.words.back_mut().expect("just added")
    }

    /// The last word, and every word held.
    pub fn last(&mut self) -> &mut Vec<u64> {
        self.words.back_mut().expect("the core's word is open")
    }
    pub fn iter_mut(&mut self) -> impl Iterator<Item = &mut Vec<u64>> {
        self.words.iter_mut()
    }

    /// The same cores, no word of them read.
    pub fn unread(&self) -> Classes {
        Classes {
            first: self.first,
            ..Classes::default()
        }
    }

    /// Read the haplotypes of `p` at the cores up to that of step `step`, if
    /// they are not: the sites `order[..ncores]`, a word of cores at a time.
    #[inline(always)]
    pub fn read(&mut self, p: &Panel, order: &[usize], step: usize, ncores: usize) {
        while (self.first + self.words.len()) * 64 <= step.min(ncores - 1) {
            let from = (self.first + self.words.len()) * 64;
            self.read_word(p, &order[from..(from + 64).min(ncores)]);
        }
    }

    #[inline(never)]
    fn read_word(&mut self, p: &Panel, sites: &[usize]) {
        let out = self.open(p.m.next_multiple_of(64));
        for (w, out) in out.as_chunks_mut::<64>().0.iter_mut().enumerate() {
            for (out, &site) in out.iter_mut().zip(sites) {
                *out = p.row(site)[w];
            }
            transpose(out);
        }
    }
}

/// Bit j of word i to bit i of word j: swaps ever smaller halves.
fn transpose(x: &mut [u64; 64]) {
    let mut half = 32;
    let mut mask = 0x0000_0000_ffff_ffffu64;
    while half != 0 {
        for block in x.chunks_exact_mut(2 * half) {
            let (upper, lower) = block.split_at_mut(half);
            for (u, l) in upper.iter_mut().zip(lower) {
                let t = ((*u >> half) ^ *l) & mask;
                *u ^= t << half;
                *l ^= t;
            }
        }
        half /= 2;
        mask ^= mask << half;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::{Rng, random_panel};

    #[test]
    fn a_transposed_block_has_its_bits_swapped() {
        let mut rng = Rng(1);
        let x: [u64; 64] = std::array::from_fn(|_| rng.next());
        let mut y = x;
        transpose(&mut y);
        for (i, x) in x.iter().enumerate() {
            for (j, y) in y.iter().enumerate() {
                assert_eq!(y >> i & 1, x >> j & 1, "{i}, {j}");
            }
        }
    }

    #[test]
    fn a_word_holds_the_alleles_at_its_cores() {
        for m in [2, 64, 70, 130] {
            let p = random_panel(m as u64, m, 300);
            // A scan of the sites from the last to the first, words left on
            // the way.
            let order: Vec<usize> = (0..300).rev().collect();
            for ncores in [1, 64, 65, 300] {
                let mut classes = Classes::default();
                for step in 0..300usize {
                    let lo = step.saturating_sub(70).min(ncores - 1);
                    classes.leave(lo);
                    classes.read(&p, &order, step, ncores);
                    assert!(classes.len() <= 3);
                    let top = step.min(ncores - 1);
                    for (c, &site) in order.iter().enumerate().take(top + 1).skip(lo) {
                        for h in 0..m {
                            let got = classes.word(c / 64, h) >> (c % 64) & 1;
                            assert_eq!(got as u8, p.allele(site, h), "core {c}, {h} of {m}");
                        }
                    }
                }
            }
        }
    }
}
