//! Whole numbers below 2^512, for the one quotient that 128 bits do not
//! hold: Rsb's area above a floor (`rsb::above`).

use super::sums::power_of_two;

/// Words of 64 bits, the lowest first.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Wide([u64; WORDS]);

const WORDS: usize = 8;

impl Wide {
    pub fn new(x: u128) -> Wide {
        let mut words = [0; WORDS];
        (words[0], words[1]) = (x as u64, (x >> 64) as u64);
        Wide(words)
    }

    /// Bits up to the highest that is set.
    fn bits(&self) -> u32 {
        let top = self.0.iter().rposition(|&w| w != 0);
        top.map_or(0, |i| 64 * (i as u32 + 1) - self.0[i].leading_zeros())
    }

    /// Each word by `f` of its place, itself and the carry of the ones
    /// below, which gives 128 bits: the word and the next carry.
    fn carried(mut self, f: impl Fn(usize, u64, u64) -> u128) -> Wide {
        let mut carry = 0;
        for (i, w) in self.0.iter_mut().enumerate() {
            let x = f(i, *w, carry);
            (*w, carry) = (x as u64, (x >> 64) as u64);
        }
        assert_eq!(carry, 0, "beyond {WORDS} words");
        self
    }

    pub fn times(self, y: u64) -> Wide {
        self.carried(|_, w, carry| w as u128 * y as u128 + carry as u128)
    }

    /// `self` x `y`.
    pub fn times_wide(self, y: u128) -> Wide {
        let high = self.times((y >> 64) as u64);
        self.times(y as u64).plus(high.shifted(64))
    }

    /// `self`^2, `self` below 2^256.
    pub fn squared(self) -> Wide {
        let [a, b, c, d, ..] = self.0;
        let low = self.times_wide((b as u128) << 64 | a as u128);
        let high = self.times_wide((d as u128) << 64 | c as u128);
        low.plus(high.shifted(128))
    }

    pub fn plus(self, y: Wide) -> Wide {
        self.carried(|i, w, carry| w as u128 + y.0[i] as u128 + carry as u128)
    }

    /// `self` - `y`, or 0 if `y` is larger.
    pub fn minus(mut self, y: Wide) -> Wide {
        let mut borrow = false;
        for (w, y) in self.0.iter_mut().zip(y.0) {
            let (x, a) = w.overflowing_sub(y);
            let (x, b) = x.overflowing_sub(borrow as u64);
            (*w, borrow) = (x, a | b);
        }
        if borrow { Wide::new(0) } else { self }
    }

    /// `self` 2^`by`.
    pub fn shifted(self, by: u32) -> Wide {
        assert!(
            self.bits() + by <= 64 * WORDS as u32,
            "beyond {WORDS} words"
        );
        let (whole, by) = ((by / 64) as usize, by % 64);
        let word = |i: usize, k: usize| i.checked_sub(k).map_or(0, |j| self.0[j]) as u128;
        Wide(std::array::from_fn(|i| {
            let pair = word(i, whole) << 64 | word(i, whole + 1);
            (pair << by >> 64) as u64
        }))
    }

    /// `self` / 2^`by`, rounded down, and whether that left anything.
    fn lowered(self, by: u32) -> (Wide, bool) {
        let (whole, by) = ((by / 64) as usize, by % 64);
        let word = |i: usize| self.0.get(i).copied().unwrap_or(0) as u128;
        let down = Wide(std::array::from_fn(|i| {
            let pair = word(i + whole + 1) << 64 | word(i + whole);
            (pair >> by) as u64
        }));
        let below = self.0.iter().take(whole).any(|&w| w != 0);
        (down, below || word(whole) & ((1 << by) - 1) != 0)
    }

    /// The quotient by `y`, rounded down, and whether that left anything.
    fn over(mut self, y: u64) -> (Wide, bool) {
        let mut rest = 0;
        for w in self.0.iter_mut().rev().skip_while(|w| **w == 0) {
            let x = (rest as u128) << 64 | *w as u128;
            *w = (x / y as u128) as u64;
            rest = (x as u64).wrapping_sub(w.wrapping_mul(y));
        }
        (self, rest != 0)
    }

    /// `self` / (`den[0]` `den[1]` 2^`shift`), rounded to the nearest `f64`
    /// (ties to even), as `sums::ratio` rounds: the quotient is taken to 64
    /// to 66 bits, and whatever is left of `self` recorded in its last one.
    pub fn ratio(self, den: [u64; 2], shift: u32) -> f64 {
        let bits = |x: u64| 64 - x.leading_zeros();
        if self.bits() == 0 {
            return 0.0;
        }
        // Up to as many bits as the divisor has and 64 more.
        let up = (64 + bits(den[0]) + bits(den[1])) as i32 - self.bits() as i32;
        let (x, a) = if up >= 0 {
            (self.shifted(up as u32), false)
        } else {
            self.lowered(-up as u32)
        };
        let (q, b) = x.over(den[0]);
        let (q, c) = q.over(den[1]);
        let q = (q.0[1] as u128) << 64 | q.0[0] as u128;
        (q | (a | b | c) as u128) as f64 * power_of_two(-(up + shift as i32))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::integrate::sums::ratio;
    use crate::testutil::Rng;

    #[test]
    fn sums_products_and_quotients_agree() {
        let mut rng = Rng(5);
        let mut any = |bits: u32| {
            let x = (rng.next() as u128) << 64 | rng.next() as u128;
            x >> (128 - 1 - rng.next() as u32 % bits)
        };
        for _ in 0..20_000 {
            let (a, b) = (any(126), any(126));
            let (x, y) = (Wide::new(a), Wide::new(b));
            // As numbers of 128 bits do it, where they hold the result.
            assert_eq!(x.plus(y), Wide::new(a + b));
            assert_eq!(x.minus(y), Wide::new(a.saturating_sub(b)));
            let k = any(63) as u64;
            if let Some(ab) = a.checked_mul(k as u128) {
                assert_eq!(x.times(k), Wide::new(ab));
            }
            // And far beyond: (a k 2^s + b) / k, a sum of parts either way.
            let s = any(8) as u32 % 200 + 1;
            let far = x
                .times(k.max(1))
                .shifted(s)
                .plus(Wide::new(b % k.max(1) as u128));
            let (q, rest) = far.over(k.max(1));
            assert_eq!(q, x.shifted(s));
            assert_eq!(rest, b % k.max(1) as u128 != 0);
            assert_eq!(x.shifted(s).lowered(s), (x, false));
            assert_eq!(
                x.lowered(s % 126),
                (Wide::new(a >> (s % 126)), a % (1 << (s % 126)) != 0)
            );
            assert_eq!(far.minus(far), Wide::new(0));
            assert_eq!(far.minus(x.shifted(s)).plus(x.shifted(s)), far);
            // (a + 2^s)^2 = a^2 + 2 a 2^s + 2^2s.
            let one = Wide::new(1);
            let square = x
                .times_wide(a)
                .plus(x.shifted(s + 1))
                .plus(one.shifted(2 * s));
            assert_eq!(x.plus(one.shifted(s)).squared(), square);
            // A quotient of both kinds of numbers.
            let (d, e) = (any(30) as u64 + 1, any(30) as u64 + 1);
            assert_eq!(x.ratio([d, e], 7), ratio(a, d * e, 7), "{a} / {d} {e}");
            assert_eq!(x.shifted(s).ratio([d, e], s + 7), ratio(a, d * e, 7));
        }
    }
}
