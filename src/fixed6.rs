//! Floats with six decimals, the bytes of std's `{:.6}`, with integer
//! arithmetic instead of `core::fmt`.

use std::io::Write;

/// 2^63. Below this magnitude the integer part, rounding included, fits a
/// u64; from it on (and for NaN) the standard formatter writes the number.
const LIMIT: f64 = 9_223_372_036_854_775_808.0;

/// The two digits of each number 0..100.
const PAIRS: &[u8; 200] = b"\
    0001020304050607080910111213141516171819\
    2021222324252627282930313233343536373839\
    4041424344454647484950515253545556575859\
    6061626364656667686970717273747576777879\
    8081828384858687888990919293949596979899";

/// Append `x` with six decimals, exactly as `write!(out, "{x:.6}")` would:
/// the exact binary value rounded to six decimals, ties to even, with the
/// sign of `x` even when all its digits are zeros.
pub(crate) fn fixed6(out: &mut Vec<u8>, x: f64) {
    if x.is_nan() || x.abs() >= LIMIT {
        // Writing into a Vec cannot fail.
        let _ = write!(out, "{x:.6}");
        return;
    }
    let (int, frac) = parts(x);
    if x.is_sign_negative() {
        out.push(b'-');
    }
    if int < 10 {
        out.push(b'0' + int as u8);
    } else {
        out.extend_from_slice(itoa::Buffer::new().format(int).as_bytes());
    }
    let pair = |n: u32| [PAIRS[2 * n as usize], PAIRS[2 * n as usize + 1]];
    let [a, b] = pair(frac / 10_000);
    let [c, d] = pair(frac / 100 % 100);
    let [e, f] = pair(frac % 100);
    out.extend_from_slice(&[b'.', a, b, c, d, e, f]);
}

/// `x` as `fixed6` prints it, in millionths: the digits without the point,
/// signed (a zero prints the same with either sign, so it is 0). Two numbers
/// print alike exactly when their millionths are equal, and the order of the
/// millionths is the order of the numbers.
pub(crate) fn millionths(x: f64) -> i128 {
    if x.is_nan() || x.abs() >= LIMIT {
        // Past 2^63 the printed digits are the number's; the order is kept.
        return (x * 1e6) as i128;
    }
    let (int, frac) = parts(x);
    let m = i128::from(int) * 1_000_000 + i128::from(frac);
    if x.is_sign_negative() { -m } else { m }
}

/// The integer part and the millionths (< 10^6) of |`x`| rounded to six
/// decimals, for |`x`| < `LIMIT`.
fn parts(x: f64) -> (u64, u32) {
    let bits = x.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as u32;
    // |x| = m * 2^(max(exp, 1) - 1075), m < 2^53.
    let m = (bits & ((1 << 52) - 1)) | (u64::from(exp != 0) << 52);
    if exp >= 1075 {
        // An integer. exp <= 1085 below LIMIT, so it fits.
        return (m << (exp - 1075), 0);
    }
    // |x| = m / 2^s with s in 1..=1074: the low s bits of m are the fraction.
    let s = 1075 - exp.max(1);
    let (int, rest) = if s < 64 {
        (m >> s, m & ((1 << s) - 1))
    } else {
        (0, m)
    };
    // rest < 2^53, so p = rest * 10^6 < 2^73: exact in a u128, and less
    // than half of 2^s from s = 74 on, where it rounds to 0.
    if s >= 74 {
        return (int, 0);
    }
    let p = u128::from(rest) * 1_000_000;
    let frac = (p >> s) as u32; // < 10^6, as rest < 2^s
    let remainder = p & ((1u128 << s) - 1);
    let half = 1u128 << (s - 1);
    // Ties to even. The last digit of the whole number is `frac`'s.
    let up = remainder > half || (remainder == half && frac & 1 == 1);
    match frac + u32::from(up) {
        // Cannot overflow: a fraction means |x| < 2^52.
        1_000_000 => (int + 1, 0),
        frac => (int, frac),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Fewer random values in debug builds, where each is some 20x slower.
    const SCALE: u64 = if cfg!(debug_assertions) { 10 } else { 1 };

    struct Check {
        out: Vec<u8>,
        n: u64,
    }

    impl Check {
        fn new() -> Check {
            Check {
                out: Vec::new(),
                n: 0,
            }
        }

        /// `x` and `-x` against std.
        fn both(&mut self, x: f64) {
            self.one(x);
            self.one(-x);
        }

        fn one(&mut self, x: f64) {
            self.out.clear();
            fixed6(&mut self.out, x);
            let std = format!("{x:.6}");
            assert!(
                self.out == std.as_bytes(),
                "{x:e} (bits {:#018x}): {} instead of {std}",
                x.to_bits(),
                String::from_utf8_lossy(&self.out)
            );
            // The millionths are the printed digits.
            if x.abs() < LIMIT {
                let digits: String = std.chars().filter(|&c| c != '.').collect();
                assert_eq!(millionths(x), digits.parse::<i128>().unwrap(), "{x:e}");
            }
            self.n += 1;
        }

        /// `x` and the `k` floats on each side of it, with both signs.
        fn around(&mut self, x: f64, k: u32) {
            self.both(x);
            let (mut down, mut up) = (x, x);
            for _ in 0..k {
                down = down.next_down();
                up = up.next_up();
                self.both(down);
                self.both(up);
            }
        }
    }

    /// xorshift64.
    fn random() -> impl FnMut() -> u64 {
        let mut s = 0x9E37_79B9_7F4A_7C15u64;
        move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        }
    }

    /// In [0, 1).
    fn unit(r: u64) -> f64 {
        (r >> 11) as f64 / (1u64 << 53) as f64
    }

    #[test]
    fn matches_std_on_special_values() {
        let mut c = Check::new();
        for x in [
            0.0,
            f64::NAN,
            f64::INFINITY,
            f64::MAX,
            f64::MIN_POSITIVE,
            f64::from_bits(1),
            f64::from_bits((1 << 52) - 1),
            4e-7,
            5e-7,
            0.999_999_6,
            9.999_999_9,
            1.000_000_5,
            0.007_812_5,
        ] {
            c.both(x);
        }
    }

    #[test]
    fn matches_std_on_random_bit_patterns() {
        let (mut c, mut r) = (Check::new(), random());
        let mut beyond = 0u64;
        for _ in 0..5_000_000 / SCALE {
            let x = f64::from_bits(r());
            // From LIMIT on both sides are the same std call, and a slow
            // one (hundreds of digits): 1 in 100 of those.
            if x.abs() >= LIMIT {
                beyond += 1;
                if !beyond.is_multiple_of(100) {
                    continue;
                }
            }
            c.one(x);
        }
        // Few of those fall where the integer path does the work: the same
        // mantissas and signs with exponents from 2^-80 to 2^70.
        for _ in 0..1_000_000 / SCALE {
            let exp = 1023 - 80 + r() % 151;
            c.one(f64::from_bits(r() & !(0x7ff << 52) | exp << 52));
        }
    }

    #[test]
    fn matches_std_on_score_like_values() {
        let (mut c, mut r) = (Check::new(), random());
        for i in 0..5_000_000 / SCALE {
            // The sum of 12 uniforms less 6 is close to a standard normal.
            let normal = (0..12).map(|_| unit(r())).sum::<f64>() - 6.0;
            c.one(match i % 4 {
                0 => normal,
                1 => normal * 100.0,
                2 => unit(r()),
                // A frequency: a count over a panel size.
                _ => {
                    let m = 1 + r() % 10_000;
                    (r() % (m + 1)) as f64 / m as f64
                }
            });
        }
    }

    /// k / 2^n: every float with a short binary fraction, among them every
    /// exact tie (n = 7: an odd multiple of 2^-7 ends in 5 at the seventh
    /// decimal).
    #[test]
    fn matches_std_on_binary_fractions() {
        let mut c = Check::new();
        for n in 1..=40 {
            let d = (1u64 << n) as f64;
            for k in 0..3000 / SCALE {
                for whole in [0, 1, 7, 100, 123_456] {
                    c.both(whole as f64 + k as f64 / d);
                    // And the fractions nearest 1, which round up.
                    c.both(whole as f64 + 1.0 - k as f64 / d);
                }
            }
        }
    }

    #[test]
    fn matches_std_beside_rounding_boundaries() {
        let (mut c, mut r) = (Check::new(), random());
        for i in 0..100_000 / SCALE {
            let j = match i % 3 {
                0 => r() % 2_000,
                1 => r() % 10_000_000,
                // Just under an integer, where rounding carries into it.
                _ => (1 + r() % 1_000) * 1_000_000 - 1,
            };
            c.around((j as f64 + 0.5) / 1e6, 3);
        }
    }

    #[test]
    fn matches_std_at_the_limit_and_on_powers() {
        let mut c = Check::new();
        c.around(LIMIT, 100);
        c.around((1u64 << 52) as f64, 100);
        c.around((1u64 << 53) as f64, 100);
        for n in -1074..=1023 {
            c.around(2f64.powi(n), 2);
        }
        for n in -30..=30 {
            c.around(format!("1e{n}").parse().unwrap(), 20);
        }
    }
}
