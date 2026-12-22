//! P-values of normalised scores under a standard normal, as rehh 3.2.3's
//! `ihh2ihs`, `ies2xpehh` and `ines2rsb` give them (R/ines2rsb.R:272-283),
//! and their adjustment for the number of loci (R's `p.adjust`,
//! "bonferroni" and "BH").
//!
//! Everything is on the −log10 scale and computed there, so a score far in a
//! tail keeps its value: rehh's p underflows to 0 beyond |z| ≈ 38 and it
//! writes the largest finite −log10 p + 1 instead.

use std::f64::consts::{LN_2, LN_10, PI};

/// Which tail a p-value counts (rehh's `p.side`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tail {
    /// 2 P(Z ≥ |z|), rehh's default.
    Both,
    /// P(Z ≥ z): large scores are extreme (rehh's "right").
    Right,
    /// P(Z ≤ z): small scores are extreme (rehh's "left").
    Left,
}

impl Tail {
    /// −log10 of the p-value of `z`; 0 or more, NaN for NaN.
    pub fn log_p(self, z: f64) -> f64 {
        // f64::min would take 0 over NaN below.
        if z.is_nan() {
            return f64::NAN;
        }
        let ln_p = match self {
            Tail::Both => (LN_2 + ln_upper(z.abs())).min(0.0),
            Tail::Right => ln_upper(z),
            Tail::Left => ln_upper(-z),
        };
        // + 0.0 turns -0 into 0.
        -ln_p / LN_10 + 0.0
    }

    /// The share of a standard normal's scores this tail holds from `level`
    /// on: P(|Z| ≥ level), P(Z ≥ level) or P(Z ≤ −level).
    pub fn share(self, level: f64) -> f64 {
        let one = ln_upper(level).exp();
        match self {
            Tail::Both => 2.0 * one,
            Tail::Right | Tail::Left => one,
        }
    }

    /// As the option takes it.
    pub fn name(self) -> &'static str {
        match self {
            Tail::Both => "two-sided",
            Tail::Right => "right",
            Tail::Left => "left",
        }
    }
}

/// ln P(Z ≥ a) for a standard normal Z.
pub fn ln_upper(a: f64) -> f64 {
    if a.is_nan() {
        return f64::NAN;
    }
    if a < 0.0 {
        // Near 1: ln(1 - P(Z ≥ -a)).
        return (-ln_upper(-a).exp()).ln_1p();
    }
    if a < 2.5 {
        (0.5 * (1.0 - erf_series(a / std::f64::consts::SQRT_2))).ln()
    } else {
        ln_upper_cf(a)
    }
}

/// erf(x) = 2/√π e^(-x²) Σ (2x²)^n x / (1·3·…·(2n+1)): every term positive,
/// so no cancellation; for small x.
fn erf_series(x: f64) -> f64 {
    let x2 = 2.0 * x * x;
    let (mut term, mut sum) = (x, x);
    let mut n = 0.0;
    while term > 1e-17 * sum {
        n += 1.0;
        term *= x2 / (2.0 * n + 1.0);
        sum += term;
    }
    2.0 / PI.sqrt() * (-x * x).exp() * sum
}

/// ln P(Z ≥ a) = ln φ(a) − ln(a + 1/(a + 2/(a + 3/(a + …)))), Laplace's
/// continued fraction for the Mills ratio, by the modified Lentz method;
/// for a ≥ 2.5, where it converges in a few dozen steps.
fn ln_upper_cf(a: f64) -> f64 {
    const TINY: f64 = 1e-300;
    let mut f = a;
    let (mut c, mut d) = (f, 0.0);
    for n in 1..10_000 {
        let an = n as f64;
        d = a + an * d;
        d = if d.abs() < TINY { 1.0 / TINY } else { 1.0 / d };
        c = a + an / c;
        if c.abs() < TINY {
            c = TINY;
        }
        let delta = c * d;
        f *= delta;
        if (delta - 1.0).abs() < 1e-16 {
            break;
        }
    }
    -0.5 * a * a - 0.5 * (2.0 * PI).ln() - f.ln()
}

/// How p-values are adjusted for the number of loci (R's `p.adjust`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Adjust {
    /// min(1, m p).
    Bonferroni,
    /// Benjamini and Hochberg (1995): min over the p-values at or above p of
    /// m p_(j) / j, capped at 1.
    Bh,
}

impl Adjust {
    /// As the option takes it.
    pub fn name(self) -> &'static str {
        match self {
            Adjust::Bonferroni => "bonferroni",
            Adjust::Bh => "bh",
        }
    }

    /// The adjustment of the −log10 p-values `log_p`, one per locus written
    /// (NaN ones left out, as `p.adjust` leaves out NA).
    pub fn table(self, log_p: Vec<f64>) -> Adjusted {
        let mut sorted: Vec<f64> = log_p.into_iter().filter(|x| !x.is_nan()).collect();
        let m = sorted.len();
        let log_m = (m.max(1) as f64).log10();
        match self {
            Adjust::Bonferroni => Adjusted { log_m, bh: None },
            Adjust::Bh => {
                // Smallest p (largest −log10 p) first: rank j = k + 1. From
                // the largest p down, the running min of m p_(j) / j is the
                // running max of log_p_(j) − log10(m / j).
                sorted.sort_by(|a, b| b.total_cmp(a));
                let mut adj = vec![0.0; m];
                let mut best = f64::NEG_INFINITY;
                for k in (0..m).rev() {
                    let v = sorted[k] - (log_m - ((k + 1) as f64).log10());
                    best = best.max(v);
                    adj[k] = best.max(0.0) + 0.0;
                }
                Adjusted {
                    log_m,
                    bh: Some((sorted, adj)),
                }
            }
        }
    }
}

/// Adjusted −log10 p-values, looked up by the unadjusted one.
#[derive(Clone, Debug)]
pub struct Adjusted {
    /// log10 of the number of loci.
    log_m: f64,
    /// BH: the −log10 p-values, largest first, and each one's adjusted
    /// value (equal p-values share one).
    bh: Option<(Vec<f64>, Vec<f64>)>,
}

impl Adjusted {
    /// The adjusted −log10 p-value of a locus whose −log10 p is `log_p`
    /// (one of those the table was made from).
    pub fn get(&self, log_p: f64) -> f64 {
        if log_p.is_nan() {
            return f64::NAN;
        }
        match &self.bh {
            None => (log_p - self.log_m).max(0.0) + 0.0,
            Some((sorted, adj)) => {
                let k = sorted.partition_point(|x| x.total_cmp(&log_p).is_gt());
                adj[k.min(adj.len() - 1)]
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// R's pnorm(-a), to 16 significant digits.
    const UPPER: [(f64, f64); 7] = [
        (0.0, 0.5),
        (1.0, 0.1586552539314571),
        (1.959963984540054, 0.025),
        (2.0, 0.02275013194817921),
        (3.0, 0.001349898031630095),
        (5.0, 2.866515718791939e-7),
        (10.0, 7.619853024160527e-24),
    ];

    #[test]
    fn upper_tail_matches_known_values() {
        for (a, p) in UPPER {
            let got = ln_upper(a).exp();
            assert!((got / p - 1.0).abs() < 1e-12, "{a}: {got} vs {p}");
            let low = ln_upper(-a).exp();
            assert!((low - (1.0 - p)).abs() < 1e-15, "{a}: {low}");
        }
    }

    #[test]
    fn shares_of_a_normal_per_tail() {
        // 2 pnorm(-2), pnorm(-3) and 2 pnorm(-4).
        let close = |a: f64, b: f64| (a / b - 1.0).abs() < 1e-12;
        assert!(close(Tail::Both.share(2.0), 0.04550026389635841));
        assert!(close(Tail::Right.share(3.0), 0.001349898031630095));
        assert!(close(Tail::Left.share(3.0), 0.001349898031630095));
        assert!(close(Tail::Both.share(4.0), 6.334248366623984e-5));
    }

    #[test]
    fn both_methods_agree_where_they_meet_and_far_out() {
        // The series and the continued fraction on either side of 2.5.
        for a in [2.0, 2.4999, 2.5, 3.0, 4.0] {
            let series = (0.5 * (1.0 - erf_series(a / std::f64::consts::SQRT_2))).ln();
            assert!((series - ln_upper_cf(a)).abs() < 1e-11, "{a}");
        }
        // Far out, the asymptotic series: φ(a)/a (1 - 1/a² + 3/a⁴ - 15/a⁶).
        for a in [40.0f64, 100.0, 1e4] {
            let s = 1.0 - 1.0 / (a * a) + 3.0 / a.powi(4) - 15.0 / a.powi(6);
            let want = -0.5 * a * a - 0.5 * (2.0 * PI).ln() - a.ln() + s.ln();
            assert!((ln_upper(a) - want).abs() < 1e-9 * want.abs(), "{a}");
        }
        // Where rehh's p underflows, the value stays finite: 2 P(Z ≥ 40) is
        // about 7.3e-350.
        let lp = Tail::Both.log_p(40.0);
        assert!((lp - 349.136).abs() < 1e-3, "{lp}");
    }

    #[test]
    fn tails_as_rehh() {
        let z = 1.959963984540054;
        let close = |a: f64, b: f64| (a - b).abs() < 1e-12;
        assert!(close(Tail::Both.log_p(z), -(0.05f64).log10()));
        assert!(close(Tail::Both.log_p(-z), -(0.05f64).log10()));
        assert!(close(Tail::Right.log_p(z), -(0.025f64).log10()));
        assert!(close(Tail::Left.log_p(-z), -(0.025f64).log10()));
        assert!(close(Tail::Right.log_p(-z), -(0.975f64).log10()));
        assert_eq!(Tail::Both.log_p(0.0).to_bits(), 0.0f64.to_bits());
        assert!(Tail::Both.log_p(f64::NAN).is_nan());
    }

    /// R's p.adjust, directly on p-values.
    fn p_adjust(p: &[f64], bh: bool) -> Vec<f64> {
        let m = p.len() as f64;
        if !bh {
            return p.iter().map(|x| (x * m).min(1.0)).collect();
        }
        let mut order: Vec<usize> = (0..p.len()).collect();
        order.sort_by(|&a, &b| p[b].total_cmp(&p[a]));
        let mut out = vec![0.0; p.len()];
        let mut best = f64::INFINITY;
        for (r, &i) in order.iter().enumerate() {
            let j = p.len() - r;
            best = best.min(m / j as f64 * p[i]);
            out[i] = best.min(1.0);
        }
        out
    }

    #[test]
    fn adjustments_match_p_adjust() {
        // Ties, p = 1, and a NaN left out of the count.
        let p: [f64; 8] = [0.01, 0.04, 0.03, 0.04, 0.5, 1.0, 0.001, 0.2];
        let mut log_p: Vec<f64> = p.iter().map(|x| -x.log10()).collect();
        log_p.push(f64::NAN);
        for (adjust, bh) in [(Adjust::Bonferroni, false), (Adjust::Bh, true)] {
            let t = adjust.table(log_p.clone());
            let want = p_adjust(&p, bh);
            for (lp, w) in log_p.iter().zip(&want) {
                let got = t.get(*lp);
                assert!(
                    (got - -w.log10()).abs() < 1e-12,
                    "{adjust:?} {lp}: {got} vs {w}"
                );
                assert!(got >= 0.0 && got.is_sign_positive());
            }
            assert!(t.get(f64::NAN).is_nan());
        }
    }
}
