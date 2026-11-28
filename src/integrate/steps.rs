//! Step lengths and their prefix sums, shared by every lazy integrator.

/// Step lengths along one scan direction, and their prefix sums, for lazy
/// integration (docs/algorithm.md). `step(k)` is the step from step k-1 to
/// k exactly as `Distance::step` gives it; the prefix is a double-double, so a
/// span of a few steps late on a long chromosome loses nothing to
/// cancellation. Every core shares it: a step's length does not depend on the
/// core (each core moves from the previous site to this one, frozen or not).
pub struct Steps {
    dist: Vec<f64>,
    hi: Vec<f64>,
    lo: Vec<f64>,
    /// Steps that are barriers (--max-gap), as a running count; empty for
    /// integrators without them.
    barriers: Vec<u32>,
}

impl Steps {
    pub fn with_capacity(n: usize) -> Steps {
        Steps {
            dist: Vec::with_capacity(n),
            hi: Vec::with_capacity(n),
            lo: Vec::with_capacity(n),
            barriers: Vec::new(),
        }
    }

    /// Record whether the step just pushed is a barrier.
    pub fn push_barrier(&mut self, barrier: bool) {
        let before = self.barriers.last().copied().unwrap_or(0);
        self.barriers.push(before + barrier as u32);
    }

    /// Whether any of steps `a+1 ..= b` is a barrier.
    #[inline]
    pub fn barrier_in(&self, a: usize, b: usize) -> bool {
        a < b && self.barriers[b] != self.barriers[a]
    }

    /// The next step's length (0 for step 0, which has no step before it).
    pub fn push(&mut self, d: f64) {
        let (h, l) = match (self.hi.last(), self.lo.last()) {
            (Some(&h), Some(&l)) => (h, l),
            _ => (0.0, 0.0),
        };
        let (s, e) = two_sum(h, d);
        let (s, e) = fast_two_sum(s, e + l);
        self.dist.push(d);
        self.hi.push(s);
        self.lo.push(e);
    }

    /// The length of step `k`.
    #[inline]
    pub fn step(&self, k: usize) -> f64 {
        self.dist[k]
    }

    /// Total length of steps `a+1 ..= b`.
    #[inline]
    pub fn span(&self, a: usize, b: usize) -> f64 {
        if a >= b {
            return 0.0;
        }
        let (s, e) = two_sum(self.hi[b], -self.hi[a]);
        s + (e + (self.lo[b] - self.lo[a]))
    }
}

/// a + b = s + e exactly (Knuth).
#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

/// a + b = s + e exactly, for |a| >= |b|.
#[inline]
fn fast_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    (s, b - (s - a))
}
