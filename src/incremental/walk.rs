//! The split walk: which cores lose pairs at a step, and the ends of the
//! families that split (see the module doc of `incremental`).

/// Every split at a step: `f(c, left, right)` for each core `c` in
/// `lo ..= top` whose family `[left, right)` of the previous order (before
/// `commit`) contains a change boundary. Each split is visited once: boundary
/// i owns the cores from d[i] up to its link with the previous boundary
/// (the largest d between them) minus one (see the module doc).
///
/// The team repeats this rule in `team::Shared::phase3_split`, over each
/// thread's block of boundaries; keep the two alike. Shared: boundary i
/// owns `lo.max(d[i]) ..= top.min(link - 1)`, nothing if `link == 0`, up
/// to `top` if it is the first boundary of the step; `left` and `right`
/// start at `i - 1` and `i + 1` and only move outward as the core rises.
/// The team's differs in: the previous boundary of a block's first comes
/// from the earlier threads' change lists; the walks are `reach_left_big`
/// / `reach_right_big`; splits are gathered per core in the thread's ring
/// and flushed once, not handed to a callback. Not merged: this is the
/// hottest loop, and the team's bookkeeping would need hooks in it. The
/// tests `team::tests::teams_equal_one_thread` and
/// `every_engine_on_teams_equals_one_thread` fail if the two disagree.
#[inline(always)]
pub(super) fn for_each_split(
    d: &[u32],
    m: usize,
    changes: &[u32],
    lo: usize,
    top: usize,
    mut f: impl FnMut(usize, usize, usize),
) {
    let mut before: Option<usize> = None;
    for &i in changes.iter() {
        let i = i as usize;
        // The cores that boundary i owns.
        let first = lo.max(d[i] as usize);
        let last = match before {
            None => top,
            Some(b) => {
                let link = d[b..=i].iter().copied().max().unwrap() as usize;
                if link == 0 {
                    before = Some(i);
                    continue;
                }
                top.min(link - 1)
            }
        };
        before = Some(i);
        // Family ends at threshold c: the nearest boundaries with d > c.
        let (mut left, mut right) = (i - 1, i + 1);
        for c in first..=last.min(top) {
            left = reach_left(d, left, c as u32);
            right = reach_right(d, right, m, c as u32);
            f(c, left, right);
        }
    }
}

/// Entries per block of the outward walks: blocks are tested whole, with a
/// branch-free fold the compiler vectorises, because walks are long (~800
/// entries per split at 1M haplotypes).
const BLOCK: usize = 16;

/// The largest `j <= from` with `j == 0` or `d[j] > c`. Short walks (small
/// panels) end within the first `BLOCK` scalar steps; only longer ones go on
/// by blocks.
#[inline(always)]
pub(crate) fn reach_left(d: &[u32], mut j: usize, c: u32) -> usize {
    let near = j.saturating_sub(BLOCK);
    while j > near && d[j] <= c {
        j -= 1;
    }
    if j > near || j == 0 {
        return j;
    }
    while j >= BLOCK {
        let block: &[u32; BLOCK] = d[j + 1 - BLOCK..=j].try_into().unwrap();
        if block.iter().fold(false, |any, &x| any | (x > c)) {
            break;
        }
        j -= BLOCK;
    }
    while j > 0 && d[j] <= c {
        j -= 1;
    }
    j
}

/// The smallest `j >= from` with `j == m` or `d[j] > c`, as `reach_left`.
#[inline(always)]
pub(crate) fn reach_right(d: &[u32], mut j: usize, m: usize, c: u32) -> usize {
    let near = (j + BLOCK).min(m);
    while j < near && d[j] <= c {
        j += 1;
    }
    if j < near || j == m {
        return j;
    }
    while j + BLOCK <= m {
        let block: &[u32; BLOCK] = d[j..j + BLOCK].try_into().unwrap();
        if block.iter().fold(false, |any, &x| any | (x > c)) {
            break;
        }
        j += BLOCK;
    }
    while j < m && d[j] <= c {
        j += 1;
    }
    j
}

/// Entries per block of `big_maxima`: a walk passes such a block, aligned,
/// with one comparison once it is far from its start.
pub(crate) const BIG: usize = 64;

/// The largest `d` of each whole block of `BIG` entries.
pub(crate) fn big_maxima(d: &[u32], out: &mut [u32]) {
    for (o, b) in out.iter_mut().zip(d.as_chunks::<BIG>().0) {
        *o = b.iter().copied().fold(0, u32::max);
    }
}

/// `reach_left` with `big = big_maxima(d)`, for the team (src/team.rs),
/// where the longest walk of a step is its critical path. The one-thread
/// engines keep `reach_left`: there the maxima pass and the extra branches
/// cost more than they save on short families (chicken scan +8.6%,
/// m100k-10 +3.5%, m1-1 unchanged).
///
/// The largest `j <= from` with `j == 0` or `d[j] > c`. Short walks (small panels) end within the first `BLOCK`
/// scalar steps; longer ones go on by aligned blocks of `BLOCK`, and by
/// blocks of `BIG` where `big` shows none of their entries exceeds `c`.
#[inline(always)]
pub(crate) fn reach_left_big(d: &[u32], big: &[u32], mut j: usize, c: u32) -> usize {
    let near = j.saturating_sub(BLOCK);
    while j > near && d[j] <= c {
        j -= 1;
    }
    if j > near || j == 0 {
        return j;
    }
    // Entries above j are <= c; d[j] is not yet tested.
    loop {
        let end = j + 1;
        if end.is_multiple_of(BIG) && big[end / BIG - 1] <= c {
            if end == BIG {
                return 0;
            }
            j -= BIG;
            continue;
        }
        if end.is_multiple_of(BLOCK) {
            let block: &[u32; BLOCK] = d[end - BLOCK..end].try_into().unwrap();
            if !block.iter().fold(false, |any, &x| any | (x > c)) {
                if end == BLOCK {
                    return 0;
                }
                j -= BLOCK;
                continue;
            }
        }
        if j == 0 || d[j] > c {
            return j;
        }
        j -= 1;
    }
}

/// The smallest `j >= from` with `j == m` or `d[j] > c`, as `reach_left_big`.
#[inline(always)]
pub(crate) fn reach_right_big(d: &[u32], big: &[u32], mut j: usize, m: usize, c: u32) -> usize {
    let near = (j + BLOCK).min(m);
    while j < near && d[j] <= c {
        j += 1;
    }
    if j < near || j == m {
        return j;
    }
    loop {
        if j == m {
            return m;
        }
        if j.is_multiple_of(BIG) && j + BIG <= m && big[j / BIG] <= c {
            j += BIG;
            continue;
        }
        if j.is_multiple_of(BLOCK) && j + BLOCK <= m {
            let block: &[u32; BLOCK] = d[j..j + BLOCK].try_into().unwrap();
            if !block.iter().fold(false, |any, &x| any | (x > c)) {
                j += BLOCK;
                continue;
            }
        }
        if d[j] > c {
            return j;
        }
        j += 1;
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn walks_match_a_scalar_scan() {
        // Runs of small d with a few large entries, every start and
        // threshold, lengths around the block sizes.
        let mut rng = crate::testutil::Rng(7);
        for m in [1usize, 15, 16, 17, 63, 64, 65, 200, 1000] {
            let d: Vec<u32> = (0..m)
                .map(|_| {
                    if rng.next().is_multiple_of(37) {
                        50 + (rng.next() % 50) as u32
                    } else {
                        (rng.next() % 40) as u32
                    }
                })
                .collect();
            let mut big = vec![0; m / super::BIG];
            super::big_maxima(&d, &mut big);
            for c in [0u32, 10, 39, 60, 99, 200] {
                for from in 0..m {
                    let left = (0..=from).rev().find(|&j| j == 0 || d[j] > c).unwrap();
                    assert_eq!(
                        super::reach_left_big(&d, &big, from, c),
                        left,
                        "m {m} c {c} from {from}"
                    );
                    assert_eq!(super::reach_left(&d, from, c), left);
                    let right = (from..=m).find(|&j| j == m || d[j] > c).unwrap();
                    assert_eq!(
                        super::reach_right_big(&d, &big, from, m, c),
                        right,
                        "m {m} c {c} from {from}"
                    );
                    assert_eq!(super::reach_right(&d, from, m, c), right);
                }
            }
        }
    }
}
