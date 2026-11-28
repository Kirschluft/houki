"""Join houki and selscan iHS output on position and report discrepancies."""

from __future__ import annotations

import sys


def load(path):
    rows = {}
    with open(path) as fh:
        header = fh.readline().split()
        ix = {name: i for i, name in enumerate(header)}
        for line in fh:
            f = line.split()
            rows[int(f[ix["pos"]])] = {
                k: float(f[ix[k]])
                for k in ("freq", "ihh1", "ihh0", "ihs", "ihh1_left", "ihh1_right")
            }
    return rows


def main() -> int:
    a = load(sys.argv[1])  # houki
    b = load(sys.argv[2])  # selscan

    common = sorted(set(a) & set(b))
    print(f"houki loci: {len(a)}   selscan loci: {len(b)}   shared: {len(common)}")
    print(f"houki-only: {len(set(a)-set(b))}   selscan-only: {len(set(b)-set(a))}")
    if not common:
        return 1

    # Frequency must agree exactly: a mismatch means the panels differ.
    freq_bad = [p for p in common if abs(a[p]["freq"] - b[p]["freq"]) > 1e-6]
    print(f"freq mismatches: {len(freq_bad)}")
    if freq_bad:
        p = freq_bad[0]
        print(f"  e.g. pos {p}: houki {a[p]['freq']} vs selscan {b[p]['freq']}")

    for key in ("ihh1", "ihh0", "ihs", "ihh1_left", "ihh1_right"):
        diffs = []
        for p in common:
            x, y = a[p][key], b[p][key]
            denom = max(abs(x), abs(y), 1e-12)
            diffs.append((abs(x - y) / denom, p, x, y))
        diffs.sort()
        rel = [d[0] for d in diffs]
        n = len(rel)
        within = sum(1 for r in rel if r < 0.01)
        print(
            f"{key:11s} median rel {rel[n//2]:.2e}  "
            f"p99 {rel[int(n*0.99)]:.2e}  max {rel[-1]:.2e}  "
            f"within 1%: {within}/{n} ({100*within/n:.1f}%)"
        )
        if rel[-1] > 0.01:
            _, p, x, y = diffs[-1]
            print(f"            worst pos {p}: houki {x:.6g} vs selscan {y:.6g}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
