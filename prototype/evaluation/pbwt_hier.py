"""The PBWT hierarchy of every core site, vectorised over cores, and the
statistics read from it (research.md 3.48).

At a core the sorted order and the divergence array of one direction are a
binary hierarchy: neighbours i, i+1 separate at X_i, the distance to their
first mismatch. Cutting every X_i <= x gives the families at distance x, so
k(x) = 1 + #{X_i <= x} families. Merging from the largest X down gives the
pair counts, hence EHH as a function of k ("the clock") instead of x."""
import numpy as np
from scipy.stats import beta

HALF = 250_000
REACH = 1_700_000


def pbwt(G, want):
    """States after site k for every k in `want` (a, d); d[i] = first site from
    which a[i-1] and a[i] agree up to k (Durbin 2014, Algorithm 2)."""
    n, m = G.shape
    a = np.arange(m)
    d = np.zeros(m, np.int64)
    out = {-1: (a.copy(), d.copy())}
    want = set(int(w) for w in want)
    for k in range(max(want) + 1 if want else 0):
        g = G[k][a] != 0
        z, o = np.flatnonzero(~g), np.flatnonzero(g)
        if len(z) and len(o):
            dz = np.maximum.reduceat(d[:z[-1] + 1], np.concatenate([[0], z[:-1] + 1]))
            do = np.maximum.reduceat(d[:o[-1] + 1], np.concatenate([[0], o[:-1] + 1]))
            dz[0] = do[0] = k + 1
            a = np.concatenate([a[z], a[o]])
            d = np.concatenate([dz, do])
        d[0] = k + 1
        if k in want:
            out[k] = (a.copy(), d.copy())
    return out


def side(pos, G, cores):
    """(order, X) before the core and (order, X) with the core's own allele as
    the first key; X (C, M-1): distance to the first mismatch, bp."""
    st = pbwt(G, np.concatenate([cores - 1, cores]))
    C, m = len(cores), G.shape[1]
    A0, X0 = np.empty((C, m), np.int64), np.empty((C, m - 1))
    A1, X1 = np.empty((C, m), np.int64), np.empty((C, m - 1))
    p = np.concatenate([[pos[0] if len(pos) else 0], pos])  # p[d] = pos[d-1], d = 0: the end
    for j, c in enumerate(cores):
        a, d = st[c - 1]
        A0[j], X0[j] = a, pos[c] - p[d[1:]]
        a, d = st[c]
        A1[j], X1[j] = a, pos[c] - p[d[1:]]
    return A0, np.minimum(X0, REACH), A1, np.minimum(X1, REACH)


def merges(X):
    """Merge from the largest X down. Returns (Xs, loss, small, where): the
    sorted X, the pairs each merge joins, its smaller side, its boundary."""
    C, m1 = X.shape
    m = m1 + 1
    o = np.argsort(-X, axis=1, kind="stable")
    st = np.tile(np.arange(m), (C, 1))
    en = st.copy()
    r = np.arange(C)
    loss, small = np.empty((C, m1)), np.empty((C, m1))
    for j in range(m1):
        b = o[:, j]
        s, e = st[r, b], en[r, b + 1]
        nl, nr = b - s + 1, e - b
        loss[:, j] = nl * nr
        small[:, j] = np.minimum(nl, nr)
        st[r, e] = s
        en[r, s] = e
    return np.take_along_axis(X, o, 1), loss, small, o


def clocks(m):
    ks = [k for k in (3, 5, 8, 12, 20, 32, 50, 80, 125, 200, 320, 500) if k <= m // 2]
    return ks


def labels_at(A, X, k):
    """Family label of every haplotype when there are k families."""
    C, m1 = X.shape
    kth = np.partition(X, k - 2, axis=1)[:, k - 2]
    cut = X <= kth[:, None]
    lab = np.concatenate([np.zeros((C, 1), np.int64), np.cumsum(cut, 1)], 1)
    out = np.empty_like(lab)
    np.put_along_axis(out, A, lab, 1)
    return out


def pairs_both(L, R, w):
    """Pairs of haplotypes with w = 1 in the same family on both sides."""
    C, m = L.shape
    key = (L * m + R) + np.arange(C)[:, None] * (m * m) if C * m * m < 2 ** 62 else None
    key = np.where(w, key, -1)
    s = np.sort(key, 1)
    P = np.zeros(C)
    run = np.ones(C)
    for j in range(1, m):
        same = (s[:, j] == s[:, j - 1]) & (s[:, j] >= 0)
        P += np.where(same, run, 0)
        run = np.where(same, run + 1, 1)
    return P


def sds(pos, G, site, cores_pos, al):
    """Singleton distances (after Field et al. 2016): per haplotype the span
    between its nearest singletons left and right of the core; the log ratio
    of the class means, derived / ancestral."""
    c = G.sum(1)
    one = c == 1
    p, h = pos[one], G[one].argmax(1)
    m = G.shape[1]
    L = np.full((len(cores_pos), m), float(pos[0]))
    U = np.full((len(cores_pos), m), float(pos[-1]))
    for x in range(m):
        q = p[h == x]
        if len(q):
            i = np.searchsorted(q, cores_pos)
            L[:, x] = np.where(i > 0, q[np.maximum(i - 1, 0)], pos[0])
            U[:, x] = np.where(i < len(q), q[np.minimum(i, len(q) - 1)], pos[-1])
    s = U - L
    f = al.sum(1)
    return np.log((s * al).sum(1) / f) - np.log((s * ~al).sum(1) / (m - f)), np.log(s.mean(1))


def stats(pos, G, site):
    """{name: per-core array} for the loci within HALF of `site`."""
    keep = np.abs(pos - site) <= HALF + REACH
    pos, G = pos[keep], G[keep]
    n, m = G.shape
    cores = np.flatnonzero(np.abs(pos - site) <= HALF)
    cores = cores[(cores > 0) & (cores < n - 1)]
    out = {"pos": pos[cores]}
    if not len(cores):
        return out
    C = len(cores)
    core_al = G[cores] != 0
    f = core_al.sum(1).astype(float)
    out["dac"] = f
    cm = m * (m - 1) / 2
    ks = clocks(m)
    logk = np.log(np.array(ks, float))
    sides = [side(pos, G, cores), side(-pos[::-1], G[::-1], (n - 1 - cores))]
    acc = {}

    def add(name, v):
        acc.setdefault(name, []).append(v)

    r = np.arange(C)
    for A0, X0, A1, X1 in sides:
        # --- all haplotypes, no alleles
        Xs, loss, small, _ = merges(X0)
        P = np.cumsum(loss, 1)  # after j+1 merges: m-1-j families
        E = P / cm
        # the EHH at k families: index j = m-1-k
        ew = []
        for k in ks:
            v = np.log(np.maximum(E[:, m - 1 - k], 1 / cm) * (k + 1) / 2)
            add(f"ew{k}", v)
            ew.append(v)
        add("ew", np.mean(ew, 0))
        # iHH of all haplotypes with the 0.05 cutoff, and without
        add("ihh1", np.where(E >= 0.05, loss * Xs, 0).sum(1) / cm / 1e6)
        # clock integral: EHH summed over ln k (each split a step of 1/k)
        kk = np.arange(m - 1, 0, -1)
        add("iek", (E / kk).sum(1))
        # --- by core allele
        Xs, loss, small, b = merges(X1)
        cls = np.take_along_axis(np.take_along_axis(core_al, A1, 1), b, 1)
        inner = Xs > 0
        inner &= b != (m - f.astype(int) - 1)[:, None]  # the class boundary
        dD, dA = cls & inner, ~cls & inner
        PD, PA = np.cumsum(loss * dD, 1), np.cumsum(loss * dA, 1)
        kD = f[:, None] - np.cumsum(dD, 1)  # families after j+1 merges
        kA = (m - f)[:, None] - np.cumsum(dA, 1)
        ED = (PD + .5) / (f * (f - 1) / 2 + .5)[:, None]
        EA = (PA + .5) / ((m - f) * (m - f - 1) / 2 + .5)[:, None]
        gr, er = [], []
        for k in ks:
            j = m - 1 - k
            g = np.log(kA[:, j] / (m - f)) - np.log(kD[:, j] / f)
            e = np.log(ED[:, j] / EA[:, j])
            add(f"gr{k}", g)
            add(f"er{k}", e)
            gr.append(g)
            er.append(e)
        add("gr", np.mean(gr, 0))
        add("er", np.mean(er, 0))
        # Relate-type tail: when the derived class last has q families, k in all.
        for q in (1, 2, 4, 8):
            hit = kD <= q  # first merge after which the class has q families
            j = np.where(hit.any(1), hit.argmax(1), m - 2)
            kt = (kD + kA)[r, j]
            p = beta.logsf(np.minimum(f / m, 1 - 1e-9), q, np.maximum(kt - q, 1e-3))
            add(f"rel{q}", -p)
        for nm, dd, EE in (("D", dD, ED), ("A", dA, EA)):
            add("ihh" + nm, np.where(EE >= 0.05, loss * Xs * dd, 0).sum(1))
        # tips: each haplotype's longest match with any other
        t = np.maximum(np.concatenate([np.zeros((C, 1)), X0], 1), np.concatenate([X0, np.zeros((C, 1))], 1))
        T = np.empty((C, m))
        np.put_along_axis(T, A0, t, 1)
        add("_tip", T)
    for k, v in acc.items():
        if k == "_tip":
            T = v[0] + v[1]
            tD = (T * core_al).sum(1) / f
            tA = (T * ~core_al).sum(1) / (m - f)
            out["tip"] = np.log(tD / tA)
            out["tipall"] = np.log(T.mean(1))
            # tip against the median pair: recent against deep, per locus
        elif k in ("ihhD", "ihhA"):
            out[k] = v[0] + v[1]
        else:
            out[k] = v[0] + v[1]
    out["pihs"] = np.log(np.maximum(out.pop("ihhD"), 1) / np.maximum(out.pop("ihhA"), 1))
    # --- both sides at once, at the same clock
    for k in [k for k in ks if k in (5, 12, 32, 125)]:
        L = labels_at(sides[0][0], sides[0][1], k)
        R = labels_at(sides[1][0], sides[1][1], k)
        P = pairs_both(L, R, np.ones_like(core_al))
        PDb = pairs_both(L, R, core_al)
        PAb = pairs_both(L, R, ~core_al)
        out[f"two{k}"] = np.log((P + .5) / cm)
        out[f"twoR{k}"] = np.log((PDb + .5) / (f * (f - 1) / 2 + .5)) - np.log((PAb + .5) / ((m - f) * (m - f - 1) / 2 + .5))
    return out


def brute(pos, G, c):
    """k(x) and pairs of the left side by direct comparison, for the test."""
    m = G.shape[1]
    out = []
    for s in range(c - 1, -1, -1):
        _, cnt = np.unique(G[s:c].T, axis=0, return_counts=True)
        out.append((pos[c] - pos[s], len(cnt), int((cnt * (cnt - 1) / 2).sum())))
    return out


def test():
    rng = np.random.default_rng(1)
    G = (rng.random((60, 24)) < rng.uniform(.1, .5, (60, 1))).astype(np.uint8)
    G[:, 5:12] = G[:, 5:6]  # a clade
    pos = np.sort(rng.choice(10_000, 60, replace=False)).astype(np.int64)
    cores = np.array([20, 30, 59])
    A0, X0, A1, X1 = side(pos, G, cores)
    Xs, loss, *_ = merges(X0)
    P = np.cumsum(loss, 1)
    for j, c in enumerate(cores):
        for x, k, p in brute(pos, G, c)[:-1]:
            assert 1 + (X0[j] <= x).sum() == k
            nm = 24 - k
            assert (P[j, nm - 1] if nm else 0) == p, (x, k, p)
    print("hierarchy equals brute force")


if __name__ == "__main__":
    test()
