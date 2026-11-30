"""Deterministic, group-blocked physical-space graphs and sparse autocorrelation."""
import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree
import hashlib
import json


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=str, allow_nan=False).encode()).hexdigest()


def neighbors(coords, ids, groups, k):
    """Find neighbors within each section, breaking distance ties by observation ID."""
    result = [[] for _ in ids]
    for group in sorted(set(groups)):
        pos = np.flatnonzero(np.asarray(groups) == group)
        order = sorted(pos, key=lambda i: str(ids[i]))
        pos = np.asarray(order)
        n, kk = len(pos), min(k, len(pos) - 1)
        if kk < 1:
            continue
        xy = np.asarray(coords)[pos]
        tree = cKDTree(xy)
        distances, _ = tree.query(xy, k=kk + 1)
        for j, p in enumerate(pos):
            radius = np.nextafter(float(distances[j, -1]), np.inf)
            candidates = tree.query_ball_point(xy[j], radius)
            ranked = sorted((q for q in candidates if q != j),
                            key=lambda q: (float(np.sum((xy[q] - xy[j]) ** 2)), str(ids[pos[q]])))
            result[p] = pos[np.asarray(ranked[:kk], dtype=int)].tolist()
    return result


def graph(coords, ids, groups, k=6, row_normalize=False):
    nn = neighbors(coords, ids, groups, k)
    rows = np.repeat(np.arange(len(ids)), [len(x) for x in nn])
    cols = np.asarray([j for x in nn for j in x], dtype=int)
    w = sparse.csr_matrix((np.ones(len(cols)), (rows, cols)), shape=(len(ids), len(ids)))
    w = w.maximum(w.T)
    if row_normalize:
        totals = np.asarray(w.sum(axis=1)).ravel()
        inv = np.divide(1., totals, out=np.zeros_like(totals), where=totals > 0)
        w = sparse.diags(inv) @ w
    return w.tocsr()


def autocorrelation(X, w, block_size=128):
    """Moran I and Geary C, identical weights for both; no permutations."""
    n, p = X.shape
    s0 = float(w.sum())
    I, C = np.full(p, np.nan), np.full(p, np.nan)
    if n < 2 or s0 <= 0:
        return I, C
    row = np.asarray(w.sum(axis=1)).ravel()
    col = np.asarray(w.sum(axis=0)).ravel()
    for start in range(0, p, block_size):
        stop = min(p, start + block_size)
        x = X[:, start:stop]
        x = x.toarray() if sparse.issparse(x) else np.asarray(x)
        x = x.astype(float)
        z = x - x.mean(axis=0)
        den = np.sum(z * z, axis=0)
        # Mean summation may leave a tiny nonzero residual even for identical
        # floating-point entries. Such a gene is still exactly constant.
        good = np.isfinite(den) & (den > 0) & (np.max(x, axis=0) > np.min(x, axis=0))
        wz = w @ z
        num = np.sum(z * wz, axis=0)
        diff = np.sum((row + col)[:, None] * z * z, axis=0) - 2 * num
        ii, cc = np.full(stop-start, np.nan), np.full(stop-start, np.nan)
        ii[good] = n / s0 * num[good] / den[good]
        cc[good] = (n - 1) / (2*s0) * np.maximum(diff[good], 0) / den[good]
        I[start:stop], C[start:stop] = ii, cc
    return I, C


def shared_samples(ids, coords, groups, n_take, repeats=5, seed=0):
    """Sample the same spatial strata for methods evaluated on the same observations."""
    if len(ids) <= n_take:
        return [np.arange(len(ids))]
    # Order observations by section, coordinates and ID before forming strata.
    order = np.asarray(sorted(range(len(ids)), key=lambda i: (
        str(groups[i]), *(tuple(coords[i]) if coords is not None else ()), str(ids[i]))))
    bins = np.array_split(order, n_take)
    cohort = digest(sorted(map(str, ids)))
    out = []
    for r in range(repeats):
        rng = np.random.default_rng(int(digest([cohort, seed, r])[:16], 16))
        out.append(np.sort(np.asarray([rng.choice(b) for b in bins])))
    return out
