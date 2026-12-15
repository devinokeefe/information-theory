"""Three-pair scalar slot codes over F_7 for a=4, k=1.

Enumerate the non-graph codes for each of two sign patterns. Compute
mask multiplicities by intersection and sum dimensions, then compare
the dimension formula with constraint matrices for each code and each
attained pair of dimension classes.
"""

from collections import Counter
from itertools import product
import numpy as np
from field7 import P, rank, eye, zero, eliminate
from mask_check import pair_excess, toy_residual
from slot_check import batchrank, conditional_sets


def intersections(mask, ann):
    """Counts with one mask fixed, and representatives as mask indices."""
    # Both mask symmetries are transitive on pairs of prescribed
    # intersection dimension for a=4. Enumerate all third masks.
    n = len(mask)
    pair = 2 - batchrank(ann @ mask[0])
    reps = {2: {}, 3: {}}
    counts = {2: Counter(), 3: Counter()}
    for r, w in Counter(pair.tolist()).items():
        i = np.flatnonzero(pair == r)[0]
        reps[2][r, r] = [0, i]
        counts[2][r, r] = w

        def rep(m):
            return np.broadcast_to(m, (n,) + m.shape)

        p = 4 - batchrank(np.concatenate([rep(ann[0]), rep(ann[i]), ann], axis=1))
        s = 4 - batchrank(np.concatenate([rep(mask[0]), rep(mask[i]), mask], axis=2))
        for j, tag in enumerate(zip(p.tolist(), s.tolist())):
            counts[3][tag] += w
            reps[3].setdefault(tag, [0, i, j])
    assert sum(counts[2].values()) == n
    assert sum(counts[3].values()) == n * n
    return counts, reps


def lines_and_units(d):
    lines = []
    units = []
    for z in product(range(P), repeat=3):
        w = np.array(z)
        q = w @ d @ w % P
        if q == 1:
            units.append(w)
        if not q and w.any() and w[np.flatnonzero(w)[0]] == 1:
            lines.append(w)
    out = []
    for w in lines:
        u = next(e for e in units if not (w @ d @ e % P))
        out.append((w, u))
    assert len(out) == 8
    return out


def slot_counts(d):
    # Last coordinate sign is +1 or -1, first two fixed positive.
    # For D=(+,+,-), the induced one-dimensional quotient has square norm.
    # For D=(+,+,+), it has nonsquare norm, so choose its negative instead.
    e = d if d[-1, -1] == -1 else -d
    lines = lines_and_units(e)
    seen = set()
    count = Counter()
    checks = []
    for (x, u), (y, v), t in product(lines, lines, [1, -1]):
        c = np.block([[x, np.zeros(3, int)], [np.zeros(3, int), y], [u, t * v]])
        j = np.block([[d, zero(3, 3)], [zero(3, 3), -d]])
        assert rank(c) == 3 and not np.any((c @ j @ c.T) % P)
        key = eliminate(c)[0].tobytes()
        assert key not in seen
        seen.add(key)
        tag = (int(np.count_nonzero(x)), int(np.count_nonzero(y)))
        count[tag] += 1
        checks.append((tag, c))
    assert len(seen) == 128
    return count, checks


def excess(p, s, b, c):
    h = 2 + s - p
    return 4 * p + h * (2 + c) + (4 - h) * b - 12


def direct(c, tag, ru, rv, ca, cb):
    """Compare all pairs of attained (intersection, codimension of sum) classes."""
    sa, sb = tag
    grid = list(product(ru[sa], rv[sb]))
    ix = np.zeros((len(grid), 6), dtype=np.int64)
    ix[:, np.flatnonzero(c[0])] = [ru[sa][a] for a, b in grid]
    ix[:, np.flatnonzero(c[1])] = [rv[sb][b] for a, b in grid]
    rows = [np.kron(c[:, j], (ca if j < 3 else cb)[ix[:, j]]) for j in range(6)]
    # There are 48 unknowns and the benchmark dimension is 12.
    actual = 36 - batchrank(np.concatenate(rows, axis=1))
    expected = np.array([excess(*a, *b) for a, b in grid])
    np.testing.assert_array_equal(actual, expected)
    return len(grid)


def run():
    u, v, ua, va = conditional_sets()
    da, ru = intersections(u, ua)
    db, rv = intersections(v, va)
    ca, cb = np.kron(ua, eye(4)), np.kron(eye(4), va)
    total = 0
    print("signs | support sizes | codes | exact moment gap")
    for sign in (1, -1):
        counts, checks = slot_counts(np.diag([1, 1, sign]))
        for tag, c in checks:
            total += direct(c, tag, ru, rv, ca, cb)
        for sa, sb in sorted(counts):
            hist = Counter()
            for a, b in product(da[sa], db[sb]):
                hist[excess(*a, *b)] += da[sa][a] * db[sb][b]
            assert sum(hist.values()) == len(u) ** (sa - 1) * len(v) ** (sb - 1)
            value = toy_residual(hist)
            assert (value > 0) == (sa == sb == 2)
            if sa == sb == 2:
                assert hist == pair_excess(4, 1)[0]
            signs = "+++" if sign == 1 else "++-"
            print(signs, "|", sa, sb, "|", counts[sa, sb], "|", value)
    print("direct rank comparisons", total)


if __name__ == "__main__":
    run()
