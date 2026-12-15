"""Conditioned stabilizer examples and controls for Sections 9, 14 and 15.

All vector spaces here use a=4, k=1. This finite model has theta=1 and
falls outside the sequence k=a^4. The product-form control additionally
violates the required radical estimate. Sampled cases are identified in
the output separately from the exact counts.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

import numpy as np

from field7 import (
    P,
    eye,
    zero,
    sym,
    rank,
    inv,
    kernel as ker,
    block,
    basis,
    equal,
    eliminate,
)
from mask_check import pair_excess, toy_residual

RNG = np.random.default_rng(15031902)
INV = np.array([0] + [pow(i, -1, P) for i in range(1, P)], dtype=np.int64)


def batchrank(a):
    """Independent row elimination for a batch of rectangular matrices."""
    a = a.copy() % P
    n, rows, cols = a.shape
    r = np.zeros(n, dtype=np.int64)
    for j in range(cols):
        live = (np.arange(rows)[None, :] >= r[:, None]) & (a[:, :, j] != 0)
        good = np.flatnonzero(live.any(1))
        if not len(good):
            continue
        piv = live[good].argmax(1)
        rr = r[good]
        a[good, piv], a[good, rr] = a[good, rr], a[good, piv]
        pr = a[good, rr, j:] * INV[a[good, rr, j]][:, None] % P
        factors = a[good, :, j].copy()
        factors[np.arange(len(good)), rr] = 0
        a[good, :, j:] = (a[good, :, j:] - factors[:, :, None] * pr[:, None, :]) % P
        r[good] += 1
    return r


def planes():
    # Inclusion bases. Z is spanned by the last two coordinate vectors.
    for c1, c2 in combinations(range(4), 2):
        free = [(i, j) for j, c in enumerate((c1, c2)) for i in range(c + 1, 4) if i != c2]
        for val in product(range(P), repeat=len(free)):
            a = eye(4)[:, [c1, c2]].copy()
            for ij, t in zip(free, val):
                a[ij] = t
            yield a


def conditional_sets():
    vs = np.stack(list(planes()))
    us = vs[: P**4]
    assert len(vs) == (P * P + 1) * (P * P + P + 1)
    assert np.all(us[:, :2] == eye(2))
    vu = np.stack([ker(x.T).T for x in vs])
    ua = vu[: len(us)]
    return us, vs, ua, vu


def two_slots(us, vs, ua, va):
    """Compare the two count formulas with direct ranks in each intersection class."""
    row_dim = 2 - batchrank(ua @ us[0])
    col_dim = 2 - batchrank(va @ vs[0])
    rows = Counter(row_dim.tolist())
    cols = Counter(col_dim.tolist())
    assert rows == {0: 2016, 1: 384, 2: 1}
    assert cols == {0: 2401, 1: 448, 2: 1}

    matrices = {}
    for sign in (1, -1):
        d = np.diag([1, sign])
        group = []
        for entries in product(range(P), repeat=4):
            t = np.array(entries, dtype=np.int64).reshape(2, 2)
            if not np.any((t.T @ d @ t - d) % P):
                group.append(t)
        dense = sum(np.count_nonzero(t) == 4 for t in group)
        assert (len(group), dense) == ((16, 8) if sign == 1 else (12, 8))
        matrices[sign] = group
        print("two slots, relative sign", sign, "isometries", len(group), "dense", dense)

    side, dense = Counter(), Counter()
    cases = 0
    for r, s in product(range(3), repeat=2):
        i = np.flatnonzero(row_dim == r)[0]
        j = np.flatnonzero(col_dim == s)[0]
        weight = rows[r] * cols[s]
        # Independent diagonals among the two A slots and the two B slots.
        a = np.vstack([np.kron(u, eye(4)) for u in (ua[0], ua[i])])
        b = np.vstack([np.kron(eye(4), v) for v in (va[0], va[j])])
        gap = 24 - rank(a) - rank(b)
        assert gap == 4 * (r + s) - 8
        side[gap] += weight
        # For a graph it suffices to restrict the input before imposing B.
        a = block(np.kron(us[0], eye(4)), np.kron(us[i], eye(4)))
        b = block(np.kron(eye(4), va[0]), np.kron(eye(4), va[j]))
        expected = -2 * (2 - r) * (2 - s)
        dense[expected] += weight
        for group in matrices.values():
            for t in group:
                nnz = np.count_nonzero(t)
                assert nnz in (2, 4)
                actual = 8 - rank(b @ np.kron(t, eye(16)) @ a)
                assert actual == (0 if nnz == 2 else expected)
                cases += 1
    assert (side, dense) == pair_excess(4, 1)
    print("direct two-slot graph cases", cases)
    print("same-side counts", dict(sorted(side.items())))


def constructed_pair():
    """Use the Section 30 formula and its four invertibility tests."""
    t = sym(4)
    for _ in range(1000):
        common = RNG.integers(P, size=(8, 8))
        if rank(common) == 8:
            break
    else:
        raise AssertionError("No invertible common basis change found.")
    change = np.kron(eye(2), common)
    jc = np.block([[-2 * t, 2 * eye(4)], [-2 * eye(4), zero(4, 4)]])
    jstar = sym(8)
    big = block(jc, jstar)

    def arm():
        for _ in range(1000):
            k = RNG.integers(P, size=(4, 4))
            k = (k - k.T) % P
            s = RNG.integers(P, size=(4, 4))
            s = (s + s.T) % P
            d = (INV[2] * eye(4) + INV[4] * t @ k + t @ s) % P
            b = np.block([[zero(4, 4), inv(t)], [INV[2] * t, d]]) % P
            b1 = (2 * eye(4) + INV[2] * k @ t - 2 * s @ t) % P
            if any(rank(x) != len(x) for x in [k, eye(8) - b, b1, b1 + 4 * eye(4)]):
                continue
            transform = np.block([[eye(8), b], [eye(8), eye(8)]])
            j = (transform.T @ big @ transform) % P
            assert rank(j) == 16 and not np.any((j + j.T) % P)
            return j
        raise AssertionError("No arm passed the four local conditions.")

    j1, j2 = arm(), arm()
    # Change from row-major physical labels to (x_1,x_2,y_1,y_2).
    perm = eye(16)[[4 * i + j for jj in [0, 2] for i in range(4) for j in (jj, jj + 1)]]
    change = change @ perm % P
    return j1, j2, change


def extend_shared(j1, j2, change, sign):
    # The common block H=(x_1,x_2,y_1) is nondegenerate. In the opposite-sign
    # case preserve a Lagrangian inside H and flip its symplectic partners.
    def symplectic_basis(j):
        w = eye(len(j))
        out = []
        while w.shape[1]:
            x = w[:, 0]
            i = np.flatnonzero(x @ j @ w % P)[0]
            y = w[:, i] * INV[x @ j @ w[:, i] % P] % P
            out.extend([x, y])
            w = np.delete(w, [0, i], axis=1)
            w = (w + np.outer(x, y @ j @ w) - np.outer(y, x @ j @ w)) % P
        return np.stack(out, axis=1)

    assert np.array_equal(j1[:12, :12], j2[:12, :12])

    def adapted_basis(j):
        h = j[:12, :12]
        assert rank(h) == 12
        ext = np.vstack([-inv(h) @ j[:12, 12:], eye(4)]) % P
        return (
            np.hstack(
                [
                    eye(16)[:, :12] @ symplectic_basis(h),
                    ext @ symplectic_basis(ext.T @ j @ ext % P),
                ]
            )
            % P
        )

    t = adapted_basis(j2) @ np.diag([1, sign] * 8) @ inv(adapted_basis(j1)) % P
    if sign == 1:
        assert np.array_equal(t[:, :12], eye(16)[:, :12])
    assert not np.any((t.T @ j2 @ t - sign * j1) % P)
    return inv(change) @ t @ change % P


def direct_dimensions(lag, u, v):
    """Compute the retained dimension directly from both constraints."""
    a = np.kron(ker(u.T).T, eye(4))
    b = np.kron(eye(4), ker(v.T).T)
    return lag.shape[1] - rank(np.vstack([a @ lag[:16], b @ lag[16:]])) - 4


def quotient_graph(j, r):
    b = ker(r.T @ j)
    lag = np.block([[b, zero(16, r.shape[1])], [b, r]])
    assert rank(lag) == 16 and not np.any(
        (lag[:16].T @ j @ lag[:16] - lag[16:].T @ j @ lag[16:]) % P
    )
    return lag


def incidence(masks, ann, x, f):
    flags = np.all(ann @ x % P == 0, axis=1), np.all(f @ masks % P == 0, axis=1)
    weights = Counter()
    reps = {}
    for m, tag in zip(masks, zip(*flags)):
        weights[tag] += 1
        reps.setdefault(tag, m)
    return weights, reps


def rank_one(us, vs, ua, va):
    """Pure tensor displacement and pure tensor functional with f(z)=0."""
    seen = set()
    gaps = []
    trials = 0
    vectors = list(eye(4))
    v = vectors[0]
    for r, e, t in product(vectors[::2], vectors + [vectors[0] + vectors[2]], vectors[:2]):
        if (e @ r) * (t @ v):
            continue
        tag = (bool(r[2:].any()), bool(e[2:].any()), int(r @ e), int(v @ t))
        if tag in seen:
            continue
        seen.add(tag)
        wu, ru = incidence(us, ua, r, e)
        wv, rv = incidence(vs, va, v, t)
        # Build a nonsingular form J with z^T J=f, pairing z with a
        # vector on which f is 1. The other fourteen basis vectors lie in ker f.
        z = np.kron(r, v)[:, None]
        f = np.kron(e, t)[None, :]
        core = basis(np.hstack([z, ker(f)]))
        i = np.flatnonzero(f)[0]
        partner = eye(16)[:, [i]] * INV[f[0, i]]
        change = inv(np.hstack([core[:, :8], partner, core[:, 8:]]))
        j = change.T @ sym(16) @ change % P
        equal(z.T @ j, f)
        trans = (eye(16) + z @ f) % P
        equal(trans.T @ j @ trans, j)
        graph = np.vstack([eye(16), trans])
        quotient = quotient_graph(j, z)
        trans_hist, quot_hist = Counter(), Counter()
        for h, k in product(wu, wv):
            c = int(h[0] or k[0])
            miss = int(not (h[1] or k[1]))
            expected_trans = -miss * (1 - c)
            expected_quot = c - miss
            assert direct_dimensions(graph, ru[h], rv[k]) == expected_trans
            assert direct_dimensions(quotient, ru[h], rv[k]) == expected_quot
            trials += 1
            trans_hist[expected_trans] += wu[h] * wv[k]
            quot_hist[expected_quot] += wu[h] * wv[k]
        assert sum(trans_hist.values()) == sum(quot_hist.values()) == len(us) * len(vs)
        gaps.append((toy_residual(trans_hist), toy_residual(quot_hist)))
    assert len(seen) == 11
    maxima = [max(values) for values in zip(*gaps)]
    assert max(maxima) < 0
    print("rank-one patterns", len(seen), "incidence classes", trials)
    print("largest moment gaps (transvection, quotient)", *maxima)


def invalid_control(us, vs, ua, va):
    """A symplectic product form with a completely radical column space."""
    row = np.block([[zero(2, 2), eye(2)], [eye(2), zero(2, 2)]])
    col = sym(4)
    j = np.kron(row, col) % P
    assert rank(j) == 16
    equal(j, -j.T)
    a = np.kron(eye(4), eye(4)[:, :2])
    b = np.kron(eye(4)[:, :2], eye(4))
    lag = block(a, b)
    assert rank(lag) == 16
    equal(lag.T @ block(j, -j) @ lag, 0)
    radical = rank(a) - rank(a.T @ j @ a)
    assert radical == 8
    # The two supported halves are independent. Count their dimensions
    # on every mask, which checks all 2401 times 2850 combinations.
    left = 8 - batchrank(np.kron(ua, eye(4)) @ a)
    right = 8 - batchrank(np.kron(eye(4), va) @ b)
    assert np.all(left == 4) and np.all(right == 4)
    assert direct_dimensions(lag, us[0], vs[0]) == 4
    print("excluded product form, rank", rank(j), "column radical", radical)
    print(
        "positive excess 4 on all",
        len(us) * len(vs),
        "masks, moment gap",
        toy_residual({4: 1}),
    )

    # With R = r tensor the full column space the quotient is preserved
    # by any common column basis change. One representative V suffices.
    r = eye(4)[:, [0]]
    qg = quotient_graph(j, np.kron(r, eye(4)))
    contained = np.all(ua @ r % P == 0, axis=(1, 2))
    ann = np.all((r.T @ row @ us) % P == 0, axis=(1, 2))
    ex = 2 * (contained.astype(int) + ann.astype(int))
    a0 = np.kron(ua, eye(4)) @ qg[:16]
    b0 = np.kron(eye(4), va[0]) @ qg[16:]
    full = np.concatenate([a0, np.broadcast_to(b0, a0.shape)], axis=1)
    assert np.array_equal(ex, 12 - batchrank(full))
    hist = Counter(ex.tolist())
    assert hist == {0: 2310, 2: 84, 4: 7}
    print("quotient excess for that form by row mask", dict(sorted(hist.items())))


def householder(us, vs, ua, va):
    """Sample the graph of the orthogonal slot reflection I - 2 11^T/n.

    For each z = sum x_i the masks determine each x_i modulo K_i, the
    tensor product of the row and column mask. The remaining equation
    is sum x_i = z modulo the sum of those K_i. Only sixteen rows are
    needed for its rank, regardless of the number of slots.
    """
    maxima = []
    for n in (2, 4, 8, 16, 32, 64, 128, 256):
        assert n % P
        hist = Counter()
        for trial in range(96):
            ai = RNG.integers(len(us), size=n)
            bi = RNG.integers(len(vs), size=n)
            combined = np.concatenate([np.kron(us[i], vs[j]) for i, j in zip(ai, bi)], axis=1)
            z = ker(np.concatenate([np.kron(ua[i], va[j]) for i, j in zip(ai, bi)], axis=0))
            # In the reflected graph, z=sum_i x_i. Determine row parts e_i(z) modulo K_i.
            corr = z.copy()
            if z.shape[1]:
                for i, j in zip(ai, bi):
                    inc = np.kron(us[i], eye(4))
                    a = np.kron(eye(4), va[j])
                    red, piv = eliminate(np.hstack([a @ inc, a @ z]), 8)
                    assert not np.any(red[len(piv) :, 8:])
                    corr = (corr - 2 * INV[n % P] * inc[:, piv] @ red[: len(piv), 8:]) % P
            ex = z.shape[1] - rank(np.hstack([combined, corr]))
            assert -16 <= ex <= 0
            if n <= 4 and trial < 8:
                mat = np.block(
                    [
                        [
                            (int(i == j) - 2 * INV[n % P]) * np.kron(us[ai[j]], va[bi[i]])
                            for j in range(n)
                        ]
                        for i in range(n)
                    ]
                )
                assert ex == 4 * n - rank(mat)
            hist[ex] += 1
        if n == 2:
            assert hist == {0: 96}
        maxima.append((n, max(hist)))
    print("sampled reflections, pairs and maximum excess", maxima)


def reciprocal(us, vs, va):
    """Reciprocal graphs through a shared symplectic summand."""
    j1, j2, change = constructed_pair()
    size = 4096
    ai, bi = RNG.integers(len(us), size=size), RNG.integers(len(vs), size=size)
    src, dest = np.kron(us[ai], eye(4)), np.kron(eye(4), va[bi])
    print("sampled reciprocal graphs (sign, rank from identity, max excess, mean)")
    for j, kind, sign in [(j2, "other arm", 1), (j2, "other arm", -1), (j1, "same arm", -1)]:
        t = extend_shared(j1, j, change, sign)
        equal(t.T @ change.T @ j @ change @ t, sign * change.T @ j1 @ change)
        ta = inv(t)
        x = 4 - batchrank(dest @ t @ src % P)
        y = 4 - batchrank(dest @ ta @ src % P)
        for ii in range(8):
            u, v = us[ai[ii]], vs[bi[ii]]
            assert x[ii] == direct_dimensions(np.vstack([eye(16), t]), u, v)
            assert y[ii] == direct_dimensions(np.vstack([eye(16), ta]), u, v)
        # Rotation pairs independent draws within an example. Different
        # examples in the reported list can reuse a draw.
        ex = x + np.roll(y, size // 2)
        print(kind, sign, rank(t - eye(16)), int(ex.max()), Fraction(int(ex.sum()), size))


if __name__ == "__main__":
    us, vs, ua, va = conditional_sets()
    two_slots(us, vs, ua, va)
    rank_one(us, vs, ua, va)
    invalid_control(us, vs, ua, va)
    reciprocal(us, vs, va)
    householder(us, vs, ua, va)
