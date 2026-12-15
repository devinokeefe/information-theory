"""Exact tests for the alternating forms of Sections 30 to 35.

Includes singular candidates in the congruence bounds, primal and dual
kernel comparisons, and graph perturbations at a fixed centre.
"""

from collections import Counter
from itertools import product
import numpy as np
from field7 import P, eye, block, zero, rank, inv, kernel, basis, equal, sym, full

rng = np.random.default_rng(20261215)


def rand(*shape):
    return rng.integers(P, size=shape, dtype=np.int64)


def invertible(a):
    assert a.shape[0] == a.shape[1]
    return rank(a) == len(a)


def columns(n, t):
    return np.vstack((eye(n), t * eye(n))) if t < P else np.vstack((0 * eye(n), eye(n)))


def pencil(a, b, j, w):
    t = a.T @ j @ a
    u = b.T @ j @ b
    return np.block([[-w * t, (1 + w) * a.T @ j @ b], [b.T @ j @ a, -u]]) % P


def form(t, k, s):
    n = len(t)
    i = eye(n)
    z = i * 0
    h = eye(2 * n)
    c = np.block([[-2 * t, 2 * i], [-2 * i, z]]) % P
    star = np.block([[z, i], [-i, z]]) % P
    # Derive D by solving the equation on the upper-right block.
    d = (inv(2 * i) @ (i + 4 * t @ k + 2 * t @ s)) % P
    B = np.block([[z, inv(t)], [4 * t, d]]) % P
    f = np.block([[h, B], [h, h]]) % P
    j = (f.T @ block(c, star) @ f) % P
    return c, star, B, f, j


def matrix_checks():
    counts = Counter()
    for n in (2, 4, 6, 8):
        i = eye(n)
        h = eye(2 * n)
        z = i * 0
        sg = block(i, -i)
        ss = block(sg, sg)
        for _ in range(8):
            for _candidate in range(1000):
                t, k = full(n, rand, True), full(n, rand, True)
                s = rand(n, n)
                s = (s + s.T) % P
                c, star, b, f, j = form(t, k, s)
                labels = [columns(2 * n, u) for u in range(8)]
                if not invertible(j):
                    continue
                if all(
                    invertible(labels[u].T @ j @ labels[u])
                    and invertible(labels[6].T @ j @ labels[u])
                    for u in [0, 1, 6, 7]
                ):
                    break
            else:
                raise AssertionError("No candidate passed the four local tests.")
            cm, starm, bm, fm, jm = form(-t, -k, -s)
            equal(jm, -ss.T @ j @ ss)
            equal(cm, -sg.T @ c @ sg)
            equal(starm, -sg.T @ star @ sg)
            equal(bm, sg @ b @ sg)
            equal(fm, ss @ f @ ss)
            equal((k @ t).T @ t, t @ (k @ t))
            equal((s @ t).T @ t, -t @ (s @ t))
            counts["negative species"] += 1
            for u in range(8):
                if u == 6:
                    continue
                frame = (f @ labels[u]) % P
                L = (frame[: 2 * n] @ inv(frame[2 * n :])) % P
                M = (inv(star) @ L.T @ c @ L) % P
                if u == 7:
                    equal(M, np.block([[i, k], [z, i]]))
                elif u == 0:
                    equal(M, np.block([[2 * i, z], [-2 * t, 2 * i]]))
                elif u == 1:
                    equal(M[n:, :n], z)
                    equal(4 * M[:n, :n], 2 * i + 4 * k @ t - 2 * s @ t)
                else:
                    assert rank(M[n:, :n]) == n
                counts["central graph tests"] += 1
            for u, v in product(range(8), repeat=2):
                if u == v:
                    continue
                a, b = labels[u], labels[v]
                if not all(invertible(g.T @ j @ h0) for g, h0 in [(a, a), (b, b), (a, b)]):
                    continue
                k0 = kernel(a.T @ j)
                g0 = inv(np.hstack((a, k0))) @ b % P
                L = (g0[: 2 * n] @ inv(g0[2 * n :])) % P
                G = a.T @ j @ a % P
                M = inv(k0.T @ j @ k0) @ L.T @ G @ L % P
                Q = inv(G) @ a.T @ j @ b @ inv(b.T @ j @ b) @ b.T @ j @ a % P
                equal(Q, L @ M @ inv(h + M) @ inv(L))
                for w in (1, 2):
                    assert 2 * n - rank(M - w * h) == 4 * n - rank(pencil(a, b, j, w))
                    if (w == 1 and {u, v} == {6, 7}) or (w == 2 and {u, v} == {0, 6}):
                        assert rank(M - w * h) == n
                        equal((M - w * h) @ (M - w * h), 0)
                        counts["nilpotent in either orientation"] += 1
                    counts["projection products"] += 1
    assert (
        counts["negative species"] == 32 and counts["nilpotent in either orientation"] == 128
    )
    print(
        "negative species",
        counts["negative species"],
        "central graph tests",
        counts["central graph tests"],
    )
    print("angle and pencil comparisons", counts["projection products"])
    print("nilpotent tests in both orientations", counts["nilpotent in either orientation"])


def excess_checks():
    counts = Counter()
    for m in [2, 3, 4, 6]:
        for _ in range(10):
            j = full(2 * m, rand, True)
            q = inv(j)
            for n1, n2 in product(range(2 * m + 1), repeat=2):
                if n1 < n2:
                    continue
                w = full(2 * m, rand)[:, :n1]
                v = full(2 * m, rand)[:, :n2]
                x = kernel(w.T)
                y = kernel(v.T)
                assert n2 - rank(w.T @ j @ v) == 2 * m - n1 - rank(x.T @ q @ y)
                counts["dual deficiency"] += 1
                test = np.block([[w.T @ j @ w, w.T @ j @ v], [v.T @ j @ w, zero(n2, n2)]]) % P
                rad = kernel(test)
                proj = basis(w @ rad[:n1])
                k = w @ kernel(v.T @ j @ w) % P
                r = k @ kernel(k.T @ j @ k) % P
                assert r.shape[1] == proj.shape[1] == rank(np.hstack((proj, r)))
                counts["projected radical"] += 1
    assert counts["dual deficiency"] == counts["projected radical"] == 1790
    print("dual deficiency and projected radical pairs", counts["dual deficiency"])


def class_test(Y):
    ell = len(Y)
    T = sym(ell)
    # Vectorize on a matrix-unit basis, with transpose constraints treated exactly.
    units = eye(ell * ell).reshape(-1, ell, ell)
    skew = []
    symmetric = []
    for i in range(ell):
        for j in range(i):
            skew.append(units[i * ell + j] - units[j * ell + i])
            symmetric.append(units[i * ell + j] + units[j * ell + i])
        symmetric.append(units[i * ell + i])

    def nullity(bases, action):
        arr = np.column_stack([action(B).reshape(-1) for B in bases])
        return len(bases) - rank(arr)

    z = nullity(units, lambda W: Y @ W - W @ Y)
    skew_com = nullity(skew, lambda W: Y @ W @ T - W @ T @ Y)
    sym_com = nullity(symmetric, lambda W: Y @ W @ T - W @ T @ Y)
    assert skew_com + sym_com <= z
    for sign in (-1, 1):
        h = nullity(units, lambda W: Y.T @ W @ Y - sign * W)
        a = nullity(skew, lambda W: Y.T @ W @ Y - sign * W)
        assert h <= z and 2 * a <= z + ell
    return z


def all_class_tests():
    total = 0
    for code in product(range(7), repeat=4):
        class_test(np.array(code).reshape(2, 2))
        total += 1
    for d in (4, 6):
        samples = [rand(d, d) for _ in range(20)]
        for shift in range(7):
            samples.extend([shift * eye(d), shift * eye(d) + np.diag([1] * (d - 1), 1)])
        for matrix in samples:
            class_test(matrix)
            total += 1
    return total


def fixed_centre_trial(m):
    B = eye(2 * m)[:, :m]
    D = eye(2 * m)[:, m:]
    for _ in range(1000):
        J = full(2 * m, rand, True)
        if rank(B.T @ J @ B) == m:
            break
    else:
        raise AssertionError("No nondegenerate centre found.")
    Z = kernel(B.T @ J)
    change = inv(np.column_stack([B, Z]))
    F = change[:m] @ B % P
    G = inv(change[m:] @ D)
    L0 = change[:m] @ D @ G % P
    change0 = full(m, rand)
    A = rand(m, m)
    X = block(change0, change0) @ (B @ A + D) % P
    L = (L0 + F @ change0 @ A @ inv(change0) @ G) % P
    equal(L, change[:m] @ X @ inv(change[m:] @ X))
    delta = rand(m, 1) @ rand(1, m) % P
    X1 = block(change0, change0) @ (B @ (A + delta) + D) % P
    L1 = change[:m] @ X1 @ inv(change[m:] @ X1) % P

    def M(R):
        return inv(Z.T @ J @ Z) @ R.T @ B.T @ J @ B @ R % P

    dist = 2 * (rank(np.column_stack([X, X1])) - m)
    assert 2 * rank(L - L1) == dist
    assert rank(M(L) - M(L1)) <= dist
    for w in (1, 2):
        assert abs(rank(pencil(B, X, J, w)) - rank(pencil(B, X1, J, w))) <= dist
    return int(rank(X.T @ J @ X) < m or rank(X1.T @ J @ X1) < m)


if __name__ == "__main__":
    matrix_checks()
    excess_checks()
    print("centralizer and congruence dimensions", all_class_tests())
    a = [fixed_centre_trial(m) for m in (2, 4, 6) for _ in range(50)]
    assert any(a)
    print("fixed-centre changes", len(a), "involving a degenerate graph", sum(a))
