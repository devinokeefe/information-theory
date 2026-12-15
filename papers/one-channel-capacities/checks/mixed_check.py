"""Exact F_7 tests for the mixed projection in Section 27, including singular differences."""

from itertools import product
from collections import Counter

import numpy as np
from field7 import P as p, eye, block, rank, sym, equal, inv

rng = np.random.default_rng(2702026)


def rand(*shape):
    return rng.integers(p, size=shape, dtype=np.int64)


def angles(T, K):
    ident = eye(len(K))
    Z = 0 * ident
    infinity = eye(2 * len(K)) + np.block([[Z, K], [Z, Z]])
    zero = 2 * eye(2 * len(K)) + np.block([[Z, Z], [-2 * T, Z]])
    return infinity % p, zero % p


def projector(M):
    U = (M - eye(len(M))) % p
    return (3 * (U @ U) - 2 * (U @ U @ U)) % p


def four(T, K, S):
    """The four local invertibility checks in Section 30."""
    ident = eye(len(T))
    G = ((4 * K + 2 * S) @ T) % p
    B1 = (2 * ident + (4 * K - 2 * S) @ T) % p
    D1 = (4 * ident + 2 * T @ K + T @ S) % p
    B = np.block([[0 * ident, inv(T)], [4 * T, D1]]) % p
    second = eye(2 * len(T)) - B
    assert rank(second) == len(T) + rank(G)
    return all(rank(A) == len(A) for A in (K, second, B1, B1 + 4 * ident))


def all_small():
    T = sym(2)
    K = 3 * T % p
    assert four(T, K, 0 * T)
    inf, zero = angles(T, K)
    assert rank(zero - inf) == 2
    equal(projector(zero), eye(4))
    equal(projector(inf), 0)
    counts = Counter()
    for t, k in product(range(1, p), repeat=2):
        T = (t * sym(2)) % p
        K = (k * sym(2)) % p
        inf, zero = angles(T, K)
        equal(projector(zero), eye(4))
        equal(projector(inf), 0)
        delta = rank(zero - inf)
        assert delta == 2 + rank(eye(2) - 2 * T @ K) == 2 + rank(inv(T) - 2 * K)
        counts["angle pairs"] += 1
        for u, v, w in product(range(p), repeat=3):
            S = np.array([[u, v], [v, w]], dtype=np.int64)
            counts["triples"] += 1
            if four(T, K, S):
                counts["passed four tests"] += 1
                if delta < 4:
                    counts["passed with singular difference"] += 1
    assert counts["angle pairs"] == 36 and counts["triples"] == 12348
    assert counts["passed four tests"] == 7392
    assert counts["passed with singular difference"] == 1050
    return counts


def large_singular():
    counts = Counter()
    for d in (2, 4, 6, 8):
        T = sym(d)
        K = 3 * T % p
        assert four(T, K, 0 * T)
        inf, zero = angles(T, K)
        assert rank(zero - inf) == d
        equal(projector(inf), 0)
        equal(projector(zero), eye(2 * d))
        for a, b in product(range(2), repeat=2):
            A = block((inf, zero)[a], (inf, zero)[b])
            PA = block(a * eye(2 * d), b * eye(2 * d))
            equal(projector(A), PA)
            for c, e in product(range(2), repeat=2):
                B = block((inf, zero)[c], (inf, zero)[e])
                PB = block(c * eye(2 * d), e * eye(2 * d))
                equal(projector(B), PB)
                swap = np.roll(eye(4 * d), 2 * d, axis=0)
                for F0 in (eye(4 * d), swap):
                    for r in (0, 1, 2, 3):
                        F = (F0 + rand(4 * d, r) @ rand(r, 4 * d)) % p
                        E = (F @ B - A @ F) % p
                        D = (F @ PB - PA @ F) % p
                        assert rank(D) <= 3 * rank(E)
                        # Stronger inclusion of the column image.
                        X = np.column_stack((E, A @ E, A @ A @ E))
                        assert rank(X) == rank(np.column_stack((X, D)))
                        counts["mixed comparisons"] += 1
                        if rank(E) <= 3:
                            counts["comparisons with angle defect <= 3"] += 1
    return counts


if __name__ == "__main__":
    small = all_small()
    large = large_singular()
    print("T standard, K = 3T, S = 0, ell = 2, 4, 6, 8")
    print("Four local tests pass. Angle difference has rank ell in size 2 ell.")
    for counts in (small, large):
        for k, v in counts.items():
            print(f"{k} {v}")
