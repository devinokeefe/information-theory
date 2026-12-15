"""Exact modular spot checks for Sections 30 and 31.

Uses NumPy integer arrays with small entries. The determinants are evaluated
with Python integers. The random pullbacks test algebraic identities alone.
"""
from itertools import permutations, product

import numpy as np

P = 7
LINE = [(1, t) for t in range(P)] + [(0, 1)]
SIGNS = [
    (q, (-1)**sum(q[i] > q[j] for i in range(4) for j in range(i+1, 4)))
    for q in permutations(range(4))
]


def det(a):
    total = 0
    for q, sign in SIGNS:
        term = sign
        for i, j in enumerate(q):
            term *= a[i][j]
        total += term
    return total % P


def gram(t, u, k, s):
    a, b = LINE[t]
    c, d = LINE[u]
    z = (a+b)*(c+d) + 2*a*c + b*d
    return np.array([
        [a*d+b*c-2*a*c, z+a*d*(-1+4*k+2*s)],
        [-z-b*c*(-1+4*k-2*s), -2*(a*d+b*c)-b*d*k],
    ], dtype=int) % P


def check_pencils():
    # A 5 x 5 grid detects any nonzero polynomial of individual degrees <= 4.
    count = 0
    for t, u, w in product(range(P+1), range(P+1), [1, 2]):
        if t == u:
            continue
        exception = ((w == 1 and {t, u} == {P-1, P}) or
                     (w == 2 and {t, u} == {P-1, 0}))
        good = False
        for k, s in product(range(5), repeat=2):
            mat = np.block([
                [-w*gram(t, t, k, s), (w+1)*gram(t, u, k, s)],
                [gram(u, t, k, s), -gram(u, u, k, s)],
            ])
            if det(mat.tolist()):
                good = True
                break
        assert good != exception, (t, u, w)
        count += 1
    print("ordered pencils", count)


def inv(a):
    n = len(a)
    m = np.concatenate([a, np.eye(n, dtype=int)], axis=1) % P
    for j in range(n):
        choices = np.flatnonzero(m[j:, j])
        if not len(choices):
            return None
        i = j + choices[0]
        m[[j, i]] = m[[i, j]]
        m[j] = (m[j] * pow(int(m[j, j]), -1, P)) % P
        c = m[:, j].copy()
        c[j] = 0
        m = (m - c[:, None] * m[j][None]) % P
    return m[:, n:]


def raw(ell, count=24):
    assert ell % 2 == 0
    rng = np.random.default_rng(133 + ell)
    I = np.eye(ell, dtype=int)
    O = np.zeros_like(I)
    J = np.block([[O, I], [-I, O]])
    H = np.eye(2*ell, dtype=int)
    for _ in range(count):
        while True:
            T = rng.integers(0, P, (ell, ell))
            T = (T - T.T) % P
            T1 = inv(T)
            if T1 is not None:
                break
        K = rng.integers(0, P, (ell, ell))
        K = (K - K.T) % P
        S = rng.integers(0, P, (ell, ell))
        S = (S + S.T) % P
        C = np.block([[-2*T, 2*I], [-2*I, O]])
        B = np.block([[O, T1], [4*T, 4*I + 2*T@K + T@S]]) % P
        E = np.block([[T1, O], [O, I]])
        F = np.block([[I, O], [O, T]])
        for t, u in product(range(P+1), repeat=2):
            a, b = LINE[t]
            c, d = LINE[u]
            G = ((a*H + b*B).T @ C @ (c*H + d*B) + (a+b)*(c+d)*J) % P
            K0 = gram(t, u, 0, 0)
            K1 = gram(t, u, 1, 0) - K0
            K2 = gram(t, u, 0, 1) - K0
            rhs = np.kron(K0, I) + np.kron(K1, K@T) + np.kron(K2, S@T)
            assert not np.any((E @ G @ F - rhs) % P)
        for t in (0, 1, P):
            a, b = LINE[t]
            M = (-J @ (a*H+b*B).T @ C @ (a*H+b*B) * pow((a+b)**2, -1, P)) % P
            if t == 0:
                assert not np.any((M - np.block([[2*I, O], [-2*T, 2*I]])) % P)
            elif t == P:
                assert not np.any((M - np.block([[I, K], [O, I]])) % P)
            else:
                assert not np.any((4*M[:ell, :ell] - 2*I - 4*K@T + 2*S@T) % P)
                assert not np.any(M[ell:, :ell] % P)
    print("pullbacks", ell, count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O. The checks require assertions.")
    check_pencils()
    for size in (2, 4, 8, 12):
        raw(size)
