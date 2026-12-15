"""Finite-field linear algebra for the small checks in Parts III to V.

Entries are stored as signed 64-bit integers. The tests reduce intermediate
products modulo seven and use small enough matrices for every integer product
to be exact. Columns of basis() and kernel() represent vectors.
"""

import numpy as np

P = 7

if not __debug__:
    raise RuntimeError("Run without -O or -OO. The checks require assertions.")


def eye(n):
    return np.eye(n, dtype=np.int64)


def zero(n, m):
    return np.zeros((n, m), dtype=np.int64)


def block(a, b):
    n, m = a.shape
    r, s = b.shape
    return np.block([[a, zero(n, s)], [zero(r, m), b]])


def sym(n):
    """Standard alternating matrix."""
    assert n % 2 == 0
    a = eye(n // 2)
    return np.block([[0 * a, a], [-a, 0 * a]]) % P


def equal(a, b):
    np.testing.assert_array_equal((a - b) % P, 0)


def eliminate(a, columns=None):
    """Reduced row echelon form. The final columns may be a right hand side."""
    b = np.asarray(a, dtype=np.int64) % P
    piv = []
    for col in range(b.shape[1] if columns is None else columns):
        r = len(piv)
        where = np.flatnonzero(b[r:, col])
        if not where.size:
            continue
        i = r + where[0]
        b[[i, r]] = b[[r, i]]
        b[r] = (b[r] * pow(int(b[r, col]), -1, P)) % P
        coeff = b[:, col].copy()
        coeff[r] = 0
        b = (b - coeff[:, None] * b[r]) % P
        piv.append(col)
    return b, piv


def rank(a):
    return len(eliminate(a)[1])


def inv(a):
    n = len(a)
    assert a.shape == (n, n)
    b, piv = eliminate(np.column_stack((a, eye(n))), n)
    assert len(piv) == n
    return b[:, n:]


def kernel(a):
    b, piv = eliminate(a)
    free = [j for j in range(a.shape[1]) if j not in piv]
    k = eye(a.shape[1])[:, free]
    k[piv, :] = -b[: len(piv), free]
    equal(a @ k, 0)
    return k % P


def basis(a):
    return a[:, eliminate(a)[1]] % P


def full(n, rand, alternating=False):
    """Rejection sample a nonsingular matrix using the caller's generator."""
    for _ in range(1000):
        a = rand(n, n)
        if alternating:
            assert n % 2 == 0
            a = (a - a.T) % P
        if rank(a) == n:
            return a
    raise AssertionError("Rejection sampling did not terminate.")
