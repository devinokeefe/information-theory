"""Exact symmetric extensions of the qubit-ququart state of trace 140.

Indices (a, i, k) label Alice, Bob and the extra copy, respectively.
An amplitude v with charge c represents the vector v tensor |c mod 4>.
Its Gram matrix is positive by construction. We check the swap symmetry
of these vectors and both reduced matrices, including every zero entry.
All matrices are unnormalized. Divide by 140 for density operators.
"""

from fractions import Fraction as Q
from itertools import product
from math import gcd

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

A, B = range(2), range(4)
R = [[0] * 8 for _ in range(8)]
for i, (a, b, r) in enumerate(zip((6, 36, 24, 4),
                                  (4, 24, 36, 6),
                                  (12, 24, 12, 4))):
    j = (i + 1) % 4
    R[i][i], R[4 + i][4 + i] = a, b
    R[i][4 + j] = R[4 + j][i] = r

for a, b in product(A, repeat=2):
    assert sum(R[4*a + i][4*b + i] for i in B) == 70 * (a == b)


def vec(x, p=1, y=0, q=1):
    """Return x sqrt(p) e0 + y sqrt(q) e1 in an orthonormal real basis."""
    assert p in (1, 2) and q in (1, 3, 11, 37)
    return ((Q(x), p), (Q(y), q))


def check(copy, amplitude, charge):
    def swap(a, i, k):
        return (k, i, a) if copy == A else (a, k, i)

    def vector(a, i, k):
        return amplitude(a, i, k), charge(a, i, k) % 4

    for u in product(A, B, copy):
        assert vector(*u) == vector(*swap(*u))

    for a, i, b, j in product(A, B, A, B):
        for exchange in (False, True):
            # Partial trace of the Gram matrix over one copy.
            coeff = {}
            for k in copy:
                u, v = (a, i, k), (b, j, k)
                if exchange:
                    u, v = swap(*u), swap(*v)
                left, c = vector(*u)
                right, d = vector(*v)
                if c != d:
                    continue
                for (x, p), (y, q) in zip(left, right):
                    # For square-free p,q this writes sqrt(pq) = g sqrt(s).
                    g = gcd(p, q)
                    s = (p // g) * (q // g)
                    coeff[s] = coeff.get(s, Q(0)) + x * y * g
            assert coeff.get(1, 0) == R[4*a + i][4*b + j]
            assert all(value == 0 for s, value in coeff.items() if s != 1)


# Two copies of Alice. The middle row handles both 01 and 10.
x = (vec(2), vec(3, y=1, q=11), vec(2, 2), vec(1, 2))
y = (vec(1, 2), vec(4), vec(4), vec(1, 2))
alice = (x, y, x[::-1])
check(A, lambda a, i, k: alice[a + k][i], lambda a, i, k: i - a - k)
print("Alice extension verified (16 x 16, trace 140)")

# Two copies of Bob. Reverse both indices for Alice's value 1.
h = Q(1, 2)
w = vec(1)
v = vec(0, y=h, q=3)
u = vec(3, y=h, q=37)
C = ((vec(h), v, vec(2), w),
     (v, u, vec(4), w),
     (vec(2), vec(4), vec(0, y=1, q=3), w),
     (w, w, w, w))
bob = (C, tuple(row[::-1] for row in C[::-1]))
check(B, lambda a, i, k: bob[a][i][k], lambda a, i, k: i + k - a)
print("Bob extension verified (32 x 32, trace 140)")
