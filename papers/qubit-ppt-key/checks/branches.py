"""Exact checks of separate symmetric extensions for two 2 x 4 families.

Each entry is a real vector in an auxiliary space with a specified Gram
matrix. An optional charge gives an additional orthogonal label. Tracing
out the auxiliary space gives a positive operator. We check symmetry and
all entries of each one-copy marginal. Divide by its trace to normalize.

The checks use exact polynomial identities. After clearing denominators,
each identity has degree at most 11 in the family parameter, and in the
second family at most 1 in t/a. We use 12 distinct rational parameters
and both endpoints of t/a. The Gram sign bounds apply on whole intervals.
"""

from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

ALICE, BOB = range(2), range(4)
NODES = tuple(Q(j, 13) for j in range(1, 13))
assert len(set(NODES)) == 12


def basis(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def scale(c, v):
    return tuple(c*x for x in v)


def diagonal(*entries):
    return [[x*int(i == j) for j in range(len(entries))]
            for i, x in enumerate(entries)]


def verify(R, copy, gram, amplitude, charge=lambda p, i, k: 0):
    def vector(p, i, k):
        v = amplitude(p, i, k)
        assert len(v) == len(gram)
        return charge(p, i, k) % 4, tuple((m, x) for m, x in enumerate(v) if x)

    def swap(p, i, k):
        return (k, i, p) if copy == ALICE else (p, k, i)

    V = {idx: vector(*idx) for idx in product(ALICE, BOB, copy)}
    for idx in V:
        assert V[idx] == V[swap(*idx)]
    for p, i, q, j in product(ALICE, BOB, ALICE, BOB):
        entry = 0
        for k in copy:
            c, u = V[p, i, k]
            d, v = V[q, j, k]
            if c == d:
                entry += sum(x*y*gram[m][n] for m, x in u for n, y in v)
        # Swap symmetry gives the same marginal on the other copy.
        assert entry == R[4*p+i][4*q+j]


def horodecki(r):
    # Physical order |0>, |1>. Scale the matrix by (1+7b)/b.
    h = 1-r*r
    c = 1/h
    R = [list(row) for row in basis(8)]
    R[4][4] = R[7][7] = c
    R[4][7] = R[7][4] = r*c
    for i in range(3):
        R[i][5+i] = R[5+i][i] = 1

    # Alice degree is 1-p. Convert the fourth Bob vector back from the
    # polynomial basis by adding r times the first vector.
    u, v, w = basis(3)
    zero = (0, 0, 0)
    seq = (u, zero, v, zero, w, scale(-r, v))

    def alice(p, i, k):
        s = 2-p-k
        if i != 3:
            return seq[s+i]
        return tuple(x+r*y for x, y in zip(seq[s+3], seq[s]))

    verify(R, ALICE, diagonal(c, 1, 1), alice)

    # The two physical Alice slices of the first vector are J4 and
    # diag(0,J3), where J is reversal. The second vector has slices
    # 0 and v v^T with squared weight c/(1+r^2).
    v = (1, 0, 0, r)

    def bob(p, i, k):
        return (int(i+k == 3+p), p*v[i]*v[k])

    verify(R, BOB, diagonal(1, c/(1+r*r)), bob)
    # Multiplying by 1-r^4 clears both Gram denominators. Amplitudes
    # have degree at most two, so the resulting degree is at most eight.


def agkl(a, ratio):
    # Eq. (6) of arXiv:0907.4979v3, in its original physical order.
    t = a*ratio
    R = [[0]*8 for _ in range(8)]
    for i, (p, q, z) in enumerate(zip((a, 1, 1/a, 1),
                                      (1, 1/a, 1, a), (-1, -1, -1, t))):
        R[i][i], R[4+i][4+i] = p, q
        j = (i+1) % 4
        R[i][4+j] = R[4+j][i] = z

    x = 1/a-Q(1, 2)
    u = 1-a*a*x
    y = a-a*a+a**3-a**4/2
    d = (1-a)**2/2
    e = d*(2+a*a-a**4)
    # x >= 1/(2a), u >= 1/2 and y >= a/2 by the following identities.
    # Hence xu, xy >= 1/4 >= (t/(2a))^2 for every |t| <= a.
    assert x-1/(2*a) == (1-a)/(2*a)
    assert u-Q(1, 2) == d
    assert y-a/2 == a*(1-a)*((a-Q(1, 2))**2+Q(3, 4))/2
    assert e == d*(2+a*a*(1-a*a))
    cross = -Q(ratio, 2)
    assert min(x*u, x*y) >= cross*cross

    # Auxiliary Gram matrices in the orders (A,H,W) and (A,B,D,E).
    GA = diagonal(x, Q(1, 2), u)
    GA[0][2] = GA[2][0] = cross
    A, H, W = basis(3)
    X = (A, W, scale(a, H), H)
    Y = (H, scale(a, A), scale(a, A), H)
    rows = (X, Y, X[::-1])

    # The formulas use Bob rotated by two and Alice acted on by Z.
    # Undo those unitaries on every copy before comparing with R.
    def alice(p, i, k):
        return scale((-1)**(p+k), rows[p+k][(i+2) % 4])

    verify(R, ALICE, GA, alice, lambda p, i, k: i+2-p-k)

    GB = diagonal(x, y, d, e)
    GB[0][1] = GB[1][0] = cross
    A, B, D, E = basis(4)
    C = ((A, B, scale(a, D), D),
         (B, E, scale(a*a, D), scale(a, A)),
         (scale(a, D), scale(a*a, D), scale(a, B), scale(a, A)),
         (D, scale(a, A), scale(a, A), D))
    slices = (C, tuple(row[::-1] for row in C[::-1]))

    def bob(p, i, k):
        return scale((-1)**p, slices[p][(i+2) % 4][(k+2) % 4])

    verify(R, BOB, GB, bob, lambda p, i, k: i+k+4-p)
    # Multiplying by a clears all denominators in a. Degrees are at most
    # 2 per amplitude and 7 for the scaled Gram matrix. Only the Gram
    # entries and R depend on ratio, and both depend on it linearly.


for node in NODES:
    horodecki(node)
print("Horodecki: Alice and Bob extensions verified")
for node, sign in product(NODES, (-1, 1)):
    agkl(node, sign)
print("AGKL: Alice and Bob extensions verified")
