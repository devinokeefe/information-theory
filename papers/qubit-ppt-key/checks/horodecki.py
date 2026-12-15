"""Exact checks for the 2 x 4 Horodecki family, 0 < b < 1.

The reference matrix is Eq. (33) of quant-ph/9703004v2, equivalently
Eq. (4) of arXiv:0907.4979v3. Use r^2 = (1-b)/(1+b), h = 1-r^2.
After multiplying H by h, every identity below is polynomial in r of
degree at most eight. Equality at nine distinct rationals proves each
identity. Sign checks use analytic bounds on entire intervals.
"""

from fractions import Fraction as Q
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

DELTA, EPS = Q(1, 256), Q(1, 32768)
CUT = Q(3, 5)
NODES = tuple(Q(i, 8) for i in range(9))
assert len(set(NODES)) == 9


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def combine(A, c, B):
    return [[x + c*y for x, y in zip(u, v)] for u, v in zip(A, B)]


def minor(M, indices):
    total = 0
    for perm in permutations(indices):
        inv = sum(x > y for k, x in enumerate(perm) for y in perm[k+1:])
        term = (-1)**inv
        for i, j in zip(indices, perm):
            term *= M[i][j]
        total += term
    return total


def psd_rank(M):
    n = len(M)
    assert all(M[i][j] == M[j][i] for i, j in product(range(n), repeat=2))
    rank = 0
    for k in range(1, n+1):
        minors = [minor(M, indices) for indices in combinations(range(n), k)]
        assert min(minors) >= 0
        if max(minors) > 0:
            rank = k
    return rank


def phi(T, M):
    """Multiply the row and column polynomials by 1 and x."""
    n = len(M)
    out = [[0]*(n+1) for _ in range(n+1)]
    for i, j, a, b in product(range(n), range(n), range(2), range(2)):
        out[i+a][j+b] += T[a][b] * M[i][j]
    return out


def pairing(H, M):
    return sum(H[i][j]*M[j][i] for i, j in product(range(len(H)), repeat=2))


def gram(r):
    """Return hH and check the original physical coordinates."""
    h = 1-r*r
    H = [[0]*5 for _ in range(5)]
    for i, d in enumerate((1, h, h, h, h*(1+r*r))):
        H[i][i] = d
    H[1][4] = H[4][1] = -r*h
    assert minor(H, (1, 4)) == h*h  # H is positive definite for h > 0.

    # Physical state scaled by h(1+7b)/b, Alice in order |0>, |1>.
    R = [[h*x for x in row] for row in eye(8)]
    R[4][4] = R[7][7] = 1
    R[4][7] = R[7][4] = r
    for i in range(3):
        R[i][5+i] = R[5+i][i] = h
    assert sum(R[i][i] for i in range(8)) == 8-6*r*r

    # In the Bob basis f=(e0,e1,e2,e3-r e0), Alice |1>, |0> act
    # by 1,x respectively. Thus e3=f3+r f0 in physical coordinates.
    def column(a, i):
        return ((1, 1-a+i), (r if i == 3 else 0, 1-a))

    for a, i, b, j in product(range(2), range(4), range(2), range(4)):
        entry = sum(x*y*H[k][l] for x, k in column(a, i)
                    for y, l in column(b, j))
        assert entry == R[4*a+i][4*b+j]
        # Partial transpose is conjugation by Bob's index reversal.
        assert R[4*a+j][4*b+i] == R[4*a+3-i][4*b+3-j]
    return H


def check_case(S, K, direction, scalar):
    # Entries of D(r) have absolute value at most one by the coefficient
    # sums of their degree-two polynomials on [0,1].
    assert all(sum(map(abs, p)) <= 1 for row in direction for p in row)
    assert all(sum(map(abs, row)) <= 2 for row in S)
    assert psd_rank(combine(S, -Q(1, 4), eye(2))) == 2
    assert psd_rank(phi(S, K)) == 2
    Kp = combine(K, DELTA, eye(3))
    assert max(sum(map(abs, row)) for row in Kp) < 4

    # Phi is positive on two positive inputs by compression of a tensor
    # product. Phi_S(I) >= I/4 and both Phi_S(Kp), Phi_D(Kp) have norm
    # at most 4*4 by the four shift terms. The basis change has norm <= 2.
    assert phi(eye(2), eye(3)) == [[1, 0, 0, 0], [0, 2, 0, 0],
                                    [0, 0, 2, 0], [0, 0, 0, 1]]
    assert 2*EPS < Q(1, 4) and 16*EPS < DELTA/4
    assert 2*2 <= 4 and 2*2**2*16 <= 128  # Alice and Bob divisors

    for r in NODES:
        H = gram(r)
        D = [[sum(c*r**k for k, c in enumerate(p)) for p in row]
             for row in direction]
        assert D[0][1] == D[1][0]
        plus, minus = combine(S, EPS, D), combine(S, -EPS, D)
        # Full matched Eve operators agree before the common Gram factor.
        assert phi(plus, phi(minus, Kp)) == phi(minus, phi(plus, Kp))
        # Degree <= 4 from hH and <= 2 from each of the two D factors.
        expected_K, expected_I = scalar(r)
        assert pairing(H, phi(D, phi(D, K))) == expected_K
        assert pairing(H, phi(D, phi(D, eye(3)))) == expected_I
        assert pairing(H, phi(D, phi(D, Kp))) == expected_K + DELTA*expected_I


def low(r):
    h = 1-r*r
    return r*r*(1-Q(5, 3)*h), r*r*(1+Q(11, 3)*h)


check_case(eye(2), [[1, 0, -2], [0, 3, 0], [-2, 0, 1]],
           [[(1,), (0, Q(2, 3))], [(0, Q(2, 3)), (-1,)]], low)
# Divide by positive h*r^2. Both terms increase with 1/h.
bound = 1/(1-CUT**2)
assert bound - Q(5, 3) == -Q(5, 48)
assert bound + Q(11, 3) == Q(251, 48)
assert -5 + 251*DELTA < 0
print("0 < r < 3/5: matched operators equal, scalar negative")


def high_K(r):
    return Q(1, 1944)*(795 - 1974*r + 800*r**2 + 310*r**4)


def high_I(r):
    return Q(1, 18)*(51 + 44*r**2 + 4*r**4)


def high(r):
    h = 1-r*r
    return h*high_K(r), h*high_I(r)


check_case([[1, -Q(1, 2)], [-Q(1, 2), Q(25, 36)]],
           [[1, -Q(7, 6), Q(17, 27)],
            [-Q(7, 6), Q(361, 324), -Q(79, 162)],
            [Q(17, 27), -Q(79, 162), Q(26, 81)]],
           [[(-Q(1, 3), 0, Q(1, 3)), (Q(1, 2),)], [(Q(1, 2),), (1,)]],
           high)
# After division by h, high_K is convex and high_I increases on [3/5,1].
assert max(high_K(CUT), high_K(1)) < -Q(3, 100)
assert high_I(1) == Q(11, 2) < 6
assert -Q(3, 100) + 6*DELTA < 0
print("3/5 <= r < 1: matched operators equal, scalar negative")
