"""Exact finite checks for The arithmetic of Shannon capacity and the powers that attain it.

Python 3.10+, standard library only. Run without -O. These checks do not replace
the proofs for arbitrary powers or arbitrary real algebraic inputs in the paper.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Run this file without -O")


def matrix(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def check_psd(a):
    """Exact Schur complementation, with explicit handling of a zero pivot."""
    a = [list(map(F, row)) for row in a]
    n = len(a)
    assert all(len(row) == n for row in a)
    assert all(a[i][j] == a[j][i] for i, j in combinations(range(n), 2))
    rank = 0
    for k in range(n):
        assert a[k][k] >= 0
        if a[k][k] == 0:
            assert all(a[k][j] == 0 for j in range(k, n))
            continue
        rank += 1
        for i in range(k + 1, n):
            q = a[i][k] / a[k][k]
            for j in range(k + 1, n):
                a[i][j] -= q * a[k][j]
    return rank


def petersen():
    labels = list(map(set, combinations(range(1, 6), 2)))
    a = matrix(10, lambda i, j: int(labels[i].isdisjoint(labels[j])))
    assert all(sum(row) == 3 for row in a)
    assert all(
        sum(a[i][k] * a[k][j] for k in range(10)) == 2 * (i == j) - a[i][j] + 1
        for i, j in product(range(10), repeat=2)
    )
    for k in range(1, 6):
        star = [i for i, v in enumerate(labels) if k in v]
        assert len(star) == 4 and not any(a[i][j] for i, j in combinations(star, 2))
    assert check_psd(matrix(10, lambda i, j: 4 * (i == j) + 2 * a[i][j] - 1)) == 5
    for n in range(1, 81):
        good = sum(comb(n, i) * 4**i * F(5, 2) ** (n - i) for i in range((n + 1) // 2, n + 1))
        assert F(13, 2) ** n / 2 <= good <= F(13, 2) ** n
    print("Petersen: rank 5 for K-J, stars and binomial bound through n=80")


def pair():
    v = [i for i in range(64) if i.bit_count() % 2]
    assert len(v) == 32
    dot = lambda a, b: (a & b).bit_count() % 2
    assert all(dot(a, b) == int(a == b) for a, b in product([1, 2, 4, 8, 16, 32], repeat=2))
    assert all(dot(a, b) == 1 for a, b in product([1, 7, 25, 31], repeat=2))
    for u in v:
        t = next(1 << i for i in range(6) if u & (1 << i) == 0)
        w = t ^ u
        apply = lambda a: a ^ (w if dot(w, a) else 0)
        assert apply(u) == t and sorted(map(apply, v)) == v
        assert all(dot(apply(a), apply(b)) == dot(a, b) for a, b in product(v, repeat=2))
    w = matrix(32, lambda i, j: (-1) ** dot(v[i], v[j]))
    antip = lambda i, j: int(v[i] == (v[j] ^ 63))
    assert all(sum(row) == 0 for row in w)
    assert all(
        sum(w[i][k] * w[k][j] for k in range(32)) == 32 * ((i == j) - antip(i, j))
        for i, j in product(range(32), repeat=2)
    )
    X = matrix(32, lambda i, j: F(4, 5) * (1 - w[i][j] + 8 * (i == j)))
    Y = matrix(32, lambda i, j: 1 + w[i][j] + 4 * ((i == j) - antip(i, j)))
    for bit, k, cost in [(1, X, 8), (0, Y, 4)]:
        assert all(k[i][i] == cost for i in range(32))
        assert all(
            k[i][j] == 0 for i, j in combinations(range(32), 2) if dot(v[i], v[j]) != bit
        )
        r = check_psd(matrix(32, lambda i, j: k[i][j] - 1))
        print("Binary pair: exact PSD rank for", "X" if bit else "Y", "minus J =", r)


def order():
    s = (0, -1, 1, 1, -1)
    good = lambda v, w: s[(v[0] - w[0]) % 5] < s[(v[1] - w[1]) % 5]
    v = list(product(range(5), repeat=2))
    a = list(product((0, 1), (0, 2)))
    assert all(good(x, y) for x, y in combinations(a, 2))
    assert not any(all(good(x, y) for x, y in combinations(c, 2)) for c in combinations(v, 5))
    assert all(
        not good(x, y) for x, y in combinations(v, 2) if (x[0] - x[1] - y[0] + y[1]) % 5 == 0
    )
    for n in range(1, 5):
        paths = [(b,) + m + (e,) for b, e in a for m in product(range(5), repeat=n - 1)]
        words = [list(zip(p, p[1:])) for p in paths]
        assert len(words) == 4 * 5 ** (n - 1)
        assert all(any(good(x, y) for x, y in zip(w, t)) for w, t in combinations(words, 2))
    print("Sign graph: independence 4 by exhaustion, paths through n=4")


def mod_rem(a, b, p):
    """Use increasing powers of the variable and a monic divisor b."""
    a = [c % p for c in a]
    assert b[-1] == 1
    while len(a) >= len(b):
        c = a[-1]
        for j, k in enumerate(reversed(b)):
            a[-1 - j] = (a[-1 - j] - c * k) % p
        a.pop()
    return a


def quintic():
    g = (-31424, 0, 1, 0, 0, 4)
    val = lambda poly, t: sum(c * t**i for i, c in enumerate(poly))
    assert val(g, 6) < 0 < val(g, 8)
    tested = 0
    for e in [1, 2]:
        for c in product(range(23), repeat=e):
            assert any(mod_rem(g, c + (1,), 23))
            tested += 1
    a, b = [5, 8, 1], [2, 2, 7, 4]
    h = [0] * 6
    for j, k in product(range(3), range(4)):
        h[j + k] += a[j] * b[k]
    assert all((c - d) % 13 == 0 for c, d in zip(h, g))
    assert all(val(f, x) % 13 for x in range(13) for f in [a, b])
    print("Quintic:", tested, "trial divisions mod 23, irreducible (2,3) factors mod 13")


def examples():
    # Check the join schedules for three additive sets.
    for generators in [[3], [4, 7], [6, 10, 15]]:
        q = 7
        c = 32 * q ** (max(generators) - 1)
        m0 = c * q // 32
        for k in generators:
            mk = c // q ** (k - 1)
            assert mk * m0 ** (k - 1) * 32 ** (k - 1) == c**k
        reached = {0}
        charges = {0}
        for n in range(1, 90):
            if any(n - k in reached for k in generators):
                reached.add(n)
            charges = {a + b for a in charges for b in [-1] + [k - 1 for k in generators]}
            assert (0 in charges) == (n in reached)
    for d in range(2, 121):
        for r in range(1, d):
            x = F(32 * d, 4 * d + r)
            assert 6 < x < 8 and x * (4 * d + r) == 32 * d
            assert 32 * d + 32 / x == 32 * d + 4 + F(r, d)
    # At the disjoint cubic minimum, on multiples of 3 the denominator is integral.
    for n in range(3, 61, 3):
        alpha = 0
        for i in range(n + 1):
            a, b = 2 * i, n - i
            alpha += (
                comb(n, i) * 20**b * 32 ** min(a, b) * 6 ** max(a - b, 0) * 4 ** max(b - a, 0)
            )
        assert alpha < 3**n * 320 ** (2 * n // 3)
    print("Three length sets through n=89, rational denominators through d=120,")
    print("and the strict finite cubic bound at multiples of 3 through n=60")


if __name__ == "__main__":
    petersen()
    pair()
    order()
    quintic()
    examples()
    print("All finite checks passed.")
