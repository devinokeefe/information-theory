"""Independent checks written from the graph specifications and statements."""

from itertools import product, combinations
from fractions import Fraction as Q
from math import gcd
from functools import reduce
from poly import factor, divmod_poly

if not __debug__:
    raise RuntimeError("Run without -O")


def dot(u, v):
    return (u & v).bit_count() % 2


def max_independent(nonconf):
    # Bits in row i give all possible partners for i in an independent code.
    best = []

    def visit(bits, selected):
        nonlocal best
        while bits:
            if len(selected) + bits.bit_count() <= len(best):
                return
            lo = bits & -bits
            bits -= lo
            i = lo.bit_length() - 1
            visit(bits & nonconf[i], selected + [i])
        if len(selected) > len(best):
            best = selected

    visit((1 << len(nonconf)) - 1, [])
    return best


def nonedges(vertices, edge):
    return [
        sum(1 << j for j, w in enumerate(vertices) if i != j and not edge(v, w))
        for i, v in enumerate(vertices)
    ]


def psd_rank(matrix):
    # Successive exact symmetric Schur complements. A zero diagonal needs a zero row.
    A = [list(map(Q, row)) for row in matrix]
    rk = 0
    while A:
        x = A[0][0]
        assert x >= 0
        if x == 0:
            assert all(y == 0 for y in A[0])
            A = [r[1:] for r in A[1:]]
            continue
        rk += 1
        A = [
            [A[i][j] - A[i][0] * A[0][j] / x for j in range(1, len(A))]
            for i in range(1, len(A))
        ]
    return rk


def cert_check(vertices, edge, gram, norm):
    n = len(vertices)
    for i, v in enumerate(vertices):
        assert sum(gram[i]) == n
        assert gram[i][i] == norm
        for j, w in enumerate(vertices):
            assert gram[i][j] == gram[j][i]
            if v != w and not edge(v, w):
                assert gram[i][j] == 0
    return psd_rank(gram)


def family():
    V = [i for i in range(64) if i.bit_count() % 2 == 1]
    e, j = 1, 63
    W = [z for z in range(64) if not dot(z, e) and not dot(z, j)]
    assert len(W) == 16

    def trans(z, c, gamma):
        alpha = dot(z, e) ^ 1
        u = z ^ e ^ (j if alpha else 0)
        assert u in W
        return e ^ u ^ c ^ (j if alpha ^ dot(c, u) ^ gamma else 0)

    shifts = list(product(W, (0, 1)))
    for v in V:
        assert sorted(trans(v, c, g) for c, g in shifts) == V
    for c, g in shifts:
        assert all(dot(v, w) == dot(trans(v, c, g), trans(w, c, g)) for v in V for w in V)
    blocks = [{trans(1 << i, c, g) for i in range(6)} for c, g in shifts]
    assert all(
        len(B) == 6 and all(not dot(v, w) for v, w in combinations(B, 2)) for B in blocks
    )
    coords = {v: [i for i, B in enumerate(blocks) if v in B] for v in V}
    for v in V:
        assert len(coords[v]) == 6
        for w in V:
            if v != w and dot(v, w):
                assert not set(coords[v]).intersection(coords[w])
    ex = lambda v, w: v != w and dot(v, w) == 1
    ey = lambda v, w: v != w and dot(v, w) == 0
    alphaX = max_independent(nonedges(V, ex))
    alphaY = max_independent(nonedges(V, ey))
    assert (len(alphaX), len(alphaY)) == (6, 4)
    GX = [[8 * (v == w) + Q(8, 5) * ex(v, w) for w in V] for v in V]
    GY = [[4 * (v == w) + 2 * ey(v, w) - 4 * ((v ^ w) == 63) for w in V] for v in V]
    rkx = cert_check(V, ex, GX, 8)
    rky = cert_check(V, ey, GY, 4)
    print(
        "X,Y: alpha",
        len(alphaX),
        len(alphaY),
        "handle Gram ranks",
        rkx,
        rky,
        "Y rank certificate clique count",
        len(blocks),
        "distinct cliques",
        len(set(map(frozenset, blocks))),
    )
    VP = [sum(1 << i for i in pair) for pair in combinations(range(5), 2)]
    ep = lambda v, w: not v & w
    ec = lambda v, w: v != w and bool(v & w)
    GP = [[4 * (v == w) + 2 * ep(v, w) for w in VP] for v in VP]
    GC = [[Q(5, 4) * (v & w).bit_count() for w in VP] for v in VP]
    rkp = cert_check(VP, ep, GP, 4)
    rkc = cert_check(VP, ec, GC, Q(5, 2))
    print(
        "P, complement: alpha",
        len(max_independent(nonedges(VP, ep))),
        len(max_independent(nonedges(VP, ec))),
        "handle Gram ranks",
        rkp,
        rkc,
    )


def sign_graph_checks():
    checked = 0
    for m in range(1, 10):
        for values in product((-1, 1), repeat=m // 2):
            s = [0] + [values[min(t, m - t) - 1] for t in range(1, m)]

            def best(sign):
                return max_independent(nonedges(range(m), lambda x, y: s[(x - y) % m] != sign))

            A, B = best(-1), best(1)
            V = list(product(range(m), repeat=2))

            def edge(v, w):
                return s[(v[0] - w[0]) % m] >= s[(v[1] - w[1]) % m]

            val = len(max_independent(nonedges(V, edge)))
            assert val == len(A) * len(B)
            checked += 1
            if m == 5 and s == [0, -1, 1, 1, -1]:
                for n in range(1, 5):
                    code = []
                    for a, b, Z in product(A, B, product(range(m), repeat=n - 1)):
                        path = (a,) + Z + (b,)
                        code.append(tuple(zip(path, path[1:])))
                    assert len(code) == 4 * 5 ** (n - 1)
                    assert all(
                        any(not edge(x, y) for x, y in zip(u, v))
                        for u, v in combinations(code, 2)
                    )
                    print("C5 sign construction n / size", n, len(code))
    print("cyclic sign functions tested (orders 1 through 9)", checked)


def degrees():
    count = 0
    for generators in ([1], [3], [4, 6], [6, 10, 15], [8, 12, 20], [4, 7, 10], [9, 18, 27]):
        g = reduce(gcd, generators)
        S = [True]
        for n in range(1, 61):
            S.append(any(n >= s and S[n - s] for s in generators))
        Ds = [-1] + [s - 1 for s in generators]
        sums = {0}
        for n in range(1, 61):
            sums = {a + b for a in sums for b in Ds}
            assert (0 in sums) == S[n]
        for d in range(1, g + 1):
            if g % d:
                continue
            t = 7 if d == 1 else 6**d + 2
            assert 6**d < t < 8**d
            if d > 1:
                assert t % 4 == 2
            N = 32 * t ** (max(generators) // d)
            for s in generators:
                assert N % (t ** (s // d)) == 0
            count += 1
    print("semigroup / degree parameter pairs", count)
    for d in range(2, 201):
        for r in range(1, d):
            x = Q(32 * d, 4 * d + r)
            assert 6 < x < 8
            assert 32 / x + max((4 * d + r) * x, 32 * d) == 32 * d + 4 + Q(r, d)
            assert 32 * (1 + 5 * d + r) <= 192 * d
    print("rational templates tested", sum(d - 1 for d in range(2, 201)))


def quintic():
    F = [-31424, 0, 1, 0, 0, 4]
    assert factor(F, 3) == [[2, 1], [2, 2, 1, 1, 1]]
    assert factor(F, 5) == [[2, 1, 1], [2, 4, 4, 1]]
    rem = [divmod_poly([2, 2, 1, 1, 1], g, 3)[1] for g in ([1, 0, 1], [2, 1, 1], [2, 2, 1])]
    assert rem == [[2, 1], [1], [0, 2]]
    print("quintic reductions mod 3, 5", factor(F, 3), factor(F, 5), "quartic remainders", rem)

    def f(x):
        return 4 * x**5 + x**2 - 31424

    l, r = Q(6), Q(8)
    assert f(l) < 0 and f(r) > 0
    for _ in range(65):
        mid = (l + r) / 2
        if f(mid) < 0:
            l = mid
        else:
            r = mid
    print("quintic root approx", float(l), "capacity approx", float(5 * l**4 + 2 * l))


if __name__ == "__main__":
    family()
    sign_graph_checks()
    degrees()
    quintic()
