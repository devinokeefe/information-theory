"""Checks for Section 7. Run with Python 3.10 or later, no dependencies.

With --terms, stdout is the coefficient table as TSV. Checks go to stderr.
Subset order is given by 'names', with A1 the least significant bit.
The checks cover finite models, entropy identities, and error accounting.
They do not replace the proofs for arbitrary systems or the limiting argument.
"""

from contextlib import redirect_stdout
from fractions import Fraction as F
from itertools import product
import sys


class Lin(dict):
    """Sparse linear forms. Integer keys are entropy bitmasks."""

    def __add__(self, other):
        if other == 0:
            return self
        out = Lin(self)
        for key, value in other.items():
            out[key] = out.get(key, 0) + value
            if not out[key]:
                del out[key]
        return out

    __radd__ = __add__

    def __mul__(self, n):
        return Lin({k: n * v for k, v in self.items() if n * v})

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def sub(self, rule):
        return sum((v * rule(k) for k, v in self.items()), Lin())

    def evaluate(self, h):
        return sum(v * h[k] for k, v in self.items())


def atom(s):
    return Lin({s: 1})


def disjoint(*sets):
    mask = 0
    for part in sets:
        assert not mask & part
        mask |= part
    return mask


def H(s, cond=0):
    total = disjoint(s, cond)
    return (atom(total) if total else Lin()) - (atom(cond) if cond else Lin())


def mutual_info(s, t, cond=0):
    disjoint(s, t, cond)
    return H(s, cond) - H(s, t | cond)


A, B, C, D, R = (1 << i for i in range(5))
x, y, z = mutual_info(A, B, C), mutual_info(A, C, B), mutual_info(B, C, A)
L = mutual_info(A, B) - mutual_info(A, B, D) - mutual_info(C, D)
T = H(A | C) + H(A | D) - H(A) - H(C | D)
assert T == mutual_info(C, D, A) + H(A, C | D)
inc = L - x
loss = y + z + mutual_info(A, D, B) + mutual_info(B, D, A)


def identities():
    assert inc == H(A, B) - y - mutual_info(A, D, B) - H(A, C | D) - mutual_info(
        C, D, A
    )
    assert -inc == (
        H(A | B)
        + H(A | C)
        + H(A | D)
        + H(B | C)
        + H(B | D)
        - H(A)
        - H(B)
        - H(C | D)
        - H(A | B | C)
        - H(A | B | D)
    )
    auxiliary = T + mutual_info(C, D, B) + H(B, C | D)
    assert loss == -2 * inc + 2 * H(A | B) - H(A) - H(B) - auxiliary
    # Copy R of C over AB. Independence terms mutual_info(R:E|AB) vanish.
    for i, j in ((A, B), (B, A)):
        for E in (C, D):
            assert mutual_info(i, E, j | R) == mutual_info(i, E, j) - mutual_info(
                R, E, j
            ) + mutual_info(R, E, A | B)
    assert mutual_info(C, D, A | R) - mutual_info(C, D, A) == mutual_info(
        C, R, A | D
    ) - mutual_info(C, R, A)
    assert mutual_info(C, R, A | D) + mutual_info(D, R, A) == mutual_info(C | D, R, A)
    assert mutual_info(C | D, R, A) + mutual_info(B, R, A | C | D) == mutual_info(
        B, R, A
    ) + mutual_info(C | D, R, A | B)
    for s in range(1, 128):
        alpha, beta = (1 << s) - 1, (s - 2) * (1 << (s - 1)) + 1
        assert alpha * 2 + 1 == (1 << (s + 1)) - 1
        assert alpha + 2 * beta == (s - 1) * (1 << s) + 1
    print("Classical identities and conditional-copy recurrence OK")


names = "A1 A2 B1 B2 C1 C2 D1 D2".split()
A1, A2, B1, B2, C1, C2, D1, D2 = (1 << i for i in range(8))
stars = (A1 | A2, B1 | B2, C1 | C2, D1 | D2)
X1, X2, P, Q = A1 | B1, A2 | B2, C1 | D1, C2 | D2
X, U, V = X1 | X2, X1 | stars[2], X2 | stars[3]


def labels(k):
    return sum(1 << j for j, pair in enumerate(stars) if pair & k)


def gamma(a, b, g, h):
    disjoint(a, b, g, h)
    result = mutual_info(a | g, b | h) - mutual_info(g, h)
    assert result == mutual_info(a, h, g) + mutual_info(b, a | g, h)
    assert result == H(a, g) + H(b, h) - H(a | b, g | h)
    return result


eC = gamma(C1, C2, X1 | D1, X2 | D2)
eD = gamma(D1, D2, X1 | C1, X2 | C2)
f = eC + eD + mutual_info(stars[2], stars[3])
gX = gamma(X1, X2, P, Q)
gC = mutual_info(C2, X2 | D2, X1 | C1)
gD = mutual_info(D1, U, X2 | D2)
e0 = f + gX + gC + gD
a, b, c, d = map(H, stars)
wA, wB, wC, wD = (H(j) + e0 for j in stars)
slacks = [H(stars[i // 2]) + e0 - H(1 << i) for i in range(8)]
lam = sum(slacks)
e, r, u, v = H(P | Q), H(X), H(U) - e0, H(V) - e0
ac, bc, ad, bd = map(H, (A1 | C1, B1 | C2, A2 | D1, B2 | D2))
G = r + ac + bc + ad + bd - a - b - e - u - v + 13 * lam
Z = 2 * G + 2 * r - a - b + 2 * lam
physical = (G, Z, wA)


def structure():
    assert disjoint(U, V) == disjoint(X1, X2, P, Q) == 255
    assert disjoint(A1 | C1, B1 | C2, A2 | D1, B2 | D2) == 255
    assert disjoint(X1 | C1, X2 | D2, D1, C2) == 255
    assert gC + gD == mutual_info(U, V) - mutual_info(X1 | C1, X2 | D2)
    assert lam == 2 * (a + b + c + d) + 8 * e0 - sum(H(1 << i) for i in range(8))

    def rep(h):
        return h.sub(lambda k: H(labels(k)))

    assert [rep(h) for h in (eC, eD, gX, gC, gD)] == [
        H(C, A | B | D),
        H(D, A | B | C),
        H(A | B, C | D),
        Lin(),
        Lin(),
    ]
    assert rep(e0) == H(C, A | B | D) + H(D, A | B | C) + mutual_info(C, D) + H(
        A | B, C | D
    )
    assert rep(lam) == 8 * rep(e0)
    assert rep(physical[0]) == x - L + (2 + 8 * 13) * rep(e0)
    assert rep(Z) == 2 * rep(G) + H(A, B) + H(B, A) + 16 * rep(e0)

    # The two orientations of Zhang-Yeung and the exact s = 2 slack.
    def zy(letter):
        return (
            mutual_info(A, B, letter)
            + mutual_info(A, letter, B)
            + mutual_info(B, letter, A)
            - inc
        )

    assert zy(C) + zy(D) == mutual_info(A, B) - mutual_info(C, D) + loss - 3 * inc
    extra = mutual_info(C, D) + H(A, B) + 547 * rep(e0)
    for letter in (A, B):
        extra += mutual_info(C, D, letter) + H(letter, C | D)
    assert rep(3 * G + Z + wA) == zy(C) + zy(D) + extra

    # A fair bit on A1 alone witnesses the failure of balance. A shared
    # bit on all four labels distinguishes the restrictions from pure CMIs.
    independent = [int(bool(k & A1)) for k in range(256)]
    shared = [0] + [1] * 255
    assert [f.evaluate(independent) for f in (e0, lam, *physical)] == [0, 1, 13, 29, 1]
    assert [f.evaluate(shared) for f in (e0, *physical)] == [1, 106, 228, 2]
    print("Eight-register cuts, label identification and balance examples OK")


def substitution():
    da, db, dc, dd, th, eta, p, wac, wbc, wad, wbd = map(
        atom, "dA dB dC dD theta eta p Wac Wbc Wad Wbd".split()
    )
    delta = da + db + dc + dd
    # Exponential log rates, ignoring o(1) terms.
    m_stack, n_stack = da + db + dc, da + db + dd
    m_clip = m_stack + 2 * th
    assert dc - 2 * th + n_stack == dd - 4 * th + m_clip == delta - 2 * th
    for h, w1, w2, theta in ((u, wac, wbc, th), (v, wad, wbd, 2 * th)):
        # log p_ij/n contributes -p; the saturated-span rank costs 4 theta.
        log_cap = -p + w1 + w2 - h + 4 * theta + eta
        removed = -p - h + 4 * theta + w1 + w2
        assert removed - log_cap == -eta
    lower = {
        A: a - eta,
        B: b - eta,
        C: e - eta - wD,
        C | D: e - eta,
        A | B | C: u + p - wac - wbc - 4 * th - eta,
        A | B | D: v + p - wad - wbd - 8 * th - eta,
    }
    upper = {
        A | B: r + p,
        A | C: ac + da + dc - wac,
        B | C: bc + db + dc - wbc,
        A | D: ad + da + dd - wad,
        B | D: bd + db + dd - wbd,
    }
    rhs = sum(v * (upper if v > 0 else lower)[k] for k, v in (-inc).items())
    assert rhs == G - 13 * lam - p + 2 * delta + 12 * th + 5 * eta
    rhs2 = 2 * rhs + 2 * upper[A | B] - lower[A] - lower[B]
    assert rhs2 == 2 * G + 2 * r - a - b - 26 * lam + 4 * delta + 24 * th + 12 * eta

    def limits(k):
        return {"theta": delta * F(1, 2), "eta": delta}.get(k, atom(k))

    assert G - rhs.sub(limits) == 13 * (lam - delta) + p
    assert Z - rhs2.sub(limits) == 28 * (lam - delta)
    print("Truncation, cap signs and limiting costs OK")


def basic(h, n):
    assert len(h) == (1 << n) and h[0] == min(h) == 0
    tight_s = tight_w = 0
    for assignment in product(range(4), repeat=n):
        X, Y, Z = [
            sum(1 << j for j, value in enumerate(assignment) if value == k)
            for k in range(1, 4)
        ]
        ssa = h[X | Z] + h[Y | Z] - h[Z] - h[X | Y | Z]
        wm = h[X | Y] - h[Y] + h[X | Z] - h[Z]
        assert min(ssa, wm) >= 0
        tight_s += ssa == 0
        tight_w += wm == 0
    print(
        f"{n} systems: nonnegative, {4**n} SSA and WM each, tight {tight_s} and {tight_w}"
    )


def witness():
    h4 = [[0, 2, 3, 4, 4][i.bit_count()] + (i == C | D) for i in range(16)]
    h8 = [h4[labels(k)] for k in range(256)]
    h9 = h8 + h8[::-1]
    assert h9 == h9[::-1]
    assert all(h8[k] <= h8[k | (1 << i)] for k in range(256) for i in range(8))
    assert [f.evaluate(h4) for f in (x, y, z, L, T)] == [0, 0, 0, 1, 0]
    for h in (h8, h9):
        assert not any(f.evaluate(h) for f in (eC, eD, gX, gC, gD, e0, lam, *slacks))
        assert [f.evaluate(h) for f in physical] == [-1, 0, 2]
    basic(h8, 8)
    basic(h9, 9)
    print("Repeated table and its pure lift: (G,Z,wA)=(-1,0,2), gap at s=2 is -1 OK")


def coordinate_table(dx, dy, dz):
    """The section of repeated tables, with either formal or rational inputs."""
    pair = dz + dx + dy
    top = pair + dy
    other = F(1, 2) * top
    return [
        0,
        dz,
        dz,
        pair,
        other,
        pair,
        pair,
        top,
        other,
        pair,
        pair,
        top,
        top,
        top,
        top,
        top,
    ]


def zero_face():
    """Check the basic certificate and the nine independent binary examples."""
    blocks = (X1, C1, D1), (X2, C2, D2)
    costs = [gX, eC, eD]
    lhs = Lin()
    for side in (0, 1):
        here, there = blocks[side], blocks[1 - side]
        for j, (big, partner) in enumerate(zip(here, there, strict=True)):
            outside = sum(here) ^ big
            far = sum(there) ^ partner
            assert costs[j] == mutual_info(big, sum(there), outside) + mutual_info(
                outside, partner, far
            )
            for a0 in [1 << k for k in range(8) if big & (1 << k)]:
                a1 = next(star ^ a0 for star in stars if star & a0)
                assert a1 & partner
                charge = H(a0, a1)
                wm = charge + H(a0, outside)
                ssa = charge - H(a0, outside | a1)
                assert 2 * charge + mutual_info(a0, a1, outside) == wm + ssa
                lhs += 2 * charge + e0
    assert lhs == 2 * lam - 8 * e0

    def ranks(columns):
        # Each column is the bit mask of a linear form in independent bits.
        values = []
        for mask in range(16):
            span = {0}
            for j, word in enumerate(columns):
                if mask & (1 << j):
                    span |= {v ^ word for v in span}
            values.append(len(span).bit_length() - 1)
        return values

    rows = []
    for cv, dv in ((1, 0), (0, 2), (1, 2)):
        ev = cv ^ dv
        for av, bv in ((ev, 0), (0, ev), (ev, ev)):
            vals = ranks((av, bv, cv, dv))
            assert all(vals[i] == vals[C] + vals[D] for i in (7, 11, 12, 13, 14, 15))
            assert not lam.evaluate([vals[labels(k)] for k in range(256)])
            rows.append([vals[i] for i in (1, 2, 4, 8, 3, 5, 9, 6, 10)])

    def determinant(matrix):
        if not matrix:
            return 1
        return sum(
            (-1) ** i * d * determinant([r[:i] + r[i + 1 :] for r in matrix[1:]])
            for i, d in enumerate(matrix[0])
            if d
        )

    assert determinant(rows) == -1
    print("Basic zero-face certificate and nine-dimensional determinant OK")


def section():
    dx, dy, dz = map(atom, "xyz")
    table = coordinate_table(dx, dy, dz)

    def restrict(f):
        return f.sub(lambda k: table[labels(k)])

    assert [restrict(f) for f in (e0, lam, G, Z, wA)] == [
        Lin(),
        Lin(),
        2 * dx - dy,
        6 * dx,
        dz,
    ]
    assert mutual_info(C, D, A).sub(table.__getitem__) == dx
    assert mutual_info(A, B).sub(table.__getitem__) == dz - dx - dy
    assert 2 * mutual_info(A, B, C).sub(table.__getitem__) == dz + dx - 2 * dy
    points = [(0, 1, 2), (0, 0, 1), (1, 0, 1), (1, 2, 3)]
    for point in points:
        h = coordinate_table(*point)
        # A four-letter polymatroid remains basic under repetition.
        for u, v in product(range(16), repeat=2):
            assert h[u | v] >= h[u]
            assert h[u] + h[v] >= h[u & v] + h[u | v]
        vec = [h[labels(k)] for k in range(256)]
        assert [f.evaluate(vec) for f in physical] == [
            2 * point[0] - point[1],
            6 * point[0],
            point[2],
        ]
    # Explicit binary construction of T. The word bits in each block are masks.
    cv, dv = [1, 2, 4, 8], [16, 32, 64, 128]
    av, bv = [1, 16, 4 ^ 64], [2, 32, 8 ^ 128]
    for mask, value in enumerate(coordinate_table(*points[-1])):
        span = {0}
        for i, word in enumerate((av, bv, cv, dv)):
            if mask & (1 << i):
                for form in word:
                    span |= {u ^ form for u in span}
        assert value == len(span).bit_length() - 1
    # Decomposition in the two sectors, as formal linear identities.
    p0, q0, u0, t0 = points
    for i, value in enumerate((dx, dy, dz)):
        assert (
            (2 * dx - dy) * u0[i] + dy * t0[i] + 2 * (dz - dx - dy) * q0[i]
        ) == 2 * value
        assert dx * t0[i] + (dy - 2 * dx) * p0[i] + (dz + dx - 2 * dy) * q0[i] == value
    print("Section identities, four basic generators and both sectors OK")

    def slack(j, v, w):
        return w - (2**j - 1) * v + (j - 2) * 2 ** (j - 1) + 1

    # Vertices of the broken line in Figure 1. Its endpoints are on
    # x = 0 and 2y = 1 + x. Affine slacks suffice between vertices.
    envelope = [
        (F(0), F(1, 63)),
        (F(1, 171), F(17, 171)),
        (F(1, 78), F(7, 39)),
        (F(1, 33), F(1, 3)),
        (F(5, 81), F(43, 81)),
    ]
    assert envelope[0][0] == 0 and 2 * envelope[-1][1] == 1 + envelope[-1][0]
    for i, (x0, y0) in enumerate(envelope):
        assert 2 * x0 < y0 <= (1 + x0) / 2 and x0 + y0 < 1
        h = coordinate_table(x0, y0, 1)
        vec = [h[labels(k)] for k in range(256)]
        g, z0, w = [f.evaluate(vec) for f in physical]
        for j in range(3, 7):
            value = (2**j - 1) * g + ((j - 2) * 2 ** (j - 1) + 1) * z0 + w
            assert value >= 0 and (value == 0) == (j in (6 - i, 7 - i))
    print("Figure 1 intersections and active inequalities OK")

    for s in range(3, 101):
        v = F(2 * s - 1, 4)
        w = 3 * 2 ** (s - 2) - F(s, 2) - 1
        weights = (v + F(1, 3), w - 2 * v - F(5, 6), F(1, 6))
        assert min(weights) >= 0
        coords = [(6 * a, b - 2 * a, c) for a, b, c in points[:3]]
        assert [
            sum(f * z for f, z in zip(weights, col, strict=True))
            for col in zip(*coords, strict=True)
        ] == [1, v, w]
        assert slack(s, v, w) == -F(1, 4)
        for j in range(1, 201):
            assert (slack(j, v, w) < 0) == (j == s)
            assert slack(j + 1, v, w) - slack(j, v, w) == 2**j * (F(j, 2) - v)
    print("Irredundancy witnesses for 3 <= s <= 100 against indices 1 to 200 OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions")
    if sys.argv[1:] not in ([], ["--terms"]):
        raise SystemExit("usage: python check.py [--terms]")
    with redirect_stdout(sys.stderr if "--terms" in sys.argv else sys.stdout):
        identities()
        structure()
        substitution()
        witness()
        zero_face()
        section()
    if "--terms" in sys.argv:
        print("mask\tG\tZ\twA\tregisters")
        for k in sorted(set().union(*physical)):
            print(
                k,
                *(form.get(k, 0) for form in physical),
                " ".join(x for j, x in enumerate(names) if k & (1 << j)),
                sep="\t",
            )
