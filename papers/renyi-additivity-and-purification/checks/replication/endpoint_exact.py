"""Exact block arithmetic for the two-copy endpoint witness. Python >=3.10."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product
from math import isqrt

if not __debug__:
    raise SystemExit("Run without -O. These checks use Python assertions.")

Z, QMINUS, BIG = Q(19, 25), Q(7, 25), Q(10**9)
A = 1 + QMINUS / 2 + 2 * Z + 2 * BIG
B = 1 + QMINUS**2 / 2 + 2 * Z**2 + 2 * BIG**2
G0 = A**2 / (18 * B)
# Each column is an unnormalized eigenvector, stored as (Alice, Bob, sign).
PLUS = ((0, 0, 1), (1, 1, 1))
MINUS = ((0, 0, 1), (1, 1, -1))
KETS = tuple(((i, j, 1),) for i, j in product(range(2), repeat=2))
BLOCKS = (
    ((Q(1), PLUS), (Z, KETS[2])),
    ((QMINUS, MINUS),),
    ((BIG, KETS[0]),),
    ((Z, KETS[1]),),
    ((BIG, KETS[1]),),
    ((BIG, KETS[2]),),
    ((BIG, KETS[3]),),
)


def label(a, b):
    r, i = divmod(a, 3)
    s, j = divmod(b, 3)
    offset = (j - i) % 3
    if s == r:
        return 1 if i == j else 0
    if (s - r) % 3 == 1:
        return 2 if offset == (0, 0, 1)[r] else 3
    return 4 + offset


def check_state():
    labels = [[label(a, b) for b in range(9)] for a in range(9)]
    expected = Counter({0: 2, 1: 1, 2: 1, 3: 2, 4: 1, 5: 1, 6: 1})
    for columns in [False, True]:
        for row in (zip(*labels) if columns else labels):
            assert Counter(row) == expected
            for power, goal in [(1, A), (2, B)]:
                tr = [[Q(0) for _ in range(2)] for _ in range(2)]
                for name in row:
                    for eig, ket in BLOCKS[name]:
                        for (a, b, s), (c, d, t) in product(ket, repeat=2):
                            if columns:
                                a, b, c, d = b, a, d, c
                            if b == d:
                                tr[a][c] += s * t * eig**power / len(ket)
                assert tr == [[goal, 0], [0, goal]]
    counts = Counter(k for row in labels for k in row)
    tr_z = sum(counts[k] * sum(w for w, _ in block) for k, block in enumerate(BLOCKS))
    assert tr_z**2 / (18**2 * 18 * B) == G0
    return counts


def local(i, j, t):
    """Unnormalized I+tH in the basis 00,01,10,11."""
    if i == j:
        return Q(1)
    return t if {i, j} == {0, 3} else Q(0)


def compressed(x, y, t):
    """Compressed sandwich, similar to symmetric PSD via column norms."""
    weights, cols = [], []
    for (s, v), (r, w) in product(BLOCKS[x], BLOCKS[y]):
        weights.append(s * r)
        cols.append([(2*a+c, 2*b+d, i*j) for (a, b, i), (c, d, j) in product(v, w)])
    m = []
    for k, v in enumerate(cols):
        row = []
        for l, w in enumerate(cols):
            val = sum(i*j * local(a, c, t) * local(b, d, t)
                      for (a, b, i), (c, d, j) in product(v, w))
            row.append(val * weights[k] * weights[l] / len(v))
        m.append(row)
    return m


def root_bounds(x, scale):
    """Inclusive fraction bounds, valid for rational x >= 0."""
    assert x >= 0
    k = isqrt((x.numerator * scale**2) // x.denominator)
    lo = Q(k, scale)
    hi = lo if lo**2 == x else Q(k+1, scale)
    assert lo**2 <= x <= hi**2
    return lo, hi


def trace_root_bounds(m, scale):
    """Exact component split. Each component here has dimension <= 2."""
    lo = hi = Q(0)
    unused = set(range(len(m)))
    while unused:
        i = unused.pop()
        connected = [j for j in unused if m[i][j] or m[j][i]]
        assert len(connected) <= 1
        if not connected:
            a, b = root_bounds(m[i][i], scale)
        else:
            j = connected[0]
            unused.remove(j)
            assert all(m[j][k] == m[k][j] == 0 for k in unused)
            tr = m[i][i] + m[j][j]
            det = m[i][i]*m[j][j] - m[i][j]*m[j][i]
            u, v = root_bounds(det, scale)
            a = root_bounds(tr + 2*u, scale)[0]
            b = root_bounds(tr + 2*v, scale)[1]
        lo += a
        hi += b
    return lo, hi


def witness_bounds(counts, t, digits):
    """Squared fidelity of a specified feasible witness, not a maximum."""
    assert abs(t) <= 1
    lo = hi = Q(0)
    for x, y in product(counts, repeat=2):
        u, v = trace_root_bounds(compressed(x, y, t), 10**digits)
        lo += counts[x] * counts[y] * u
        hi += counts[x] * counts[y] * v
    denom = 18 * B * 18**2
    return (lo/denom)**2, (hi/denom)**2


def show(x):
    with localcontext() as ctx:
        ctx.prec = 22
        return format(Decimal(x.numerator) / Decimal(x.denominator), ".18E") if x else "0"


def main():
    counts = check_state()
    print("All 81 flag blocks and both partial traces of Z and Z^2 checked exactly.")
    print(f"Tracial g0={show(G0)}, g0^2={show(G0**2)}")
    print("t  W(t)-g0^2 [midpoint]   enclosure width  sign")
    for t in map(Q, ["0", "1/1000", "-1/1000", "1/100", "1/10", "1/4", "1/2", "1"]):
        lo, hi = witness_bounds(counts, t, 75)
        x, y = witness_bounds(counts, t, 45)
        assert x <= lo <= hi <= y
        lo -= G0**2
        hi -= G0**2
        if not t:
            assert lo == hi == 0
        elif abs(t) <= Q(1, 4):
            assert lo > 0
        else:
            assert hi < 0
        sign = "+" if lo > 0 else "-" if hi < 0 else "0" if lo == hi == 0 else "?"
        print(f"{str(t):>7s} {show((lo+hi)/2):>28s} {show(hi-lo):>28s} {sign}")
    print("PASS. These enclosures compare against the tracial value only.")


if __name__ == "__main__":
    main()
