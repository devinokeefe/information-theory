#!/usr/bin/env python3
"""Exact finite checks for the accompanying manuscript, using only Python.

All bounds use integers or fractions. No numeric eigensolver, random state,
or optimization library is used. These checks cover specified identities,
examples and inequalities, not the general analytical arguments.
"""

import argparse
from collections import Counter
from difflib import unified_diff
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import isqrt
from pathlib import Path


def require(condition, description):
    """Keep failures active under python -O."""
    if not condition:
        raise ArithmeticError(description)


def matrix(n, entry):
    return tuple(tuple(Q(entry(i, j)) for j in range(n)) for i in range(n))


def eye(n):
    return matrix(n, lambda i, j: i == j)


def scale(c, a):
    return matrix(len(a), lambda i, j: c * a[i][j])


def add(*terms):
    n = len(terms[0])
    require(all(len(t) == n for t in terms), "sum dimensions")
    return matrix(n, lambda i, j: sum(t[i][j] for t in terms))


def multiply(a, b):
    n = len(a)
    require(len(b) == n, "matrix dimensions")
    return matrix(n, lambda i, j: sum(a[i][k] * b[k][j] for k in range(n)))


def kron(a, b):
    d = len(b)
    return matrix(len(a) * d,
                  lambda i, j: a[i // d][j // d] * b[i % d][j % d])


def tensor(v, w):
    return tuple(x * y for x in v for y in w)


def dot(v, w):
    return sum(x * y for x, y in zip(v, w, strict=True))


def projector(v):
    """Orthogonal projector on a real, possibly unnormalized vector."""
    return matrix(len(v), lambda i, j: Q(v[i] * v[j], dot(v, v)))


def trace_other(a, keep):
    """Two qubits in Alice, Bob order. Keep either A or B."""
    index = (lambda i, k: 2 * i + k) if keep == "A" else (lambda i, k: 2 * k + i)
    return matrix(2, lambda i, j: sum(a[index(i, k)][index(j, k)] for k in (0, 1)))


def log_product(terms, multiplier):
    """Compute exp(multiplier * sum(weight * log(base))) exactly."""
    result = Q(1)
    for weight, base in terms:
        exponent = Q(weight) * multiplier
        require(exponent.denominator == 1 and base > 0, "formal logarithm")
        result *= Q(base)**exponent.numerator
    return result


def bell_and_cutoff():
    # alpha = 3/5, gamma = 3/4, p = (16,1)/17.
    # K columns are (4,+/-1)/sqrt(34), so 34R = diag(16,1).
    alpha, beta, gamma = Q(3, 5), Q(2, 3), Q(3, 4)
    require(beta == (1 - alpha) / alpha and gamma == 1 / (2 - beta),
            "order parameters")
    p, q = (Q(16, 17), Q(1, 17)), (Q(8, 9), Q(1, 9))
    require((q[0] / q[1])**4 == (p[0] / p[1])**3, "tilted law")
    # The normalized squared components (KKT contributions) equal q.
    require((Q(16, 2 * 9), Q(1, 9)) == q and sum(q) == 1, "stationarity")
    require(p[0] > p[1] > 0 and min(q) > 0, "no eigenvector letter")
    # Remove the positive diagonal sqrt(q^n) on both sides of the
    # tilted covariance. The remaining matrix must be the identity.
    for n in range(1, 6):
        d = 2**n
        rows = [tuple((-1)**((x & y).bit_count()) for x in range(d))
                for y in range(d)]
        for i, j in product(range(d), repeat=2):
            require(dot(rows[i], rows[j]) == d * (i == j), "Bell covariance")

    # At 2r = H(q), compare the two exact exponent expressions.
    # 1 < 16^(2/3) < 8 < 16 means H(p) < H(q) < H(p_(2/3)).
    require(1 < 16**2 < 8**3 < 16**3, "rate interval")
    fourth_power_T = Q(9**4, 34**3)
    # B = -(1/gamma) log(T); 27 clears all denominators.
    left = log_product([(-1 / (4 * gamma), fourth_power_T)]
                       + [(beta * x, x) for x in q], 27)
    right = log_product([(1, 2)] + [(x, x) for x in q]
                        + [(x, x / y) for x, y in zip(q, p, strict=True)], 27)
    require(left == right > 1, "discard exponent")
    require(beta * alpha / (2 * (1 - alpha)) == Q(1, 2), "log prefactor")
    return "Bell example: tilted law (8/9, 1/9), powers 1..5, cutoff identity"


def trine():
    # G = K* K, and 3G is the Gram matrix of the three unit columns.
    g = matrix(3, lambda i, j: (Q(i == j) - Q(1, 3)) / 2)
    require(sum(g[i][i] for i in range(3)) == 1, "trine normalization")
    require(multiply(g, g) == scale(Q(1, 2), g), "trine spectrum")
    v = scale(3, g)
    for i, j in product(range(3), repeat=2):
        require(v[i][j] == (1 if i == j else Q(-1, 2)), "trine Gram")
    cube = kron(kron(v, v), v)
    require(all(x != 0 for row in cube for x in row), "trine product Gram")
    require(multiply(cube, cube) == scale(Q(3, 2)**3, cube), "trine product rank")
    return "Trine example: rank 2, pairwise inner product -1/2"


@lru_cache(maxsize=None)
def root_bounds(x, n, scale=10**10):
    """Enclose the nonnegative nth root of a rational x between grid points."""
    require(x >= 0 and n >= 2, "invalid radical")
    target = x.numerator * scale**n // x.denominator
    if n == 2:
        lo = isqrt(target)
    else:
        lo, hi = 0, 1 << ((target.bit_length() + n - 1) // n)
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if mid**n <= target:
                lo = mid
            else:
                hi = mid
    lower, upper = Q(lo, scale), Q(lo + 1, scale)
    require(lower**n <= x < upper**n, "radical not enclosed")
    return lower, upper


def diagonal_upper(r, s):
    """Upper bound on Tr[(sqrt(D) H diag(r,s) H* sqrt(D))^(3/5)]."""
    tr = 11 * (r + s) / 2
    det = 10 * r * s
    low, high = root_bounds(tr**2 - 4 * det, 2)
    large = (tr + high) / 2
    small = (tr - low) / 2
    return sum(root_bounds(x**3, 5)[1] for x in (large, small))


def parity(grid):
    # At alpha=3/5, u:v=10:1, the common one-copy scalar
    # 2^(-4/5) 11^(-3/5) cancels in the comparison with two copies.
    # For every grid cell, raise both entries of the diagonal multiplier
    # to rational upper bounds. The resulting matrix dominates it in
    # positive semidefinite order, so both ordered eigenvalues increase.
    one = Q(0)
    for i in range(grid):
        r = root_bounds((1 + Q(i + 1, grid))**4, 3)[1]
        s = root_bounds((1 - Q(i, grid))**4, 3)[1]
        one = max(one, diagonal_upper(r, s))

    # At t=1 the two parity blocks are rank one, with nonzero
    # eigenvalues equal to 2^(1/3) times 10^2 + 1 and 2*10.
    two = sum(root_bounds(Q(2 * x**3), 5)[0] for x in (101, 20))
    return one, two


def parity_test():
    upper, lower = parity(128)
    require(upper < 5 and lower > Q(631, 25), "parity interval test")
    return "Parity test: 128 intervals, scaled diagonal maximum < 5, two-copy test > 631/25"


def flag_matrices():
    # Row differences are uniformly distributed, so the Fourier rows
    # at each nonzero frequency are orthogonal, without rounding roots
    # of unity. The small arrays are examples of the general construction.
    for prime, dim in ((2, 4), (7, 2)):
        labels = list(product(range(prime), repeat=dim))
        n = len(labels)
        arr = [[dot(i, j) % prime for j in labels] for i in labels]
        for row, other in combinations(arr, 2):
            counts = Counter((u - v) % prime for u, v in zip(row, other, strict=True))
            require(all(counts[k] == n // prime for k in range(prime)),
                    "Fourier row difference")
        counts = Counter(s for row in arr for s in row)
        for k in range(prime):
            expected = (n - 1) * (n // prime) + n * (k == 0)
            require(counts[k] == expected, "flag frequencies")
    return "Register labels: Fourier orthogonality for N=16 and N=49"

# Real unnormalized support vectors for the two qubits in copy order.
BELL_PLUS = (1, 0, 0, 1)
BELL_MINUS = (1, 0, 0, -1)
BITS = {(a, b): eye(4)[2 * a + b] for a, b in product(range(2), repeat=2)}


def block_label(row, col):
    r, i = row
    s, j = col
    group, offset = (s - r) % 3, (j - i) % 3
    if group == 0:
        return "minus" if offset == 0 else "plus"
    if group == 1:
        return (0, 0) if offset == (0, 0, 1)[r] else "balance"
    return ((0, 1), (1, 0), (1, 1))[offset]


def block_matrices(z, b, spectator):
    out = {bits: scale(spectator, projector(v)) for bits, v in BITS.items()}
    out["plus"] = add(projector(BELL_PLUS), scale(z, projector(BITS[1, 0])))
    out["minus"] = scale(b, projector(BELL_MINUS))
    out["balance"] = scale(z, projector(BITS[0, 1]))
    return out


def endpoint():
    z, b, big = Q(19, 25), Q(7, 25), 10**9
    blocks = block_matrices(z, b, big)
    flags = list(product(range(3), repeat=2))
    entries = {(r, s): block_label(r, s) for r, s in product(flags, repeat=2)}
    counts = Counter({"plus": 2, "minus": 1, "balance": 2})
    counts.update(BITS.keys())
    for f in flags:
        require(Counter(entries[f, s] for s in flags) == counts, "row labels")
        require(Counter(entries[r, f] for r in flags) == counts, "column labels")

    # Checking both partial traces of Z^2 also checks the isometry
    # normalization and complementary Choi marginal of Section 7.
    constants = {}
    for h in (1, 2):
        power = {k: (m if h == 1 else multiply(m, m)) for k, m in blocks.items()}
        constants[h] = 1 + b**h / 2 + 2 * z**h + 2 * big**h
        target = scale(constants[h], eye(2))
        for f in flags:
            alice = add(*(trace_other(power[entries[f, j]], "A") for j in flags))
            bob = add(*(trace_other(power[entries[i, f]], "B") for i in flags))
            require(alice == bob == target, "partial traces")
    g0 = constants[1]**2 / (18 * constants[2])
    require(0 < g0 < 1, "tracial fidelity")

    vertices = {(side, flag, bit) for side in "AB" for flag in flags for bit in (0, 1)}
    graph = {v: set() for v in vertices}
    for (i, j), k in entries.items():
        if k in BITS:
            a, d = k
            x, y = ("A", i, a), ("B", j, d)
            graph[x].add(y)
            graph[y].add(x)
    seen, todo = set(), [("A", (0, 0), 0)]
    while todo:
        x = todo.pop()
        if x not in seen:
            seen.add(x)
            todo.extend(graph[x] - seen)
    require(seen == vertices and all(len(s) == 2 for s in graph.values()),
            "large-weight graph")
    poincare = Q(len(vertices)**2, 2)
    require(poincare == 648 and big / (2 * poincare) > 3 * 20000,
            "diagonal error budget")

    # Local error bounds for D <= 1 and the grouped coherence bound.
    tolerance = Q(1, 1000)
    require(Q(9, 8) + Q(9, 4) * z < 6, "diagonal-only terms")
    require(Q(1 + 2 + 4 + 8, 2) <= 8, "four-factor telescoping")
    require(8**2 / (4 * tolerance) + 6 <= 20000, "square inequality")
    op = max(abs(2 - b * (1 + z)), 1 + b * (1 + z))
    net = (op - 2 * z) / (2 * (1 + z)) + 3 * tolerance
    require(net == -Q(7, 11000), "coherence margin")
    return f"Endpoint: 81 blocks, both partial traces for Z and Z^2, 36-cycle, net {net}"


def act(v, sides):
    """Apply H_A, H_B or H_A H_B to a vector on A1 B1 A2 B2."""
    out = [0] * 16
    for pos, bits in enumerate(product((0, 1), repeat=4)):
        new_bits = list(bits)
        for side in sides:
            if bits[side] != bits[side + 2]:
                break
            new_bits[side] = new_bits[side + 2] = 1 - bits[side]
        else:
            index = sum(x << (3 - i) for i, x in enumerate(new_bits))
            out[index] += v[pos]
    return tuple(out)


def compressions():
    # Orthogonal bases, unit norm except that the Bell vectors have
    # norm sqrt(2). Each unnormalized Bell pair has squared norm four.
    support = {bits: (v,) for bits, v in BITS.items()}
    support.update(plus=(BELL_PLUS, BITS[1, 0]), minus=(BELL_MINUS,),
                   balance=(BITS[0, 1],))
    signs = {"plus": 1, "minus": -1}
    for a, b in product(support, repeat=2):
        basis = [tensor(x, y) for x, y in product(support[a], support[b])]
        for j, v in enumerate(basis):
            ha, hb, u = act(v, [0]), act(v, [1]), act(v, [0, 1])
            for i, w in enumerate(basis):
                k_entry = dot(w, ha) + dot(w, hb)
                u_entry = dot(w, u)
                coupled = a == b == "plus" and {i, j} == {0, 3}
                expect_k = 2 if coupled else 0
                expect_u = 2 * signs.get(a, 0) * signs.get(b, 0) if i == j == 0 else 0
                require((k_entry, u_entry) == (expect_k, expect_u),
                        f"compressed entry {a}, {b}, {i}, {j}")
    return "Coherent test: all K and U entries for 49 ordered block types"


def gain(plus, minus, z, b, a_num):
    # Direct lower enclosures at t=1/10. Both coefficients multiplying
    # u and w in the gain, and the coefficient of u inside a, are positive.
    t = Q(1, 10)
    u, w, a = (Q(num, 100000) for num in (99749, 100249, a_num))
    require(u**2 <= 1 - t**2 / 2 and w**2 <= 1 + t**2 / 2, "u and w")
    require(a**2 <= 1 + t**2 / 2 + z**4 + 2 * z**2 * u, "coupled radical")
    increment = (plus**2 * (a - 1 - z**2) + 2 * plus * minus * b * (u - 1)
                 + minus**2 * b**2 * (w - 1))
    quadratic = ((plus - minus * b)**2 - 2 * plus**2 * z**2 / (1 + z**2)) / 4
    require(increment > 0 and quadratic > 0, "strict two-copy gain")
    return increment, quadratic


def margins():
    a, c = gain(18, 9, Q(19, 25), Q(7, 25), 157826)
    require(a == Q(121581, 62500000) and c == 81 * Q(9057, 1232500),
            "dimension-18 increment")
    z, b = Q(1, 4), Q(5, 8)
    h, d = gain(1, 1, z, b, 106470)
    require(h == Q(9, 256000) and d == Q(25, 4352), "purification increment")
    active = block_matrices(z, b, 1)
    summed = add(*(active[k] for k in ("plus", "minus", "balance")))
    for side in "AB":
        require(trace_other(summed, side) == scale((1 + 2 * z + b) / 2, eye(2)),
                "balanced active terms")
    require((abs(1 / (1 + z) - b) - z / (1 + z)) / 2 == -Q(1, 80),
            "purification coherence margin")
    return f"At t=1/10: unnormalized gain >= {a}, seven-label mean gain >= {h/196} * eps^2"


def cq_example():
    # Equiprobable qubit states rho = (I + 31 P) / 33 for rank-one
    # projectors on the Z and X eigenvectors. At the tracial test and
    # alpha=3/5, the gradient of each summand is proportional to
    # rho^(3/5), hence to I + 7 P, with the same factor for every letter.
    ps = [projector(v) for v in ((1, 0), (0, 1), (1, 1), (1, -1))]
    require(multiply(ps[0], ps[2]) != multiply(ps[2], ps[0]), "noncommuting letters")
    require(32**3 == 8**5, "CQ power")
    grads = [add(eye(2), scale(7, p)) for p in ps]
    average = scale(Q(1, 4), add(*grads))
    require(average == scale(Q(9, 2), eye(2)), "CQ gradient")
    pairs = [kron(u, v) for u, v in product(grads, repeat=2)]
    require(scale(Q(1, 16), add(*pairs)) == kron(average, average),
            "CQ product gradient")
    return "Classical-quantum example: scalar gradients for 4 letters and 16 pairs"


def purification_constants():
    # Sign checks for the one-copy estimate, independent of any target p.
    z, b = Q(1, 4), Q(5, 8)
    require(Q(17, 16) < (2 - z - b)**2, "active sum norm")
    require((1 + b - z) / 4 == Q(11, 32), "diagonal coefficient")
    require(2 + 2 * Q(11, 16) == Q(27, 8) < Q(7, 2), "tail coefficient")
    g = Q(9, 50176000)
    require(2 * Q(7, 16) + 5 * g / 8 < 1 and Q(5, 8) < Q(36, 49),
            "two-copy comparison")
    exponents = []
    for p in (Q(2), Q(3, 2)):
        q = 2 * p / (2 * p - 1)
        # q/2 - 1 = -1/n at these two example orders.
        n = 1 / (1 - q / 2)
        require(n.denominator == 1, "example root degree")
        root_lo, root_hi = root_bounds(Q(1, 2), n.numerator)
        # Bound kappa = (2 - 2^(q/2 - 1))^(1/q) - 1 from both sides.
        k_lo = root_bounds((2 - root_hi)**q.denominator, q.numerator)[0] - 1
        k_hi = root_bounds((2 - root_lo)**q.denominator, q.numerator)[1] - 1
        require(0 < k_lo <= k_hi, "kappa enclosure")
        power = 2 * p - 1
        require(power.denominator == 1, "example conjugate degree")

        def constant(k):
            return (7 / (4 * q * k))**power.numerator / (4 * p)

        c_lo, c_hi = constant(k_hi), constant(k_lo)
        # Locate the exact ceiling in the dyadic prescription using
        # only integer powers, then check the selected margin.
        degree = power.numerator - 1
        level = 0
        while 2**(degree * level) < 2 * c_hi / g:
            level += 1
        require(level > 0 and 2**(degree * (level - 1)) < 2 * c_lo / g,
                "dyadic ceiling")
        eps = Q(1, 2**level)
        require(c_hi * eps**degree <= g / 2, "one-copy error")
        eta = g * eps**2 / 8
        rank_power = 2 * p / (p - 1)
        require(rank_power.denominator == 1, "example truncation degree")
        rank = (9 / eta)**rank_power.numerator
        require(rank.denominator == 1, "integer truncation rank")
        delta = (eta / (24 * rank))**2
        require(0 < delta < 1 and (8 * rank)**2 * delta == (eta / 3)**2,
                "net precision")
        # The expression K = (1 + 2/delta)^(4*rank^2) stays symbolic.
        exponents.append(f"p={p} gives L={level}")
    return "Purification constants: " + ", ".join(exponents)


def coefficient_grams():
    # A complex example of the Gram identity in the label-replacement
    # argument. Pairs encode Gaussian integers. Each of the two families
    # has four rows indexed by (qubit, Schmidt term), with different
    # ancillary dimensions. The common normalizations cancel.
    def total(values):
        real = imag = 0
        for x, y in values:
            real += x
            imag += y
        return real, imag

    def mul(z, w):
        a, b = z
        c, d = w
        return a*c - b*d, a*d + b*c

    def gram(u, v):
        return total(mul(z, (a, -b)) for z, (a, b) in zip(u, v, strict=True))

    left = (((1, 2), (2, -1), (0, 1)), ((1, -1), (0, 2), (3, 0)),
            ((2, 1), (1, 0), (0, -2)), ((0, 1), (2, 2), (-1, 3)))
    right = (((-1, 2), (1, 1)), ((2, 0), (1, 3)),
             ((2, 1), (0, -2)), ((1, -2), (0, 3)))
    coeff = (3, 4)
    bits = list(product((0, 1), repeat=2))
    rows = {}
    for x, y in bits:
        rows[x, y] = [
            total(mul((coeff[k], 0), mul(left[2*x+k][r], right[2*y+k][s]))
                  for k in range(2))
            for r, s in product(range(3), range(2))]
    nonreal = False
    for (x, y), (a, b) in product(bits, repeat=2):
        direct = gram(rows[x, y], rows[a, b])
        compressed = total(
            mul((coeff[k] * coeff[l], 0),
                mul(gram(left[2*x+k], left[2*a+l]),
                    gram(right[2*y+k], right[2*b+l])))
            for k, l in product(range(2), repeat=2))
        require(direct == compressed, "complex row Gram identity")
        nonreal = nonreal or direct[1] != 0
    require(nonreal, "Gram test must distinguish complex conjugation")
    return "Label replacement: complex row Gram identity, 16 entries"


def order_zero():
    table = ((1, 4), (4, 4))
    require(sum(map(sum, table)) == 13
            and table[0][0] * table[1][1] != table[0][1] * table[1][0],
            "normalized table is nonproduct")
    # A pair (a,b) denotes a + i*sqrt(7)*b. Divide all entries by 26.
    coeff = (
        ((2, 0), (3, 1), (3, -1), (-8, 0)),
        ((4, 0), (-4, 0), (8, 0), (-8, 0)),
        ((4, 0), (8, 0), (-4, 0), (-8, 0)),
        ((8, 0), (-8, 0), (-8, 0), (8, 0)),
    )
    target = scale(Q(1, 13**2), kron(table, table))
    for i, row in enumerate(coeff):
        require(all(sum(part) == 0 for part in zip(*row, strict=True)), "phase sums")
        for j, (a, b) in enumerate(row):
            require(Q(a*a + 7*b*b, 26**2) == target[i][j], "phase magnitudes")
    # A nonzero real minor shows the chosen matrix has rank exactly 3.
    (a, b, c), (d, e, f), (g, h, i) = (
        tuple(u for u, _ in row[:3]) for row in coeff[1:])
    require(a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g) != 0, "minor")
    return "Order zero: correct squared amplitudes, zero row sums, rank 3"


def werner_sign():
    # Sign in Baghali Khanian and Negari, Eq. (10), using f=1/64.
    f = Q(1, 64)
    require(3 * f / (1 - f) == Q(1, 21), "Werner square root")
    # (1 - 1/sqrt(21))/4 > 25/128, and 2h(25/128) > log(8/3).
    require(Q(1, 21) < (1 - 4 * Q(25, 128))**2, "entropy argument")
    require(3**64 * 128**128 > 8**64 * 25**25 * 103**103, "entropy sign")
    return "Order one: strict entropy comparison at singlet weight 1/64"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", action="store_true",
                        help="compare the report with the adjacent expected.txt")
    args = parser.parse_args()
    checks = (bell_and_cutoff, trine, parity_test, flag_matrices, endpoint,
              compressions, margins, cq_example, purification_constants,
              coefficient_grams, order_zero, werner_sign)
    report = [check() for check in checks]
    report.append(f"PASS: {len(checks)} finite checks")
    if args.compare:
        expected = Path(__file__).with_name("expected.txt")
        lines = expected.read_text(encoding="utf-8").splitlines()
        if report != lines:
            diff = unified_diff(lines, report, "expected.txt", "observed", lineterm="")
            raise SystemExit("\n".join(diff))
    print("\n".join(report))


if __name__ == "__main__":
    main()
