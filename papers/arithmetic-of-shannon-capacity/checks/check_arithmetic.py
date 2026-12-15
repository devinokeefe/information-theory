"""Finite arithmetic checks for Sections 4 and 5.

Run with Python 3.10 or later, using only the standard library. All operations
are on integers, rational numbers or pairs representing Q(sqrt(65)).
"""

from fractions import Fraction as F
from itertools import combinations
from math import ceil, gcd, lcm

if not __debug__:
    raise RuntimeError("Run without -O")


def schedules():
    """Check integer copy counts for the indicated degrees in Section 4.2."""
    examples = [(1,), (3,), (4, 7), (6, 10, 15), (4, 8), (6, 12)]
    cases = 0
    for generators in examples:
        g = gcd(*generators)
        for d in range(1, g + 1):
            if g % d:
                continue
            # gamma = 2^(1/d). Choose q with 6 < q/gamma < 8.
            q = next(j for j in range(1, 17) if 2 * 6**d < j**d < 2 * 8**d)
            c = 32 * q ** (max(generators) - 1)
            m0 = c * q // 32
            assert 32 * m0 == c * q
            for k in generators:
                assert k % d == 0
                gamma_k = 2 ** (k // d)
                mk = c * gamma_k // q ** (k - 1)
                assert mk * q ** (k - 1) == c * gamma_k
                assert mk * (32 * m0) ** (k - 1) == c**k * gamma_k
            cases += 1
    print(f"Degree schedules: {cases} generator-set and divisor pairs")


def multiply(x, y):
    a, b = x
    c, d = y
    return a * c + 65 * b * d, a * d + b * c


def positive(x):
    """Exact sign of a + b sqrt(65) by comparison of squares."""
    a, b = x
    if b == 0:
        return a > 0
    if b > 0:
        return a >= 0 or 65 * b * b > a * a
    return a > 0 and a * a > 65 * b * b


def columns(x):
    """Store first the coordinates of h_j(x), then those of j h_j(x)."""
    a, b = x
    norm = a * a - 65 * b * b
    reciprocal = (32 * a / norm, -32 * b / norm)
    assert multiply(x, reciprocal) == (32, 0)
    result = {}
    for sign, base in [(1, x), (-1, reciprocal)]:
        h = F(1), F(0)
        for i in range(1, 5):
            h = multiply(h, base)
            j = sign * i
            result[j] = h + tuple(j * z for z in h)
    return result


def apply(v, coeff):
    return tuple(sum(c * v[j][i] for j, c in coeff.items()) for i in range(4))


def solve(v, indices, target):
    """Solve a four-column rational system. Return None for singular supports."""
    rows = [[v[j][i] for j in indices] + [F(target[i])] for i in range(4)]
    for k in range(4):
        r = next((i for i in range(k, 4) if rows[i][k]), None)
        if r is None:
            return None
        rows[k], rows[r] = rows[r], rows[k]
        rows[k] = [c / rows[k][k] for c in rows[k]]
        for i in range(4):
            if i != k:
                rows[i] = [x - rows[i][k] * y for x, y in zip(rows[i], rows[k])]
    coeff = dict(zip(indices, (row[-1] for row in rows)))
    assert apply(v, coeff) == target
    return coeff


def denominator(coeff):
    return lcm(*(q.denominator for q in coeff.values()))


def integral(coeff, scale):
    assert all((c * scale).denominator == 1 for c in coeff.values())
    return {j: int(c * scale) for j, c in coeff.items()}


def progression():
    """Test a = 1 + sqrt(65)/3, b = -1/5, using one common value of x."""
    y = (F(-1), F(1))
    original = columns(y)
    a = (F(1), F(1, 3), F(0), F(0))
    b = (F(-1, 5), F(0), F(0), F(0))
    bases = [tuple(range(1, 5)), tuple(range(-1, -5, -1))]
    early = [solve(original, js, t) for t in (a, b) for js in bases]
    assert all(q is not None for q in early)
    B = lcm(64, *(denominator(q) for q in early))
    x = tuple(z * F(B + 1, B) for z in y)
    assert positive((x[0] - 6, x[1])) and positive((8 - x[0], -x[1]))
    # The conjugate is negative and larger in absolute value than x.
    assert x[0] < 0 < x[1]
    v = columns(x)

    signed = []
    for target in (a, b):
        plus, minus = (solve(v, js, target) for js in bases)
        dp, dm = denominator(plus), denominator(minus)
        # Negative powers keep the old denominator dividing B and gain
        # up to four more factors of B. Positive powers absorb the old one.
        assert (B + 1) ** 4 % dp == B**5 % dm == 0
        assert gcd(dp, dm) == 1
        # Use the modular inverse to obtain Bezout coefficients.
        t = pow(dp, -1, dm)
        u = (1 - t * dp) // dm
        assert t * dp + u * dm == 1
        coeff = integral(plus, dp * t) | integral(minus, dm * u)
        assert apply(v, coeff) == target
        signed.append(coeff)
    u, w = signed
    print("Quadratic field: two signed integral targets, eight allowed exponents")

    # Reserve weight on every signed column, then search for a positive solution.
    eps = F(1, 10**6)
    sums = apply(v, dict.fromkeys(v, 1))
    residual = tuple(z - eps * s for z, s in zip(a, sums))
    assert positive(residual[:2])
    solution = None
    for support in combinations(v, 4):
        q = solve(v, support, residual)
        if q is not None and min(q.values()) >= 0:
            solution = q
            break
    assert solution is not None
    weights = {j: eps + solution.get(j, 0) for j in v}
    L = denominator(weights)
    p = integral(weights, L)
    assert min(p.values()) > 0
    assert apply(v, p) == tuple(L * z for z in a)
    print("Positive representation: eight positive multiplicities and zero derivative")

    # For each coordinate the minimum over r in [0, L-1] is at an endpoint.
    m0 = 1 + max(0, *(ceil(F(-w[j] - r * u[j], p[j])) for j in v for r in (0, L - 1)))
    assert L > 2
    tested = 0
    for m in (m0, m0 + 1):
        for r in (0, L // 2, L - 1):
            n = m * L + r
            c = {j: m * p[j] + r * u[j] + w[j] for j in v}
            assert min(c.values()) > 0
            assert apply(v, c) == tuple(n * z + t for z, t in zip(a, b))
            tested += 1
    print(
        f"Progression: {tested} value and derivative identities including both residue endpoints"
    )


if __name__ == "__main__":
    schedules()
    progression()
    print("All arithmetic checks passed.")
