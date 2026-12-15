"""Exact quadratic-field check of signed powers, a positive cone and residue absorption."""

from fractions import Fraction as Q
from itertools import combinations
from math import gcd, lcm

if not __debug__:
    raise RuntimeError("Run without -O")

zero = (Q(0), Q(0))


def mul(x, y):
    a, b = x
    c, d = y
    return (a * c + 2 * b * d, a * d + b * c)


def inv(x):
    a, b = x
    return (a / (a * a - 2 * b * b), -b / (a * a - 2 * b * b))


def scale(x, t):
    return tuple(a * t for a in x)


def v(x, j):
    h = (Q(1), Q(0))
    arg = x if j > 0 else scale(inv(x), 32)
    for _ in range(abs(j)):
        h = mul(h, arg)
    return h + scale(h, j)


def positive(x):
    a, b = x
    if not b:
        return a > 0
    if b < 0:
        return a > 0 and a * a > 2 * b * b
    return a >= 0 or 2 * b * b > a * a


def suitable(x):
    a, b = x
    # Here b>0, a<0, hence the conjugate is negative of greater magnitude.
    return b > 0 and a < 0 and positive((a - 6, b)) and positive((8 - a, -b))


def solve(columns, z):
    size = len(z)
    R = [list(row) + [c] for row, c in zip(zip(*columns), z)]
    for i in range(size):
        pivot = next((j for j in range(i, size) if R[j][i]), None)
        if pivot is None:
            return None
        R[pivot], R[i] = R[i], R[pivot]
        R[i] = [a / R[i][i] for a in R[i]]
        for j in range(size):
            if j != i:
                R[j] = [a - R[j][i] * b for a, b in zip(R[j], R[i])]
    return tuple(row[-1] for row in R)


def combine(vectors, coefs):
    return tuple(sum(coefs.get(j, 0) * vec[i] for j, vec in vectors.items()) for i in range(4))


def sample():
    y = (Q(-1), Q(5))
    assert suitable(y)
    targets = [(Q(0), Q(1, 5)) + zero, (Q(-3), Q(2, 7)) + zero, (Q(7, 11), Q(-1, 13)) + zero]
    J = range(1, 5)
    expansions = {}
    D = 1
    for idx, z in enumerate(targets):
        for sign in (-1, 1):
            coeff = solve([v(y, j * sign) for j in J], z)
            assert coeff
            expansions[(idx, sign)] = coeff
            D = lcm(D, *(a.denominator for a in coeff))
    N = 12 * D
    x = scale(y, Q(N + 1, N))
    assert suitable(x)
    U = (N + 1) ** 4
    V = D * N**4
    assert gcd(U, V) == 1
    r = pow(U, -1, V)
    s = (1 - r * U) // V
    assert r * U + s * V == 1
    vectors = {j * sign: v(x, j * sign) for j in range(1, 11) for sign in (1, -1)}
    signed = []
    for idx, z in enumerate(targets):
        cp = {j: c * (N**j) * (N + 1) ** (4 - j) for j, c in zip(J, expansions[idx, 1])}
        cn = {-j: c * D * (N + 1) ** j * N ** (4 - j) for j, c in zip(J, expansions[idx, -1])}
        assert combine(vectors, cp) == scale(z, U)
        assert combine(vectors, cn) == scale(z, V)
        coefs = {j: r * c for j, c in cp.items()} | {j: s * c for j, c in cn.items()}
        assert all(c.denominator == 1 for c in coefs.values())
        assert combine(vectors, coefs) == z
        signed.append(coefs)
    # Give positive slack to every exponent in the signed lattices.
    delta = Q(1, 10**8)
    slack = {j: delta for j in vectors if abs(j) <= 4}
    residual = tuple(x - y for x, y in zip(targets[0], combine(vectors, slack)))
    assert positive(residual[:2])
    for js in combinations(vectors, 4):
        y0 = solve([vectors[j] for j in js], residual)
        if y0 and min(y0) >= 0:
            break
    else:
        raise AssertionError("four-generator search exhausted")
    for j, c in zip(js, y0):
        slack[j] = slack.get(j, Q(0)) + c
    assert combine(vectors, slack) == targets[0]
    T = lcm(*(c.denominator for c in slack.values()))
    M = {j: T * c for j, c in slack.items()}
    assert all(c.denominator == 1 and c >= 0 for c in M.values())
    assert all(M[j] >= 1 for j in signed[0])
    q0 = 1 + int(
        max(
            -(T - 1) * min(0, signed[0][j]) - min(0, B[j])
            for j in signed[0]
            for B in signed[1:]
        )
    )
    threshold = q0 * T
    for offset in (0, 1, T - 1, 2 * T + 5):
        n = threshold + offset
        q, r0 = divmod(n, T)
        for idx, B in enumerate(signed[1:], 1):
            mults = {
                j: q * M.get(j, 0) + r0 * signed[0].get(j, 0) + B.get(j, 0) for j in vectors
            }
            assert all(c.denominator == 1 and c >= 0 for c in mults.values())
            expected = tuple(n * a + b for a, b in zip(targets[0], targets[idx]))
            assert combine(vectors, mults) == expected
    print(
        "quadratic example common denominator",
        D,
        "N",
        N,
        "cone support after reserving slack",
        js,
    )
    print(
        "verified signed targets",
        len(targets),
        "residue period digits",
        len(str(T)),
        "threshold digits",
        len(str(threshold)),
        "translated checks",
        8,
    )


if __name__ == "__main__":
    sample()
