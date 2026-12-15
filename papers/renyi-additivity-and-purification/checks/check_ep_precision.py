"""Enclose two-copy and one-copy comparisons for the seven-label ensemble.

Python 3.10+ standard library only. Run python check_ep_precision.py, or
python check_ep_precision.py --bits 1024 for a higher-precision repeat.
No finite flag array is built. C_p is a supplied bound, not inferred by search.
"""

import argparse
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import isqrt


G = F(9, 50176000)
Z, B = F(1, 4), F(5, 8)
P_ORDERS = (F(3, 2), F(5, 4), F(11, 10), F(21, 20), F(101, 100))
BITS = 768


def check(condition, text):
    if not condition:
        raise ArithmeticError(text)


def floor_root(n, d):
    """Integer Newton iteration from an upper bound, certified at exit."""
    if d == 2:
        x = isqrt(n)
    elif n < 2:
        x = n
    else:
        x = 1 << ((n.bit_length() + d - 1) // d)
        while True:
            y = ((d - 1) * x + n // x ** (d - 1)) // d
            if y >= x:
                break
            x = y
    check(x**d <= n < (x + 1)**d, "integer root")
    return x


def pow_bounds(x, exponent):
    """Enclose a positive rational power by adjacent dyadics."""
    if exponent < 0:
        return pow_bounds(1 / x, -exponent)
    check(x >= 0, "negative base")
    a, d = exponent.numerator, exponent.denominator
    value = x**a
    if d == 1 or value == 0:
        return value, value
    u, v = value.numerator, value.denominator
    shift = BITS - (u.bit_length() - v.bit_length()) // d
    if shift >= 0:
        u <<= shift * d
    else:
        v <<= -shift * d
    r = floor_root(u // v, d)
    step = F(2)**(-shift)
    return r * step, (r + (r**d * v != u)) * step


@dataclass(frozen=True)
class I:
    """Closed rational intervals. Only nonintegral powers need rounding."""
    lo: F
    hi: F

    @staticmethod
    def of(x):
        return x if isinstance(x, I) else I(F(x), F(x))

    def __add__(self, other):
        y = I.of(other)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, other):
        y = I.of(other)
        return I(self.lo - y.hi, self.hi - y.lo)

    def __rsub__(self, other):
        return I.of(other) - self

    def __mul__(self, other):
        y = I.of(other)
        ends = (self.lo * y.lo, self.hi * y.hi)
        if self.lo < 0 or y.lo < 0:
            ends += (self.lo * y.hi, self.hi * y.lo)
        return I(min(ends), max(ends))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = I.of(other)
        check(y.lo > 0, "nonpositive denominator")
        return self * I(1 / y.hi, 1 / y.lo)

    def __rtruediv__(self, other):
        return I.of(other) / self

    def __pow__(self, exponent):
        e = F(exponent)
        x, y = (self.lo, self.hi) if e >= 0 else (self.hi, self.lo)
        return I(pow_bounds(x, e)[0], pow_bounds(y, e)[1])

    def overlaps(self, other):
        y = I.of(other)
        return self.lo <= y.hi and y.lo <= self.hi


def sqrt(x):
    return I.of(x)**F(1, 2)


def show(x):
    """Both exact endpoints must round identically and pass a width test."""
    def out(v):
        with localcontext() as ctx:
            ctx.prec = 24
            return format(Decimal(v.numerator) / Decimal(v.denominator), ".23E")

    x = I.of(x)
    d = min(abs(x.lo), abs(x.hi))
    check(x.lo <= x.hi and x.lo * x.hi > 0, "uncertified sign")
    check((x.hi - x.lo) * 10**75 < d, "relative width >= 1e-75")
    check(out(x.lo) == out(x.hi), "ambiguous rounding")
    return out(x.lo)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def mv(matrix, vector):
    return [dot(row, vector) for row in matrix]


def unit(i):
    return tuple(int(j == i) for j in range(4))


# Each entry is (eigenvalue, unnormalized eigenvector). Active labels here
# have epsilon removed. Coordinates within a qubit pair are 00,01,10,11.
LABELS = [[(1, unit(i))] for i in range(4)] + [
    [(1, (1, 0, 0, 1)), (Z, unit(2))],
    [(B, (1, 0, 0, -1))],
    [(Z, unit(1))],
]


def group(x, y):
    """Reorder A1 B1 A2 B2 to A1 A2 B1 B2."""
    return [x[2*a+b] * y[2*c+d] for a, c, b, d in product(range(2), repeat=4)]


def root_trace(spectrum, K, diagonal_required=False):
    """tr sqrt(W K W), compressed to the orthogonal support of W."""
    values, vectors = zip(*spectrum)
    norms = [dot(x, x) for x in vectors]
    indices = range(len(values))
    for i, j in product(indices, repeat=2):
        check(i == j or dot(vectors[i], vectors[j]) == 0, "orthogonality")
    kv = [mv(K, v) for v in vectors]
    mat = [[values[i] * values[j] * dot(vectors[i], kv[j])
            for j in indices] for i in indices]
    if diagonal_required:
        for i, j in product(indices, repeat=2):
            expected = values[i]**2 * norms[i] if i == j else 0
            check(mat[i][j] == expected, "unexpected dependence on t")
    pending = set(indices)
    total = I.of(0)
    while pending:
        i = min(pending)
        pending.remove(i)
        others = [j for j in indices if j != i and mat[i][j] != 0]
        u = F(mat[i][i], norms[i])
        if not others:
            total += sqrt(u)
            continue
        check(len(others) == 1 and others[0] in pending, "block size > 2")
        j = others[0]
        pending.remove(j)
        check(all(k in (i, j) or not mat[j][k] for k in indices), "coupling")
        v = F(mat[j][j], norms[j])
        det = u * v - F(mat[i][j] * mat[j][i], norms[i] * norms[j])
        check(u > 0 and det > 0, "indefinite block")
        total += sqrt(u + v + 2 * sqrt(det))
    return total


def kappa(t):
    """Direct exact rational matrices for all 49 pairs, plus a formula check."""
    check(abs(t) < 1, "P and Q must be positive definite")
    R = [[F(i == j) + t * ({i, j} == {0, 3}) for j in range(4)]
         for i in range(4)]
    K = [[R[i//4][j//4] * R[i%4][j%4] for j in range(16)]
         for i in range(16)]  # 16(P tensor Q)
    diff = I.of(0)
    for r, s in product(range(7), repeat=2):
        spectrum = [(a * b, group(u, v))
                    for a, u in LABELS[r] for b, v in LABELS[s]]
        fixed = r not in (4, 5) or s not in (4, 5)
        trial = root_trace(spectrum, K, fixed)
        diff += trial - sum(d for d, v in spectrum)
    result = diff / 196  # 1/49 for the labels and 1/4 for the square root
    x = t*t / 2
    y = sqrt(1 - x)
    formula = (sqrt(1 + x + Z**4 + 2*Z**2*y) - 1 - Z**2
               + 2*B*(y - 1) + B**2*(sqrt(1 + x) - 1)) / 196
    check(result.overlaps(formula), "matrix and radical disagree")
    return result


def c_e(e):
    return (4 + (1 + B + 2*Z)*e) / 14


def lemma_constant(p):
    q = 2*p / (2*p - 1)
    k = (2 - I.of(2)**(q/2 - 1))**(1/q) - 1
    return (7 / (4*q*k))**(2*p - 1) / (4*p)


def epsilon_exponent(p, C):
    """Prove both the dyadic inequality and failure at the predecessor."""
    r = 2*p - 2
    threshold = (2*C/G)**r.denominator
    m = 0
    while (1 << (m * r.numerator)) < threshold.hi:
        m += 1
    if m:
        check((1 << ((m-1)*r.numerator)) < threshold.lo, "ambiguous m")
    return m


def upper_cost(p, e, C):
    """(U^2-c^2)/epsilon^2 for U=c+C epsilon^(2p)."""
    A = C * I.of(e)**(2*p - 2)
    return A, (2*c_e(e) + e*e*A)*A


def direct_one_copy(e, a, b):
    """Independent matrix check for p=3/2 where both parameters are rational."""
    N = [[(1+a)/2, 0, 0, b], [0, (1-a)/2, 0, 0],
         [0, 0, (1-a)/2, 0], [b, 0, 0, (1+a)/2]]
    M = [[N[2*(i//2)+j//2][2*(i%2)+j%2] for j in range(4)] for i in range(4)]
    for ev, v in [(1, (1, 0, 0, 1)), (a, (1, 0, 0, -1)),
                  (b, (0, 1, 1, 0)), (b, (0, 1, -1, 0))]:
        check(mv(M, v) == [ev*s for s in v], "reshuffled spectrum")
    K = [[dot(v, w) for w in N] for v in N]
    numerator = sum((1 if i < 4 else e) * root_trace(label, K)
                    for i, label in enumerate(LABELS)) / 7
    norm = (1 + a*sqrt(a) + 2*b*sqrt(b))**F(2, 3)
    return ((numerator / norm)**2 - c_e(e)**2) / (e*e)


def feasible_cost(p, e):
    """(F^2-c^2)/epsilon^2 for one explicit feasible dual witness."""
    c = c_e(e)
    u, v = 9*e/(112*c), 3*e/(112*c)
    a, b = I.of(u)**(2*p-1), I.of(v)**(2*p-1)
    check(0 < b.lo and b.hi < a.lo and a.hi < 1, "trial positivity")
    s = u*a + 2*v*b
    delta = 4*b**2 / (7 * (sqrt((1+a)**2 + 4*b**2) + 1 + a))
    w = delta / (c*(1+s))
    # L = (1+s)^(1/p) - 1. For tiny s integrate the derivative between
    # 0 and s to enclose L without losing relative accuracy by subtraction.
    if s.hi < F(1, 1 << (BITS//2)):
        L = I(s.lo / (p*(1+s.hi)), s.hi / p)
    else:
        L = (1+s)**(1/p) - 1
    result = (c/e)**2 * (L + (1+L)*w*(2+w))
    if p == F(3, 2):
        check(a.lo == a.hi and b.lo == b.hi, "exact parameters")
        direct = direct_one_copy(e, a.lo, b.lo)
        check(result.overlaps(direct), "direct one-copy evaluation")
        show(direct)
    elif p >= F(11, 10):
        # A second calculation uses the unscaled label sum and q-norm.
        # For smaller p, direct subtraction can lose hundreds of digits.
        q = 2*p / (2*p - 1)
        spect = sqrt((1+a)**2 + 4*b**2) + 1 - a
        active = (1+a+2*b + B*(1+a-2*b) + 2*Z*(1-a))*e/2
        norm = (1+a**q + 2*b**q)**(1/q)
        direct = (((spect + active)/(7*norm))**2 - c**2) / (e*e)
        check(result.overlaps(direct), "direct sum and q-norm")
        show(direct)
    return result


# sign columns refer to the trial at t=39/200 minus F^2 and U^2 respectively.
CASES = {
    P_ORDERS[0]: [("4.30e-4", "--"), ("4.25e-4", "+-"), ("4e-4", "+-"),
                  ("2e-4", "+-"), ("1e-4", "+-"), ("1e-8", "++")],
    P_ORDERS[1]: [("4e-4", "--"), ("3.3e-8", "--"), ("3.2e-8", "+-"),
                  ("1e-9", "+-"), ("1e-15", "++")],
    P_ORDERS[2]: [("4e-4", "--"), ("1.2e-20", "--"), ("1.1e-20", "+-"),
                  ("1e-22", "+-"), ("1e-38", "++")],
}


def bracket(p, right, k):
    """Enclose a zero of the feasible comparison. No uniqueness is assumed."""
    def sign(e):
        difference = k - feasible_cost(p, e)
        check(difference.lo > 0 or difference.hi < 0, "unresolved sign")
        return difference.lo > 0

    left = right / 1000
    check(sign(left) and not sign(right), "invalid initial bracket")
    for _ in range(272):
        mid = (left + right) / 2
        if sign(mid):
            left = mid
        else:
            right = mid
    return I(left, right)


def main():
    global BITS
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=BITS)
    BITS = parser.parse_args().bits
    check(BITS >= 768, "use at least 768 bits for this width target")
    print("root bits", BITS, " | displayed interval relative widths < 1e-75")
    print("g", show(G))
    weak, strong, control = F(1, 10), F(39, 200), F(1, 5)
    coeff = {}
    for t in (weak, strong, control):
        coeff[t] = kappa(t)
        check(coeff[t].lo > G, "kappa <= g")
        print("kappa", t, show(coeff[t]))
    check(c_e(F(1)) + G/4 < F(1, 2), "uniform slack")
    print("\np m epsilon C A gap_g gap_1/10 gap_39/200 half_g_epsilon_squared")
    for p in P_ORDERS:
        C = lemma_constant(p)
        m = epsilon_exponent(p, C)
        e = F(1, 1 << m)
        A, cost = upper_cost(p, e, C)
        check(A.hi <= G/2, "dyadic bound")
        check((G - cost).lo > G/2, "lower gap")
        check(feasible_cost(p, e).hi < cost.lo, "one-copy bound test")
        print(p, m, show(e), show(C), show(A), show(e*e*(G-cost)),
              show(e*e*(coeff[weak]-cost)), show(e*e*(coeff[strong]-cost)),
              show(G*e*e/2))
    print("\np epsilon trial_gap_1/10 trial_gap_39/200 lower_gap_39/200")
    for p, points in CASES.items():
        C = lemma_constant(p)
        for text, expected in points:
            e = F(text)
            A, cost = upper_cost(p, e, C)
            trial = feasible_cost(p, e)
            check(trial.hi < cost.lo, "one-copy bound test")
            D0 = (coeff[weak] - trial)*e*e
            D1 = (coeff[strong] - trial)*e*e
            D2 = (coeff[strong] - cost)*e*e
            signs = "".join("+" if d.lo > 0 else "-" for d in (D1, D2))
            check(signs == expected, "unexpected sign")
            print(p, text, show(D0), show(D1), show(D2))
    print("\np trial_crossing_1/10 trial_crossing_39/200 (272 bisections)")
    for p, right in zip(P_ORDERS[:3], (F("1e-3"), F("1e-7"), F("1e-19"))):
        print(p, show(bracket(p, right, coeff[weak])),
              show(bracket(p, right, coeff[strong])))
    print("PASS")


if __name__ == "__main__":
    main()
