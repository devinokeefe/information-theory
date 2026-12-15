"""Exact finite checks of the digit formulas. Only the standard library is used.

The numerators and denominators of all probabilities in the examples are
integers. A sum of rational multiples of binary logarithms of rational numbers
is represented by its coefficients of log2(prime), with log2(2) = 1.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product


def require(condition, msg):
    if not condition:
        raise ArithmeticError(msg)


@lru_cache(maxsize=None)
def factors(n):
    require(n > 0, "Expected positive argument of logarithm")
    result = []
    d = 2
    while d * d <= n:
        count = 0
        while n % d == 0:
            count += 1
            n //= d
        if count:
            result.append((d, count))
        d += 1
    if n > 1:
        result.append((n, 1))
    return tuple(result)


def log_term(result, weight, x):
    for d, e in factors(x.numerator):
        result[d] += weight * e
    for d, e in factors(x.denominator):
        result[d] -= weight * e


def entropy(result, weight, law):
    require(sum(law.values()) == 1, "Mass is not one")
    for q in law.values():
        require(q > 0, "Expected positive mass on support")
        log_term(result, -weight * q, q)


def independent(a, b):
    return {(x, y): u*v for x, u in a.items() for y, v in b.items()}


def uniform(m):
    return {x: F(1, m) for x in range(m)}


def shifted(m, digit):
    return {(digit + z) % m: F(1, 2 ** min(z+1, m-1)) for z in range(m)}


def determinant(rows):
    rows = [r.copy() for r in rows]
    value = F(1)
    for k in range(len(rows)):
        index = next((i for i in range(k, len(rows)) if rows[i][k]), None)
        if index is None:
            return F(0)
        if index != k:
            rows[index], rows[k] = rows[k], rows[index]
            value *= -1
        pivot = rows[k][k]
        value *= pivot
        for row in rows[k+1:]:
            scale = row[k] / pivot
            for j in range(k, len(row)):
                row[j] -= scale * rows[k][j]
    return value


def noise_checks():
    for s in range(2, 6):
        m = 2**s
        rows = [shifted(m, a) for a in range(m)]
        require(all(sum(row.values()) == 1 and min(row.values()) > 0
                    for row in rows), "Noise row")
        matrix = [[row[a] for a in range(m)] for row in rows]
        require(all(sum(column) == 1 for column in zip(*matrix)), "Noise column")
        require(determinant(matrix) != 0, "Singular cyclic channel")
        h = 2-F(1, 2**(m-2))
        entropy_terms = defaultdict(F)
        entropy(entropy_terms, F(1), rows[0])
        require(entropy_terms == {2: h}, "Truncated entropy")
        div = defaultdict(F)
        for y, q in rows[m//2].items():
            log_term(div, q, q/rows[0][y])
        require(set(div) == {2} and div[2] >= F(m, 4)-h, "Divergence bound")
        if m == 4:
            p = F(1, 4)/(2*(s-h))
            require(p == F(1, 2) and p*div[2] == F(7, 16) > F(1, 4),
                    "Derivative margin")
    print("Cyclic noise, exact entropy, determinant and divergence: m = 4, 8, 16, 32")
    print("m = 4, r = 1/4: p D(W_3 || W_1) = 7/16 > 1/4")


def data(kind, digit, extra, active, flag, m):
    """Return a conditional data law. Digit 0 is digit 1 in the paper."""
    any_digit = uniform(m)
    if kind == "noisy":
        if active:
            prefix = shifted(m, 0) if flag else any_digit
            return independent(prefix, shifted(m, extra))
        if flag:
            return independent(shifted(m, digit), shifted(m, extra))
        return independent(any_digit, any_digit)
    if active:
        # H transmits a measured bit, independently of the flag.
        return independent({0: F(1)} if flag else any_digit, {extra: F(1)})
    if kind == "shift":
        # Use basis states on the identity wire and a measured shift.
        symbol = digit if flag else (digit + extra) % m
        return independent({symbol: F(1)}, any_digit)
    if flag:
        return {(digit, extra): F(1)}
    return independent(any_digit, any_digit)


def channel(kind, m):
    """All one-use input letters, with R included in the output."""
    table = {}
    symbols = [(a, b, False) for a, b in product(range(m), repeat=2)]
    symbols += [(0, b, True) for b in range(m)]
    for a, b, active in symbols:
        row = {}
        for r in range(2):
            conditional = data(kind, a, b, active, r, m)
            row.update({(r, x): v/2 for x, v in conditional.items()})
        require(sum(row.values()) == 1, "Channel row")
        table[a, b, active] = row
    if kind == "noisy":
        diagonal = [v for row in table.values() for v in row.values()]
        require(len(diagonal) == len(table)*2*m*m == 640, "Diagonal length")
        require(min(diagonal) == F(1, 128), "Minimum diagonal")
        print("Noisy Choi matrix: 640 positive diagonal entries, minimum 1/128")
    return table


def add_law(average, weight, law):
    for y, q in law.items():
        average[y] += weight*q


def direct_information(rows, digits, m):
    """Compute H(average output) minus mean output entropy."""
    mean = defaultdict(F)
    score = defaultdict(F)
    for (a, b), mass in digits.items():
        for x, y in product(range(m), repeat=2):
            weight = mass/(m*m)
            law = independent(rows[a, x, a == 0], rows[b, y, b == 0])
            add_law(mean, weight, law)
            entropy(score, -weight, law)
    entropy(score, F(1), mean)
    return score


def formula(kind, digits, m):
    """Evaluate the proposed law in (6.1) or (8.2) for n = 2."""
    # H transmits one bit in the two noiseless examples and has
    # capacity 1/4 in the noisy example, with product optimal inputs.
    base, rate = (F(1, 8), F(1, 4)) if kind == "noisy" else (F(1, 2), F(1))
    score = defaultdict(F)
    score[2] = 2 * base
    for s, mass in digits.items():
        score[2] += mass * max(k * (rate - base) for k in range(s.count(0)+1))
    for mask in product((0, 1), repeat=2):
        # Compute the projected digit law and apply W only on the subset.
        mean = defaultdict(F)
        for s, mass in digits.items():
            law = {(): F(1)}
            for a, keep in zip(s, mask):
                if keep:
                    marginal = shifted(m, a) if kind == "noisy" else {a: F(1)}
                    law = independent(law, marginal)
            add_law(mean, mass, law)
            if kind == "noisy":
                entropy(score, -mass/4, law)
        entropy(score, F(1, 4), mean)
    return score


def compare():
    for kind, m in (("shift", 2), ("classical", 2), ("noisy", 4)):
        rows = channel(kind, m)
        for correlation in (F(0), F(1, 4), F(1)):
            digits = {(a, b): (1-correlation)/(m*m) + correlation*(a == b)/m
                      for a, b in product(range(m), repeat=2) if a == b or correlation < 1}
            require(sum(digits.values()) == 1, "Input law")
            direct = direct_information(rows, digits, m)
            rhs = formula(kind, digits, m)
            require(all(direct[x] == rhs[x] for x in set(direct) | set(rhs)),
                    f"Digit formula mismatch for {kind} at {correlation}")
        print(f"{kind}: 3 exact two-use Holevo comparisons passed")


if __name__ == "__main__":
    noise_checks()
    compare()
