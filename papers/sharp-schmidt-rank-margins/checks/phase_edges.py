"""Exact small phase distributions for the averaged subtraction in Section 2.

With S = diag(1/3, 2/3), take P = R tensor S, Q = (2 I/d - R) tensor S
and R = (I - |+><+|)/(d-1), with |+> flat.  The chosen physical basis
diagonalizes the sum.  Interchanging P and Q exercises the other zero trace.
In these cases A(z) = a(z) S and B(w) = b(w) S.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product, permutations
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def distribution(d, m, h):
    """Angles are exponents mod m. The joint law is built without sampling."""
    assert m % d == 0 and m in (3, 4)
    # Twice the real parts of the roots, in exponent order.
    cos2 = {3: (2, -1, -1), 4: (2, 0, -2, 0)}[m]
    for k in (1, 2):
        assert sum(cos2[k * j % m] for j in range(m)) == 0
        # The imaginary parts cancel under j -> -j.
    roots = list(product(range(m), repeat=d))
    fraction = (d - 1) * h
    nus = Counter({x: (1 - fraction) / len(roots) for x in roots})
    for p in permutations(range(0, m, m // d)):
        nus[p] += fraction / factorial(d)
    assert sum(nus.values()) == 1
    pairs = Counter()
    for nu, mass in nus.items():
        if mass == 0:
            continue
        conditional = Counter()
        for z in roots:
            w = tuple((z[i] + nu[i]) % m for i in range(d))
            conditional[w] += 1
            pairs[z, w] += mass / len(roots)
        # For every allowed nu the conditional law of w is uniform.
        assert conditional == Counter(roots)
    assert sum(pairs.values()) == 1
    traces = {}
    for z in roots:
        squared = F(sum(cos2[(i - j) % m] for i in z for j in z), 2)
        traces[z] = (d - squared / d) / (d - 1)
    return roots, pairs, traces


def check(d, m, h, exchange):
    phases, law, trace = distribution(d, m, h)
    tr_s2 = F(5, 9)

    def quotient(t):
        return F(0) if t == 0 else tr_s2 * t**2 / t

    a = {z: 2 - trace[z] if exchange else trace[z] for z in phases}
    b = {w: 2 - a[w] for w in phases}
    ab = Counter()
    ba = Counter()
    zero = 0
    lhs = F(0)
    for (z, w), mass in law.items():
        ab[z] += mass * b[w]
        ba[w] += mass * a[z]
        term = (quotient(a[z]) * b[w] + quotient(b[w]) * a[z]) / 2
        if not a[z] or not b[w]:
            zero += 1
            assert term == 0
        lhs += mass * term
    assert zero > 0
    for z in phases:
        assert len(phases) * ab[z] == h * a[z] + 1 - h
        assert len(phases) * ba[z] == h * b[z] + 1 - h
    rhs = sum(h * tr_s2 * (a[z]**2 + b[z]**2)
              + (1 - h) * (quotient(a[z]) + quotient(b[z]))
              for z in phases) / (2 * len(phases))
    assert lhs == rhs
    return len(law), zero


if __name__ == "__main__":
    results = [check(d, m, F(k, 2 * (d-1)), exchange)
               for d, m in [(2, 4), (3, 3)]
               for k in range(3) for exchange in (False, True)]
    print("PASS  Exact conditional means and averaged subtraction in", len(results), "cases")
    print("Weighted pairs:", sum(x for x, _ in results))
    print("Pairs with a zero trace:", sum(y for _, y in results))
    print("Maximum exact discrepancy: 0")
