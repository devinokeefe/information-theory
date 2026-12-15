"""Exact mask counts and sign tests for two stabilizer constructions.

The two-pair examples use the conditioned row law in Section 9. Decimal
arithmetic is used for displayed magnitudes. Sign checks use integers or
fractions independently of the decimal evaluation.
"""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


@lru_cache(None)
def gaussian(n, r, q):
    if not (0 <= r <= n):
        return 0
    if r == 0 or r == n:
        return 1
    return gaussian(n - 1, r - 1, q) + q**r * gaussian(n - 1, r, q)


def u_multiplicities(h, q):
    """Fix an allowed U₀. Count allowed U with dim(U∩U₀)=r."""
    dist = {}
    for r in range(h + 1):
        width = h - r
        count = 0
        for s in range(min(width, 2) + 1):
            w = (
                gaussian(2, s, q)
                * gaussian(h - 2, width - s, q)
                * q ** ((2 - s) * (width - s))
            )
            maps = q ** (width * (width - s)) * prod(q**width - q**j for j in range(s))
            count += w * maps
        dist[r] = gaussian(h, r, q) * count
    assert sum(dist.values()) == q ** (2 * h) * gaussian(2 * h - 2, h, q)
    # Double count nonzero vectors, exploiting transitivity away from Z.
    assert (
        sum(m * (q**r - 1) for r, m in dist.items()) * (q ** (2 * h) - q * q)
        == sum(dist.values()) * (q**h - 1) ** 2
    )
    return dist


def b_multiplicities(q):
    return {0: q**4, 1: q * (q + 1) ** 2, 2: 1}


def pair_excess(a, k):
    """Excesses are in extension dimensions for both families."""
    h, q = a // 2, 7**k
    assert a == 2 * h and h >= 2
    rows, cols = u_multiplicities(h, q), b_multiplicities(q)
    assert sum(cols.values()) == gaussian(4, 2, q)
    same, dense = Counter(), Counter()
    for r, s in product(rows, cols):
        weight = rows[r] * cols[s]
        same[4 * r + a * s - 2 * a] += weight
        dense[-2 * (h - r) * (2 - s)] += weight
    assert sum(same.values()) == sum(dense.values())
    assert min(dense) < 0 and max(dense) == 0
    if (a, k) == (4, 1):
        assert same == {-8: 4840416, -4: 1825152, 0: 176449, 4: 832, 8: 1}
    return same, dense


def toy_residual(hist):
    """Exact F^p-1 for k=1 and theta=1."""
    numerator = sum(int(c) * (Fraction(7) ** int(e) - 1) for e, c in hist.items())
    return numerator / sum(map(int, hist.values()))


def signed_moment(hist, k):
    """Check sign by rational arithmetic, then return the displayed values."""
    n = sum(hist.values())
    first = sum(c * e for e, c in hist.items())
    second = sum(c * e * e for e, c in hist.items())
    assert first < 0
    if k == 1:
        sign = toy_residual(hist) > 0
    else:
        # tau = log(7)/k^39. For |x| <= 1, exp(x) <= 1+x+x^2
        # by bounding the absolute tail by (exp(1)-2)*x^2.
        # These integer inequalities imply tau*first+tau^2*second < 0.
        assert 2 * max(map(abs, hist)) <= k**39
        assert k**39 * first + 2 * second < 0
        sign = False
    with localcontext() as ctx:
        ctx.prec = 220
        log7 = D(7).ln()
        tau = log7 / D(k**39)
        entropy = -log7 * k * first / n

        def residual(s):
            return (
                sum(
                    (D(c) * ((tau * e).exp() - 1) for e, c in hist.items() if s * e > 0), D(0)
                )
                / n
            )

        pos, neg = residual(1), residual(-1)
        value = pos + neg
        assert value and (value > 0) == sign
        if k == 1:
            r = toy_residual(hist)
            assert abs(value - D(r.numerator) / r.denominator) < D("1e-200")
        return entropy, value, pos


def run():
    print("a k | same side (entropy margin, positive tail, moment gap) | dense moment gap")
    for a, k in [(4, 1), (4, 4**4), (6, 6**4), (8, 8**4)]:
        same, dense = pair_excess(a, k)
        entropy, value, pos = signed_moment(same, k)
        _, dense_value, dense_pos = signed_moment(dense, k)
        assert pos > 0 and dense_pos == 0 and dense_value < 0
        assert (value > 0) == (k == 1)
        print(f"{a} {k} | {entropy:.8E} {pos:.8E} {value:.8E} | {dense_value:.8E}")


if __name__ == "__main__":
    run()
