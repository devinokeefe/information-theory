"""Exact checks for the computation, laws and optimization sections.

Run with Python 3.10+ and assertions enabled. The entropy identities and
polynomial certificates are coefficient checks. The population and grid
examples are finite tests. None of these checks establishes the limiting
or computability arguments. Only the standard library is needed.
"""

from fractions import Fraction
from itertools import product
from math import factorial, prod


def entropy_charges():
    """Expand each slack as a sum of elementary nonnegative terms."""
    atoms = (1, 2, 4, 8, 16)
    for mask in range(1, 64):
        # Extract the coefficient of H(mask) in each conditional quantity.
        def h(x, z=0):
            assert not x & z
            return ((x | z) == mask) - (z == mask)

        def info(x, y, z=0):
            assert not y & z
            return h(x, z) - h(x, y | z)

        X, K, L, G, V = atoms
        # One extension with carriers X, previous history K and shifts L.
        assert h(L) - h(X, K) + h(X, L | K) - info(L, K) == h(L, X | K)
        # Now X is the source carrier and K the source observation.
        price = info(G, X) + info(L, G | X) + h(K | V, X | L)
        assert price - info(G, V, K | L) == (
            info(G, K | L) + info(G, X, K | L | V) + info(L, X) + h(K | V, X | L | G)
        )
        # D combines the destination observations and all other arrivals.
        Y, K, L, G, V, D = (*atoms, 32)
        price = h(Y, D | L) + h(D, K | G | L) + h(V, Y | G) + info(G, V, K | L)
        assert price - h(V, K | L) == (
            info(Y, K | G, D | L) + info(V, K | D | L, Y | G) + h(D | Y, V | K | G | L)
        )
        # A and B are the arrivals before and after J. Summing info(X,J|ZA)
        # over J telescopes to the information in all arrivals given Z.
        X, J, Z, A, B = atoms
        price = h(X, Z | A | J | B) + h(J, X) + info(X, J, Z | A)
        assert price - h(X, Z | A | B) == (
            h(J, X | Z | A | B) + info(J, B, Z | A) + info(J, Z | A, X)
        )
        # Lower time bound. Keep just the four-carrier total correlation
        # in delta. The residual is affine in t = 1/a_k in [0,1].
        X, Y, U, V, Z = atoms
        carriers = X | Y | U | V
        total = h(X) + h(Y) + h(U) + h(V) - h(carriers)
        for t in (0, 1):
            gap = t * (h(carriers | Z) - h(X) - h(Y)) + total
            assert gap == (
                t * h(U | V | Z, X | Y)
                + (1 - t) * info(X, Y)
                + info(U, X | Y)
                + info(V, X | Y | U)
            )
        # Classical denominator charge and the two quantum SSA terms.
        price = h(X, U) + h(Y, V) + h(Z, X | Y) + info(Z, U | V)
        assert price - h(Z) == (
            info(X, V, U)
            + info(Y, X | U, V)
            + info(Z, U | V, X | Y)
            + h(X | Y, Z | U | V)
        )
        gamma = h(Z, X) + h(Z, Y)
        assert gamma - 2 * h(Z, X | Y) == info(Z, X, Y) + info(Z, Y, X)
    print("Transport, arrivals and both denominator identities passed.")


def budgets():
    # The following polynomials are affine in each argument separately.
    # Two distinct values of each argument suffice for each identity.
    # Old bundle and correlation, carrier recovery, two shift bounds.
    extension = (1 + 1) + 2 + 2 * (1 + 1)
    for b, r in product((1, 2), repeat=2):
        source = 1 + b * (2 * r + 1)
        target = 1 + b * (r + 2 * (r + 1))
        dependence = 1 + extension * b * r + source + 1
        transport = target + 1 + dependence
        assert transport == 5 + b * (13 * r + 3)
        # Divide out L(a+1). Charge both tracks, arrivals and departures.
        loss = 2 * (transport + 2 + 1 + extension * b)
        assert 64 * b * r - loss == 38 * b * (r - 1) + 16 * (b - 1)

    # Discounted tails solve these recurrences since n / 2**n tends to 0.
    def runtime(n):
        return n + 2

    def readout(n):
        return 4 * n + 14

    for n in (0, 1):
        assert 2 * runtime(n) == n + 1 + runtime(n + 1)
        assert 2 * readout(n) == 2 * (n + 2 + runtime(n + 1)) + readout(n + 1)
    for a, b in product((1, 2), repeat=2):
        # The path factor a/L is 1/2. The remaining coefficient is E/L.
        loss = 2 * (extension * b + 1) + 64 * (a + 1) * b * readout(0)
        slack = 1024 * (a + 1) * b - loss
        assert slack == 128 * (a - 1) * b + 240 * (b - 1) + 238
    print("Row budget, discounted tails and final D bound passed.")


def selectors():
    # After clearing denominators the degrees in k,t are at most three
    # each. Check a tensor interpolation grid. Separate a generator of
    # weight w from a box of readout errors of radius e = D*delta.
    for k, t in product(range(1, 5), repeat=2):
        for w, e in ((1, 0), (0, 1)):
            for x, y, z in product((-1, 1), repeat=3):
                a, b, c = w + x * e, t * w + y * e, t**2 * w + z * e
                A, B, C = a + 3 * e, b, c - a + 3 * e
                assert C == (t**2 - 1) * w + (3 + z - x) * e
                price = (k**2 - 1) * (1 + x) + 2 * k * (1 - y) + 1 + z
                assert 2 * k * B - k**2 * A - C == (
                    (1 - (t - k) ** 2) * w - (2 * k * (k - 1) + 3 + price) * e
                )
                # Remove d*e reserved for the first d coordinates of T_k.
                tag = c - 2 * k * b + k**2 * a + (k + 1) ** 2 * e
                assert tag == (t - k) ** 2 * w + (price + 1 + x) * e
        # Both sides are affine in r. The off-index penalty exceeds t.
        for r in (0, 1):
            A, B = t**2 - r, Fraction(1, t)
            score = 3 * k**2 - A - 2 * k**3 * B
            assert t * score == t * r - (t - k) ** 2 * (t + 2 * k)
    print("Quadratic selector, tag error and cubic objective passed.")


def population(g):
    """Solve LY(f) = sum Y(f+e_i) + R(f) backwards without factorials."""
    n, m = len(g), sum(g)
    L = 2 * n
    Y = {}
    for f in product(*(range(t, -1, -1) for t in g)):
        rhs = L ** (m + 1) if f == g else 0
        for i in range(n):
            rhs += Y.get(f[:i] + (f[i] + 1,) + f[i + 1 :], 0)
        Y[f], remainder = divmod(rhs, L)
        assert remainder == 0
    units = (tuple(int(i == j) for j in range(n)) for i in range(n))
    values = [2 * Y.get(v, 0) for v in units]
    count = factorial(m) // prod(map(factorial, g))
    assert Y[(0,) * n] == count and sum(Y.values()) < 2 * L**m
    assert [m * x for x in values] == [2 * L * count * x for x in g]
    return values, sum(Y.values()), Fraction(count, m * L**m)


def witnesses():
    for k in (1, 2, 5, 12):
        g = (1, k, k**2)
        scale = 6 ** sum(g)
        (a, b, c), total, factor = population(g)
        violation = 2 * k * b - k**2 * a - (c - a)
        assert violation == 12 * scale * factor and 0 < factor <= 1
        # factor / u = 1/a_k, u = 2**T. Divide out the grid volume.
        # Both sides are affine in u, and the right side is below 4*u.
        for u in (1, 2):
            nodes = 6 * scale * (2 * u - 1) + total
            assert 4 * nodes * factor / violation == (
                4 * u - 2 + Fraction(total, 3 * scale)
            )
    # Keep the program tag t distinct from the objective index j.
    # The first example has a zero cost and hence a missing neighbor.
    for t, j, r, p in ((2, 1, 1, (1, 0, 1)), (1, 2, Fraction(1, 2), (2, 7, 1))):
        q = sum(p)
        values, _, _ = population(p + (q, t * q, t**2 * q))
        unit, A, B, Q, U, V = values
        assert unit > 0 and Q == unit + A + B
        assert V - 2 * t * U + t**2 * Q == 0
        assert V - 2 * j * U + j**2 * Q == Q
        assert 3 * j**2 * unit - A - 2 * j**3 * B == r * unit
    print("Population counts, witness time bound and tagged objectives passed.")


def support_grid():
    # f(w) = inf_{t>0 rational} t*w1 + w2/t = 2*sqrt(w1*w2).
    # At nonzero axis weights this infimum is unattained. The support
    # region has interior x1*x2 > 1. Test x = (a,b)/3 including equality.
    for a, b in product(range(1, 10), repeat=2):
        # If ab > 9 the least eigenvalue of [[a,-3],[-3,b]] is at least
        # (ab-9)/(a+b), so this N suffices for the strict margin test.
        n = (a + b) ** 2 + 1
        passed = True
        for i in range(n + 1):
            for j in range(n - i, min(n, n + 2 - i) + 1):
                margin = a * i + b * j - (a + b)
                passed &= margin > 0 and margin**2 > 36 * i * j
        assert passed == (a * b > 9)
    print("Strict support grid test passed for all 81 rational pairs.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions by running without -O.")
    entropy_charges()
    budgets()
    selectors()
    witnesses()
    support_grid()
