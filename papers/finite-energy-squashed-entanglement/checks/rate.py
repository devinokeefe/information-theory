"""Exact finite Fourier checks for the sharp exponential rate.

The angular test uses real coefficients of complex Laurent polynomials.
On the unit circle conjugation reverses exponents. Fixed scalar factors
depending on the radii and photon index are absorbed into the fields.
Only the standard library is required.
"""
from collections import defaultdict
from fractions import Fraction as Q
from math import factorial


def shifts():
    def field(seed):
        return {n: (n*n + seed*n + 3*seed) % 23 - 11 for n in range(-13, 15)}

    ell = field(4)
    f1 = [field(s+5) for s in range(6)]
    f2 = [field(s+13) for s in range(6)]
    # Expand each numerator directly in angular variables w and z.
    left, right = defaultdict(int), defaultdict(int)
    for s in range(len(f1)):
        for i, x in ell.items():
            for j, y in f1[s].items():
                left[-j, i+s] += y*x
            for j, y in f2[s].items():
                right[-i-s, j] += x*y

    # Multiply by the degree-eight truncation of exp(-w_bar*z/5).
    weights = [Q(-1, 5)**k / factorial(k) for k in range(9)]

    def product(poly):
        result = defaultdict(Q)
        for (i, j), value in poly.items():
            for k, c in enumerate(weights):
                result[i-k, j+k] += c*value
        return result

    first, second = product(left), product(right)
    count = 0
    for n in range(1, 13):
        for j in range(n+1):
            a = b = Q(0)
            for k, c in enumerate(weights):
                for s in range(len(f1)):
                    a += c*f1[s].get(j-k, 0)*ell.get(n-1-k-s, 0)
                    b += c*ell.get(j-k-s, 0)*f2[s].get(n-1-k, 0)
            if (a, b) != (first[-j, n-1], second[-j, n-1]):
                raise AssertionError(("Fourier shift", j, n))
            count += 2
    return count


def gram_factors():
    count = 0
    for nu in (Q(1, 7), Q(1), Q(5)):
        # Squaring cancels the common exponentials and all square roots.
        def ratio(i):
            r2 = Q(i+1, 1)/(1+nu)
            p = (nu*r2)**i / factorial(i)
            previous = (nu*r2)**(i-1) / factorial(i-1)
            return r2*previous/p

        for n in range(1, 41):
            for j in range(1, n+1):
                if (nu/n)**2 * ratio(j) * ratio(n) != Q(j, n):
                    raise AssertionError(("Gram factor", nu, j, n))
                count += 1
    return count


if __name__ == "__main__":
    print("Fourier coefficients checked:", shifts())
    print("Squared Gram factors checked:", gram_factors())
