"""Exact flag splitting and a cyclotomic change of basis on four rotation orbits."""

from fractions import Fraction as F
from itertools import product
from math import ceil, isqrt, prod


def splitting():
    count = 0
    for b, theta in product([2, 4, 6], [F(0), F(1, 3), F(2, 3), F(1)]):
        for weights in [(0, 1, 2, 4), (2, 1, 1, 0), (1, 7, 0, 3)]:
            n, lower = sum(weights), 7**b-len(weights)
            copies = [ceil(F(lower*w, n)) for w in weights]
            assert 0 < lower <= sum(copies) <= 7**b
            for w, c in zip(weights, copies):
                if not w:
                    assert c == 0
                    continue
                tail = F(w, n)*theta/c
                first = F(w, n)*(1-theta) + tail
                assert first + (c-1)*tail == F(w, n)
                assert first >= tail >= 0 and (tail > 0) == (theta > 0)
                if theta == 1:
                    assert first <= F(1, lower)
            # Compare exp(n H) at both endpoints without rounding logarithms.
            start = prod(F(n, w)**w for w in weights if w)
            end = prod(F(n*c, w)**w for c, w in zip(copies, weights) if w)
            assert start <= len(weights)**n < lower**n <= end <= sum(copies)**n
            count += 1
    print(f"{count} flag splittings with exact endpoint entropy bounds")


def four_squares(q):
    n, d = q.numerator, q.denominator
    target = n*d
    pairs = {i*i+j*j: (i, j) for i in range(isqrt(target)+1)
             for j in range(isqrt(target-i*i)+1)}
    a = next(i for i in pairs if target-i in pairs)
    return [F(v, d) for v in (*pairs[a], *pairs[target-a])]


def mix(s):
    a, b, c, d = four_squares(1/s)
    matrix = [(a, -b, -c, -d), (b, a, -d, c), (c, d, a, -b), (d, -c, b, a)]
    for i, j in product(range(4), repeat=2):
        assert s*sum(matrix[r][i]*matrix[r][j] for r in range(4)) == (i == j)
    return matrix


def entry(x, y, h, phase=0, reverse=False):
    # Store x and y on the rational basis zeta^1,...,zeta^6. Row r applies sigma^(-r).
    coeff = [F(0)]*7
    for r in range(h):
        scale = pow(3, -r, 7)
        shift = phase*(pow(3, r, 7) if reverse else scale)
        for i, a in enumerate(x, 1):
            for j, b in enumerate(y, 1):
                coeff[((j-i)*scale+shift) % 7] += a*b
    # The unique relation on the seven powers is their sum.
    if len(set(coeff[1:])) != 1:
        return None
    return coeff[0]-coeff[1]


def orbit(h):
    basis = []
    for j in range(h):
        powers = {pow(3, r, 7) for r in range(j, 6, h)}
        x = [F(i in powers) for i in range(1, 7)]
        for y in basis:
            coeff = entry(y, x, h)/entry(y, y, h)
            x = [a-coeff*b for a, b in zip(x, y)]
        e = 6//h
        assert entry(x, x, h) == F(7*(7-e*(j+1)), 7-e*j) > 0
        assert all(entry(x, y, h) == 0 for y in basis)
        assert all(x[i-1] == x[(i*3**h) % 7-1] for i in range(1, 7))
        basis.append(x)
    matrices = [mix(entry(x, x, h)) for x in basis]
    # A sixfold tensor of conjugate diagonal Weyl phases. Shorter orbits have phase 0.
    phases = [1, 2, 3, 4] if h == 6 else [0]*4
    descended = [[F(0)]*(4*h) for _ in range(4*h)]
    for i, j in product(range(h), repeat=2):
        block = [entry(basis[i], basis[j], h, t) for t in phases]
        assert None not in block
        for a, b in product(range(4), repeat=2):
            descended[4*i+a][4*j+b] = sum(
                matrices[i][r][a]*block[r]*matrices[j][r][b] for r in range(4))
    for i, j in product(range(4*h), repeat=2):
        assert sum(a*b for a, b in zip(descended[i], descended[j])) == (i == j)
    if h == 6:
        assert any(entry(x, y, h, 1, reverse=True) is None for x, y in product(basis, repeat=2))
    return (4*h)**2


if __name__ == "__main__":
    splitting()
    d = 49
    counts = [d, (d*d-d)//2, (d**3-d)//3, (d**6-d**3-d*d+d)//6]
    assert sum(n*h for n, h in zip(counts, [1, 2, 3, 6])) == d**6
    assert all(n % 4 == 0 for n in counts[1:])
    assert (7*6//2) % 4 != 0
    total = sum(orbit(h) for h in [2, 3, 6])
    print(f"{total} rational entries in three orthogonal descent matrices")
    print("Negative controls detected a reversed phase rotation and incomplete orbit groups")
    print("PASS (integer and rational arithmetic)")
