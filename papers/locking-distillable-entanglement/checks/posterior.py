"""Exact finite posterior, sequential coupling and decoding checks."""

from fractions import Fraction as F
from itertools import product
from math import prod


def project(x, indices):
    return tuple(a for i, a in enumerate(x) if i not in indices)


def averages(w, indices, m):
    buckets = {}
    for x, v in w.items():
        key = project(x, indices)
        buckets[key] = buckets.get(key, 0) + v
    return {x: buckets[project(x, indices)] / m**len(indices) for x in w}


def posterior(m, g, counts, cap, scale):
    # p_0 = n / total. The comparison weights below are also scaled by total.
    r, p, c = 2, 4, 2
    a = F(2, 2**(r*(p-1)))
    n = dict(zip(product(range(m), repeat=g), counts, strict=True))
    total = sum(counts)
    w = {x: a**g * (1 + F(m**g*v, total)) / 2 for x, v in n.items()}
    means = {}
    for bits in product(range(2), repeat=g):
        indices = tuple(i for i, bit in enumerate(bits) if bit)
        means[indices] = averages(w, indices, m)
        assert max(means[indices].values()) <= a**len(indices)
    errors = []
    for i in range(g):
        keys = sorted({project(x, [i]) for x in n})
        b = {y: scale * (1 + sum(y) % 3) for y in keys}
        error = sum(max(0, n[x] - F(cap, m)*b[project(x, [i])]) for x in n)
        errors.append(error + F(cap, c)*sum(b.values()))

    for t in [F(1, 3), F(2), 1/a]:
        def term(j, x):
            return t**len(j) * means[j][x]

        z = {x: sum(term(j, x) for j in means) for x in n}
        derivative = {x: sum(len(j)*term(j, x) for j in means) for x in n}
        mass = dict.fromkeys(n, F(0))
        for i in range(g):
            rem = {x: sum(term(j, x) for j in means if i not in j) for x in n}
            mean = averages(rem, [i], m)
            assert all(z[x] == rem[x] + t*mean[x] for x in n)
            assert sum(n[x] for x in n if rem[x] > c*mean[x]) <= errors[i]
            for x in n:
                mass[x] += t*mean[x]
        assert mass == derivative
        assert sum(n[x]*mass[x]/z[x] for x in n) >= (
            t/(c+t) * sum(max(0, total-e) for e in errors))
        if t == 1/a:
            assert max(z.values()) <= 2**g

    # Clear all denominators after exponentiating the two logarithmic inequalities.
    geometric = prod(w[x]**v for x, v in n.items())
    exponent = sum(max(F(0), total-e) for e in errors)
    u, v = exponent.numerator, exponent.denominator
    assert geometric**v * (1 + 1/(a*c))**u <= 2**(g*total*v)
    bound = r*p*(sum(errors)-g*total) + g*total*((c.bit_length()-1)+r+2)
    assert geometric**bound.denominator <= F(2)**bound.numerator


def coupled(row):
    # Complete min(p,1/2) into a probability law q still capped by 1/2.
    p = [F(x, sum(row)) for x in row]
    keep = [min(x, F(1, 2)) for x in p]
    lost = 1-sum(keep)
    q = [v + lost*(F(1, 2)-v)/(2-sum(keep)) for v in keep]
    joint = {}
    for x, u in product(range(4), repeat=2):
        extra = (p[x]-keep[x])*(q[u]-keep[u])/lost if lost else 0
        joint[x, u] = (keep[x] if x == u else 0) + extra
    for i in range(4):
        assert sum(joint[i, u] for u in range(4)) == p[i]
        assert sum(joint[x, i] for x in range(4)) == q[i] <= F(1, 2)
    assert sum(v for (x, u), v in joint.items() if x != u) == lost
    return joint


def sequential():
    rows = [coupled(row) for row in [(4, 1, 1, 0), (0, 0, 1, 0),
                                     (1, 1, 1, 1), (0, 7, 1, 1)]]
    law = {(): F(1)}
    for step in range(3):
        new = {}
        for past, v in law.items():
            row = rows[sum(x for x, _ in past) % 4]
            for pair, mass in row.items():
                if mass:
                    new[past + (pair,)] = v*mass
        law = new
    assert sum(law.values()) == 1
    for bits in product(range(2), repeat=3):
        marginal = {}
        for path, weight in law.items():
            key = tuple(u for bit, (_, u) in zip(bits, path) if bit)
            marginal[key] = marginal.get(key, 0) + weight
        assert max(marginal.values()) <= F(1, 2**sum(bits))
    # A large conditional atom of the true outcome cannot be used as a capped law.
    assert sum(v for path, v in law.items() if path[0][0] == 0) > F(1, 2)


def decoding():
    # Uniform Pauli errors excluding identity after an isotropic twirl.
    for r in range(1, 7):
        for u in range(r+1):
            accepted = [((x >> u), (z >> u)) for x, z in product(range(2**r), repeat=2)
                        if (x or z) and x % (2**u) == 0]
            assert len(accepted) == 2**(2*r-u)-1
            assert accepted.count((0, 0)) == 2**u-1
    for s in (10, 12, 16):
        r, u = 2**s, 30*s
        theta = F(1, r**4)
        for j in range(24*s+1):
            f = (1-theta)/2**j
            assert F(1, 2**u)/f <= F(2, r**6)
            # h_2(x) <= x log_2(e/x), x <= 2 r^(-6), log_2(e) < 2.
            penalty = F(2, r**6)*(6*s+1+2*(r-u))
            assert f*(r-u-penalty) >= F(r-u-1, 2**j)
        assert theta*(4*s+2+2*r) < F(3, r**3)


if __name__ == "__main__":
    cases = 0
    for counts in product(range(3), repeat=4):
        if sum(counts):
            for cap, scale in [(1, F(0)), (1, F(5, 3)), (2, F(17))]:
                posterior(2, 2, counts, cap, scale)
                cases += 1
    for g in [2, 3]:
        points = list(product(range(4), repeat=g))
        for counts in [[int(len(set(x)) == 1) for x in points],
                       [int(not any(x)) for x in points],
                       [(sum(x)**2 + x[0]) % 5 for x in points]]:
            posterior(4, g, counts, 1, F(1, 3))
            cases += 1
    print(f"{cases} rational posterior comparisons and {3*cases} derivative checks")
    # r = 2, b = 1. W and p_0 are both indicators of label zero. A = 1/M.
    p = 2**3 * 2
    m, cap, c = 2**29, p**2, p**3
    assert F(2, 4**(p-1)) == F(1, m)
    constant = F(c.bit_length()-1+2+2, p)
    for b in (0, m//cap):
        parts = [max(0, 1-F(cap*b, m)), F(cap*b, c)]
        assert constant + 2*sum(parts) >= 2 > constant + 2*min(parts)
    sequential()
    print("All 8 subsets checked for the three-step capped coupling")
    decoding()
    print("27 prefix counts and 915 scalar decoding bounds checked")
    print("Negative controls detected each omitted posterior term and an uncapped atom")
    print("PASS (integer and rational arithmetic)")

