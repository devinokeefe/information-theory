"""Exact finite checks for the reduction to two counting queries.

Run with Python 3.10+ and assertions enabled. Two set relations, an integer
bag and a rational-weight instance are evaluated by direct enumeration.
The query counts include the anchor and all private fillers.
The entropy calculation uses integer powers and rational arithmetic.
It does not check the limiting passage from type classes to general laws.
"""

from collections import Counter
from fractions import Fraction
from itertools import count, permutations, product
from math import prod


def restrict(x, s):
    return tuple(x[i] for i in s)


def marginal(w, s):
    result = Counter()
    for x, weight in w.items():
        result[restrict(x, s)] += weight
    return result


def entropy(p):
    """Return 2**(N H(p/N)) for a positive integer table of mass N."""
    n = sum(p.values())
    return Fraction(n**n, prod(v**v for v in p.values()))


def divergence(p, q):
    """Return 2**(N D(p/N || q/M)) for masses N and M."""
    n, m = sum(p.values()), sum(q.values())
    return prod(Fraction(v * m, n * q[x]) ** v for x, v in p.items())


def formula(w, S, T):
    w = {x: v for x, v in w.items() if v}
    r = len(T) + 1
    ws = {s: marginal(w, s) for s in S + T}

    def star(leaves):
        return {
            x: v * prod(ws[s][restrict(x, s)] for s in leaves) for x, v in w.items()
        }

    a, b = star(S), star(T)
    c = {s: {z: v**r for z, v in ws[s].items()} for s in S}
    n = sum(a.values())
    left = n**r
    right = sum(b.values()) * prod(sum(c[s].values()) for s in S)
    if not n:
        return left, right

    # The log ratio equals F at the tilted law a/N plus three types
    # of relative entropy. Each quotient below is conditional divergence
    # after exponentiation. Keep repeated occurrences in every product.
    ps = {s: marginal(a, s) for s in ws}
    factors = [divergence(a, b)]
    factors.extend(divergence(ps[s], c[s]) for s in S)
    factors.extend(divergence(a, w) / divergence(ps[t], ws[t]) for t in T)
    assert min(factors) >= 1
    positive = prod(entropy(ps[s]) for s in S)
    negative = prod(entropy(ps[t]) for t in T)
    assert Fraction(right, left) ** n * negative == positive * prod(factors)
    return left, right


def query(groups, n):
    """Each group has a central atom and leaves sharing specified slots."""
    fresh = count(1)
    atoms, parents = [], []
    for leaves in groups:
        center = len(atoms)
        x = tuple(next(fresh) for _ in range(n))
        atoms.append((0, *x, next(fresh)))  # variable 0 is the anchor
        parents.append(0 if center else None)
        for s in leaves:
            y = tuple(x[i] if i in s else next(fresh) for i in range(n))
            atoms.append((0, *y, next(fresh)))
            parents.append(center)

    # A parent precedes its child and contains every variable the child
    # shares with earlier atoms. This checks the join tree directly.
    seen = set()
    for i, atom in enumerate(atoms):
        assert len(set(atom)) == n + 2 and atom[0] == 0
        assert sum(atom[-1] in other for other in atoms) == 1
        if i:
            parent = parents[i]
            assert parent < i and parents[parent] in (None, 0)
            assert {0} <= seen.intersection(atom) <= set(atoms[parent])
        seen.update(atom)
    return atoms


def assignments(atoms, relation):
    """Enumerate all consistent row choices with no marginal factorization."""

    def visit(i, bound):
        if i == len(atoms):
            return 1
        total = 0
        for row, weight in relation.items():
            binding = dict(zip(atoms[i], row, strict=True))
            if all(bound.get(k, v) == v for k, v in binding.items()):
                total += weight * visit(i + 1, bound | binding)
        return total

    return visit(0, {})


def verify():
    X, Y, Z = (0,), (1,), (2,)
    XY, XZ, YZ, XYZ = X + Y, X + Z, Y + Z, X + Y + Z
    cases = [
        ((X, Y), (XY,)),
        ((XZ, YZ), (Z, XYZ)),
        ((Z, XYZ), (XZ, YZ)),
        ((Y, Y), (X, X)),
        ((X, Y), ()),
        ((), (Z,)),
        ((), ()),
    ]
    # The same payload can occur at both anchors and with two fillers.
    relation = {
        (0, 0, 0, 0, 0),
        (0, 0, 0, 0, 1),
        (0, 1, 0, 0, 0),
        (0, 1, 1, 1, 0),
        (1, 0, 0, 0, 0),
        (1, 0, 1, 0, 1),
        (1, 1, 0, 1, 0),
    }
    parity = {(x, y, x ^ y) for x, y in product(range(2), repeat=2)}
    parity_relation = {(0, *x, 0) for x in parity}
    sample = [(0, 0, 0), (1, 0, 0), (1, 0, 0), (0, 1, 0)]
    type_class = {tuple(zip(*rows)) for rows in permutations(sample)}
    bag = {row: 1 + i % 3 for i, row in enumerate(sorted(relation))}
    # The common denominator of the tuple weights can be factored out
    # to the power of the atom count on each side. Keep the entropy
    # calculation integral and evaluate the weighted relation directly.
    examples = [
        (dict.fromkeys(relation, 1), 1),
        (dict.fromkeys(parity_relation, 1), 1),
        (bag, 1),
        (bag, 5),
    ]
    signs = set()
    for S, T in cases:
        m = len(T)
        first = query([S] * (m + 1), 3)
        second = query([T] + [(s,) * m for s in S], 3)
        assert len(first) == len(second) == (m + 1) * (len(S) + 1)
        for rows, den in examples:
            tables = {}
            for row, weight in rows.items():
                tables.setdefault(row[0], Counter())[row[1:-1]] += weight
            totals = zip(*(formula(w, S, T) for w in tables.values()))
            expected = tuple(Fraction(sum(side), den ** len(first)) for side in totals)
            db = {row: Fraction(weight, den) for row, weight in rows.items()}
            actual = assignments(first, db), assignments(second, db)
            assert actual == expected
            if rows.keys() == parity_relation and S == (Z, XYZ):
                assert actual == (512, 256)  # reversed strong subadditivity
        assert formula({}, S, T) == (0, 0)

        # For flat supports the ratio itself is the product of positive
        # projection sizes divided by the product of negative ones.
        for support in (parity, type_class):
            w = Counter(support)
            sizes = {}
            for s in S + T:
                fibers = marginal(w, s)
                assert len(set(fibers.values())) == 1
                sizes[s] = len(fibers)
            left, right = formula(w, S, T)
            assert right * prod(sizes[t] for t in T) == left * prod(sizes[s] for s in S)
            signs.add((right > left) - (right < left))
    assert signs == {-1, 0, 1}
    print(
        f"{len(cases)} query pairs on {len(examples)} weighted tables, "
        "join trees and assignment counts passed."
    )
    print("Exact entropy gaps and both flat-support tests passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions by running without -O.")
    verify()
