"""Exact block identities and binary event bounds on small real matrices."""

from itertools import product


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def transpose(a):
    return tuple(zip(*a))


def mul(a, b):
    columns = transpose(b)
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in columns)
                 for row in a)


def add(*matrices):
    return tuple(tuple(map(sum, zip(*rows))) for rows in zip(*matrices))


def scale(c, a):
    return tuple(tuple(c*x for x in row) for row in a)


def hs2(a):
    return sum(x*x for row in a for x in row)


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def block(i, j, a):
    """Embed a two-by-two block at coordinates i,j of three axes."""
    return tuple(tuple(a[p % 2][q % 2] if (p//2, q//2) == (i, j) else 0
                       for q in range(6)) for p in range(6))


def swap(i, j, u):
    return add(block(i, j, u), block(j, i, transpose(u)))


def projection(a, den):
    return a == transpose(a) and mul(a, a) == scale(den, a)


def swaps():
    identity = ((1, 0), (0, 1))
    axes = [block(i, i, identity) for i in range(3)]
    full = add(*axes)
    unitaries = [((p, 0), (0, q)) for p, q in product((-1, 1), repeat=2)]
    unitaries += [((0, p), (q, 0)) for p, q in product((-1, 1), repeat=2)]
    triples = products = reversed_errors = 0
    for (i, j), u in product(((0, 1), (1, 2), (0, 2)), unitaries):
        support = add(axes[i], axes[j])
        difference = add(axes[i], scale(-1, axes[j]))
        x = swap(i, j, u)
        rotated = add(scale(3, x), scale(4, difference))
        for y, den in ((x, 1), (rotated, 5)):
            require(mul(y, y) == scale(den**2, support), "swap square")
            parts = (add(scale(den, support), y),
                     add(scale(den, support), scale(-1, y)),
                     scale(2*den, add(full, scale(-1, support))))
            require(all(projection(a, 2*den) for a in parts), "binary yes projections")
            require(add(*parts) == scale(2*den, full), "resolution")
            require(all(not hs2(mul(a, b)) for i, a in enumerate(parts)
                        for j, b in enumerate(parts) if i != j), "ordered overlap")
            triples += 1
    for u, v in product(unitaries, repeat=2):
        base = add(full, swap(0, 1, u), swap(1, 2, v))
        require(projection(add(base, swap(0, 2, mul(u, v))), 3), "product equation")
        reversed_errors += not projection(add(base, swap(0, 2, mul(v, u))), 3)
        products += 1
    require(reversed_errors > 0, "no noncommuting examples")
    print(f"Binary triples: {triples} resolutions, {products} product tests")
    print(f"Negative control: {reversed_errors} reversed products fail")


def rank_one(u, v):
    return ((u*u, u*v), (u*v, v*v))


def readouts(projections, full):
    # The projection y is the mean of I and the reflection 2y-I.
    for y in projections:
        reflection = add(scale(2, y), scale(-1, full))
        require(mul(reflection, reflection) == scale(25, full), "reflection")
        lifted = add(block(0, 0, y), block(1, 1, y), swap(0, 1, y))
        require(projection(lifted, 50), "readout projection")
        for i in (0, 1):
            complement = add(*(block(j, j, full) for j in range(3) if j != i))
            require(hs2(mul(block(i, i, y), complement)) == 0, "coordinate support")
    print(f"Readout blocks: {len(projections)} projections with coordinate supports")


def comparisons(projections, full):
    # All projection denominators are 25. The common squared Schmidt
    # normalization cancels, including when one diagonal entry vanishes.
    weights = [((c, 0), (0, d)) for c, d in ((0, 1), (1, 0), (1, 1), (3, 4))]
    pairs = tests = negative = 0
    for t in weights:
        disagreements = {}
        for p, r in product(projections, repeat=2):
            pt, tr = mul(p, t), mul(t, r)
            d = hs2(add(pt, scale(-1, tr)))
            disagreements[p, r] = d
            require(25*abs(trace(mul(mul(t, t), add(p, scale(-1, r))))) <= d,
                    "weighted projection comparison")
            left = hs2(mul(pt, add(full, scale(-1, r))))
            right = hs2(mul(add(full, scale(-1, p)), tr))
            require(left+right == 25**2*d, "binary disagreement")
            cp = hs2(add(pt, scale(-1, mul(t, p))))
            cr = hs2(add(tr, scale(-1, mul(r, t))))
            require(cp+cr <= 2*d, "commutators")
            pairs += 1
        for p, q, r, s in product(projections, repeat=4):
            # Alice uses p,q and Bob uses r,s. The affine test is their
            # difference and the support event pairs yes with no.
            a = mul(add(p, scale(-1, q)), t)
            b = mul(t, add(r, scale(-1, s)))
            z = trace(mul(a, transpose(b)))
            d = disagreements[p, r] + disagreements[q, s]
            require(hs2(a)+hs2(b) == 2*z+hs2(add(a, scale(-1, b))), "polarization")
            require(hs2(a) <= 2*z+4*d, "affine bound")
            negative += z < 0
            pq = hs2(mul(mul(p, add(full, scale(-1, q))), t))
            event = hs2(mul(mul(p, t), add(full, scale(-1, s))))
            require(pq <= 2*event+2*25**2*disagreements[q, s], "support bound")
            tests += 1
    require(negative > 0, "no signed cross terms")
    print(f"Weighted comparisons: {pairs} projection pairs, {tests} two-question tests")
    print("Negative control: a paired affine test can be negative")


if __name__ == "__main__":
    swaps()
    identity = ((25, 0), (0, 25))
    family = [identity, scale(0, identity)]
    family += [rank_one(u, v) for u, v in ((5, 0), (0, 5), (3, 4), (4, -3))]
    require(all(projection(a, 25) for a in family), "input projection")
    readouts(family, identity)
    comparisons(family, identity)
