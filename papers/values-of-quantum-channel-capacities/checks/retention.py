"""Subspace sampling and an exact two-position dual-mask calculation over F_7."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product


def planes():
    # Every plane in four dimensions has a unique reduced row echelon basis.
    for i, j in combinations(range(4), 2):
        free = [(r, c) for r, pivot in enumerate([i, j]) for c in range(pivot+1, 4) if c != j]
        for entries in product(range(7), repeat=len(free)):
            rows = [[0]*4 for _ in range(2)]
            rows[0][i] = rows[1][j] = 1
            for (r, c), v in zip(free, entries):
                rows[r][c] = v
            yield rows


def thinning():
    counts = Counter()
    total = contains = 0
    for u, v in planes():
        total += 1
        contains += int(u == [1, 0, 0, 0])
        if u[0] == v[1] == 1:  # disjoint from the last two axes
            counts[tuple(v)] += 1
            for a in range(7):
                counts[tuple((s+a*t) % 7 for s, t in zip(u, v))] += 1
    assert F(contains, total) == F(7**2-1, 7**4-1)
    assert len(counts) == (7**4-7**2)//6 and set(counts.values()) == {49}
    print(f"{total} planes, {contains} containing a fixed direction, {len(counts)} equally weighted lines")


def nullity(columns):
    pivots = {}
    for column in columns:
        col = {i: v % 7 for i, v in column.items() if v % 7}
        while col:
            i = min(col)
            if i not in pivots:
                pivots[i] = {j: v*pow(col[i], -1, 7) % 7 for j, v in col.items()}
                break
            a = col[i]
            for j, v in pivots[i].items():
                col[j] = (col.get(j, 0)-a*v) % 7
                if not col[j]:
                    del col[j]
    return len(columns)-len(pivots)


def example(keep, first, successor, last, unit):
    # Each edge contributes A at its source and B at its destination.
    # The first two arms swap sites. The third uses the identity matching.
    ordinary, selected = [], [[], []]
    predicted = [0, 0]
    z, other = (0, 1, 0), (0, 0, 1)
    e, h, l, w = [tuple(int(i == j) for j in range(4)) for i in range(4)]

    def tensor(side, site, arm, row, column):
        edge = 1-site if side == "B" and arm < 2 else site
        factor = 1 if side == "B" else -pow(unit, 1+edge+arm, 7)
        return {(arm, edge, i, j): factor*a*b
                for i, a in enumerate(row) for j, b in enumerate(column) if a*b}

    for site, arm in product(range(2), range(3)):
        seed = (site, arm)
        state = {(1, 0): (first, 0, 0), (0, 1): successor, (0, 2): last}.get(seed, (1, 0, 1))
        retain, latent, enlarge = state
        plane = [(1, 0, 0, 1), w] if latent else [(1, 1, 0, 0), l]
        columns = (plane if retain else []) + ([e] if enlarge else [])
        for row in [(1, 0, 0), z, other]:
            for col in columns:
                ordinary.append(tensor("B", site, arm, row, col))
        source = 1-site if arm < 2 else site
        if keep >> source & 1:
            predicted[source] += 2*retain+enlarge
        if keep >> site & 1:
            for col in (e, h, l, w):
                selected[site].append(tensor("A", site, arm, (1, site+1, arm+1), col))

    # A permanent bridge at site 1 feeds the second arm there.
    bridge = tensor("B", 1, 0, z, e) | tensor("A", 1, 1, other, e)
    selected[0].append(tensor("A", 0, 0, z, e) | tensor("A", 0, 2, z, e))
    selected[1].append(tensor("A", 1, 1, z, e))

    def has_e(state):
        c, latent, extra = state
        return c*latent+extra

    predicted[0] += has_e(successor)*has_e(last)
    predicted[1] += has_e(successor)
    p, mean = F(1, 5), 0
    for mask in range(4):
        chosen = [i for i in range(2) if mask >> i & 1]
        columns = ordinary + [bridge] + [v for i in chosen for v in selected[i]]
        value = nullity(columns)
        assert value == sum(predicted[i] for i in chosen)
        mean += p**len(chosen)*(1-p)**(2-len(chosen))*value
    assert mean == p*sum(predicted)
    if keep == 0 and all(map(has_e, [successor, last])):
        assert nullity(ordinary + selected[0]) == 0 < predicted[0]
        return 1
    return 0


if __name__ == "__main__":
    thinning()
    options = [(c, h, e) for c, h, e in product(range(2), repeat=3) if not h*e]
    total = broken = 0
    for data in product(range(4), range(2), options, options, [1, 3, 6]):
        broken += example(*data)
        total += 1
    assert broken > 0
    print(f"{4*total} active-subset nullities and {total} affine rank averages checked")
    print(f"Dropping the permanent bridge at an inactive destination fails in {broken} selected cases")
    print("PASS (finite-field, integer and rational arithmetic)")
