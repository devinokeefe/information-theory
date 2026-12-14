"""Independent exact check of the short run in simulation.tex.

Run with Python 3.10+ without -O.  Each carrier is an independent copy of
GF(2) to the power 50250.  The program constructs the partial permutations
on the entire grid, not only on the active cells.  A subtuple observation is
represented by the set it reveals or hides.  A label X_j + A X_i has one
identity block, so it is uniform independently of X_i. Given this label and
some coordinates of X_i, the unknown X_j coordinates are exactly the image
under A of hidden coordinates (A is a partial permutation). Vertical labels
use the opposite orientation, with a full permutation. These facts reduce
the GF(2) recovery checks to integer set and permutation checks. All four
orientations of a given kind use identical coordinate maps on independent
copies, so each map is checked once up to renaming the four carriers.

The scope is one constructive witness for part (ii), including all five compiler
items, the boundary guards and both readouts. This cannot test the error
bound for arbitrary laws, closure, infinite computations or undecidability.
"""

from collections import defaultdict
from itertools import product
from math import comb


def add(f, d):
    return f[0] + d[0], f[1] + d[1]


zero, e1, e2 = (0, 0), (1, 0), (0, 1)
L = 4


def population():
    """Run the entry increment and the decrement loop through the zero branch."""
    g = (1, 1)
    counts = {}
    p, f, size = "R", g, L ** (sum(g) + 1)
    while True:
        counts[p, f] = size
        if p == "H":
            break
        if p == "R":
            p, f = "P", add(f, e1)
        elif f[0]:
            f = add(f, (-1, 0))
        else:
            p = "H"
        size *= 2
    assert list(counts.values()) == [64, 128, 256, 512, 1024]
    for x, y in product(range(2), repeat=2):
        counts["Y", (x, y)] = L ** (x + y) * comb(2 - x - y, 1 - x)
    return [key for key, size in counts.items() for _ in range(size)]


# Each occurrence is (letter, base offset, guard). A guard is (axis, positive).
R, P, H, Y = [(p, zero, None) for p in "RPHY"]
right = [("Y", e1, None), ("Y", e2, None), R]
reverse = [("Y", e1, (0, True)), ("Y", e2, (1, True)), R]
rows = [
    ([R, R], [("P", e1, None)]),
    ([("P", zero, (0, True))] * 2, [("P", (-1, 0), None)]),
    ([("P", zero, (0, False))] * 2, [H]),
    ([Y] * L, right),
    (reverse, [Y] * L),
]


def verify():
    nodes = population()
    assert len(nodes) == 2010
    N = 3 + max(max(f) for _, f in nodes)
    grid = list(product(range(N), repeat=2))
    n = len(grid) * len(nodes)
    assert (N, n) == (5, 50250)

    def cell(v, f):
        return v * N * N + (f[0] % N) * N + f[1] % N

    by_key = defaultdict(list)
    hidden = defaultdict(set)
    for v, (p, f) in enumerate(nodes):
        by_key[p, f].append(v)
        hidden[p].add(cell(v, f))
    active = [cell(v, f) for v, (_, f) in enumerate(nodes)]
    assert len(set(active)) == len(nodes)
    cells = set(range(n))
    # W tests show these sets. U tests show their complements.
    W = {
        (c, u): {x for x in cells if grid[x % (N * N)][c] == u}
        for c, u in product(range(2), repeat=2)
    }
    shift = [
        [cell(v, add(f, d)) for v in range(len(nodes)) for f in grid] for d in (e1, e2)
    ]
    for c, T in enumerate(shift):
        # T X_i at output x reads X_i at T[x]. This checks both test
        # recoveries for W and by bijectivity for its complement U.
        assert set(T) == cells
        assert {T[x] for x in W[c, 0]} == W[c, 1]

    def eligible(occurrence, base):
        p, offset, guard = occurrence
        f = add(base, offset)
        if guard and (f[guard[0]] > 0) != guard[1]:
            return []
        return by_key.get((p, f), [])

    def omitted(occurrence):
        p, _, guard = occurrence
        if not guard:
            return hidden[p]
        c, positive = guard
        return hidden[p] - W[c, 0] if positive else hidden[p] & W[c, 0]

    edge_count = total_matches = unused = 0
    matches_by_row = []
    for src, dst in rows:
        edges = list(product(range(len(src)), range(len(dst))))
        matches = {e: {} for e in edges}
        # Offsets are at most one. All nonempty lists have base in this box,
        # even the unused targets one step beyond the largest occupied grade.
        for base in grid:
            left = [(i, v) for i, o in enumerate(src) for v in eligible(o, base)]
            right = [(j, v) for j, o in enumerate(dst) for v in eligible(o, base)]
            assert len(left) <= len(right)
            for (i, v), (j, w) in zip(left, right):
                assert v not in matches[i, j]
                matches[i, j][v] = w
        matches_by_row.append(sum(map(len, matches.values())))
        departures, arrivals = {}, {}
        for i, j in edges:
            m = matches[i, j]
            departures[i, j] = {active[v] for v in m}
            arrivals[i, j] = {active[w] for w in m.values()}
            assert len(arrivals[i, j]) == len(m)
        for i, o in enumerate(src):
            assert set.union(*(departures[i, j] for j in range(len(dst)))) == omitted(o)
        for j, (p, _, _) in enumerate(dst):
            parts = [arrivals[i, j] for i in range(len(src))]
            used = set.union(*parts)
            assert used <= hidden[p] and len(used) == sum(map(len, parts))
            unused += len(hidden[p] - used)
            parts[0].update(hidden[p] - used)
            assert set.union(*parts) == hidden[p]
        for i, j in edges:
            edge_count += 1
            m = matches[i, j]
            total_matches += len(m)
            d = tuple(b - a for a, b in zip(src[i][1], dst[j][1]))
            # Store A as a sparse map from input to output cells.
            A = {cell(v, f): cell(w, add(f, d)) for v, w in m.items() for f in grid}
            assert len(A) == len(set(A.values())) == N * N * len(m)
            assert departures[i, j] <= A.keys()  # read from X_j and G
            for c, T in enumerate(shift):
                u = max(0, -d[c])
                assert all(
                    (x in W[c, u]) == (y in W[c, u + d[c]]) for x, y in A.items()
                )
                # Commutation on support, including wraparound. Since T is
                # bijective, this also proves invariance off the support.
                assert all(A[T[x]] == T[y] for x, y in A.items())
            unknown = {A[x] for x in omitted(src[i]) if x in A}
            assert unknown <= hidden[dst[j][0]]
            assert all(
                unknown.isdisjoint(arrivals[h, j]) for h in range(len(src)) if h != i
            )
            for c, change in enumerate(d):
                if change == 1:
                    assert unknown.isdisjoint(W[c, 0])
    # Machine rows use twice their enabled populations. Both readout rows
    # use L times the Y population. Spare target slots include 6+6 boundary
    # nodes at the two shifted forward readout occurrences.
    assert matches_by_row == [128, 768, 1024, 104, 104]
    assert unused == (896 - 128) + (896 - 768) + 6 + 6
    assert edge_count == 30
    assert 4 + 4 * len(hidden) + 20 * len(shift) + 12 * edge_count == 420
    # Conditional entropy given a tuple of coordinate observations is the
    # number of hidden bits. Each readout uses two independent carriers.
    readouts = [
        2 * len((hidden["Y"] & W[j, 1] & W[1 - j, 0]) - W[j, 0]) for j in (0, 1)
    ]
    assert readouts == [8, 8]
    print(
        f"{len(nodes)} nodes, {n} bits per carrier, {edge_count} edges, 420 variables"
    )
    print(f"{total_matches} active matches, {unused} unused target slots")
    print(f"All compiler constraints verified, delta = 0, readouts = {readouts}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions")
    verify()
