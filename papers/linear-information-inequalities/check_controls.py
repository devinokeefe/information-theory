"""Additional finite runs and negative controls for the entropy simulation.

The machine enters P without changing the input, decrements the last counter
until zero, then halts. Integer intervals represent lists of consecutive nodes,
so even (1, 2, 4) needs no large arrays. We check the matches, guards,
translations and readouts. For (1,) we also form binary matrices for three
charged recoveries. Each corruption must turn the specified conditional
entropy from zero to one bit. This gives a lower bound on delta without
evaluating its other summands.

Run with Python 3.10+ and assertions enabled. Only the standard library is used.
"""

from collections import Counter
from itertools import product
from math import factorial, prod


def populations(g):
    scale = 2 * len(g)
    size = scale ** (sum(g) + 1)
    counts = Counter({("R", g): size})
    for k in range(g[-1], -1, -1):
        size *= 2
        f = (*g[:-1], k)
        counts["P", f] = size
    counts["H", (*g[:-1], 0)] = 2 * size
    for f in product(*(range(x + 1) for x in g)):
        left = tuple(x - y for x, y in zip(g, f))
        ways = factorial(sum(left)) // prod(map(factorial, left))
        counts["Y", f] = scale ** sum(f) * ways
    return counts


def enabled(f, guard):
    return guard is None or (f[guard[0]] > 0) == guard[1]


def slots(side, base, counts):
    """Concatenate the occurrence lists at this base, using half-open intervals."""
    start = 0
    for i, (letter, offset, guard) in enumerate(side):
        grade = tuple(x + y for x, y in zip(base, offset))
        size = counts[letter, grade]
        if size and enabled(grade, guard):
            yield i, grade, start, start + size
            start += size


def check_translation(f, h, modulus):
    """Every matched node pair uses the same translation on its whole grid."""
    assert sum(abs(x - y) for x, y in zip(f, h)) <= 1
    residues = range(modulus)
    shift = [(r + 1) % modulus for r in residues]
    assert set(shift) == set(residues)
    # Distinct axes commute automatically. Check each common axis, including
    # inactive cells, for the square and both tests (W and its complement U).
    for x, y in zip(f, h):
        step = y - x
        move = [(r + step) % modulus for r in residues]
        assert set(move) == set(residues) and move[x] == y
        u = max(0, -step)
        for r in residues:
            assert (r == 0) == (shift[r] == 1)
            assert (r == u) == (move[r] == u + step)
            assert move[shift[r]] == shift[move[r]]


def check_run(g, expected):
    counts = populations(g)
    a = len(g)
    zero = (0,) * a
    units = [tuple(int(i == j) for j in range(a)) for i in range(a)]
    entry, loop, halt, readout = [(p, zero, None) for p in "RPHY"]
    neighbors = [("Y", e, None) for e in units]
    reverse = [("Y", e, (j, True)) for j, e in enumerate(units)]
    rows = [
        ([entry] * 2, [loop]),
        ([("P", zero, (a - 1, True))] * 2, [("P", (*zero[:-1], -1), None)]),
        ([("P", zero, (a - 1, False))] * 2, [halt]),
        ([readout] * (2 * a), [*neighbors, entry]),
        ([*reverse, entry], [readout] * (2 * a)),
    ]
    totals = []
    for src, dst in rows:
        sent, received = Counter(), Counter()
        # Include the extra base for a target of a decrement.
        for base in product(*(range(x + 2) for x in g)):
            # Match equal positions in the two concatenated lists.
            for i, f, lo, hi in slots(src, base, counts):
                for j, h, start, stop in slots(dst, base, counts):
                    width = min(hi, stop) - max(lo, start)
                    if width > 0:
                        check_translation(f, h, max(g) + 3)
                        sent[i, f] += width
                        received[j, h] += width
        totals.append(sum(sent.values()))
        # Check coverage from the actual source grades, including boundaries.
        for (letter, f), n in counts.items():
            for i, (p, _, guard) in enumerate(src):
                if p == letter:
                    assert sent[i, f] == (n if enabled(f, guard) else 0)
            for j, (p, _, _) in enumerate(dst):
                if p == letter:
                    assert received[j, f] <= n
    # The zero branch follows exactly g[-1] decrements. The decrement
    # populations form a geometric sum starting at 2*start and ending at
    # finish/2. This sum is zero when the initial last counter is zero.
    start = 2 * counts["R", g]
    finish = start * 2 ** (g[-1] + 1)
    read = 2 * a * sum(n for (p, _), n in counts.items() if p == "Y")
    assert totals == [start, finish - 2 * start, finish, read, read]
    # The readout masks omit precisely the active Y positions at each unit.
    values = tuple(2 * counts["Y", e] for e in units)
    assert values == expected, (g, values)
    print(f"Input {g}, {sum(counts.values())} nodes, readouts {values}")
    return counts


def rank(rows):
    """Binary elimination with each linear observation encoded as a bit mask."""
    pivots = {}
    for row in rows:
        while row:
            k = row.bit_length()
            if k not in pivots:
                pivots[k] = row
                break
            row ^= pivots[k]
    return len(pivots)


def conditional(target, given):
    return rank(given + target) - rank(given)


def control(name, original, corrupted):
    assert (original, corrupted) == (0, 1), (name, original, corrupted)
    print(f"{name} changed from {original} to {corrupted} bit. delta > 0.")


def check_corruptions(counts):
    # At input (1,) the modulus is four. X and Y denote the independent
    # carriers of one ordered pair. There is one coordinate per node and residue.
    nodes = [(p, f[0]) for (p, f), n in counts.items() for _ in range(n)]
    assert len(nodes) == 63
    n = 4 * len(nodes)
    X = [1 << i for i in range(n)]
    Y = [1 << (n + i) for i in range(n)]

    # First R -> P edge, displacement zero. The two source occurrences
    # take consecutive halves of the grade-one P list.
    sources = [v for v, node in enumerate(nodes) if node == ("R", 1)]
    targets = [v for v, node in enumerate(nodes) if node == ("P", 1)]
    assert len(targets) == 2 * len(sources) == 8
    matched = targets[: len(sources)]
    label = Y.copy()
    for v, w in zip(sources, matched, strict=True):
        for k in range(4):
            label[4 * w + k] ^= X[4 * v + k]
    departure = [X[4 * v + 1] for v in sources]
    # Remove the first match at every residue while keeping the departure.
    broken = label.copy()
    first = 4 * matched[0]
    broken[first : first + 4] = Y[first : first + 4]
    control(
        "Deleted match, H(V | X_j,G)",
        conditional(departure, Y + label),
        conditional(departure, Y + broken),
    )

    # Give all spare P nodes to the second arrival. Together with the P
    # mask it reveals all but the first edge's matched active positions.
    hidden = {4 * v + 1 for v in sources}
    given = [bit for i, bit in enumerate(X) if i not in hidden] + label
    omitted = {4 * v + 1 for v in matched}
    other = [bit for i, bit in enumerate(Y) if i not in omitted]
    # Move one active bit from the first arrival to the second.
    control(
        "Misassigned arrival, H(P_j,J_other | F,G)",
        conditional(other, given),
        conditional(other + [Y[first + 1]], given),
    )

    # Vertical pair with old X and new Y. At residue k the shift uses
    # old residue k+1 modulo four. Drop one halt-node bit from the old test.
    shift = [
        Y[4 * v + k] ^ X[4 * v + (k + 1) % 4]
        for v in range(len(nodes))
        for k in range(4)
    ]
    old, new = X[1::4], Y[0::4]
    missing = old.copy()
    del missing[nodes.index(("H", 0))]
    control(
        "Incomplete test, H(W[0,m] | W[1,i],L)",
        conditional(new, old + shift),
        conditional(new, missing + shift),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions.")
    check_run((0,), (0,))
    check_run((0, 0), (0, 0))
    check_run((2, 0), (8, 0))
    check_run((0, 2), (0, 8))
    check_run((1, 1, 1), (24, 24, 24))
    check_run((1, 2, 4), (180, 360, 720))
    check_corruptions(check_run((1,), (4,)))
    print("All seven runs and three negative controls passed.")
