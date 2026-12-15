"""Finite examples of the Boolean reduction in Section 36.

Only the decoded row conventions and the orbit-to-measurement step are
exercised. This script does not implement the tailored game compiler.
"""
from functools import lru_cache
from itertools import permutations, product


def fold_loop(row, width):
    """A decoded two-slot parity row at a loop; None denotes a decoding error."""
    if row is None or len(row) != 2*width + 1 or any(x not in (0, 1) for x in row):
        return (0,) * width + (1,)  # always reject
    return tuple(x ^ y for x, y in zip(row[:width], row[width:-1])) + row[-1:]


def parity(row, answers):
    return (sum(x*y for x, y in zip(row, answers)) + row[-1]) % 2


def check_loops():
    count = 0
    for n in range(5):
        answers = list(product((0, 1), repeat=n))
        for bad in (None, (), (0,) * (2*n+2), (0,) * (2*n) + (2,)):
            assert all(parity(fold_loop(bad, n), x) == 1 for x in answers)
        for row in product((0, 1), repeat=2*n+1):
            folded = fold_loop(row, n)
            assert all(parity(folded, x + ()) == parity(row, x+x) for x in answers)
            count += len(answers)
    print("loop assignments", count, "and malformed rows passed")


@lru_cache(maxsize=None)
def accepted(generators, row):
    """J is the last generator. Return all points passing one edge."""
    points = set()
    names = range(len(generators))
    words = range(1 << len(generators))
    for p, image in enumerate(generators[-1]):
        if p == image:
            continue
        ends = []
        for word in words:
            x = p
            for i in names:
                if (word >> i) & 1:
                    x = generators[i][x]
            ends.append(x)
        if any(generators[i][ends[v]] != ends[v ^ (1 << i)]
               for i in names for v in words):
            continue
        stabilizer = [v for v in words if ends[v] == p]
        chars = [c for c in words if c >= len(words)//2 and
                 all((c & v).bit_count() % 2 == 0 for v in stabilizer)]
        assert chars
        if all(parity(row, [(c >> i) & 1 for i in names[:-1]]) == 0 for c in chars):
            points.add(p)
    return frozenset(points)


@lru_cache(maxsize=None)
def measurement(x, j, pairs):
    """One matrix for this question on ALL its edges. Return twice each P_a."""
    d = len(pairs)
    identity = [[int(r == c) for c in range(d)] for r in range(d)]
    if x is None:  # unique empty answer of a dummy question
        return {(): [[2*a for a in row] for row in identity]}
    valid = accepted((x, j), (0, 0))
    bit = [[0]*d for _ in range(d)]
    for col, p in enumerate(pairs):
        q = x[p] if p in valid else p
        row = pairs.index(min(q, j[q]))
        bit[row][col] = 1 if q == pairs[row] else -1
    for r, c in product(range(d), repeat=2):
        assert bit[r][c] == bit[c][r]
        assert sum(bit[r][i] * bit[i][c] for i in range(d)) == int(r == c)
    return {(a,): [[identity[r][c] + (-1)**a * bit[r][c] for c in range(d)]
                   for r in range(d)] for a in (0, 1)}


def check_actions():
    # Equality on xy, inequality on xz and one loop on x reduced to a dummy.
    # Two choices of J on four points with a nonempty odd space.
    perms = tuple(permutations(range(4)))
    edges = [(0, 1, (1, 1, 0)), (0, 2, (1, 1, 1)),
             (0, 3, fold_loop((1, 0, 0), 1))]
    for j in ((1, 0, 3, 2), (1, 0, 2, 3)):
        pairs = tuple(p for p in range(4) if p < j[p] and j[j[p]] == p)
        d = len(pairs)
        tested, positive = 0, 0
        for x, y, z in product(perms, repeat=3):
            questions = (x, y, z, None)
            pvm = [measurement(w, j, pairs) for w in questions]
            passing = set(range(4))
            for a, b, row in edges:
                names = tuple(questions[i] for i in (a, b) if questions[i] is not None)
                local = accepted(names + (j,), row)
                passing.intersection_update(local)
                total, won = 0, 0
                for u, pu in pvm[a].items():
                    for v, pv in pvm[b].items():
                        weight = sum(pu[r][c] * pv[c][r] for r, c in product(range(d), repeat=2))
                        assert weight >= 0
                        total += weight
                        if not parity(row, u + v):
                            won += weight
                assert total == 4*d
                # At least the passing fraction on this edge alone, hence also
                # the fraction passing all three. Compare exact integers.
                assert won * len(j) >= total * len(local)
            tested += 1
            positive += bool(passing)
        assert 0 < positive < tested
        print(f"odd dimension {d}: {tested} actions, {positive} with a passing point")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O. The checks require assertions.")
    check_loops()
    check_actions()
