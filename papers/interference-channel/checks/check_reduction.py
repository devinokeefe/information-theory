"""Finite integer checks for the Boolean game test in Section 2.1.

Each of two ordinary questions has one answer bit. The joint predicates
range over all 16 truth tables. A second test uses one question with an
empty-answer partner. Products and projective traces are computed by
different routines. No external verifier or machine simulation is used.
"""
from itertools import permutations, product

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")


def check_unary_rows():
    count = 0
    for bits in range(1, 6):
        strings = range(1 << bits)
        for a, u, v, j in product(strings, strings, strings, range(2)):
            two_slots = ((u & a).bit_count() + (v & a).bit_count() + j) % 2
            unary = (((u ^ v) & a).bit_count() + j) % 2
            assert unary == two_slots
            count += 1
    print("Parity rows with repeated questions and a single constant", count)


def requested_outcomes(root, generators):
    """Return a mask of the required answers, or zero if translation fails."""
    # Last generator is J. Its coordinate is always 1 in the character.
    sign_bit = 1 << (len(generators) - 1)
    if generators[-1][root] == root:
        return 0
    points = [root]
    for g in generators:
        points += [g[p] for p in points]
    for i, g in enumerate(generators):
        if any(g[p] != points[v ^ (1 << i)] for v, p in enumerate(points)):
            return 0
    stabilizer = [v for v, p in enumerate(points) if p == root]
    allowed = 0
    for answer in range(sign_bit):
        gamma = answer | sign_bit
        if all((v & gamma).bit_count() % 2 == 0 for v in stabilizer):
            allowed |= 1 << answer
    assert allowed
    return allowed


def question(j, x, representatives):
    """Build the signed matrix on the odd basis of J-pairs.

    Index 1 is the first representative. Each signed image is an integer
    whose absolute value names its basis vector. Use identity on bad orbits.
    """
    signed = {}
    for i, p in enumerate(representatives, start=1):
        signed[p], signed[j[p]] = i, -i
    result = list(range(1, 1 + len(representatives)))
    unexplored = set(range(len(j)))
    while unexplored:
        orbit = set()
        frontier = [min(unexplored)]
        while frontier:
            p = frontier.pop()
            if p not in orbit:
                orbit.add(p)
                frontier.extend([j[p], x[p]])
        unexplored -= orbit
        if all(j[p] != p and j[j[p]] == x[x[p]] == p and
               j[x[p]] == x[j[p]] for p in orbit):
            for p in orbit:
                if signed[p] > 0:
                    result[signed[p] - 1] = signed[x[p]]
    assert sorted(map(abs, result)) == list(range(1, 1 + len(result)))
    assert all(signed_image(result, t) == i for i, t in enumerate(result, 1))
    return result


def signed_image(x, i):
    return x[i-1] if i > 0 else -x[-1-i]


def compose(x, y):
    return [signed_image(x, p) for p in y]


def trace(x):
    return sum(int(p == i) - int(p == -i) for i, p in enumerate(x, 1))


def check_action(j, a, b):
    n = len(j)
    reps = [p for p in range(n) if j[p] > p and j[j[p]] == p]
    d = len(reps)
    pair = [requested_outcomes(p, (a, b, j)) for p in range(n)]
    unary = [requested_outcomes(p, (a, j)) for p in range(n)]
    if d == 0:
        assert not any(pair) and not any(unary)
        return (0, 0)
    x, y = question(j, a, reps), question(j, b, reps)
    # Numerators of Tr(P_a Q_b)/d with denominator 4d.
    tx, ty, txy = trace(x), trace(y), trace(compose(x, y))
    weights = [d + s*tx + t*ty + s*t*txy
               for t in (1, -1) for s in (1, -1)]
    assert min(weights) >= 0 and sum(weights) == 4*d
    # Repeating the question gives zero mismatch and preserves each marginal.
    assert trace(compose(x, x)) == d
    marginal = [weights[0]+weights[2], weights[1]+weights[3]]
    assert marginal == [2*(d+tx), 2*(d-tx)]
    global_edge = all(pair)
    for rows, masses in ((pair, weights), (unary, marginal)):
        for table in range(1 << len(masses)):
            passed = sum(bits != 0 and bits & table == bits for bits in rows)
            reward = sum(w for k, w in enumerate(masses) if table >> k & 1)
            assert 4*d*passed <= n*reward
            if all(rows) and reward == 4*d:
                assert passed == n
    return (int(global_edge), int(0 < sum(map(bool, pair)) < n))


def all_small_actions():
    totals = valid = partial = 0
    for n in range(1, 5):
        for j, a, b in product(permutations(range(n)), repeat=3):
            whole, some = check_action(j, a, b)
            totals += 1
            valid += whole
            partial += some
    assert totals == 1 + 8 + 216 + 13824 and partial > 0 and valid > 0
    print("All actions on 1 to 4 points", totals,
          "full translation actions", valid, "partly passing", partial)


def exterior_example():
    # Pair 0 is good. Pairs 1 to 3 have noncommuting observables.
    # A has order four on pairs 4 and 5. J has a final three-cycle.
    j = [i ^ 1 for i in range(12)] + [13, 14, 12]
    a, b = list(range(15)), list(range(15))
    a[2:6] = [4, 5, 2, 3]
    b[4:8] = [6, 7, 4, 5]
    a[8:12] = [9, 10, 11, 8]
    assert check_action(j, a, b) == (0, 1)
    reps = list(range(0, 12, 2))
    x, y = question(j, a, reps), question(j, b, reps)
    assert compose(x, y) != compose(y, x)
    assert x[4:] == [5, 6]
    assert [i for i in range(15) if requested_outcomes(i, (a, b, j))] == [0, 1]
    print("Mixed 15-point action with noncommuting remainder passed")


if __name__ == "__main__":
    check_unary_rows()
    all_small_actions()
    exterior_example()
