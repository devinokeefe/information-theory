"""Direct encoder tests, complete moment inversion, and negative controls."""

from itertools import product
from random import Random

from model import Model, adjust, check, total, word_b


def matrix_rank(field, rows):
    a = [row[:] for row in rows]
    n = len(a)
    rank = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(rank, n) if a[i][col]), None)
        if pivot is None:
            continue
        a[pivot], a[rank] = a[rank], a[pivot]
        unit = field.inv(a[rank][col])
        line = [field.mul(x, unit) for x in a[rank]]
        for i in range(rank+1, n):
            f = a[i][col]
            a[i] = [x ^ field.mul(f, y) for x, y in zip(a[i], line)]
        rank += 1
    return rank


def geometry(g):
    """Independent construction by translation, with no center formula."""
    blocks = {}
    for c in g.group():
        u = g.pi(c)
        table = blocks.setdefault(u, {})
        for s in g.S:
            v = g.add(c, s)
            check(v not in table, "overlapping translated blocks")
            table[v] = c
    check(len(blocks) == g.r, "number of residue classes")
    for u, table in blocks.items():
        check(len(table) == g.m, "translation coverage")
        for v, c in table.items():
            check(g.center(v, u) == c, "center formula")
    for a in g.S:
        for b in g.S:
            mid = g.add(a, b)
            if a != b:
                check(mid not in doubles(g), "nontrivial midpoint")
    return blocks


def doubles(g):
    if not hasattr(g, "double_set"):
        g.double_set = {g.add(s, s) for s in g.S}
        check(len(g.double_set) == g.r, "colliding doubles")
    return g.double_set


def independent_rows(g, u, c, word, centers, beta, rows):
    """Literal powers, independent of the encoder's geometric progression loop."""
    f = g.field
    xc = g.label(c)
    ans = {i: f.mul(beta, xc) if i == 0 else 0 for i in rows}
    for v, x in word.items():
        node = g.label(v)
        factor = g.label(centers[v]) ^ xc
        for i in rows:
            power = f.power(node, i)
            ans[i] ^= f.mul(x, f.mul(factor, power))
    return ans


def check_triples(g, a, t, s, beta, encoded):
    b = word_b(a, t)
    cdata, ddata = encoded
    u, _ = cdata
    d, _ = ddata
    check(total(a) == 0 and total(b) == 1, "word sums")
    check(g.encode(b, t, s, beta) == encoded, "A/B replacement")
    check(g.from_word_c(a, cdata, beta) == g.sub(t, s), "AC center")
    check(g.from_word_c(b, cdata, beta) == g.sub(t, s), "BC center")
    diff = a.copy()
    for v, x in b.items():
        adjust(diff, v, x)
    check(len(diff) == 1, "AB support")
    recovered_t, unit = next(iter(diff.items()))
    check(unit == 1 and recovered_t == t, "AB offset")
    abc_s = g.lift(x-y for x, y in zip(g.pi(recovered_t), u))
    abd_s = g.sub(d, recovered_t)
    check(abc_s == abd_s == s, "ABC and ABD")
    check(g.decode(cdata, ddata, beta) == (a, t, s), "CD, ACD and BCD")


def independent_target(g, u, d, beta, hidden, rng):
    """Sample a product-alphabet point without first encoding a source."""
    y = tuple(rng.randrange(g.q) for _ in range(g.r-1))
    payload = {v: x for v in g.group() if v not in hidden and (x := rng.randrange(g.q))}
    target = ((u, y), (d, payload))
    a, t, s = g.decode(*target, beta)
    check(total(a) == 0, "sum after product-target decoding")
    check(g.encode(a, t, s, beta) == target, "product-target surjectivity")


def hidden_rank(g, c, t, hidden, centers):
    """Rank from original coefficient columns on the sum-zero basis e_v + e_t."""
    f = g.field
    check(centers[t] == c, "t column is zero")
    selected = [v for v in hidden if v != t]
    check(len(selected) == g.r-1, "hidden basis size")
    rows = [[f.mul(g.label(centers[v]) ^ g.label(c), f.power(g.label(v), i))
             for v in selected] for i in range(g.r-1)]
    check(matrix_rank(f, rows) == g.r-1, "deficient hidden matrix")


def test_one(rng):
    g = Model(1)
    blocks = geometry(g)
    points = list(g.group())
    seen = set()
    cases = 0
    for i, (t, s) in enumerate(product(points, g.S)):
        beta = 2+i % (g.q-2)
        u, c, d = g.seed(t, s)
        check((u, d) not in seen, "seed collision")
        seen.add((u, d))
        check(g.from_ud(u, d) == (t, s, c), "tag inverse")
        hidden = {g.sub(d, offset) for offset in g.S}
        check(hidden & {g.add(c, a) for a in g.S} == {t}, "hidden intersection")
        centers = blocks[u]
        hidden_rank(g, c, t, hidden, centers)
        for v in points:
            # v=t is the affine origin. Every other input is e_v + e_t.
            a = {} if v == t else {v: 1, t: 1}
            encoded = g.encode(a, t, s, beta)
            literal = independent_rows(g, u, c, a, centers, beta, range(g.r-1))
            visible = {w: x for w, x in a.items() if w not in hidden}
            check(encoded == ((u, tuple(literal.values())), (d, visible)), "literal encoder")
            check_triples(g, a, t, s, beta, encoded)
            cases += 1
        independent_target(g, u, d, beta, hidden, rng)
    check(len(seen) == g.m*g.r, "seed count")

    # Every valid beta for a nonzero word at one seed. All beta also occur above.
    t, s = points[-1], g.S[-1]
    a = {points[1]: 255, points[2]: 217, points[3]: 38}
    check(total(a) == 0, "fixture sum")
    for beta in range(2, g.q):
        check_triples(g, a, t, s, beta, g.encode(a, t, s, beta))
    print(f"j=1 seeds={len(seen)} affine_inputs={cases} hidden_rank={g.r-1} "
          f"independent_targets={len(seen)} beta_sweep={g.q-2}")


def test_two(rng):
    g = Model(2, reverse=True)
    blocks = geometry(g)
    # Index each (u,d) directly. Equal finite domain and codomain sizes suffice.
    visited = bytearray(g.r * g.m)
    for t in g.group():
        for s in g.S:
            u, c, d = g.seed(t, s)
            idx = (u[0]*g.p + u[1])*g.m + (g.q-1-g.label(d))
            check(not visited[idx], "seed collision")
            visited[idx] = 1
            check(g.from_ud(u, d) == (t, s, c), "seed inverse")
    check(all(visited), "missed (u,d)")

    points = list(g.group())
    fixtures = [(points[0], g.S[0], 2), (points[-1], g.S[-1], g.q-1)]
    fixtures += [(rng.choice(points), rng.choice(g.S), rng.randrange(2, g.q)) for _ in range(3)]
    for t, s, beta in fixtures:
        u, c, d = g.seed(t, s)
        hidden = {g.sub(d, offset) for offset in g.S}
        hidden_rank(g, c, t, hidden, blocks[u])
        a = {v: x for v in points[1:] if (x := rng.randrange(g.q))}
        adjust(a, points[0], total(a))
        encoded = g.encode(a, t, s, beta)
        literal = independent_rows(g, u, c, a, blocks[u], beta, range(g.r-1))
        check(tuple(literal.values()) == encoded[0][1], "all dense C rows")
        check({w: x for w, x in a.items() if w not in hidden} == encoded[1][1], "dense D")
        check_triples(g, a, t, s, beta, encoded)
        independent_target(g, u, d, beta, hidden, rng)
    print(f"j=2 seeds={len(visited)} dense_roundtrips={len(fixtures)} hidden_rank={g.r-1} "
          f"independent_targets={len(fixtures)}")


def test_three(rng):
    g = Model(3)
    check(g.p == 9, "odd composite p fixture")
    t = tuple(n-1 for n in g.mod)
    s, beta = g.S[-1], g.q-1
    u, c, d = g.seed(t, s)
    hidden = {g.sub(d, offset) for offset in g.S}
    # Draw every nondistinguished hidden value nonzero. Use a sparse visible part.
    a = {v: rng.randrange(1, g.q) for v in sorted(hidden) if v != t}
    for idx in (1, 2, g.m//2, g.m-1):
        v = g.point(idx)
        if v not in hidden:
            a[v] = rng.randrange(1, g.q)
    adjust(a, t, total(a))
    encoded = g.encode(a, t, s, beta)
    # Compute centers again by scanning S for each active position.
    centers = {}
    for v in a:
        candidates = [g.sub(v, b) for b in g.S if g.pi(g.sub(v, b)) == u]
        check(len(candidates) == 1, "unique center in composite residues")
        centers[v] = candidates[0]
    selected = [0, 1, 2, g.r//2, g.r-3, g.r-2]
    literal = independent_rows(g, u, c, a, centers, beta, selected)
    check(all(encoded[0][1][k] == val for k, val in literal.items()), "composite-p rows")
    check_triples(g, a, t, s, beta, encoded)
    print(f"j=3 p={g.p} moments={g.r-1} hidden_unknowns={len(hidden)-1} "
          f"independent_rows={len(selected)} full_decode=ok")


def negative_controls():
    g = Model(1)
    points = list(g.group())
    c, c2 = points[0], points[1]
    s = g.S[0]
    check(c != c2 and g.pi(c) == g.pi(c2), "control centers")
    # With A=0, beta=0 destroys center recovery from (A,C).
    check(g.encode({}, c, s, 0)[0] == g.encode({}, c2, s, 0)[0], "beta=0 collision")
    # With sum B=1 and first moment zero, beta=1 destroys recovery from (B,C).
    a, b = g.label(points[2]), g.label(points[3])
    inv = g.field.inv(a ^ b)
    word = {points[2]: g.field.mul(b, inv), points[3]: g.field.mul(a, inv)}
    check(total(word) == 1, "B control sum")
    check(g.encode(word, c, s, 1)[0] == g.encode(word, c2, s, 1)[0], "beta=1 collision")
    # Force two hidden columns to use the same node and scale.
    t = g.zero
    u, c, d = g.seed(t, s)
    v1, v2 = [g.sub(d, b) for b in g.S[1:]]
    check(g.center(v1, u) == g.center(v2, u) != c, "equal scales")
    original = g.label
    g.label = lambda v: original(v1 if v == v2 else v)
    check(g.encode({}, t, s, 2) == g.encode({v1: 1, v2: 1}, t, s, 2),
          "duplicate-label collision")
    print("negative_controls beta=0:AC beta=1:BC duplicate_label:CD collisions=3")


if __name__ == "__main__":
    rng = Random(0x739)
    test_one(rng)
    test_two(rng)
    test_three(rng)
    negative_controls()
    print("roundtrip PASS")
