"""Direct binary-rank test of every specified recovery and independence.

Example with one counter, one accepted input, all guards, both signs of
displacement, and both directions of the readout row. All entropy vectors
are row spaces over GF(2). No outside files are used.
"""
from collections import Counter
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required.")

# The execution at input 1 is R(1) -> A(0) -> B(0) -> H(1).
# Other branches of R,A also exist and have zero active source count.
letters = "RABHY"
counts = {("R", 1): 4, ("A", 0): 8, ("B", 0): 16,
          ("H", 1): 32, ("Y", 0): 1, ("Y", 1): 2}
M = 7
# Each source carries its letter, offset from base, and guard.
# Each target carries just its letter and offset from base.
rows = [
    ([("R", 0, "U")]*2, [("H", 0)]),
    ([("R", 0, "W")]*2, [("A", -1)]),
    ([("A", 0, "U")]*2, [("B", 0)]),
    ([("A", 0, "W")]*2, [("H", -1)]),
    ([("B", 0, "")]*2, [("H", 1)]),
    ([("Y", 0, "")]*2, [("Y", 1), ("R", 0)]),
    ([("Y", 1, "W"), ("R", 0, "")], [("Y", 0)]*2),
]
lanes = [key for key, n in counts.items() for _ in range(n)]
N = len(lanes)*M


def ids(letter, grade=None):
    return [i for i, (p, x) in enumerate(lanes)
            if letter == p and (grade is None or grade == x)]


def designated(lane):
    return lane*M+lanes[lane][1]


edges = {}
for r, (src, tgt) in enumerate(rows):
    for a, (_, h, _) in enumerate(src):
        for c, (_, k) in enumerate(tgt):
            edges[r, a, c] = (k-h, {}, set())
    for base in range(M):
        left = [(a, l) for a, (p, h, guard) in enumerate(src)
                if not guard or (guard == "U" and base+h == 0)
                or (guard == "W" and base+h > 0) for l in ids(p, base+h)]
        right = [(c, l) for c, (p, h) in enumerate(tgt) for l in ids(p, base+h)]
        assert len(left) <= len(right)
        for (a, u), (c, v) in zip(left, right):
            d, mapping, arrivals = edges[r, a, c]
            assert u not in mapping and v not in arrivals
            assert lanes[v][1] - lanes[u][1] == d
            mapping[u] = v
            arrivals.add(v)
    for c, (p, _) in enumerate(tgt):
        arrived = set().union(*(edges[r, a, c][2] for a in range(len(src))))
        edges[r, 0, c][2].update(set(ids(p))-arrived)


def span(*vectors):
    basis = {}
    for vector in vectors:
        for row in vector:
            while row:
                idx = row.bit_length()
                old = basis.get(idx)
                if old is None:
                    basis[idx] = row
                    break
                row ^= old
    return basis


def H(*vectors):
    return len(span(*vectors))


checks = Counter()


def rec(tag, target, *source):
    basis = span(*source)
    for row in target:
        while row:
            pivot = basis.get(row.bit_length())
            assert pivot is not None, (tag, row.bit_length())
            row ^= pivot
    checks[tag] += 1


def indep(tag, a, b):
    assert H(a)+H(b) == H(a, b)
    checks[tag] += 1


horizontal = [(0, 1), (1, 0), (2, 3), (3, 2)]
vertical = [(0, 2), (2, 0), (1, 3), (3, 1)]
X = [[1 << (N*i+k) for k in range(N)] for i in range(4)]
assert sum(H(x) for x in X) == H(*X) == 4*N
mask, test, shift, G, V, J = {}, {}, {}, {}, {}, {}
for i, p in product(range(4), letters):
    hidden = set(map(designated, ids(p)))
    mask[p, i] = [x for h, x in enumerate(X[i]) if h not in hidden]
    rec("mask", mask[p, i], X[i])
for i, u, B in product(range(4), range(2), "UW"):
    test[B, u, i] = [x for h, x in enumerate(X[i]) if (h % M == u) == (B == "W")]
    rec("test", test[B, u, i], X[i])
for m, i in vertical:
    L = [X[m][l*M+h] ^ X[i][l*M+(h+1) % M]
         for l, h in product(range(len(lanes)), range(M))]
    shift[m, i] = L
    rec("vertical", L, X[m], X[i])
    indep("vertical independent", L, X[i])
    rec("vertical inverse", X[m], X[i], L)
    for B in "UW":
        rec("vertical test", test[B, 0, m], test[B, 1, i], L)
        rec("vertical test", test[B, 1, i], test[B, 0, m], L)

for e, (d, mapping, arrivals) in edges.items():
    for i, j in horizontal:
        g = X[j].copy()
        for u, v in mapping.items():
            for h in range(M):
                g[v*M+(h+d) % M] ^= X[i][u*M+h]
        G[i, j, e] = g
        V[i, j, e] = [X[i][designated(u)] for u in mapping]
        J[i, j, e] = [X[j][designated(v)] for v in arrivals]
        rec("V", V[i, j, e], X[i])
        rec("J", J[i, j, e], X[j])
        rec("G", g, X[i], X[j])
        indep("G independent", g, X[i])
        rec("V inverse", V[i, j, e], X[j], g)
        u = max(0, -d)
        for B in "UW":
            rec("edge test", test[B, u+d, j], test[B, u, i], g)

for e in edges:
    for i, j in horizontal:
        m, n = i ^ 2, j ^ 2
        rec("lift edge", G[m, n, e], G[i, j, e], shift[m, i], shift[n, j])

for r, (src, tgt) in enumerate(rows):
    for i, j in horizontal:
        for c, (q, _) in enumerate(tgt):
            arrivals = [J[i, j, (r, a, c)] for a in range(len(src))]
            rec("target", X[j], mask[q, j], *arrivals)
        for a, (p, _, guard) in enumerate(src):
            F = mask[p, i]+(test[guard, 0, i] if guard else [])
            rec("source", X[i], F, *(V[i, j, (r, a, c)] for c in range(len(tgt))))
            for c, (q, _) in enumerate(tgt):
                e = r, a, c
                left = mask[q, j].copy()
                for aa in range(len(src)):
                    if aa != a:
                        left.extend(J[i, j, (r, aa, c)])
                if edges[e][0] == 1:
                    left.extend(test["W", 0, j])
                rec("edge tuple", left, F, G[i, j, e])

all_obs = X+[v for group in [mask, test, shift, G, V, J] for v in group.values()]
assert len(all_obs) == 4+4*5+20+12*18
assert H(*all_obs) == 4*N
readout = 0
for i in (0, 1):
    obs = mask["Y", i]+test["U", 1, i]+test["W", 0, i]
    readout += H(X[i], obs)-H(obs)
assert readout == 4
print("binary variables", len(all_obs), "carrier rank", N, "total rank", 4*N)
print("recoveries and independence excluding total correlation", sum(checks.values()))
print("all specified defects zero, single readout", readout)
print("checks by kind", dict(checks))
