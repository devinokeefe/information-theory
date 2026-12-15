"""Expand the fixed template into a sparse integer inequality.

This file uses the accompanying interpreter.py implementation. It avoids
materializing the repeated lists of query atoms.
"""
from collections import Counter
from itertools import count, product
from interpreter import PROGRAM

if not __debug__:
    raise RuntimeError("Assertions required.")

a, b, L = 3, 13, 6
letters = list(range(93))+["Y"]
rows = []
for state, (op, c, *jump) in PROGRAM.items():
    if op == "D":
        rows.append(([(state, ("W", c))]*2, [jump[0]], [[(c, -1)]]*2))
        rows.append(([(state, ("U", c))]*2, [jump[1]], [[(None, 0)]]*2))
    elif op == "I":
        rows.append(([(state, None)]*2, [jump[0]], [[(c, 1)]]*2))
    else:
        rows.append(([(state, None)]*2, [jump[0]], [[(None, 0)]]*2))
rows.append(([("Y", None)]*L, ["Y"]*a+[1],
             [[(i, 1) for i in range(a)]+[(None, 0)]]*L))
rows.append(([("Y", ("W", i)) for i in range(a)]+[(1, None)], ["Y"]*L,
             [[(i, -1)]*L for i in range(a)]+[[(None, 0)]*L]))

edge = {(r, h, k): dis[h][k] for r, (src, tgt, dis) in enumerate(rows)
        for h, k in product(range(len(src)), range(len(tgt)))}
pair = [(0, 1), (1, 0), (2, 3), (3, 2)]
vertical = [(0, 2), (2, 0), (1, 3), (3, 1)]
idx = count(1)
X = {i: next(idx) for i in range(4)}
P = {(i, p): next(idx) for i, p in product(range(4), letters)}
B = {(i, name, c, u): next(idx) for i, name, c, u in
     product(range(4), "UW", range(b), range(2))}
D = {(m, i, c): next(idx) for (m, i), c in product(vertical, range(b))}
G, V, J = ({(i, j, e): next(idx) for (i, j), e in product(pair, edge)}
           for _ in range(3))
n = next(idx)-1
assert (n, len(rows), len(edge)) == (4672, 146, 336)


def atom(X):
    return tuple(sorted(set(X)))


delta = Counter()
costs = Counter()


def rec(target, source):
    delta[atom(target+source)] += 1
    delta[atom(source)] -= 1
    costs["recovery"] += 1
    costs["independent bit value"] += len(set(target)-set(source))


def independent(x, y):
    delta[(x,)] += 1
    delta[(y,)] += 1
    delta[atom([x, y])] -= 1
    costs["independence"] += 1


for x in X.values():
    delta[(x,)] += 1
delta[atom(X.values())] -= 1
for (i, p), var in P.items():
    rec([var], [X[i]])
for (i, *_), var in B.items():
    rec([var], [X[i]])
for (m, i, c), var in D.items():
    rec([var], [X[m], X[i]])
    independent(var, X[i])
    rec([X[m]], [X[i], var])
    for name in "UW":
        left, right = B[m, name, c, 0], B[i, name, c, 1]
        rec([left], [right, var])
        rec([right], [left, var])
for (i, j, e), g in G.items():
    v, arrival = V[i, j, e], J[i, j, e]
    rec([v], [X[i]])
    rec([arrival], [X[j]])
    rec([g], [X[i], X[j]])
    independent(g, X[i])
    rec([v], [X[j], g])
    counter, shift = edge[e]
    for c in range(b):
        d = shift if c == counter else 0
        u = max(0, -d)
        for name in "UW":
            rec([B[j, name, c, u+d]], [B[i, name, c, u], g])
        rec([G[i ^ 2, j ^ 2, e]], [g, D[i ^ 2, i, c], D[j ^ 2, j, c]])
for r, (src, tgt, dis) in enumerate(rows):
    for i, j in pair:
        for k, label in enumerate(tgt):
            rec([X[j]], [P[j, label]]+[J[i, j, (r, h, k)] for h in range(len(src))])
        for h, (label, guard) in enumerate(src):
            F = [P[i, label]]
            if guard:
                F.append(B[i, guard[0], guard[1], 0])
            rec([X[i]], F+[V[i, j, (r, h, k)] for k in range(len(tgt))])
            for k, target in enumerate(tgt):
                e = r, h, k
                tup = [P[j, target]]
                tup.extend(J[i, j, (r, h2, k)] for h2 in range(len(src)) if h2 != h)
                c, d = edge[e]
                if d == 1:
                    tup.append(B[j, "W", c, 0])
                rec(tup, F+[G[i, j, e]])

read = []
for j in range(a):
    form = Counter()
    for i in [0, 1]:
        obs = [P[i, "Y"], B[i, "U", j, 1], B[i, "W", j, 0]]
        obs.extend(B[i, "U", c, 0] for c in range(b) if c != j)
        form[atom(obs+[X[i]])] += 1
        form[atom(obs)] -= 1
    read.append(form)


def coefficients(k):
    out = Counter()
    for factor, form in zip([k*k-1, -2*k, 1, 3*53248*(k*k+1)], [*read, delta]):
        for label, coeff in form.items():
            out[label] += factor*coeff
    return {label: c for label, c in out.items() if c}


def check():
    # Test h(S)=1 on nonempty S, then h(S)=|S|.
    assert (costs["recovery"], costs["independence"]) == (61840, 1396)
    assert costs["independent bit value"] == 64080
    assert () not in delta
    assert sum(delta.values()) == 3+4*b+4*len(edge) == 3+costs["independence"]
    assert sum(len(key)*v for key, v in delta.items()) == costs["independent bit value"]
    assert all(sum(form.values()) == 0 and
               sum(len(key)*v for key, v in form.items()) == 2 for form in read)
    print("variables, directed rows, edges", n, len(rows), len(edge))
    print("recoveries, independences, total correlation",
          costs["recovery"], costs["independence"], 1)
    print("defect on one shared bit, on independent bits",
          sum(delta.values()), costs["independent bit value"])
    polys = [coefficients(k) for k in (1, 2, 3, 4)]
    for key in set().union(*map(set, polys)):
        assert sum(v*f.get(key, 0) for v, f in zip((-1, 3, -3, 1), polys)) == 0
    for k in (1, 7):
        form = coefficients(k)
        assert sum(form.values()) == 3*53248*(k*k+1)*1399
        assert len(set().union(*map(set, form))) == n
        lhs = sum(v for v in form.values() if v > 0)
        rhs = -sum(v for v in form.values() if v < 0)
        expected = {1: (121613, 20203143174, 19756179462),
                    7: (121617, 505078579326, 493904486526)}
        assert (len(form), lhs, rhs) == expected[k]
        print("k, signed support size, A, B, atoms per side",
              k, len(form), lhs, rhs, (lhs+1)*(rhs+1))


if __name__ == "__main__":
    check()
