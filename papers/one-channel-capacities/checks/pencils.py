"""Exact arithmetic for the two scalar substitutions in Part V.
Run with Python 3. No numerical algebra or packages required.
"""
from itertools import permutations, product

P = 7
INF = 7
LABELS = tuple(range(P+1))
WITNESSES = [(5, 1), (0, 0)]


def det(rows):
    n = len(rows)
    value = 0
    for seq in permutations(range(n)):
        inversions = sum(seq[i] > seq[j] for i in range(n) for j in range(i+1,n))
        term = (-1)**inversions
        for i in range(n):
            term *= rows[i][seq[i]]
        value += term
    return value % P


def point(t):
    return (0, 1) if t == INF else (1, t)


def test(t, u, h, s):
    a, b = point(t)
    c, d = point(u)
    g = (a+b)*(c+d) + 2*a*c + b*d
    f = 4*h-1
    return [[a*d+b*c-2*a*c, g+a*d*(f+2*s)],
            [-g-b*c*(f-2*s), -2*(a*d+b*c)-b*d*h]]


def block(t, u, w, h, s):
    tt, tu, ut, uu = [test(i, j, h, s) for i, j in product((t, u), repeat=2)]
    return [[-w*x for x in a] + [(1+w)*x for x in b]
            for a,b in zip(tt,tu)] + [a + [-x for x in b] for a,b in zip(ut,uu)]


def verify():
    counts = [0, 0, 0]
    exceptions = [0, 0, 0]
    misses = [[], [], []]
    for t,u in product(LABELS, repeat=2):
        for w in (0, 1, 2):
            if w and t == u:
                continue
            if (w == 1 and {t,u} == {6,INF}) or (w == 2 and {t,u} == {6,0}):
                exceptions[w] += 1
                continue
            def evaluate(h, s):
                return det(block(t,u,w,h,s) if w else test(t,u,h,s))
            vals = [evaluate(h,s) for h,s in WITNESSES]
            if not any(vals):
                raise ArithmeticError((t,u,w,vals))
            if not vals[0]:
                misses[w].append((t,u,vals[1]))
            counts[w] += 1
    assert counts == [64,54,54] and exceptions == [0,2,2]
    for w in (0,1,2):
        print(f"{w}: {counts[w]} tests, {exceptions[w]} prescribed exceptions")
        print("  Missed by (5,1): (first label, second label, determinant at (0,0))")
        print(" ",misses[w])
    print("All 172 required ordered tests passed.")


if __name__ == "__main__":
    verify()
