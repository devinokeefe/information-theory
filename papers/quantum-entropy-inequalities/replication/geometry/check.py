"""Exact arithmetic checks generated from the public statement sheet.

Python 3 standard library only.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

LABELS = "ABCD"
COORDS = ("A", "B", "C", "D", "AB", "AC", "AD", "BC", "BD")
ALL = tuple("".join(c) for n in range(5) for c in combinations(LABELS, n))


def det(matrix):
    """Rational Gauss elimination with sign tracked through row swaps."""
    a = [list(map(F, row)) for row in matrix]
    n = len(a)
    out = F(1)
    for j in range(n):
        pivot = next((k for k in range(j, n) if a[k][j]), None)
        if pivot is None:
            return F(0)
        if pivot != j:
            a[pivot], a[j] = a[j], a[pivot]
            out = -out
        out *= a[j][j]
        for k in range(j + 1, n):
            multiplier = a[k][j] / a[j][j]
            a[k] = [x - multiplier * y for x, y in zip(a[k], a[j])]
    return out


def fair_entropy(outcomes, labels, base=2):
    """Use exact cardinalities after checking the marginal is flat."""
    counts = Counter(tuple(row[LABELS.index(x)] for x in labels) for row in outcomes)
    assert len(set(counts.values())) == 1
    entropy = 0
    while base**entropy < len(counts):
        entropy += 1
    assert base**entropy == len(counts)
    return entropy


def evaluate(h):
    """Evaluate the eight-register definitions on a twice-repeated table."""
    def S(registers):
        return h["".join(a for a in LABELS if a in {v[0] for v in registers})]

    def i(a, b, c=()):
        return S(a+c) + S(b+c) - S(c) - S(a+b+c)

    def gamma(a, b, z, zprime):
        return i(a+z, b+zprime) - i(z, zprime)

    (a1, a2), (b1, b2), (c1, c2), (d1, d2) = pairs = [
        ((letter+"1",), (letter+"2",)) for letter in LABELS]
    A, B, C, D = [v+w for v, w in pairs]
    x1, x2, p, q = a1+b1, a2+b2, c1+d1, c2+d2
    eps_c = gamma(c1, c2, x1+d1, x2+d2)
    eps_d = gamma(d1, d2, x1+c1, x2+c2)
    eps = (eps_c + eps_d + i(C, D) + gamma(x1, x2, p, q)
           + i(c2, x2+d2, x1+c1) + i(d1, x1+C, x2+d2))
    lam = sum(2*(S(v+w)+eps)-S(v)-S(w) for v, w in pairs)
    a, b, e, r = S(A), S(B), S(C+D), S(x1+x2)
    u, v = S(x1+C)-eps, S(x2+D)-eps
    g = (r + S(a1+c1) + S(b1+c2) + S(a2+d1) + S(b2+d2)
         - a - b - e - u - v + 13*lam)
    z, w = 2*g+2*r-a-b+2*lam, a+eps
    return eps, lam, g, z, w


def verify_repetition_identities(h):
    def H(s):
        return h["".join(a for a in LABELS if a in s)]

    def cond(s, t):
        return H(s+t)-H(t)

    def info(s, t, v=""):
        return H(s+v)+H(t+v)-H(v)-H(s+t+v)

    eps, lam, g, z, w = evaluate(h)
    assert eps == (cond("C", "ABD") + cond("D", "ABC")
                   + info("C", "D") + cond("AB", "CD"))
    x = lambda v: info("A", "B", v)
    violation = info("A", "B") - x("C") - x("D") - info("C", "D")
    assert lam == 8*eps
    assert g == -violation + 106*eps
    assert z == 2*g + cond("A", "B") + cond("B", "A") + 16*eps
    def m(v):
        return x(v) + info("A", v, "B") + info("B", v, "A") - violation
    assert 3*g+z+w == (m("C")+m("D")+info("C", "D")+cond("A", "B")
                       + 547*eps + sum(info("C", "D", v)+cond(v, "CD")
                                      for v in "AB"))


def verify_rows():
    rows = []
    for c_on, d_on in [(1,0), (0,1), (1,1)]:
        for a_on, b_on in [(1,0), (0,1), (1,1)]:
            outcomes = [(a_on*(c^d), b_on*(c^d), c, d)
                        for c, d in product(range(c_on+1), range(d_on+1))]
            h = {s: fair_entropy(outcomes, s) for s in ALL}
            assert h["CD"] == h["C"] + h["D"]
            assert all(h[s] == h["CD"] for s in ALL if len(s) >= 3)
            assert evaluate(h)[:2] == (0, 0)
            rows.append([h[s] for s in COORDS])
    print("Coordinates:", *COORDS)
    for row in rows:
        print(*row)
    print("determinant =", det(rows))
    assert det(rows) == -1


def section(x, y, z):
    total = z+x+2*y
    h = {}
    for s in ALL:
        if not s:
            h[s] = 0
        elif len(s) == 1:
            h[s] = z if s in "AB" else F(total, 2)
        elif len(s) == 2 and s != "CD":
            h[s] = z+x+y
        else:
            h[s] = total
    return h


def verify_section():
    for x,y,z in [(1,0,0), (0,1,0), (0,0,1)]:
        assert evaluate(section(x,y,z)) == (0,0,2*x-y,6*x,z)
    for x,y,z in [(1,0,1), (1,2,3), (0,0,1), (0,1,2)]:
        h = section(x,y,z)
        for s, t in product(ALL, repeat=2):
            union = "".join(i for i in LABELS if i in s or i in t)
            inter = "".join(i for i in LABELS if i in s and i in t)
            assert h[union] >= h[s]
            assert h[s]+h[t] >= h[union]+h[inter]
    rays = [
        (section(0,0,2), 2,
         [((c,d), (c,d), c, d) for c,d in product(range(2),repeat=2)]),
        (section(1,0,1), 3,
         [((c+d)%3, (c+2*d)%3, c, d) for c,d in product(range(3),repeat=2)]),
        (section(1,2,3), 2,
         [((c[0],d[0],c[2]^d[2]), (c[1],d[1],c[3]^d[3]), c,d)
          for c,d in product(product(range(2),repeat=4),repeat=2)]),
    ]
    for h,base,law in rays:
        assert h == {s: fair_entropy(law,s,base) for s in ALL}
    print("Section map, monotonicity and submodularity of all four rays,")
    print("and finite classical realizations of three rays verified.")


if __name__ == "__main__":
    for s in ALL[1:]:
        verify_repetition_identities({t: int(t==s) for t in ALL})
    print("Repetition identities verified on all 15 basis tables.")
    verify_rows()
    verify_section()
