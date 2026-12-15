"""Generate and verify the rational symmetric helper in the manuscript.

No dependencies outside the Python 3 standard library. Run with assertions on.
A 15 by 6 matrix W is stored as strings in helper.json. To build column j
of the 10 by 10 output array put W[3i:3i+3,j]=(a,b,c) into the 2 by 2
diagonal block at positions 2i,2i+1 as [[a,b],[b,c]]. Other entries vanish.
The recipient is the first factor and the environment the second.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from pathlib import Path
import json
import sys

P, Q = 7, 241
WEIGHTS = (1, 2, 1)*5
G = ((1,0,0,0), (1,0,0,1), (1,0,-1,0), (0,1,0,1), (0,0,1,-1))


def transpose(a):
    return [list(r) for r in zip(*a)]


def mul(a, b):
    return [[sum(x*y for x,y in zip(r,c)) for c in transpose(b)] for r in a]


def mod(a, p):
    return [[z % p for z in row] for row in a]


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def gram(w):
    return mul(transpose(w),[[d*x for x in r] for d,r in zip(WEIGHTS,w)])


def det(a):
    a = [list(map(F,r)) for r in a]
    d = F(1)
    for j in range(len(a)):
        i = next((i for i in range(j,len(a)) if a[i][j]), None)
        if i is None:
            return 0
        if i != j:
            a[i], a[j] = a[j], a[i]
            d = -d
        d *= a[j][j]
        for i in range(j+1,len(a)):
            ratio = a[i][j]/a[j][j]
            a[i] = [x-ratio*y for x,y in zip(a[i],a[j])]
    return d


def rank(a, p):
    rows = mod(a,p)
    i = 0
    for j in range(len(rows[0])):
        pivot = next((s for s in range(i,len(rows)) if rows[s][j]),None)
        if pivot is None:
            continue
        rows[i],rows[pivot] = rows[pivot],rows[i]
        scale = pow(rows[i][j],-1,p)
        for s in range(i+1,len(rows)):
            ratio = scale*rows[s][j]
            rows[s] = [(x-ratio*y)%p for x,y in zip(rows[s],rows[i])]
        i += 1
    return i


def add(x, y, scale, p):
    return [(a+scale*b)%p for a,b in zip(x,y)]


def inner(x, y):
    return sum(d*a*b for d,a,b in zip(WEIGHTS,x,y))


def frame(w, p):
    """Diagonalize a finite-field Gram matrix, then normalize in pairs."""
    def ip(x, y):
        return inner(x,y) % p
    vectors = transpose(w)
    basis = []
    while vectors:
        x = vectors.pop()
        if not ip(x,x):
            y = next(v for v in vectors if ip(x,v))
            x = next(z for j in (1,2) for z in [add(x,y,j,p)] if ip(z,z))
        basis.append(x)
        vectors = [add(v,x,-ip(v,x)*pow(ip(x,x),-1,p),p) for v in vectors]
    sq = {i*i%p:i for i in reversed(range(p))}
    ns = next(i for i in range(1,p) if i not in sq)
    good, bad = [], []
    for x in basis:
        a = ip(x,x)
        b = 1 if a in sq else ns
        scale = sq[b*pow(a,-1,p)%p]
        (good if b==1 else bad).append([i*scale%p for i in x])
    assert len(bad)%2 == 0
    while bad:
        x,y = bad.pop(),bad.pop()
        a,b = next((a,b) for a,b in product(range(p),repeat=2)
                   if ns*(a*a+b*b)%p==1)
        good.extend([[(a*u+b*v)%p for u,v in zip(x,y)],
                     [(b*u-a*v)%p for u,v in zip(x,y)]])
    w = transpose(good)
    assert mod(gram(w),p)==eye(6)
    return w


def coeff(g, j):
    return g[j] if 0 <= j < len(g) else 0


def seven():
    w = [[coeff(g,k-h) for k in range(6)] for g in G for h in range(3)]
    sym = [[sum(coeff(g,a-i)*coeff(g,b-j) for i,j in terms)
            for a,b in combinations_with_replacement(range(5),2)] for g in G
           for terms in (((0,0),), ((1,0),(0,1)), ((1,1),))]
    assert det(sym)==8 and det(gram(w))==18575
    print("PASS  Integral coefficient determinant 8, Gram determinant 18575")
    return frame(w,P)


def twofortyone():
    z = 6
    assert pow(z,20,Q)==1 and pow(z,10,Q)!=1 and pow(z,4,Q)!=1
    assert 22**2%Q==2
    rows = [[pow(z,(2*j-5)*s,Q) for j in range(6)] for s in range(10)]
    w = []
    for i in range(0,10,2):
        w.extend([rows[i], [a*pow(22,-1,Q)%Q for a in rows[i+1]], [0]*6])
    assert mod(gram(w),Q)==[[10*int(i+j==5) for j in range(6)] for i in range(6)]
    # Pair condition via full spark of all six-row restrictions.
    from itertools import combinations
    assert all(rank(sub,Q)==6 for sub in combinations(rows,6))
    print("PASS  Reversal Gram matrix, all 210 Vandermonde minors")
    return frame(w,Q)


START = [row for row,w in zip(eye(15),WEIGHTS) if w==1][:6]


def reflections(w, p):
    curr = [x.copy() for x in START]
    normals = []

    def reflect(h):
        assert inner(h,h)%p
        normals.append(h)
        denom = pow(inner(h,h),-1,p)
        curr[:] = [add(x,h,-2*inner(x,h)*denom,p) for x in curr]
    target = transpose(w)
    for i,y in enumerate(target):
        x = curr[i]
        if x==y:
            continue
        h = add(x,y,-1,p)
        if inner(h,h)%p:
            reflect(h)
        else:
            reflect(add(x,y,1,p))
            reflect(y)
        assert curr[i]==y
    assert curr==target
    # One additional reflection for padding.
    residuals = []
    for x in eye(15):
        for y in target:
            x = add(x,y,-inner(x,y),p)
        residuals.append(x)
    trials = residuals + [add(x,y,1,p) for x in residuals for y in residuals]
    pad = next(r for r in trials if inner(r,r)%p)
    assert all(inner(pad,x)%p==0 for x in curr)
    return normals,pad


def crt(a, b):
    x = a + P*((b-a)*pow(P,-1,Q)%Q)
    return x-P*Q if x>P*Q//2 else x


def lift(u, v):
    a,pad_a = reflections(u,P)
    b,pad_b = reflections(v,Q)
    l = max(len(a),len(b))
    a += [pad_a]*(l-len(a))
    b += [pad_b]*(l-len(b))
    curr = [[F(i) for i in x] for x in START]
    for r,s in zip(a,b):
        h = [crt(x,y) for x,y in zip(r,s)]
        g = inner(h,h)
        assert g>0 and g%P and g%Q
        curr = [[v-2*inner(x,h)*y/g for v,y in zip(x,h)] for x in curr]
    print("PASS ",l,"rational reflections")
    return transpose(curr)


def test_lift(w, a, b):
    assert gram(w)==eye(6)
    for p,target in [(P,a),(Q,b)]:
        reduced = [[x.numerator*pow(x.denominator,-1,p)%p for x in row] for row in w]
        assert reduced==target
        assert mod(gram(reduced),p)==eye(6)
    # Compute actual Kraus-pair products from the symmetric tensor.
    V = [[[F(0)]*6 for _ in range(10)] for _ in range(10)]
    for i in range(5):
        a0,a1,a2 = w[3*i:3*i+3]
        V[2*i][2*i] = a0
        V[2*i+1][2*i] = V[2*i][2*i+1] = a1
        V[2*i+1][2*i+1] = a2
    assert all(V[i][j]==V[j][i] for i,j in product(range(10),repeat=2))
    assert gram(w)==mul(transpose(sum(V,[])),sum(V,[]))
    graph = [sum(mul(transpose(x),y),[]) for x,y in product(V, repeat=2)]
    assert sum(any(x) for x in graph)==20
    reduced = [[x.numerator*pow(x.denominator,-1,P)%P for x in row] for row in graph]
    assert rank(reduced,P)==20
    print("PASS  Exact 100 by 6 symmetric isometry, both reductions, graph rank 20")


def main():
    a,b = seven(),twofortyone()
    w = lift(a,b)
    test_lift(w,a,b)
    obj = {"layout":"5 symmetric 2x2 blocks per column, rows a,b,c in each block",
           "W":[[str(x) for x in r] for r in w]}
    dst = Path(__file__).with_name("helper.json")
    if "--write" in sys.argv:
        dst.write_text(json.dumps(obj,indent=2)+"\n",encoding="utf-8")
    assert json.loads(dst.read_text(encoding="utf-8"))==obj
    print("PASS  Coefficients match helper.json")


if __name__=="__main__":
    main()
