"""Reconstruct the 45 by 15 rational matrix and check the distributed arrays."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import json
if not __debug__:
    raise RuntimeError('Use normal Python assertions')

P, Q = 7, 241
WEIGHTS = (1, 2, 1)*15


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
    assert mod(gram(w),p)==eye(15)
    return w


START = [row for row,w in zip(eye(45),WEIGHTS) if w==1][:15]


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
    for x in eye(45):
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



e=eye(5)
w7=[]
for x in e+[[(a+b) for a,b in zip(i,j)] for i,j in combinations(e,2)]:
    for h in range(3):
        w7.append([x[j//3]*int(j%3==h) for j in range(15)])
u=frame(w7,P)
roots=[x for x in range(1,241) if pow(x,30,241)==1]
assert len(roots)==30
w241=[]
for i in range(15):
    a,b=roots[2*i:2*i+2]
    w241.extend([[pow(a,j-7,Q) for j in range(15)],[pow(b,j-7,Q)*pow(22,-1,Q)%Q for j in range(15)],[0]*15])
v=frame(w241,Q)
w=lift(u,v)
assert gram(w)==eye(15)
out=Path(__file__).resolve().parent/'replication'
assert json.loads((out/'D15.json').read_text(encoding='utf-8'))==[[str(z) for z in row] for row in w]
for p, target in ((P,u),(Q,v)):
    reduced=[[x.numerator*pow(x.denominator,-1,p)%p for x in r] for r in w]
    assert reduced==target
assert json.loads((out/'D6.json').read_text(encoding='utf-8'))==json.loads(
    (out.parent/'helper.json').read_text(encoding='utf-8'))['W']
print('PASS  Exact D15 frame, Gram identity and both reductions')
print('PASS  D6 and D15 match the independent input arrays')
