"""Check the independent Han--Kobayashi elimination at vertices of small regions."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

from collections import Counter, defaultdict
from itertools import combinations, product
from math import prod, log2
from random import Random

rng = Random(8113)
eps = 1e-8


def law(enc,chan,probs):
    rows = []
    def lookup(table,u,v):
        return (table>>(2*u+v))&1
    for u,w,v,z in product(range(2),repeat=4):
        x = lookup(enc[0],u,w)
        y = lookup(enc[1],v,z)
        p = prod(probs[i] if b else 1-probs[i] for i,b in enumerate((u,w,v,z)))
        yy = [lookup(t,x,y) for t in chan]
        rows.append((p,(u,w,v,z,x,y,*yy)))
    return rows


def original(rows,drop=-1):
    # Rows have (U1,W1,U2,W2,X1,X2,Y1,Y2).
    legs = []
    def h(indices):
        weights = defaultdict(float)
        for p,row in rows:
            weights[tuple(row[i] for i in indices)] += p
        return -sum(v*log2(v) for v in weights.values() if v>0)
    for i in (0,1):
        j = 1-i
        own = 2*i if drop!=i else None
        priv = 2*i+1 if drop!=i else 4+i
        other = 2*j if drop!=j else None
        def cond(indices):
            ids = tuple(k for k in indices if k is not None)
            return h(ids+(6+i,))-h(ids)
        all3 = cond((own,priv,other))
        # a,b,c,d,e,f,g ordered by nonempty decoded subset.
        legs.append([cond(rest)-all3 for rest in
            ((own,other),(priv,other),(own,priv),(other,),(own,),(priv,),())])
    return legs


def compact(legs):
    (a1,b1,c1,d1,e1,f1,g1),(a2,b2,c2,d2,e2,f2,g2) = legs
    return [(1,0,d1),(0,1,d2),(1,1,a1+g2),(1,1,a2+g1),(1,1,e1+e2),
            (2,1,a1+g1+e2),(1,2,a2+g2+e1),(-1,0,0),(0,-1,0)]


def vertices(rows):
    seen = set()
    for (u,v,b),(x,y,d) in combinations(rows,2):
        det = u*y-v*x
        if det==0:
            continue
        rates = [(y*b-v*d)/det,(u*d-x*b)/det]
        key = tuple(round(z,8) for z in rates)
        if key in seen or any(p*rates[0]+q*rates[1]>c+eps for p,q,c in rows):
            continue
        seen.add(key)
        yield rates


def verify(laws,counts):
    legs = original(laws)
    a,b,c,d,e,f,g = zip(*legs)
    cache = {}
    for r in vertices(compact(legs)):
        tot = sum(r)
        extra = [i for i in (0,1) if r[i]>a[i]+c[1-i]+eps]
        if extra:
            i = extra[0]
            j = 1-i
            if i not in cache:
                cache[i] = original(laws,drop=i)
            checks = cache[i]
            t = [0,0]
            t[j] = max(0,r[j]-checks[j][0])
            counts["drop " + str(i+1)] += 1
        else:
            checks = legs
            t = [max(0,r[i]-a[i],tot-a[1-i]-e[i]) for i in (0,1)]
            if any(t[i] > max(0,r[i]-a[i])+eps for i in (0,1)):
                counts["extra lower bound active"] += 1
            else:
                counts["base split"] += 1
        for i in (0,1):
            j = 1-i
            s = r[i]-t[i]
            values = (s,t[i],t[j],r[i],s+t[j],sum(t),r[i]+t[j])
            assert min(values)>=-3*eps, (legs,r,t,values)
            assert all(x<=y+3*eps for x,y in zip(values,checks[i])), (legs,r,t,values,checks)


counts = Counter()
num = 0
for enc in product((3,5,6,8),repeat=2):
    for chan in product(range(16),repeat=2):
        verify(law(enc,chan,[.5]*4),counts)
        num += 1
for _ in range(3000):
    enc = [rng.randrange(16) for _ in range(2)]
    chan = [rng.randrange(16) for _ in range(2)]
    probs = [rng.choice((.001,.02,.99,.13,.5,.8,.65,rng.random())) for _ in range(4)]
    verify(law(enc,chan,probs),counts)
    num += 1
print("HK laws",num,"vertices",sum(counts.values()),"split cases",dict(counts))
