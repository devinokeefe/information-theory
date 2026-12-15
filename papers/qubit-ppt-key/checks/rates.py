"""Exact certificate for both rational sources and their rates. Python 3, assertions enabled."""
from fractions import Fraction as Q
from itertools import product as cartesian

if not __debug__:
    raise RuntimeError("Please run Python with assertions enabled")

sources = [
    ((6,36,24,4), (4,24,36,6), (12,24,12,4), (3,4), (0,4,3,7),
     140, (720,20), (384,864,384,84), (1716,1714), Q(1,1715),
     11, Q(92,1000), Q(1,2), Q(14,10**8)),
    ((45,100,80,36), (36,80,100,45), (60,80,60,36), (7,16), (0,16,7,23),
     522, (3600,729), (20480,22400,20480,5796), (69156,68913), Q(27,15341),
     10, Q(28,1000), Q(1,5), Q(137,10**8))
]
I = range(4)
J = range(8)

def check_psd(C, pairs):
    assert sorted(z for ij in pairs for z in ij) == list(J)
    assert all(C[i][j] == C[j][i] for i,j in cartesian(J,repeat=2))
    assert all(C[i][j] == 0 for k,l in cartesian(I,repeat=2) if k != l
               for i in pairs[k] for j in pairs[l])
    ds = []
    for i,j in pairs:
        assert C[i][i] > 0 and C[j][j] > 0
        ds.append(C[i][i]*C[j][j] - C[i][j]**2)
    assert min(ds) >= 0 and sum(x>0 for x in ds) == 1
    return ds

for a,b,r,X,Y,T,Ds,corners,expected,delta,k,t_hi,cost_hi,rate_lo in sources:
    R = [[0]*8 for _ in J]
    for i in I:
        j = (i+1)%4
        R[i][i],R[4+i][4+i] = a[i],b[i]
        R[i][4+j] = R[4+j][i] = r[i]
    RT = [[R[4*(i//4)+j%4][4*(j//4)+i%4] for j in J] for i in J]
    assert sum(R[i][i] for i in J) == T
    assert all(sum(R[4*x+i][4*y+i] for i in I) == (T//2 if x == y else 0)
               for x,y in cartesian([0,1],repeat=2))
    P = [(i,4+(i+1)%4) for i in I]
    PT = [((i+1)%4,4+i) for i in I]
    d = check_psd(R,P)
    e = check_psd(RT,PT)
    assert d == [0,Ds[0],0,0] and e == [0,0,0,Ds[1]]
    print("trace",T,"R and PT block determinants",d,e,"ranks 5,5")
    # Express Gram vectors as L z_i where L is diagonal with strictly
    # positive diagonal entries sqrt(weights). Both L and the z_i are
    # the same for the two match outcomes.
    weights = list(a) + [Q(d[1],a[1])]
    assert all(z>0 for z in weights)
    z = [[Q(0)]*5 for _ in J]
    for i,j in P:
        z[i][i],z[j][i] = Q(1),Q(r[i],a[i])
        if d[i]:
            z[j][4] = Q(1)
    assert all(sum(z[i][h]*w*z[j][h] for h,w in enumerate(weights)) == R[i][j]
               for i,j in cartesian(J,repeat=2))
    m = sum(X)
    assert all(0 <= x <= m for x in X+Y)
    def W(x,y,j):
        u,v = X[j//4],Y[j%4]
        return (m-u if x else u)*(m-v if y else v)
    assert all(sum(W(x,y,i) for x,y in cartesian((0,1),repeat=2)) == m*m for i in J)
    # Exact full Eve operators in common coordinates with L factored out.
    def eve(x,y):
        return [[sum(W(x,y,j)*z[j][h]*z[j][l] for j in J) for l in range(5)]
                for h in range(5)]
    assert eve(0,0) == eve(1,1)
    def probs(x,y):
        A = eve(x,y)
        blocks = tuple(sum(W(x,y,j)*R[j][j] for j in pair) for pair in P)
        assert sum(blocks) == sum(A[h][h]*w for h,w in enumerate(weights))
        if x == y:
            assert blocks == corners
        return sum(blocks)
    law = [[probs(x,y) for y in (0,1)] for x in (0,1)]
    u,v = expected
    assert law == [[u,v],[v,u]] and 2*(u+v) == T*m*m
    print("Eve operators equal, matched block masses",corners)
    print("binary law",law,"denominator",T*m*m)
    p,q = Q(u,u+v),Q(v,u+v)
    assert p-q == delta > 0
    n = 2**k
    t = (q/p)**n
    assert 0 < t < t_hi
    assert Q(3,2)*t_hi*(1+t_hi+n*(p-q)/q) < cost_hi < 1
    y = Q(1)
    for _ in range(k):
        accept = p*p+q*q
        y *= accept/2
        p,q = p*p/accept,q*q/accept
    assert p == 1/(1+t) and q == t/(1+t)
    assert y == delta*(1+t)/(n*(1-t))
    lower = delta*(1-cost_hi)/n
    assert y*(1-cost_hi)/(1+t) > lower > rate_lo
    print("rounds",k,"bias",delta,"entropy cost below",cost_hi,"rate above",lower)


