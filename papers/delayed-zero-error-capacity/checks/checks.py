"""Finite exact checks for Almost maximal quantum zero-error capacity.
Uses only the Python standard library. Run with assertions enabled.
"""
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
rng = Random(20261215)

def partial(n):
    x = [2*j for j in range(n+1)]
    y = [2*i+1 for i in range(n)]
    w = [F(prod(t-s for s in y),prod(t-v for v in x if v != t)) for t in x]
    assert min(w)>0 and sum(w)==1
    rows = [[F(1,t-s) for s in y] for t in x]
    # All squarefree mixed moments, including the empty one.
    totals = [F(0)]*(1<<n)
    for wi,row in zip(w,rows):
        values=[wi]
        for coefficient in row:
            values += [v*coefficient for v in values]
        totals = [a+b for a,b in zip(totals,values)]
    assert totals == [F(1)]+[F(0)]*((1<<n)-1)
    for t in x:
        for s in y:
            z=abs(t-s)
            factors=[-1] if t<s else []
            p=3
            while p<=z:
                while z%p==0:
                    factors.append(p)
                    z//=p
                p+=2
            assert F(1,prod(factors))==F(1,t-s)
    return x,y,w

def power(z,b):
    return prod(F(u)**j for u,j in zip(z,b))
def add(a,b):
    return [x+y for x,y in zip(a,b)]
def entry(a,b,t,lamb,L):
    return power(t,a)*power(lamb,b)*power(t,[L-1-j for j in b])
def shift_test():
    # Evaluate actual grid generators on randomly chosen entries. Include
    # shifts with prime multiplicities greater than 1 in the general test.
    x,y,w=partial(6)
    lam=[F(-1),F(1,3),F(1,5),F(1,7),F(1,11)]
    L=8
    count=0
    for _ in range(8):
        data=[]
        for _ in range(6):
            a=[rng.randrange(L-2) for _ in lam]
            b=[rng.randrange(L-2) for _ in lam]
            t=[rng.choice([-3,-2,1,2,4]) for _ in lam]
            data.append((a,b,t))
        rows=[]
        for j,X in enumerate(x):
            row=[]
            for i,Y in enumerate(y):
                a,b,t=data[i]
                z=abs(X-Y)
                h=[int(X<Y)]
                for p in [3,5,7,11]:
                    h.append(0)
                    while z%p==0:
                        z//=p
                        h[-1]+=1
                assert z==1 and max(h)<=2
                value=entry(add(a,h),add(b,h),t,lam,L)
                assert value==entry(a,b,t,lam,L)/(X-Y)
                row.append(value)
            rows.append(row)
        for mask in range(1,64):
            assert sum(q*prod(row[i] for i in range(6) if mask>>i&1)
                       for q,row in zip(w,rows))==0
            count+=1
    return count

def mat(n):
    return [[F(rng.randint(-3,3),rng.randint(1,6)) for _ in range(n)] for _ in range(n)]
def scale(x,a):
    return [[u*a for u in row] for row in x]
def mul(x,y):
    return [[sum(u*v for u,v in zip(row,col)) for col in zip(*y)] for row in x]
def traceprod(x):
    m=x[0]
    for a in x[1:]:
        m=mul(a,m)
    return sum(m[i][i] for i in range(len(m)))

def cycle(params):
    # Evaluate both cyclic matrix elements with independent rational tests.
    scalar=[rng.randrange(-2,3) for _ in params]
    d0=[mat(7) for _ in params]
    d1=[mat(7) for _ in params]
    off=[mat(7) for _ in params]
    def second(xs,sign=False):
        return traceprod([scale(x,t*s if sign else t) for x,(t,s) in zip(xs,params)])
    assert prod(scalar)+traceprod(d0)+second(d1)==prod(scalar)+traceprod(d1)+second(d0)
    assert traceprod(off)+second(off,True)==0
def resonance_tests():
    count=0
    for N in [1,2,6,12]:
        a=F(109,103)
        b=a**(-N)
        cycle([(a,1)]*N+[(b,-1)])
        count+=1
    # Ratio in (1/2,2) for the valuations of the variable role.
    p,q,u=101,103,107
    r=F(p*q,u*u)
    s=F(p*u,q*q)
    # For a convenient illustrative log ratio, multiply s by a rational
    # unit at the three primes, ensuring r^2*s<1<r*s^2.
    s*=F(16,15)
    assert r<1<s and r*r*s<1<r*s*s
    def val(x,p):
        def exponent(n):
            a=0
            while n%p==0:
                a+=1
                n//=p
            return a
        return exponent(x.numerator)-exponent(x.denominator)
    assert [val(r,z) for z in [p,q,u]]==[1,1,-2]
    assert [val(s,z) for z in [p,q,u]]==[1,-2,1]
    for N,M in [(1,1),(5,3),(4,7),(7,5)]:
        t=r**(-N)*s**(-M)
        assert val(t,q)==2*M-N>0 and val(t,u)==2*N-M>0
        cycle([(r,1)]*N+[(s,1)]*M+[(t,-1)])
        count+=1
    return count

def factorization():
    # A symmetric test, including pairs which are the same index.
    v=[F(1,3),F(2,3),F(-2,3),F(0)]
    P=[[a*b for b in v] for a in v]
    assert mul(P,P)==P
    for i,j,sign in product(range(4),range(4),(1,-1)):
        norm=sum((P[h][i]+sign*P[h][j])**2+
                 (int(h==i)-P[h][i])**2+(int(h==j)-P[h][j])**2 for h in range(4))
        assert 1+sign*P[i][j]==norm/2

if __name__=='__main__':
    factorization()
    print("PASS  Projection sum-of-squares identity, 32 signed coordinate pairs")
    print("PASS ",resonance_tests(),"two- and three-role matrix-product examples")
    for n in range(1,14):
        x,y,w=partial(n)
        if n==2:
            assert w==[F(3,8),F(2,8),F(3,8)]
    print("PASS  All partial-fraction moments and integer shift factorizations, n = 1 through 13")
    print("PASS ",shift_test(),"weighted compressions of nonempty products of lattice tests")
    print("These finite examples do not replace the dimension-independent proofs.")
