"""Arithmetic checks for the path in Section 5 at m=2. Requires NumPy."""
from fractions import Fraction as Q
import math
import numpy as np
if not __debug__:
    raise RuntimeError('Use assertions when running these checks')


def eye(n):
    return np.eye(n,dtype=object) * Q(1)
def rankone(x,y):
    return np.outer(x,y)
def gram_schmidt(cands,init=()):
    prev=list(init)
    out=[]
    for x in cands:
        r=x.copy()
        for u in prev:
            r=r-u*((u@r)/(u@u))
        if any(r):
            out.append(r)
            prev.append(r)
    return out
def proj(u):
    return rankone(u,u)/(u@u)
def normval(x,p):
    x=Q(x)
    if x==0:return 100000
    def v(n):
        k=0
        while n%p==0:k+=1;n//=p
        return k
    return v(x.numerator)-v(x.denominator)
def val(a,p):
    return min(normval(x,p) for x in a.flat)
def blockdiag(a,b):
    return np.block([[a,np.zeros((len(a),len(b)),dtype=object)],[np.zeros((len(b),len(a)),dtype=object),b]])

d=4
n=d*d
I=eye(n)
i=eye(d).ravel()
T=np.array([x.reshape(d,d).T.ravel() for x in I])
V=[]
for h in range(2*d-1):
    f=Q(0)*i
    for b in range(d):
        j=h-d+1+b
        if 0<=j<d:
            f[d*j+b]=Q((-1)**b)
    V.append(f)
assert all(not(f@i) for f in V)
sym=gram_schmidt([v+T@v for v in V])
skw=gram_schmidt([v-T@v for v in V])
assert (len(sym),len(skw))==(4,3)
D1=sym+skw
D2=gram_schmidt([v+T@v for v in I],[i]+sym)[:4]+gram_schmidt([v-T@v for v in I],skw)[:3]
assert len(D2)==len(D1) and all(x@y==0 for x in D1 for y in D2)
Ds=[D1,D2]
P=[I,I-sum((proj(x)+proj(y)-rankone(y,x)/(x@x)-rankone(x,y)/(y@y)) for x,y in zip(D1,D2))]
Pi=[sum(map(proj,D)) for D in Ds]
for a in range(2):
    assert np.array_equal(P[a]@P[a],I) and np.array_equal(P[a]@T,T@P[a])
    assert np.array_equal(i@P[a],i)
def G(r,a):
    if r is None:return eye(1)
    return P[a]@(I-Pi[a]+Pi[a]/r)
def Gi(r,a):
    if r is None:return eye(1)
    return (I-Pi[a]+Pi[a]*r)@P[a]
E=D1+[i]
F=gram_schmidt(I,E)
assert len(F)==len(E)
def Y(r,z):
    if r is None:return eye(1)*Q(z)
    return sum(rankone(x,y)/(r*(y@y))+rankone(y,x)*r/(x@x) for x,y in zip(E,F))
def phys(X,do,di):
    return X.reshape(do,do,di,di).transpose(0,2,1,3).reshape(do*di,do*di)
def eq(A,B):
    assert np.array_equal(A,B)

primes=[101,103,107,109]
total=0
for k in (2,3,4):
    rs=[None]+[math.prod(Q(p)**(l if l<j else l-k) for j,p in enumerate(primes[:k],1)) for l in range(1,k)]+[None]
    for l,(o,u) in enumerate(zip(rs[1:],rs),1):
        do,di=(d if o else 1),(d if u else 1)
        O,U=eye(do**2),eye(di**2)
        To,Tu=(T if o else O),(T if u else U)
        Yo,Yu=Y(o,-1),Y(u,1)
        eq(Yo@Yo,O)
        eq(Yu@Yu,U)
        for a in range(2):
            eq(G(o,a)@Gi(o,a),O)
            eq(G(u,a)@Gi(u,a),U)
            D=G(o,a)@rankone(eye(do).ravel(),eye(di).ravel())@Gi(u,a)
            eq(phys(D,do,di),eye(do*di))
        for j,p in enumerate(primes[:k],1):
            if l==j:continue
            for a in range(2):
                b=1-a
                L=G(o,b)@Gi(o,a)
                R=G(u,a)@Gi(u,b)
                if l<j:
                    assert val(L@np.array(V).T,p)+val(R,p)>=1
                else:
                    assert val(L,p)+val(np.array(V)@R,p)>=1
            # Explicit upper off-diagonal lifts. The two signs form orthogonal
            # eigencolumns only in a rescaled basis, so use dual vectors here.
            if u is None:
                B=[(e.reshape(-1,1),f.reshape(-1,1)*o) for e,f in zip(E,F)]
            elif o is None:
                B=[(e.reshape(1,-1)/(e@e),-f.reshape(1,-1)/(u*(f@f))) for e,f in zip(E,F)]
            else:
                B=[]
                for e,f in zip(E,F):
                    for h,t in zip(E,F):
                        r,s=h/(h@h),t/(t@t)
                        B.append((rankone(e,r),rankone(f,s)*(o/u)))
                        if l<j:
                            B.append((rankone(e,s),rankone(f,r)*(o*u)))
                        else:
                            B.append((rankone(f,r),rankone(e,s)/(o*u)))
            assert len(B)==len(O)*len(U)//2
            for q,g in B:
                assert val(q,p)==0 and val(g,p)>=1
                M=q+g
                eq(Yo@M,M@Yu)
                eq(phys(To@M@Tu,do,di),phys(M,do,di).T)
                total+=1
    print(f"m=2, k={k} passed")
print(total,"intertwiner lifts passed")
