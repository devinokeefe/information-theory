"""Finite checks of the proof identities. Generates all data internally."""

import itertools
import math
import numpy as np


if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

rng = np.random.default_rng(83021)


def tensor_power(a, n):
    y = np.ones((1, 1))
    for _ in range(n):
        y = np.kron(y, a)
    return y


def dagger(a):
    return a.conj().T


def marginal(a, dims, keep):
    rest = [j for j in range(len(dims)) if j not in keep]
    order = list(keep) + rest
    axes = order + [j + len(dims) for j in order]
    k = math.prod(dims[j] for j in keep)
    r = math.prod(dims[j] for j in rest)
    return np.trace(a.reshape(dims + dims).transpose(axes).reshape(k,r,k,r),
                    axis1=1,axis2=3)


def entropy(a):
    x = np.linalg.eigvalsh(a)
    x = x[x > 1e-13]
    return -(x*np.log2(x)).sum()


def divergence(a,b):
    mu,v = np.linalg.eigh(b)
    w = np.diag(dagger(v) @ a @ v).real
    assert w[mu < 1e-13].sum() < 1e-10
    return -entropy(a)-np.dot(w[mu>1e-13],np.log2(mu[mu>1e-13]))


def normalized_state(n,rank):
    m = rng.normal(size=(n,rank))+1j*rng.normal(size=(n,rank))
    state = m @ dagger(m)
    return state/np.trace(state)


def shuffle_test(rho,x,y,n):
    rhoX = marginal(rho,(x,y),[0])
    rhoY = marginal(rho,(x,y),[1])
    tau = np.kron(rhoX,rhoY)
    dims = (x,y)*n
    base = tensor_power(rho,n).reshape(dims+dims)
    perms = list(itertools.permutations(range(n)))
    omega = 0
    for p in perms:
        perm = [idx for j in range(n) for idx in (2*j,2*p[j]+1)]
        omega += base.transpose(perm + [a+2*n for a in perm])
    N = (x*y)**n
    omega = omega.reshape(N,N)/len(perms)
    assert np.linalg.norm(marginal(omega,dims,range(0,2*n,2))-
                          tensor_power(rhoX,n))<1e-10
    assert np.linalg.norm(marginal(omega,dims,range(1,2*n,2))-
                          tensor_power(rhoY,n))<1e-10
    D = divergence(omega,tensor_power(tau,n))
    assert abs(D - n*(entropy(rhoX)+entropy(rhoY))+entropy(omega)) < 1e-9
    lam,v = np.linalg.eigh(omega)
    root = (v*np.sqrt(lam.clip(min=0)))@dagger(v)
    # The coefficient matrix across (XX'):(YY') of vec(sqrt(omega)).
    cut = [*range(0,4*n,2),*range(1,4*n,2)]
    pur = root.reshape(dims+dims).transpose(cut).reshape(x**(2*n),y**(2*n))
    sv = np.linalg.svd(pur,compute_uv=False)
    rank = int((sv > 1e-7).sum())
    occ = math.comb(n+y*y-1,y*y-1)
    assert rank<=occ
    ent = entropy(pur@dagger(pur))
    assert D<=2*ent+1e-9 and ent<=np.log2(occ)+1e-9
    last = np.ones((1,1))
    cost = squared = 0
    for j in range(1,n+1):
        cur = marginal(omega,dims,range(2*j))
        product = np.kron(last,tau)
        delta = divergence(cur,product)
        u = np.abs(np.linalg.eigvalsh(cur-product)).sum()/2
        assert u*u<=np.log(2)*delta/2+1e-9
        cost += delta
        squared += u*u
        last = cur
    assert abs(cost-D)<1e-9 and squared<=np.log(2)*D/2+1e-9
    return rank,occ,D


def wedge(d,k):
    choices = list(itertools.combinations(range(d),k))
    cols = np.zeros((d**k,len(choices)))
    for j,c in enumerate(choices):
        for p in itertools.permutations(c):
            inv = sum(p[u]>p[v] for u in range(k) for v in range(u+1,k))
            cols[np.ravel_multi_index(p,(d,)*k),j] = (-1)**inv
    return cols/np.sqrt(math.factorial(k))


def antisymmetric(d):
    w = wedge(d,2)
    t = w.shape[1]
    B = np.kron(w,w)
    both = B.reshape(d,d,d,d,t*t)
    Q = B.T @ both.transpose(2,1,0,3,4).reshape(B.shape)
    F = B.T @ both.transpose(2,3,0,1,4).reshape(B.shape)
    A = B.T @ wedge(d,4)
    I = np.eye(t*t)
    error = np.linalg.norm(6*(A@A.T)-(I+F-4*Q))
    assert error<1e-12
    vals = np.linalg.eigvalsh(Q)
    assert vals.min()>=-1-1e-12 and vals.max()<=0.5+1e-12
    # Use general entanglement across two copies.
    n = 2
    v = rng.normal(size=t**n)+1j*rng.normal(size=t**n)
    v /= np.linalg.norm(v)
    coeff = (B@v).reshape(d,d,d,d).transpose(0,2,1,3).reshape(d*d,d*d)
    r = coeff @ dagger(coeff)
    pur = np.trace(r@r).real
    marginal1 = marginal(r,(d,d),[0])
    marginal2 = marginal(r,(d,d),[1])
    target = pur + np.trace(marginal1@marginal1+marginal2@marginal2).real/4+1/16
    two = np.kron(v,v).reshape(t,t,t,t).transpose(0,2,1,3).reshape(t*t,t*t)
    shifted = Q+I/4
    numerical = np.vdot(two, shifted @ two @ shifted.T)
    assert abs(numerical-target)<1e-12
    assert pur<=target<=0.75**n+1e-12
    return error


if __name__ == '__main__':
    bell = np.array([1.,0.,0.,1.])/np.sqrt(2)
    samples = [np.diag([0.5,0,0,0.5]),np.outer(bell,bell),
               np.diag([0.25,0.75,0,0])]
    samples.extend(normalized_state(4,r) for r in (1,2,3,4))
    values = [shuffle_test(rho,2,2,n) for rho in samples for n in (1,2,3)]
    values.extend(shuffle_test(normalized_state(6,r),x,y,2)
                  for x,y in [(2,3),(3,2)] for r in (1,3,6))
    print("shuffle and chain checks",len(values))
    print("largest attained paired-rank fraction", max(r/t for r,t,_ in values))
    assert max(antisymmetric(d) for d in range(2,7)) < 1e-12
    print("antisymmetric identity error below 1e-12 for d=2,...,6")
    for n in (10,100,1000,10000):
        print("classical-bit trace distance",n,1-math.comb(2*n,n)/(4**n))
