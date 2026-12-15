"""Sanity tests independent of the symbolic proof. Double precision only."""
import numpy as np
from scipy.optimize import brentq
from math import cosh, sinh, exp, log

if not __debug__:
    raise SystemExit("Run without -O. These checks use Python assertions.")

rng = np.random.default_rng(274813)
laws = [.500001,.505,.55,.60,.75,.90,.95,.99,.999,.99999]
orders = [.5000001,.5001,.51,.525,.55,.565399,.57,.60,.62,.65,.6665,2/3-.00001]
n_random = 1024


def predicted(p, a):
    s=a/(1-a)
    def diff(u):
        k=(2-s)/s if not u else sinh((2-s)*u)/sinh(s*u)
        return log(k)-a*log((1-p)/p)-(1-a)*log(cosh(2*u))
    u=0 if diff(0)<=0 else brentq(diff,0,40,xtol=1e-14)
    E=1/cosh(2*u)
    H=cosh(2*u)/(2*cosh(s*u))**(2/s)
    return H**a*(p**a+((1-p)*E)**a), u


def random_root(n,b):
    z=rng.normal(size=(n,2,2))+1j*rng.normal(size=(n,2,2))
    U,_=np.linalg.qr(z)
    t=rng.random(n)
    t[:n//5]=0
    t[n//5:2*(n//5)]=10.**rng.uniform(-13,-3,size=n//5)
    d=np.stack([t,1-t],axis=1)**(b/2)
    return (U*d[:,None,:])@U.conj().transpose(0,2,1)


def direct(p,a,A,B):
    # Evaluate sqrt(rho) (A^b/2 tensor B^b/2) in the original four-dimensional space.
    plus=np.array([1.,0.,0.,1.])/np.sqrt(2)
    minus=np.array([1.,0.,0.,-1.])/np.sqrt(2)
    root=p**.5*np.outer(plus,plus)+(1-p)**.5*np.outer(minus,minus)
    tensor=np.einsum('nij,nkl->nikjl',A,B).reshape(-1,4,4)
    return np.sum(np.linalg.svd(root@tensor,compute_uv=False)**(2*a),axis=-1)


def axial_root(u,b):
    U=np.array([[1.,1.],[1.,-1.]])/np.sqrt(2)
    weights=np.array([exp(u/b),exp(-u/b)])
    return ((U*((weights/weights.sum())**(b/2)))@U.T)[None,:,:]


def triangle(p,a):
    # P=Q, common real positive matrix, entrywise square then direct eigenvalues.
    s=a/(1-a)
    r=np.linspace(0,1,301)[:,None]
    theta=np.linspace(0,np.pi/2,241)[None,:]
    z=r*np.cos(theta)
    h=r*np.sin(theta)
    scale=((1+r)**s+(1-r)**s)**(-1/s)
    P=np.stack([np.stack([1+z,h],axis=-1),np.stack([h,1-z],axis=-1)],axis=-2)
    P=P*scale[:,:,None,None]
    K=np.array([[p**.5,p**.5],[(1-p)**.5,-(1-p)**.5]])/np.sqrt(2)
    # Use the determinant to reduce roundoff at nearly singular inputs.
    op=K@(P*P)@K.T
    top=np.linalg.eigvalsh(op)[:,:,-1]
    determinant=p*(1-p)*scale**4*(1-r**2)*(1-r**2+2*h**2)
    return np.max(top**a+(determinant/top)**a)


max_grid=-np.inf
max_random=-np.inf
max_residual=0.
for a in orders:
    b=(1-a)/a
    A=random_root(n_random,b)
    B=random_root(n_random,b)
    for p in laws:
        target,u=predicted(p,a)
        v=axial_root(u,b)
        residual=abs(direct(p,a,v,v)[0]-target)
        max_residual=max(max_residual,residual)
        max_grid=max(max_grid,triangle(p,a)-target)
        max_random=max(max_random,direct(p,a,A,B).max()-target,
                       direct(p,a,A,A.conj()).max()-target)
        if p in (.75,.9) and a in (.55,.60):
            print(f'p={p}, a={a}: F={target:.14f}, u={u:.14f}')
print(f'{len(orders)*len(laws)} law/order pairs, {2*n_random} random direct trials and 301 x 241 grid points each.')
print(f'Max absolute residual at the predicted optimizer: {max_residual:.3g}.')
print(f'Max excess over formula, grid: {max_grid:.3g}, random: {max_random:.3g}.')
assert max(max_grid,max_random,max_residual)<2.e-10
