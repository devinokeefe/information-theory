"""Reproducible finite checks for Sharp Schmidt-rank margins. Requires NumPy.

The random probes are diagnostics and do not certify any universal statement.
Run without Python's -O flag so all assertions are active.
"""
from fractions import Fraction as F
from functools import reduce
from itertools import product, permutations
from math import prod, sqrt
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
rng = np.random.default_rng(20261215)
tol = 5e-10
dag = lambda x: x.conj().T
outer = lambda x,y: np.outer(x,y.conj())
n2 = lambda x: float(np.vdot(x,x).real)
zrand = lambda *s: rng.normal(size=s)+1j*rng.normal(size=s)
iso = lambda d,r: np.linalg.qr(zrand(d,r))[0]
unit = lambda d: iso(d,1)[:,0]
kron = lambda *xs: reduce(np.kron,xs)

def close(x,y):
    np.testing.assert_allclose(x,y,atol=tol,rtol=tol)

def tr_i(x, dims, i):
    b,a = prod(dims[:i]),prod(dims[i+1:])
    y = x.reshape(b,dims[i],a,b,dims[i],a)
    return y.trace(axis1=1,axis2=4).reshape(b*a,b*a)

def apply_i(x, dims, i, t):
    b,d,a=prod(dims[:i]),dims[i],prod(dims[i+1:])
    y=tr_i(x,dims,i).reshape(b,a,b,a)
    return x-t*np.einsum("ij,abcd->aibcjd",np.eye(d),y).reshape(x.shape)

def form(x,dims,ts):
    z=x
    for i,t in enumerate(ts):
        z=apply_i(z,dims,i,t)
    return np.vdot(x,z).real

def margin(s,H):
    return (1+H)*sum(s*s)-H*sum(s)**2

def one_decomposition(d,r,h,H):
    # Enumerate the phases directly, including the correction at basis vectors.
    # The residual system has dimension r+1.
    a=r+1
    u,v=iso(d*a,r),iso(d*a,r)
    s=rng.uniform(.05,1,r)
    s/=s.sum()
    x=((u*s)@dag(v)).reshape(d,a,d,a)
    # Select the basis from the *sum* of the weighted physical marginals.
    p=np.zeros((d,d),dtype=complex)
    for q in (u,v):
        q=q.reshape(d,a,r)
        p+=np.einsum("iak,jak,k->ij",q,q.conj(),s)
    _,base=np.linalg.eigh(p)
    x=np.einsum("xi,iajb,jy->xayb",dag(base),x,base)
    def value(z,w):
        xzw=np.einsum("i,iajb,j->ab",z.conj(),x,w)
        return margin(np.linalg.svd(xzw,compute_uv=False),H)
    total=0.
    matrix=np.zeros((d*d,d*d),dtype=complex)
    m=4 if d==2 else 3
    phases=np.exp(2j*np.pi*np.arange(m)/m)
    ll=np.array(list(product(phases,repeat=d)))
    prob=(d-1)*h
    for mass,nus in [(prob,list(permutations(phases[::m//d]))),(1-prob,ll)]:
        if mass==0: continue
        wt=d*d*mass/(len(ll)*len(nus))
        for z in ll/sqrt(d):
            for nu in nus:
                w=z*nu
                t=kron(z,w.conj())
                matrix+=wt*outer(t,t)
                total+=wt*value(z,w)
    for i,j in permutations(np.eye(d),2):
        t=kron(i,j)
        matrix+=h*outer(t,t)
        total+=h*value(i,j)
    omega=np.eye(d).ravel()
    close(matrix,(1+h)*np.eye(d*d)-h*outer(omega,omega))
    assert total>=margin(s,H)-tol

def terminal():
    dims=(3,5)
    pair=lambda z: [tr_i(z,dims,j) for j in range(2)]
    inner=lambda x,y: sum(np.vdot(a,b) for a,b in zip(pair(x),pair(y)))
    for _ in range(50):
        u,v,x,y=[unit(15) for j in range(4)]
        close(inner(outer(u,v),outer(x,y)),inner(outer(y,v),outer(x,u)))
        r=int(rng.integers(1,6))
        s=rng.uniform(.1,1,r)
        z=(iso(15,r)*s)@dag(iso(15,r))
        assert sum(map(n2,pair(z)))<=n2(z)+(1-1/r)*s.sum()**2+abs(z.trace())**2/r+tol

def spectrum():
    count=0
    for d,n in ((2,3),(3,2),(3,3),(4,3),(5,2)):
        dims=[d]*n
        ts=[1/d]*n
        for r in range(1,d+1):
            for _ in range(10):
                s=rng.uniform(.01,1,r)
                s/=np.linalg.norm(s)
                x=(iso(d**n,r)*s)@dag(iso(d**n,r))
                rhs=(1-1/d)**(n-1)*(1-s.sum()**2/d)
                assert form(x,dims,ts)>=rhs-tol
                f=iso(d,r)
                opt=kron((f*s)@dag(f),*[outer(q,q) for q in map(unit,dims[1:])])
                close(form(opt,dims,ts),rhs)
                if r<d:
                    # Nonzero tangent perturbation of a ray in an equality case.
                    e=iso(d,2)
                    dx=outer(e[:,0],(e[:,0]+.001*e[:,1])/sqrt(1.000001))
                    near=kron((f*s)@dag(f),dx,*[np.diag([1]+[0]*(d-1))]*(n-2))
                    close(form(near,dims,ts)-rhs,rhs/(d-1)*.000001/1.000001)
                count+=1
    return count

def heterogeneous():
    for dims,ts,r in [((3,4,3,2),(.5,.41,1/3,.16),2),
                      ((4,2,5),(1/3,.21,.32),3),
                      ((3,3,2),(.19,.1,.98),1),
                      ((2,3,2),(.24,.31,.1),3)]:
        H=max(t/(1-t) for t in ts)
        for _ in range(20):
            s=rng.uniform(.02,1,r)
            x=(iso(prod(dims),r)*s)@dag(iso(prod(dims),r))
            assert form(x,dims,ts)>=margin(s,H)*prod(1-t for t in ts)-tol

def gap_and_help():
    for d in (3,4,5):
        eye=np.eye(d)
        p=outer(eye[0],eye[0])
        diff=kron(p,eye)-kron(eye,p)
        close(form(diff,[d,d],[1/d]*2),0.)
        assert np.linalg.matrix_rank(diff)==2*d-2
        y=outer(unit(2*d),unit(2*d))
        x=kron(eye,y)
        close(form(x,[d,d,2],[1/d,1/d,0]),0.)
        assert np.linalg.matrix_rank(x)==d
        # S = scalars on a noiseless (d+2)-space. Its graph G contains
        # all traceless first-slot matrices tensored with arbitrary matrices.
        a=d+2
        for k in range(d,2*d-2):
            code=[]
            for ray in np.eye(a):
                u=np.zeros((d,a,k))
                u[:,:,:d]=np.einsum("ij,k->ikj",eye,ray)/sqrt(d)
                code.append(u.reshape(d*a,k))
            def gp(x):
                z=apply_i(x,(d,a),0,1/d)
                return z+np.eye(d*a)*np.trace(x)/(d*a)
            ref=gp(code[0]@dag(code[0]))
            for i,u in enumerate(code):
                close(gp(u@dag(u)),ref)
            for j in range(d,k):
                code.append(outer(unit(d*a),np.eye(k)[j]))
            for u,v in permutations(code,2):
                close(gp(u@dag(v)),0.)
            assert len(code)==a+k-d
        for k in range(1,d):
            m=k+5
            words=[unit(d*d*2*k).reshape(d*d*2,k) for _ in range(m)]
            val=sum(form(u@dag(v),(d,d,2),(1/d,1/d,0.)) for u,v in permutations(words,2))
            assert val>=(1-k/d)*(1-1/d)*m*(m/k-1)-tol

def horizon():
    # Hadamard state and rotation per Das, Baeuml and Horodecki, (S43)-(S47).
    p=np.diag([1,0,0,1])
    v=np.eye(4)[[0,2,1,3]]
    v[-1,-1]=-1
    h=np.zeros((4,4))
    h[::3,::3]=np.array([[1,1],[1,-1]])/sqrt(2)
    b=2-sqrt(2)
    a0=b*np.eye(4)/4
    b0=(1-b)*p/2
    x=b*v/4
    y=(1-b)*h/2
    z=np.zeros_like(a0)
    tau=np.block([[a0,z,z,x],[z,b0,y,z],[z,y,b0,z],[x,z,z,a0]])/2
    j=kron(np.eye(8),np.array([[0,-1],[1,0]]))
    sigma=(j@tau@j.T).reshape((2,)*8).transpose(0,2,1,3,4,6,5,7).reshape(16,16)
    close(np.linalg.eigvalsh(sigma),[0]*10+[b/4]*4+[(sqrt(2)-1)/2]*2)
    close(sigma@np.eye(4).ravel(),0.)
    close(sigma,sigma.reshape(4,4,4,4).transpose(0,3,2,1).reshape(16,16))
    A,B=F(1,180000),F(5,24)
    assert 3*A/(4*B)==F(1,50000)
    # (sqrt(2)-1)/2 < B by integer arithmetic.
    assert (1+2*B)**2>2 and F(8,116)<B and F(1,15)<B
    for N in range(1,51):
        p=F(29,720000)*F(1,50000)**(N-1)
        assert 0<p<F(1,12000)
        for n in range(1,N+1):
            m=F(1,2)*F(3,4)**(n-1)
            assert (p/29)*B**(n-1)<=A**n*m/2

if __name__=="__main__":
    for args in [(2,2,.5,1.),(2,3,.43,.5),(3,2,.5,1.),(3,3,.5,.5),(3,2,.27,.27)]:
        one_decomposition(*args)
    print("PASS  Finite phase averages and nonlinear local rule, five parameter choices")
    terminal()
    print("PASS  50 complex partial-trace identities and trace-norm bounds")
    print("PASS ",spectrum(),"random spectra and exact optimizers, plus near-equality checks")
    heterogeneous()
    print("PASS  80 weighted product examples, including two indefinite slots")
    gap_and_help()
    print("PASS  Kernel ranks, assisted code witnesses and projection bounds for d = 3, 4, 5")
    horizon()
    print("PASS  Spectrum of the rotated Hadamard state, horizon arithmetic through 50")
    print("Finite diagnostics only. Universal assertions require the proofs in the paper.")
