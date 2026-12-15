"""Reproducible small-instance diagnostics for the quantum and private capacity manuscript.

Run with python -B -W error checks/checks.py from the directory containing README.md.
Requires Python 3.10+ and NumPy. No large-block capacity is computed.
"""
from pathlib import Path
from itertools import combinations, product
from math import comb, log, sqrt
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import os
for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np
from numpy.linalg import eigvalsh, norm
from numpy.polynomial.legendre import leggauss
import fixed_test
import balanced

rng = np.random.default_rng(567014)
I = np.eye(2, dtype=complex)
X = np.array([[0,1],[1,0]], dtype=complex)
Y = np.array([[0,-1j],[1j,0]], dtype=complex)
Z = np.array([[1,0],[0,-1]], dtype=complex)
SIGMA = [X,Y,Z]
QUAT = np.array([I,1j*X,1j*Y,1j*Z])


def check(a, b, tol=1e-10):
    d = float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    if not np.isfinite(d) or d > tol:
        raise AssertionError((d,tol))


def H(a):
    t = eigvalsh(a)
    assert t.min() > -1e-10
    t = t[t>1e-14]
    return float(-np.dot(t, np.log2(t)))


def unit(s):
    a = rng.normal(size=s)+1j*rng.normal(size=s)
    return a/norm(a)


def unitary():
    a, _ = np.linalg.qr(unit((2,2)))
    return a


def frame():
    N = 5
    D = N*N
    E = list(combinations(range(N),2))
    cp = [(a,b,N+2*j,N+2*j+1) for j,(a,b) in enumerate(E)]
    graph = np.zeros((len(cp),D))
    for row, corners in zip(graph,cp):
        row[list(corners)] = 1
    deg = graph.sum(axis=0)
    check(deg, [N-1]*N+[1]*(D-N))
    check((graph/np.sqrt(deg))**2, graph/deg)
    check(np.sum((graph/np.sqrt(deg))**2, axis=0), 1)
    vec = np.sqrt(deg/(4*len(E)))
    restricted = graph/np.sqrt(deg)*vec
    check((restricted**2).sum(axis=1), 1/len(E))
    check(restricted*sqrt(len(E)), graph/2)

    print("Physical resolution and weighted Schmidt coefficients passed.")


def quaternions():
    G = QUAT
    check(G.reshape(4,4)@G.reshape(4,4).conj().T, 2*np.eye(4))
    check(G.conj(), Y@G@Y)
    for _ in range(30):
        r = rng.normal(size=4)
        v = np.einsum("l,lij->ij",r/norm(r),G)
        check(v@v.conj().T,I)
    for trans in (False,True):
        for signs in product((-1,1),repeat=4):
            D = G.transpose(0,2,1) if trans else G
            M = unitary()@D@unitary()
            M *= np.array(signs)[:,None,None]
            for a,b in combinations(range(4),2):
                for orientation in (M,M.transpose(0,2,1)):
                    L, R = orientation[a],orientation[b]
                    pure = np.array([L,R])/2
                    joined = pure.reshape(4,2)@pure.reshape(4,2).conj().T
                    half = np.einsum('abad->bd',joined.reshape(2,2,2,2))
                    check(half,I/2)
                    check(H(joined)-H(half),0)
                    cross = L@R.conj().T
                    check(joined[:2,2:],cross/4)
                    check(cross+cross.conj().T,0)
                    check(np.trace(cross),0)
                    check(cross@cross.conj().T,I)
                    # Decode the skew off-diagonal via a signed Y measurement.
                    seen = np.einsum('ba,apbq->pq',Y,joined.reshape(2,2,2,2))
                    check(seen, 1j*cross/2)
                    observed = np.array([np.trace(seen@(I+s*A/2)/6)
                                         for A in SIGMA for s in (+1,-1)])
                    reconstructed = sum(3*(observed[2*j]-observed[2*j+1])*A
                                        for j,A in enumerate(SIGMA))
                    check(reconstructed,seen)
                    # Both X readouts leave a tracial physical half.
                    for sign in (-1,1):
                        T=(L+sign*R)/sqrt(2)
                        check(T@T.conj().T,I)
                    # The two orientations give compatible intertwiners.
                    check(L@R.conj().T@R,L)
                    check(R@(L.T@R.conj()).T,L)
    print("Quaternion steering, all six pairs, two routings, signed Y tomography passed.")


def code(a,b):
    bits=[(a>>j)&1 for j in range(b)]
    return bits+[u*v for u,v in combinations(bits,2)]


def star_check():
    b,k=4,3
    words=np.array([code(a,b) for a in range(1<<b)])
    def pack(a):
        return sum(int(s)<<i for i,s in enumerate(a))
    seen={}
    for a,c in combinations(range(len(words)),2):
        v=words[a]^words[c]
        assert pack(v) not in seen
        seen[pack(v)]=a,c
        i=int(np.flatnonzero(v[:b])[0])
        x,y=(a,c) if ((a>>i)&1) else (c,a)
        first=(1<<i)
        for val,(j,l) in zip(v[b:],combinations(range(b),2)):
            if i in (j,l):
                first += int(val) << (l if i==j else j)
        assert x==first and y==x^pack(v[:b])
    q=words.shape[1]+k
    N=2
    while N<=2*sum(j+1 for j in range(1,q+1)):
        N=1+(N-1)*4
    for _ in range(50):
        bits=rng.integers(0,2,size=q)
        matrix=np.zeros((N,N),int)
        center=0
        for j,on in enumerate(bits,1):
            if on:
                matrix[center,center+1:center+1+j]=1
            center+=j+1
        matrix+=matrix.T
        perm=rng.permutation(N)
        raw=matrix[np.ix_(perm,perm)]
        flips=rng.integers(0,2,size=N)
        obs=raw^flips[:,None]^flips[None,:]
        # Try every vertex as an isolated vertex after switching.
        pivots=[]
        for i in range(N):
            candidate=obs^obs[i,:,None]^obs[i,None,:]
            if np.count_nonzero(candidate.sum(axis=0))<N//2+1:
                pivots.append(i)
                check(candidate,raw)
        assert len(pivots)>N//2
        deg=raw.sum(axis=1)
        recovered = [int(np.count_nonzero(deg==j)) for j in range(2,q+1)]
        edges=sum(deg)//2
        single=edges-sum(j*on for j,on in enumerate(recovered,2))
        check([single]+recovered,bits)
    print(f"{len(seen)} unordered symbol pairs and {N}-vertex switched star tests passed.")


def haar():
    x,w=leggauss(140)
    uniform_gap=1-1/(2*log(2))
    for r in np.linspace(0,1,41):
        pdf=1+r*x
        val=(w@(pdf*np.log2(pdf)))/2
        q=np.array([(1+r)/2, (1-r)/2])
        q=q[q>0]
        d=1+q@np.log2(q)
        assert val+1e-8>=uniform_gap*d
        assert val<=uniform_gap+1e-8
    check(val,uniform_gap,1e-8)
    # Integrate the degree-four mixed moment by product quadrature.
    t,v=leggauss(5)
    points=[]
    weights=[]
    for z,weight in zip(t,v):
        for k in range(12):
            f=2*np.pi*k/12
            points.append([sqrt(1-z*z)*np.cos(f),sqrt(1-z*z)*np.sin(f),z])
            weights.append(weight/24)
    for _ in range(100):
        c=rng.normal(size=(3,3))
        c/=norm(c,2)
        mat=c@c.T
        q=np.trace(mat)/3
        a=np.sum((np.array(points)@c)**2,axis=1)
        check(np.dot(a,weights),q)
        gap=np.dot(a*(1-a),weights)
        formula=(np.trace(mat)*np.trace(np.eye(3)-mat)
                +2*np.trace(mat@(np.eye(3)-mat)))/15
        check(gap,formula)
        assert gap+1e-11 >= 3*q*(1-q)/5
    print(f"Haar cap {uniform_gap:.12f}, polarizations and fourth moment passed.")


def coherent_masks():
    """A 4 by 4 public/hidden model with both routes and one residual.

    Hidden labels control arbitrary three-qubit states. Fourier amplitudes
    for H interfere before the unshifted mask outputs are forgotten.
    Bob keeps P and one physical qubit. Eve keeps the other and Q.
    """
    m=4
    A=log(m,2)
    nB=m*2*2*m*2
    nE=2*2*m*2*2
    phase=np.array([[1-2*((z&h).bit_count()%2) for h in range(m)]
                    for z in range(m)])
    check(phase@phase.conj().T,m*np.eye(m))
    for iteration in range(12):
        ctrl=np.array([[unit((2,2,2)) for j in range(m)] for i in range(m)])
        v=np.zeros((m,m,m,2,2,m,2,2,2,m,2,2),complex)
        # order of outputs B=(P,a,t,z+ap,Bq), E=(a,t,z+ap,Eq,Q).
        for p,h,a,t,z in product(range(m),range(m),range(2),range(2),range(m)):
            r=z^(a*p)
            out=ctrl[p,h].transpose(1-t,t,2)
            v[p,h,p,a,t,r,:,a,t,r,:,:]=out*phase[z,h]/sqrt(4*m)
        vv=v.reshape(m*m,-1)
        check(vv@vv.conj().T,np.eye(m*m))
        w=unit((m*m,5))
        inp=w@w.conj().T
        def marg(input_state):
            b=np.einsum('ij,ibe,jce->bc',input_state,v.reshape(-1,nB,nE),
                        v.reshape(-1,nB,nE).conj(), optimize=True)
            e=np.einsum('ij,ibe,jbf->ef',input_state,v.reshape(-1,nB,nE),
                        v.reshape(-1,nB,nE).conj(), optimize=True)
            return b,e
        def onlyblock(p):
            op=np.zeros_like(inp)
            k=slice(p*m,(p+1)*m)
            op[k,k]=inp[k,k]
            return op

        def drop(raw):
            a=raw.reshape(2,2,m,4,2,2,m,4)
            return np.einsum('atzuawzv->tuwv',a).reshape(8,8)

        def noQ(raw):
            return np.einsum('iaja->ij',raw.reshape(
                raw.shape[0]//2,2,raw.shape[1]//2,2))

        b,e=marg(inp)
        bpin,e2=marg(sum(onlyblock(p) for p in range(m)))
        check(e2,e)
        check(bpin,b*np.kron(np.eye(m),np.ones((nB//m,nB//m))))
        assert H(bpin)+1e-10>=H(b)
        branches=[marg(onlyblock(p))[1] for p in range(m)]
        pe=np.array([np.trace(e0).real for e0 in branches])
        norms=[r/t for r,t in zip(branches,pe)]
        hp=-pe@np.log2(pe)
        leak=H(e)-sum(p*H(r) for p,r in zip(pe,norms))
        before=sum(p*(H(r)-H(noQ(r))) for p,r in zip(pe,norms))
        assert before>=-1e-10 and leak>=-1e-10
        delta=A-hp+leak+before
        check(H(bpin)-H(e), A-delta)
        g=drop(e)
        e_diag=marg(np.diag(np.diag(inp)))[1]
        check(drop(e_diag),g)
        gs=[drop(r) for r in norms]
        raw_def=A-sum(p*(H(r)-1-H(rr)) for p,r,rr in zip(pe,norms,gs))
        assert -1e-10<=raw_def<=A-hp+2*leak+1e-10
        assert H(g)-H(noQ(g))<=4*delta+1e-10
        assert norm(e_diag-e)>1e-4
        assert abs(np.trace(g)-1)<1e-12
    print("12 coherent mask models: isometry, both routed entropies,")
    print("Fourier dephasing and conditional mask inequality passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O. Assertions are part of these checks.")
    fixed_test.check()
    frame()
    balanced.run()
    quaternions()
    star_check()
    haar()
    coherent_masks()
    print("All finite checks passed.")
