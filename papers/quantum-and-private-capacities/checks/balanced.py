"""Finite pattern and probe tests for Sections 4, 5, 12 and 15.

Only small local identities are checked. No approximation to a capacity is
produced. We keep label multiplicities compressed instead of allocating the
entire matrix of a channel.
"""
from collections import Counter
from itertools import combinations, product
from math import comb, log2
from fractions import Fraction
import numpy as np


def least_power(k):
    return 1 << (k-1).bit_length()


def supports(n):
    """Weighted rows as (nonzero column indices, positions assigned row one).

    The sign on the cut is kept in the string tag, and the relative pattern
    signs on target pairs are synchronized separately. Units are twice the
    actual letter weight, so the resolution check uses only integers.
    """
    D = n*n
    cliques = [(v,w,n+2*i,n+2*i+1)
               for i,(v,w) in enumerate(combinations(range(n),2))]
    first = [p[2] for p in cliques]
    basic = []
    def put(tag, one, used, row1=()):
        basic.append((tag, one, tuple(sorted(used)), tuple(sorted(row1))))
    put("private", True, first)
    for p in cliques:
        put("private", True, [v if v!=p[2] else p[3] for v in first])
    for v in range(n):
        put("central", True, [v]+[p[2] for p in cliques if v not in p])
    for p in cliques:
        for tag in ["cut","cut-xi"]:
            put(tag, True, first, [t for t in first if t!=p[2]])
    targets = []
    for p in cliques:
        for v,w in combinations(p, 2):
            support = {v,w}
            for q in cliques:
                if q!=p:
                    support.update(q[2:4-len({v,w} & set(q))])
            put("target", False, support, [w])
            targets.append((p,v,w,tuple(sorted(support))))
    B = len(basic)
    M = least_power(100*n*B)
    copies = Counter(basic*2)
    total = np.zeros(D,dtype=int)
    for (_,one,cols,_),count in copies.items():
        total[list(cols)] += count*(2 if one else 1)
    for p in basic:
        if p[0] == "central":
            v=p[2][0]
            amount = (4*B-total[v])//2
            copies[p] += amount
            total[list(p[2])] += 2*amount
    half = ("all-central",False,tuple(range(n)),())
    amount=2*(M//4-2*B)
    copies[half]+=amount
    total[:n]+=amount
    assert np.all(total[:n]==M//2)
    remaining=M-sum(copies.values())
    boundaries={0,remaining}
    for p in cliques:
        i,j=p[2:]
        assert total[i]%2==total[j]%2==0
        assert (M-total[i]-total[j])//2 == remaining
        boundaries.add(M//4-total[i]//2)
    order=sorted(boundaries)
    for left,right in zip(order,order[1:]):
        cols=tuple(p[2] if left < M//4-total[p[2]]//2 else p[3] for p in cliques)
        copies[("completion",True,cols,())]+=right-left
    assert sum(copies.values())==M
    rows = []
    total[:]=0
    for (tag,one,cols,row1),count in copies.items():
        assert count>=0 and set(row1).issubset(cols)
        row=np.zeros(D,dtype=int)
        row[list(cols)]=2 if one else 1
        for p in cliques:
            assert row[list(p)].sum()==2
        total += count*row
        if tag in ("private","central"):
            rows.append(row)
    assert np.all(total==M//2)
    assert np.linalg.matrix_rank(np.array(rows)) == D-len(cliques)+1
    return cliques,targets,M


def test_patterns():
    n=5
    D=n*n
    cliques,targets,M=supports(n)
    L=least_power(1+D+comb(D,3))
    walsh=[]
    for _ in range(D):
        forbidden=set(walsh) | {a^b^c for a,b,c in combinations(walsh,3)}
        walsh.append(next(x for x in range(L) if x not in forbidden))
    pairs={x^y for x,y in combinations(walsh,2)}
    assert len(pairs)==comb(D,2) and 0 not in pairs
    # Character orthogonality plus the integer weight totals verifies the
    # complete measurement matrix exactly for all M*L labels.
    for p,v,w,cols in targets:
        assert set(p)&set(cols)=={v,w}
        inside=[sorted(set(q)&set(cols)) for q in cliques]
        # The graph on the supports is a forest after removing isolated
        # vertices. All products prescribed by the logical signs must lift.
        assert max(sum(l in pair for pair in inside) for l in cols if l>=n)==1
        for mask in range(1<<len(cliques)):
            signs={}
            requirements=[]
            for i,(q,(a,b)) in enumerate(zip(cliques,inside)):
                want=((mask>>i)&1) and q[1] in (a,b)
                requirements.append((a,b,int(want)))
            requirements.sort(key=lambda t: int(t[1]>=n))
            for a,b,want in requirements:
                signs.setdefault(a,0)
                signs.setdefault(b,signs[a]^want)
            assert all(signs[a]^signs[b]==want for a,b,want in requirements)
    # Also run the completion check at the next physical dimension.
    supports(17)
    print(f"Exact balance at N=5: {M:,} patterns x {L:,} signs = {M*L:,} labels.")
    print("All 60 target supports x 1024 cochains and N=17 completion passed.")


def normcheck(a,b,err=3e-11):
    assert np.max(np.abs(a-b))<err


def probe():
    rng=np.random.default_rng(123083)
    I=np.eye(2,dtype=complex)
    X=np.array([[0,1],[1,0]],complex)
    Y=np.array([[0,-1j],[1j,0]],complex)
    Z=np.diag([1.,-1.])
    phases=(1,1j,-1,-1j)
    # Tensor order K H G J Q. H is kept coherent.
    for _ in range(12):
        r=rng.normal(size=(32,9))+1j*rng.normal(size=(32,9))
        rho=r@r.conj().T
        rho/=np.trace(rho)
        a,b,c=rho[:16,:16],rho[16:,16:],rho[:16,16:]
        for bit,V in product((0,1),(I,X,Y,Z)):
            p=np.kron(np.diag([1-bit,bit]),np.eye(8))
            vp=np.kron(np.eye(4),np.kron(V,I))
            pp=np.eye(16)-p
            coeff={}
            for sign in (1,-1):
                blocks=[]
                for z in phases:
                    uz=pp+z*p@vp
                    op=np.hstack([np.eye(16),sign*uz])/np.sqrt(2)
                    t=op@rho@op.conj().T
                    normcheck(pp@t@pp,pp@(a+b+sign*(c+c.conj().T))@pp/2)
                    blocks.append(t)
                fourier=sum(2*z*t for z,t in zip(phases,blocks))/4
                coeff[sign]=fourier@vp
                normcheck(coeff[sign],(pp@b+sign*c)@p)
            normcheck((coeff[1]-coeff[-1])/2,c@p)
            # This term is generically nonzero. Losing it is an actual error.
            assert np.linalg.norm(pp@b@p)>1e-5
        # A conjugate branch pair becomes real by the stated flag change.
        u=np.kron(np.array([[1,1],[1j,-1j]])/np.sqrt(2),np.eye(32))
        direct=np.block([[rho,np.zeros_like(rho)],[np.zeros_like(rho),rho.conj()]])
        normcheck(u@direct@u.conj().T,np.block([[rho.real,rho.imag],[-rho.imag,rho.real]]))
    print("Two Hadamard outcomes, first Fourier coefficients and real flags passed.")


def shift():
    rng=np.random.default_rng(813510)
    def entropy(rho):
        lam=np.linalg.eigvalsh(rho)
        assert lam.min()>-1e-11
        a=lam[lam>1e-14]
        return float(-a@np.log2(a))
    for size in (2,4,8):
        for _ in range(50):
            r=rng.normal(size=(size,size,3,2))+1j*rng.normal(size=(size,size,3,2))
            a=r@r.swapaxes(-1,-2).conj()
            a/=np.trace(a.sum(axis=(0,1))).real
            s=entropy(a)
            k=log2(size)
            background=entropy(a.sum(axis=(0,1)))
            unshifted=entropy(a.sum(axis=1))
            shifted=entropy(sum(np.roll(a[:,z],z,axis=0) for z in range(size)))
            d0=k-s+unshifted
            d1=k-s+shifted
            assert k-unshifted+background <= d0+d1+1e-10
            assert k-shifted+background <= d0+1e-10
    print("150 shifted-record inequalities with quantum side information passed.")


def carries():
    # No need to iterate across the very long auxiliary cycles.
    for r in range(1,101):
        x=Fraction(1)
        for j in range(r-1):
            p,q=(2,1) if x<3 else (1,3)
            y=x*p/q
            den=max(x.denominator,y.denominator)
            assert den%x.denominator==den%y.denominator==0
            floor=lambda a:a.numerator//a.denominator
            digit=lambda a,k: floor((k+1)*a)-floor(k*a)
            carry=lambda k: q*floor(k*y)-p*floor(k*x)
            for k in {0,1,2,den-1,den//2,2*den+7}:
                assert 1<=digit(x,k)<=6 and 1<=digit(y,k)<=6
                assert -4<=carry(k)<=4 and carry(k+den)==carry(k)
                assert q*digit(y,k)-p*digit(x,k)==carry(k+1)-carry(k)
            x=y
    print("Finite-attainment reset rules for periods 1 through 100 passed.")


def run():
    test_patterns()
    probe()
    shift()
    carries()


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O. Assertions are used for verification.")
    run()
