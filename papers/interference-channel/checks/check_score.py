"""Rebuild the query inventory from the printed appendix. Check every
counter command on every Boolean input and perturb record and bead checks.
"""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

from pathlib import Path
import sys, random, itertools
from collections import Counter
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
from scipy.optimize import linprog
ipath=Path(__file__).resolve().parents[1]/'instance'
sys.path.insert(0,str(ipath))
import observable as o, witness as w, channel as ch
rng=random.Random(982401)
def inventory():
    reads=set(); tests=set()
    def read(w,*ind):
        for j in ind: reads.add((tuple(w),j))
    def equation(l,r):
        stack=[]
        for a in tuple(l)+tuple(-x for x in reversed(r)):
            if stack and a==-stack[-1]: stack.pop()
            else: stack.append(a)
        if stack: tests.add(tuple(stack))
    for f in range(6,12): read([f],*range(5))
    read([-1],0,1,2); read([-1,7],4); read([1],0,1,2,5,6,7,8,9,10)
    for g in range(2,5): read([g],0,1,2)
    for p in range(12,16): read([p],0,1,2,12,13); read([p,6],4)
    for p in range(18,46): read([p],15,16,17,18,19)
    for p in (16,17): read([p],0,1,2,11,14)
    equation([5],[]); equation([1,5],[1]); equation([1,5],[5,1])
    for g in range(2,5):
        for q in (g,-g): equation([1,5],[5,1,q])
        equation([1,g],[g,1])
    pairs=[(1,i) for i in range(6)]+list(itertools.product((2,3,4),(0,1)))+[(d,1) for d in range(12,16)]+[(16,0),(17,0)]
    for idx,(p,j) in enumerate(pairs):
        f=6+j; z=46+idx
        read([f],20+idx); read([f,f],20+idx); read([p,f],4); read([z],0,1,2,4)
        for a,b in ((2,1),(1,1),(1,2)): equation([f]*a+[z],[p]+[f]*b)
        equation([f,z],[z,f])
    assert tuple(sorted(reads))==o.COLOURS and tuple(sorted(tests))==o.WORDS
    counts=Counter(abs(a) for l,j in reads for a in l)
    for l in tests:
        for a in l: counts[abs(a)]+=3
    expected=[139]+[35]*3+[48,213,278]+[39]*4+[16]*4+[15]*2+[5]*28+[19]*18
    assert len(counts)==63
    assert [counts[g] for g in range(1,64)]==expected
    assert (352,84,1516,1700,354762,10200,125856431776)==(len(reads),len(tests),sum(counts.values())+1,ch.CELLS,ch.M,ch.W,ch.L)
    return dict(colours=len(reads),fixed=len(tests),binary_steps=sum(counts.values()),tracks=ch.M)
def commands():
    count=0
    for s in range(16):
        for q in itertools.product((False,True),repeat=9):
            zero=q[:6]; t,a,b=map(int,q[6:]); u,v=t,a
            d=[1,-1,0,0,0,0]; cmd=None
            if s==0: g=1; d[2]=1; cmd=0; u,v=1,0
            if s==1:
                g=2 if zero[2] else 1
                if g==1: d[2:]=[-1,1,1,0]
            if s==2:
                g=3 if zero[4] else 2
                if g==2: d[2:]=[1,0,-1,0]
            if s==3:g=15 if zero[3] else 4
            if 4<=s<=13:
                k=s-4
                if zero[3]:
                    g=14
                    if k<7:cmd=[0,2,-2,3,-3,4,-4][k]
                    if k==7:u=t*b
                    if k==8:u=t*(1-b)
                    if k==9:u,v=1,max(a,t)
                else:
                    d[3]=-1;d[5]=int(k==9);g=4+(k+1)%10
            if s==14:
                g=3 if zero[5] else 14
                if g==14: d[3]=1; d[5]=-1
            if s==15:g=0
            assert (g,tuple(d),u,v,cmd)==o.step(s,zero,t,a,b)
            count+=1
    return count
def corruptions():
    # Hold the finite action at a short valid truncation and attack individual
    # guards. For each attack find a violated check, unless an affected label
    # was legitimately free. Require the bad mark at the precise local owner.
    G=w.truncation(2); p=G.complete(); c=G.colours
    count=0; by={}
    for i in range(len(c)): assert w.score_at(i,p,c)==(0,0)
    def flip(i,x,d,expect):
        nonlocal count
        c[x]^=1<<d
        assert w.score_at(i,p,c)[1]==expect,(i,x,d,expect)
        c[x]^=1<<d
        count+=1
    for x in G.count:
        for j in range(6):
            t=G.lists[x,j]
            # First bead invariant.
            flip(x,t[0],3,1)
            # No subsequent bead may be marked first.
            for a,b in zip(t,t[1:]): flip(a,b,3,1)
            for a in t:
                for idx,(g,jj) in enumerate(o.COMPARE):
                    if jj==j and c[a]>>(20+idx)&1:
                        # Corrupt target final flag in a required comparison.
                        z=p[46+idx][a]
                        if z!=a: flip(a,z,4,1)
        s,u=G.count[x][:2]
        if not s:
            for bit in range(5,11): flip(x,x,bit,1)
            names=range(12,16) if u else range(18,46)
            for g in names:
                y=p[g][x]
                for j in (range(12,14) if u else range(15,20)): flip(x,y,j,1)
        if u:
            for bit in range(5,11): flip(x,p[1][x],bit,1)
        else: flip(x,x,11,1)
    # Rewire a comparison on a nonterminal bead. Exact permutation swaps
    # leave the group axioms intact while disrupting the square.
    rewires=0
    for (x,j),t in G.lists.items():
        for gi,(g,jj) in enumerate(o.COMPARE):
            if jj!=j or len(t)<2:continue
            a,b=t[:2]
            if not (c[a]>>(20+gi)&1):continue
            z=46+gi; f=list(p[z]); f[a],f[b]=f[b],f[a]
            pp={**p,z:tuple(f),-z:w.inverse(f)}
            assert w.score_at(a,pp,c)[1]==1
            rewires+=1
    return dict(vertices=len(c),targeted_bit_flips=count,permutation_swaps=rewires)
def attack_recurrence():
    # Normalize one defect budget B0 in the printed error proof. Maximize
    # the leakage via every source of additive error simultaneously, allowing
    # independent saturation at all 61 levels. No dependence on a tiny tau.
    D=61
    A=np.eye(D)-np.diag(np.full(D-1,.5),1)
    t=np.arange(D)
    b=3+(t+1)*(2*t+1)
    scale=2**36
    c=np.zeros(D); c[0]=-scale
    z=linprog(c,A_ub=A,b_ub=b,bounds=[(0,None)]*D,method='highs')
    assert z.success
    coeff=(1-z.fun/scale)*32
    # Exact dual prices 2^(-t) give the matching upper bound. Saturate all constraints.
    from fractions import Fraction
    exact=32*(1+sum(Fraction(int(x),1<<i) for i,x in enumerate(b)))
    assert 0<864-exact<Fraction(1,10**10) and abs(coeff-exact)<1e-6
    assert abs(coeff-864)<1e-6 and coeff<1024
    return float(coeff)
if __name__=='__main__':
    res=inventory(); print(res)
    res['commands']=commands(); print('command rows',res['commands'])
    res.update(corruptions()); res['lp_cost_per_bad']=attack_recurrence()
    print(res)
