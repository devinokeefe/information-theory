"""Optimize small instances of the uniform mask inequality in Lemma 3.1."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

from itertools import product, permutations, islice
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
import scipy.optimize

rng=np.random.default_rng(65387289)

def dist(n):
    t=np.arange(1<<n)
    pc=np.array([i.bit_count() for i in range(1<<n)])
    per=np.array([[sum((1<<p[i]) for i in range(n) if x>>i&1) for x in t] for p in permutations(range(n))])
    return pc[per[:,:,None]^t[None,None,:]]

def rates(d,n,dm):
    # Optimize over all couplings of uniform X with an unconstrained Y,
    # then minimize over ALL single P and maximize over ALL (C,Z).
    k=2*n-d[:,-1,0]-d[:,0,-1]+d.min(2).mean(1)
    gap=np.max(dm[None,:,:,:]-d[:,None,:,:],axis=(2,3)).min(1)
    ratio=gap/np.where(k>1e-17,k,1)
    return k,gap,ratio

def all_uniform(n, iterator):
    m=2**n
    dm=dist(n)
    masks=np.arange(m)
    vx=(masks[None,:]&masks[:,None])
    same=(vx[:,:,None]==vx[:,None,:]).astype(np.uint8)
    logcount=np.log2(np.arange(1,m+1))
    result={'n':n,'count':0,'exact_zero_count':0,'worst_ratio':0,'smallest_positive_K':2*n,'min_margin_positive_K':float('inf')}
    while batch:=list(islice(iterator,750)):
        b=np.asarray(batch)
        # Given C,Z and sampled word x, count y such that y_C=x_C and f(y)_Z=f(x)_Z.
        uy=b[:,None,:]&masks[None,:,None]
        same2=(uy[:,:,:,None]==uy[:,:,None,:]).astype(np.uint8)
        mult=np.einsum('cxy,bzxy->bczx',same,same2)
        h=n-logcount[mult-1].mean(3)
        d=2*h-h[:,:,:1]-h[:,:1,:]
        k,gap,ratio=rates(d,n,dm)
        result['count']+=len(batch)
        assert np.min(k)>=-2e-15
        zero=k<1e-14
        assert np.max(gap[zero],initial=0)<1e-13
        assert np.all(gap[~zero]<=1353*k[~zero]+1e-12)
        result['exact_zero_count']+=int(np.count_nonzero(zero))
        ix=int(np.argmax(ratio))
        if ratio[ix]>result['worst_ratio']:
            result.update(worst_ratio=float(ratio[ix]),witness=list(batch[ix]),witness_k=float(k[ix]),witness_gap=float(gap[ix]))
        if np.any(~zero):
            result['smallest_positive_K']=min(result['smallest_positive_K'],float(k[~zero].min()))
            result['min_margin_positive_K']=min(result['min_margin_positive_K'],float(np.min(1353*k[~zero]-gap[~zero])))
    return result

def arbitrary(n,near=False):
    # This cost table works on an arbitrary law of the two bit strings.
    m=1<<n; size=m*m
    dm=dist(n)
    masks=np.arange(size)
    proj=(masks[None,:]&masks[:,None]).astype(int)
    typ=np.longdouble if near else float
    def table(P):
        p=np.asarray(P,dtype=typ).ravel()
        p=p/p.sum()
        mass=np.zeros((size,size),dtype=typ)
        np.add.at(mass,(np.arange(size)[:,None],proj),p[None,:])
        h=-(mass*np.log2(np.maximum(mass,typ(1.e-300)))).sum(1).reshape(m,m)
        d=2*h-h[:,:1]-h[:1,:]
        return rates(d[None,:,:],n,dm)
    if near:
        data={'count':0,'k_under_nontrivial_threshold':0,'worst_ratio':-1,'max_violation':-1e20}
        for j in range(1800):
            perm=rng.permutation(n)
            t=rng.integers(m)
            p=np.zeros((m,m),dtype=typ)
            # Mix a perfect permutation coupling with a biased sparse coupling.
            for x in range(m):
                y=t^sum(1<<perm[i] for i in range(n) if x>>i&1)
                p[x,y]=typ(1)/m
            q=np.zeros_like(p)
            for i in range(int(rng.integers(1,2*m))):
                q[rng.integers(m),rng.integers(m)]+=rng.random()
            q/=q.sum()
            weight=typ(10)**(-rng.uniform(5,12))
            p=(1-weight)*p+weight*q
            k,gap,r=map(lambda l:float(l[0]),table(p))
            if k<1e-14: continue
            data['count']+=1
            data['k_under_nontrivial_threshold']+=int(2**26*k<n)
            if r>data['worst_ratio']:
                data.update(worst_ratio=r,K=k,gap=gap,witness=p.astype(float).tolist())
            data['max_violation']=max(data['max_violation'],gap-1353*k)
            assert gap<=1353*k+1e-13
        data['precision_bits']=int(np.finfo(typ).nmant+1)
        return data
    def loss(y):
        return -float(table(np.exp(y))[2][0])
    sol=scipy.optimize.differential_evolution(loss,[(-19,4)]*size,rng=rng,popsize=6,maxiter=140,tol=1e-6,polish=True)
    p=np.exp(sol.x)
    k,gap,r=map(lambda l:float(l[0]), table(p))
    assert gap<=1353*k
    return dict(worst_ratio=r,K=k,gap=gap,witness=(p/p.sum()).tolist(),evaluations=int(sol.nfev))

if __name__=='__main__':
    res={}
    for label,fn in [('all_maps_N2',lambda:all_uniform(2,product(range(4),repeat=4))),
        ('all_bijections_N3',lambda:all_uniform(3,permutations(range(8)))),
        ('arbitrary_joint_N2',lambda:arbitrary(2)),
        ('near_permutations_N3',lambda:arbitrary(3,True)),
        ('near_permutations_N4',lambda:arbitrary(4,True))]:
        a=res[label]=fn()
        print(label,{k:v for k,v in a.items() if k!='witness'})
