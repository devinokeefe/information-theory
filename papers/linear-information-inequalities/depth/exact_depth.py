"""Exact two-counter, two-depth tests of the observation claims in Lemma 2.2.

This file uses no external libraries. Every bit is a row of a linear map from
independent uniform bits. The fresh extensions are constructed in depth order.
"""
if not __debug__:
    raise RuntimeError("Run without -O or -OO to enable every check.")

from itertools import product

def rank(*groups):
    basis={}
    for rows in groups:
        for u in rows:
            while u:
                k=u.bit_length()-1
                if k not in basis:
                    basis[k]=u
                    break
                u ^= basis[k]
    return len(basis)

def H(obs,*given):
    return rank(obs,*given)-rank(*given)
def MI(x,y):
    return rank(x)+rank(y)-rank(x,y)
def join(*tuples):
    return [x for t in tuples for x in t]

class TwoDepth:
    def __init__(self,step=1,axis=1,flaw='none',deep=False):
        assert step in (-1,1) and axis in (0,1)
        self.step,self.axis,self.flaw=step,axis,flaw
        self.deep=deep
        self.N=[3,3]
        if flaw=='increment_W0':
            assert step==1
            self.N[axis]=2
        self.tags=list(product(range(self.N[0]),range(self.N[1]),range(2)))
        self.pos={t:k for k,t in enumerate(self.tags)}
        self.dim=len(self.tags)
        # The requested grades lie in N^2, not on a torus. Only the linear
        # laws use cyclic indexing so every shift is a permutation.
        f=[2,2] if deep else [1,1]
        if step==1:f[axis]=1
        self.f=tuple(f)
        f[axis]+=step
        self.t=tuple(f)
        self.r=1+max(self.f)
        self.src_hole=self.f+(0,)
        self.q_holes=[self.image(self.src_hole,slot) for slot in (0,1)]
        # Original two independent layers. Fresh independent pairs are
        # exactly the extension rule here, since each old bundle contains
        # its two carriers and deterministic functions of them only.
        self.arr={}
        self.xcount=0
        for chain,k in [(-1,0),(-2,0),(0,1),(1,1),(0,2),(1,2),(0,3),(1,3)]:
            self.arr[chain,k]=[self.new(),self.new()]
        self.orig=self.arr[-1,0]+self.arr[-2,0]
        self.shifts={}
        for k,c,i in product([1,2,3],range(2),range(2)):
            self.shifts[c,k,i]=self.shift(self.X(c,k,i),self.X(c,k-1,i),c)

    def X(self,c,k,i):
        return self.arr[(c,k) if k else (-1,0)][i]
    def new(self):
        v=[1<<(self.xcount+i) for i in range(self.dim)]
        self.xcount+=self.dim
        return v
    def image(self,loc,slot):
        r=list(loc)
        step=0 if self.flaw=='horizontal_tests' else self.step
        r[self.axis]=(r[self.axis]+step)%self.N[self.axis]
        if self.flaw=='square' and r[1-self.axis]:
            r[1-self.axis]=3-r[1-self.axis]
        r[2]=slot
        return tuple(r)
    def G(self,x,y,slot):
        z=y.copy()
        for m in self.tags:
            if m[2]==0:z[self.pos[self.image(m,slot)]] ^= x[self.pos[m]]
        return z
    def shift(self,new,old,c):
        z=new.copy()
        for i,t in enumerate(self.tags):
            u=list(t)
            u[c]=(u[c]+1)%self.N[c]
            z[i]^=old[self.pos[tuple(u)]]
        return z
    def test(self,x,B,c,u=0):
        return [x[i] for i,r in enumerate(self.tags) if (r[c]==u)==(B=='W')]
    def mask(self,x,is_src):
        return [x[i] for i,r in enumerate(self.tags) if r not in ([self.src_hole] if is_src else self.q_holes)]
    def V(self,x):return [x[self.pos[self.src_hole]]]
    def J(self,y,slot):return [y[self.pos[self.q_holes[slot]]]]
    def F(self,x):
        return self.mask(x,True)+(self.test(x,'W',self.axis) if self.step<0 else [])
    def K(self,i,is_src,grade):
        v=self.mask(self.orig[i],is_src)
        for c,k in enumerate(grade):
            v+=self.test(self.X(c,k,i),'U',c)
            for m in range(k):v+=self.test(self.X(c,m,i),'W',c)
        return v
    def L(self,depth):
        return [u for (_,k,_),z in self.shifts.items() if k<=depth for u in z]
    def bottom(self):
        # All local terms for a row 2P(f)<=Q(f+d).
        # No other machine rows are used in this diagnostic.
        ct={}
        def add(key,t):
            assert t>=0
            ct[key]=ct.get(key,0)+t
        add('carrier_tc',sum(rank(x) for x in self.orig)-rank(*self.orig))
        for i,x in enumerate(self.orig):
            for src in (False,True):add('mask',H(self.mask(x,src),x))
            for c in (0,1):
                for B,u in product('UW',(0,1)):add('test',H(self.test(x,B,c,u),x))
                m=self.orig[i^2]
                l=self.shift(m,x,c)
                add('vertical',H(l,m,x)+MI(l,x)+H(m,x,l))
                for B in 'UW':
                    t0,t1=self.test(m,B,c),self.test(x,B,c,1)
                    add('vertical_tests',H(t0,t1,l)+H(t1,t0,l))
            y=self.orig[i^1]
            add('target',H(y,self.mask(y,False),self.J(y,0),self.J(y,1)))
            for slot in (0,1):
                g=self.G(x,y,slot)
                add('horizontal',H(g,x,y)+MI(g,x)+H(self.V(x),y,g))
                add('horizontal',H(self.V(x),x)+H(self.J(y,slot),y))
                add('source',H(x,self.F(x),self.V(x)))
                for c in (0,1):
                    d=self.step if c==self.axis else 0
                    u=max(0,-d)
                    for B in 'UW':
                        add('horizontal_tests',H(self.test(y,B,c,u+d),self.test(x,B,c,u),g))
                    m,n=self.orig[i^2],self.orig[i^3]
                    add('square',H(self.G(m,n,slot),g,self.shift(m,x,c),self.shift(n,y,c)))
                v=self.mask(y,False)+self.J(y,1-slot)
                base=H(v,self.F(x),g)
                add('target_tuple',base)
                if self.step>0:
                    add('increment_W0',H(v+self.test(y,'W',self.axis),self.F(x),g)-base)
        return ct

    def observations(self):
        l=self.L(self.r)
        calls=[]
        for i,slot in product((0,1),repeat=2):
            x=self.orig[i]
            y=self.orig[i^1]
            K=self.K(i,True,self.f)
            T=self.K(i^1,False,self.t)
            g=self.G(x,y,slot)
            j_other=self.J(y,1-slot)
            check=lambda z:(H(K,x,z),H(T+j_other,K,g,z),H(x,K,z),H(y,T,z))
            assert check(l)==check(self.L(2))
            calls.append(check(l))
        return calls

    def read(self,i,is_src,j):
        x=self.orig[i]
        return self.mask(x,is_src)+self.test(x,'U',j,1)+self.test(x,'W',j)+self.test(x,'U',1-j)

    def verify_extensions(self):
        prefixes=[join(*self.orig)]
        for h in (1,2,3):
            old=prefixes[-1]
            now=[u for c in (0,1) for x in self.arr[c,h] for u in x]
            assert MI(old,now)==0
            assert MI(old,self.L(h)[len(self.L(h-1)):])==0
            prefixes.append(old+now)
        for i,j,src in product([0,1],[0,1],[False,True]):
            read=self.read(i,src,j)
            grade=(1,0) if j==0 else (0,1)
            assert H(self.orig[i],read)==H(self.orig[i],self.K(i,src,grade),self.L(1))
        # Distinct depth-one and local index-one tests. They agree as
        # observations modulo the shift, not as bare random variables.
        uhat=self.test(self.X(0,1,0),'U',0)
        ulocal=self.test(self.X(0,0,0),'U',0,1)
        assert H(uhat,ulocal)>0 and H(uhat,ulocal,self.L(1))==0
        # Check a direct consequence of conditioning on the whole history.
        assert H(self.K(0,True,(2,2)),self.orig[0],self.L(1))>0

def run():
    total=0
    for step,axis,deep in product((1,-1),range(2),(False,True)):
        for flaw in ['none','square','horizontal_tests']+(['increment_W0'] if step>0 else []):
            law=TwoDepth(step,axis,flaw,deep)
            law.verify_extensions()
            costs={k:v for k,v in law.bottom().items() if v}
            rows=law.observations()
            assert len(set(rows))==1
            obs=rows[0]
            total+=len(rows)
            if flaw=='none':
                assert not costs and obs==(0,0,1,2)
            else:
                assert set(costs)=={flaw} and obs==(0,1,1,0)
            print('increment' if step>0 else 'decrement','axis',axis+1,'r=',law.r,flaw,'nonzero charges',costs,
                  '(obs1,obs2,source,target)',obs)
    print('PASS',total,'edge checks, each by exact GF(2) elimination')
if __name__=='__main__':run()
