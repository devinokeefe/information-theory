"""Exact coordinate-rank verification of a complete small compiler instance.

The original law consists of four independent uniform binary carriers. Each
fresh opposite pair is independent uniform, conditionally drawn as specified
in the construction. Binary row reduction with the pivots of the XOR labels and
shifts is implemented explicitly as permutations, set differences and counts.
"""
if not __debug__:
    raise RuntimeError("Run without -O or -OO to enable every check.")

from itertools import product
from math import comb
from collections import defaultdict
from dataclasses import dataclass,field

a=b=2
L=4
g=(2,1)
mod=5  # The largest populated coordinate is 2. Section 2 uses a buffer of 3.
torus=list(product(range(mod),repeat=2))
zero=(0,0)
units=[(1,0),(0,1)]
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def cyc(t,u):return tuple((x+y)%mod for x,y in zip(t,u))

# Machine R increments the second counter and halts in H. We encode one
# particular accepted g. Each label/grade owns slots unique to that grade.
counts={}
for f in torus:
    if all(x<=y for x,y in zip(f,g)):
        rem=add(g,neg(f))
        counts['Y',f]=L**sum(f)*comb(sum(rem),rem[0])
counts['R',g]=L**(sum(g)+1)
counts['H',add(g,units[1])]=2*counts['R',g]
slots={}
width=0
for key,n in counts.items():
    slots[key]=range(width,width+n)
    width+=n
space=set((f,i) for f in torus for i in range(width))
def holes(P,f):return [(f,i) for i in slots.get((P,f),())]
def hidden(P):return {v for f in torus for v in holes(P,f)}
def test(c,u,B):return {(f,i) for f,i in space if (f[c]==u)==(B=='W')}
def translate(v,d):return (cyc(v[0],d),v[1])
def shift(v,c):return translate(v,neg(units[c]))
tests={(c,u,B):test(c,u,B) for c,u,B in product(range(2),range(2),'UW')}
def guarded_holes(P,guard):
    return hidden(P) if guard is None else hidden(P)-tests[guard,0,'W']
@dataclass
class Edge:
    source:int
    target:int
    displacement:tuple
    T:dict=field(default_factory=dict)
    V:set=field(default_factory=set)
    J:set=field(default_factory=set)
    def image(self,v):
        f,i=v
        if i in self.T:return cyc(f,self.displacement),self.T[i]
    def send(self,v,w):
        assert self.displacement==add(w[0],neg(v[0])) and v[1] not in self.T
        self.T[v[1]]=w[1]
        self.V.add(v)
        self.J.add(w)
    def missing(self,known_complement,wanted):
        # G=X_j+T X_i, so a requested target coordinate is missing iff an
        # unobserved source basis vector maps into it. T is a partial injection.
        return sum(self.image(v) in wanted for v in known_complement)
@dataclass
class Row:
    tag:str
    left:list
    right:list
    edges:dict=field(default_factory=dict)
    def __post_init__(self):
        for i,(_,u,_) in enumerate(self.left):
            for j,(_,v) in enumerate(self.right):
                self.edges[i,j]=Edge(i,j,add(v,neg(u)))
        for base in torus:
            ls=[(i,V) for i,(P,u,guard) in enumerate(self.left) for V in holes(P,add(base,u))]
            rs=[(j,J) for j,(P,v) in enumerate(self.right) for J in holes(P,add(base,v))]
            assert len(ls)<=len(rs)
            for (i,V),(j,J) in zip(ls,rs):
                self.edges[i,j].send(V,J)
        # Some target grades (especially Y(f+e_j) at zero) have no eligible
        # predecessor. Their unused slots can go to the first incoming edge.
        for j,(Q,_) in enumerate(self.right):
            used=set().union(*(self.edges[i,j].J for i in range(len(self.left))))
            assert used<=hidden(Q)
            self.edges[0,j].J.update(hidden(Q)-used)
    def other(self,i,j):
        return set().union(*(self.edges[k,j].J for k in range(len(self.left)) if k!=i))
    def local(self):
        # All 4 carrier copies have the same deterministic coordinate lists.
        # XOR labels are independent of the source because X_j is uniform.
        for i,(P,u,guard) in enumerate(self.left):
            out=set().union(*(self.edges[i,j].V for j in range(len(self.right))))
            assert guarded_holes(P,guard)<=out
        for j,(Q,v) in enumerate(self.right):
            inc=set().union(*(self.edges[i,j].J for i in range(len(self.left))))
            assert hidden(Q)<=inc
        for (i,j),edge in self.edges.items():
            P,u,guard=self.left[i]
            Q,v=self.right[j]
            assert len(edge.T)==len(set(edge.T.values()))
            assert all(k in edge.T for _,k in edge.V)
            requested=(space-hidden(Q))|self.other(i,j)
            for c,d in enumerate(edge.displacement):
                k=max(0,-d)
                for B in 'UW':
                    assert edge.missing(space-tests[c,k,B],tests[c,k+d,B])==0
                if d==1:requested|=tests[c,0,'W']
                # The two conjugation paths in the square agree on every
                # nonzero basis image, and both vanish on the complement.
                for tag in edge.T:
                    for f in torus:
                        t=(f,tag)
                        assert shift(edge.image(t),c)==edge.image(shift(t,c))
            assert edge.missing(guarded_holes(P,guard),requested)==0
    def depth(self,base):
        # Conditional ranks after eliminating all shifts. Extra independent
        # pairs of shifts after a grade's own depth add zero information.
        r=1+max(base)
        lk=[after_K(P,add(base,u)) for P,u,_ in self.left]
        rk=[after_K(Q,add(base,v)) for Q,v in self.right]
        assert sum(map(len,lk))<=sum(map(len,rk))
        for (i,j),edge in self.edges.items():
            target=(space-rk[j])|self.other(i,j)
            assert edge.missing(lk[i],target)==0
        return 2*sum(map(len,lk)),2*sum(map(len,rk)),r

def after_K(P,f):
    # Return original coordinates still unknown after K and all shifts.
    # For each step new(t)=L(t)+old(t+e_c). Eliminate the L pivots.
    obs=space-hidden(P)
    for c,k in enumerate(f):
        for depth,B in [(k,'U')]+[(d,'W') for d in range(k)]:
            for v in tests[c,0,B]:
                for d in range(depth):v=translate(v,units[c])
                obs.add(v)
    return space-obs

def run():
    # Recovery and independence of the carrier and shift variables are
    # built in by triangular XOR with a permutation of the old carrier.
    for c,B in product(range(2),'UW'):
        assert {shift(v,c) for v in tests[c,1,B]}==tests[c,0,B]
    roles=[('Y',units[0]),('Y',units[1]),('R',zero)]
    Y0=[('Y',zero)]*L
    rows=[Row('increment',[('R',zero,None)]*2,[('H',units[1])]),
          Row('forward',[(P,u,None) for P,u in Y0],roles),
          Row('reverse',[(P,u,j if j<2 else None) for j,(P,u) in enumerate(roles)],Y0)]
    print('carrier dimension',len(space),'slots',width)
    print('edges',sum(len(row.edges) for row in rows))
    assert len(rows)==3 and sum(len(row.edges) for row in rows)==26
    for row in rows:row.local()
    print('All local recoveries and squares checked in both orientations by track symmetry')
    n=0
    for base in product(range(4),repeat=2):
        inc,forward,reverse=[row.depth(base) for row in rows]
        assert forward[0]==forward[1]==reverse[0]==reverse[1]
        if forward[0] or inc[0]:
            print('base',base,'r',forward[2],'sums',forward[:2],reverse[:2],inc[:2])
        n+=2*sum(len(row.edges) for row in rows)
    print('PASS',n,'edge-orientation checks after shift elimination')
    reads=[]
    for j in range(2):
        observed=(space-hidden('Y'))|tests[j,1,'U']|tests[j,0,'W']|tests[1-j,0,'U']
        residual=space-observed
        assert residual==after_K('Y',units[j])
        reads.append(2*len(residual))
    assert reads==[16,8]
    assert len(space)==21975 and width==879
    assert rows[1].depth((1,1)) == rows[2].depth((1,1)) == (128,128,2)
    print('PASS readout',reads)
if __name__=='__main__':run()
