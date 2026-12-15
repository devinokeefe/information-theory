"""Independent graph, tag and indexing checks against the symbolic channel."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

import sys
from pathlib import Path
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'instance'))
import channel as ch
from math import comb
from random import Random

def main():
    tree_lengths=[139,35,35,35,48,213,278]+[39]*4+[16]*4+[15]*2+[5]*28+[19]*18
    sizes=[200*(d+1) for d in tree_lengths]+[200+2*j for j in range(122)]
    assert len(tree_lengths)==63 and sum(tree_lengths)==1515
    m=sum(sizes)
    assert m==354762==ch.M
    left=0
    # Independently construct adjacency from arm lengths.
    edges=[[] for _ in range(m)]
    boundaries=[]
    for g,size in enumerate(sizes,1):
        arms=[1,g+1,size-g-3] if g<=63 else [size-1]
        dest=left+1
        for length in arms:
            cur=left
            for _ in range(length):
                edges[cur].append(dest)
                edges[dest].append(cur)
                cur=dest
                dest+=1
        assert dest==left+size
        boundaries.append(left)
        left+=size
    edge_count=0
    rank=0
    intervals=0
    for i,adj in enumerate(edges):
        assert tuple(sorted(adj))==tuple(sorted(ch.neighbours(i)))
        assert ch.edges_before(i)==edge_count
        assert ch.nonedges_before(i)==rank
        right=[j for j in adj if i<j]
        edge_count+=len(right)
        a=i+1
        for j in right+[m]:
            if a<j:
                assert ch.nonedge(rank)==(i,a)
                rank+=j-a
                assert ch.nonedge(rank-1)==(i,j-1)
                intervals+=1
            a=j+1
    assert ch.edges_before(m)==edge_count==m-185
    assert ch.nonedges_before(m)==rank==comb(m,2)-edge_count
    assert ch.L==4*m+2*rank==125856431776
    print(f'{m} adjacency lists, {intervals} nonadjacent intervals, {rank} ranked nonedges accounted for',flush=True)
    rand=Random(941)
    # Data assignment all 0 or all 1 covers the local possibilities in every cell.
    # Also try nonconstant data, crossing all boundaries.
    data=[(0,)*ch.CELLS,(1,)*ch.CELLS,tuple(rand.randrange(2) for _ in range(ch.CELLS))]
    def check(tag):
        ret=set()
        for row in data:
            mask=ch.input_mask(tag,row)
            assert ch.decode_mask(mask)==row
            current=set(mask)
            assert all(current.isdisjoint(edges[x]) for x in current)
            ret.update(current)
        return ret
    forced=[0,1,2,4,99,100,199,200,boundaries[62]+66,boundaries[63],m-222,m-221,m-1]
    for x in forced:
        seen=[]
        for j in range(4):
            present=check(x*4+j)
            assert (x in present)==(j<2)
            for i,A in enumerate(seen):
                assert A&present==({x} if (i,j)==(0,1) else set())
            seen.append(present)
    double=[(0,99),(0,100),(1,2),(2,4),(99,101),(100,199),(199,201),(198,200),(m-222,m-220),(m-221,m-1),(m-3,m-1)]
    for x,y in double:
        r=ch.nonedges_before(x)+y-x-1-sum(x<z<y for z in edges[x])
        assert ch.nonedge(r)==(x,y)
        A=check(4*m+2*r)
        B=check(4*m+2*r+1)
        assert {x,y}<=A and not A&B
    print(f'{len(forced)} singleton and {len(double)} paired tag groups passed with three assignments each', flush=True)
if __name__=='__main__': main()
