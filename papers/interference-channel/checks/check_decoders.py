"""Independent path and decoder tests for the symbolic channel in §§5–6 and A."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

import sys
from pathlib import Path
from random import Random
from collections import Counter
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'instance'))
import channel as ch
import observable as obs
def appendix():
    # Reconstruct all nonlocal fields and endpoint tests in their stated order.
    fields,words=set(),set()
    def query(path,bits):
        fields.update((path,i) for i in bits)
    def equal(p,q):
        reduced=[]
        for x in p+tuple(-y for y in q[::-1]):
            if reduced and reduced[-1]==-x: reduced.pop()
            else: reduced.append(x)
        if reduced: words.add(tuple(reduced))
    for f in range(6,12): query((f,),range(5))
    query((-1,),range(3))
    query((-1,7),(4,))
    query((1,),(0,1,2,5,6,7,8,9,10))
    for g in range(2,5): query((g,),range(3))
    for p in range(12,16):
        query((p,),(0,1,2,12,13))
        query((p,6),(4,))
    for p in range(18,46): query((p,),range(15,20))
    for p in (16,17): query((p,),(0,1,2,11,14))
    equal((5,),())
    equal((1,5),(1,))
    equal((1,5),(5,1))
    for g in range(2,5):
        equal((1,g),(g,1))
        for a in (-g,g): equal((1,5),(5,1,a))
    pairs=[(1,f) for f in range(6,12)]+[(g,f) for g in range(2,5) for f in (6,7)]
    pairs+=[(p,7) for p in range(12,16)]+[(16,6),(17,6)]
    for i,(p,f) in enumerate(pairs):
        z=i+46
        query((f,),(20+i,))
        query((f,f),(20+i,))
        query((p,f),(4,))
        query((z,),(0,1,2,4))
        equal((f,f,z),(p,f))
        equal((f,z),(p,f))
        equal((f,z),(p,f,f))
        equal((f,z),(z,f))
    return tuple(sorted(fields)), tuple(sorted(words))

def run(seed):
    rng=Random(seed)
    fields,words=appendix()
    assert len(fields)==352 and len(words)==84
    assert fields==obs.COLOURS and words==obs.WORDS
    tally=Counter()
    for path,i in fields:
        for a in path: tally[abs(a)]+=1
    for path in words:
        for a in path: tally[abs(a)]+=3
    assert tally==ch.STEPS and sum(tally.values())==1515
    n=7
    idx=range(n)
    perm={}
    for g in range(1,64):
        perm[g]=rng.sample(idx,n)
        if g==5: perm[g]=[1,2,0,4,3,5,6]
        perm[-g]=[perm[g].index(i) for i in idx]
    def walk(i,path):
        for a in path: i=perm[a][i]
        return i
    def colouring(word):
        answer=[None]*n
        for i in idx:
            used={answer[j] for j in idx if walk(i,word)==j or walk(j,word)==i}
            answer[i]=min({0,1,2}-used)
        return answer
    cols=[rng.getrandbits(38) for i in idx]
    # One site tests a signalled root, another is a blank vertex.
    cols[0]=1+(1<<11)
    cols[1]=0
    cols[perm[6][0]] |= (1<<4)
    trits=[colouring(path) for path in words]
    moved=[tuple(int(walk(i,w)!=i) for w in words) for i in idx]
    assert any(2 in v for v in trits)
    colourChains=[(p,[(c>>j)&1 for c in cols]) for p,j in fields]
    def make(i,path,values):
        # The ith chain's kth value uses the k-letter suffix, walked forwards.
        return tuple(values[walk(i,path[k:])] for k in range(len(path),-1,-1))
    tags=[0,1,2,3,ch.L-1,4*ch.M,rng.randrange(ch.L)]
    def reports(probetable,movement):
        all_chains=colourChains+list(zip(words,zip(*probetable)))+list(zip(words,trits))
        chains=[tuple(make(i,p,values) for p,values in all_chains) for i in idx]
        packed=[ch.cell_data(cols[i],probetable[i],movement[i],chains[i]) for i in idx]
        return chains,packed
    scores=[]
    for i in idx:
        true_read={(p,j):(cols[walk(i,p)]>>j) & 1 for p,j in fields}
        z,bad=obs.evaluate(cols[i],true_read,dict(zip(words,moved[i])))
        scores.append(z-1024*bad)
    # Keep all probes perfectly correlated for one pass.
    constant=[(0,)*84 for _ in idx]
    _,data=reports(constant,moved)
    assert [row[2] for row in data]==scores
    probes=[tuple(rng.getrandbits(1) for _ in words) for i in idx]
    chains,data=reports(probes,moved)
    assert [row[2] for row in data]==scores
    # Inject an incorrect declaration for W at i=0. On independent fair bits,
    # the probe predicate fails on exactly 2 of the 4 endpoint assignments.
    wi=words.index((5,))
    false=[list(row) for row in moved]
    false[0][wi]=0
    values=[]
    for a,b in ((0,0),(0,1),(1,0),(1,1)):
        fake=[list(s) for s in constant]
        fake[0][wi],fake[1][wi]=a,b
        values.append(reports(fake,false)[1][0][2])
    assert values[0]==values[3]==values[1]+8192==values[2]+8192
    false=[list(row) for row in moved]
    false[5][wi]=1
    assert reports(probes,false)[1][5][2]<=1-8192
    # Source and target mask generation uses only the tags, probes and code.
    cmasks=[ch.input_mask(tags[i],data[i][0]) for i in idx]
    decl=[tuple((cols[i]>>j)&1 for j in range(38))+moved[i] for i in idx]
    starts=[0]
    for length in ch.LENGTHS: starts.append(starts[-1]+length)
    def chunks(i):
        for g in range(1,186):
            a,b=starts[g-1:g+1]
            if g<=63: yield perm[g][i],a,b,False
            else: yield i,a,b,decl[i][g-64]
    def mapped(i,vs):
        res=bytearray()
        for s,a,b,rev in chunks(i):
            part=vs[s][a:b]
            res.extend(part[::-1] if rev else part)
        return bytes(res)
    binary=[bytearray(ch.M) for _ in idx]
    for i in idx:
        for j in cmasks[i]: binary[i][j]=1
    zmasks=[tuple(j for j,x in enumerate(mapped(i,binary)) if x) for i in idx]
    for i in idx: assert ch.decode_mask(zmasks[i])==data[i][1]
    def bitstring(n): return rng.randbytes(n).translate(bytes(j&1 for j in range(256)))
    vs=[bitstring(ch.M) for _ in idx]
    payload=[bitstring(ch.W) for _ in idx]
    kept=[None]*n
    keyports=[None]*n
    masks2=[None]*n
    selected_bytes=[None]*n
    for i in idx:
        s=ch.Q+scores[i]
        bonus=s-1 if i%2 else min(s,ch.Q)
        x=ch.User1(vs[i],mapped(i,vs),ch.M1-1,bonus,1)
        y=ch.User2(tags[i],probes[i],cols[i],moved[i],chains[i],zmasks[i],payload[i],ch.M2-1,i%2)
        y1,y2=ch.transmit(x,y)
        assert y1[:4]==(cmasks[i],zmasks[i],i%2,s)
        assert y1[6:]==(ch.M1-1,bonus if bonus<s else 0,1 if i%2 else None)
        assert y2[:4]==(tags[i],probes[i],i%2,ch.M2-1)
        assert y1[5]==y2[4]
        kept[i],keyports[i]=y1[4:6]
        masks2[i],selected_bytes[i]=y2[4:]
    # Decoder 2 recomputes from its own tag and probe words. Decoder 1 has
    # the two masks. Recover the sender 1 omissions in source order.
    recovered=[{} for _ in idx]
    for i in idx:
        for s,a,b,rev in chunks(i):
            for j,v in zip(zmasks[i],keyports[i]):
                if a<=j<b: recovered[s][a+b-1-j if rev else j]=v
    for i in idx:
        assert sorted(recovered[i])==list(cmasks[i])
        rest=iter(kept[i])
        assert bytes(recovered[i][j] if j in recovered[i] else next(rest) for j in range(ch.M))==vs[i]
        assert bytes(v^recovered[i][j] for v,j in zip(selected_bytes[i],cmasks[i]))==payload[i]
    print(f'Trial {seed} verified 352 colour and 84 fixed-point paths, all 1515 steps, {n} full decodes, odd cycles, constant probes, injected movement and fixed-point declarations.')
if __name__=='__main__':
    for seed in [72,149]: run(seed)
