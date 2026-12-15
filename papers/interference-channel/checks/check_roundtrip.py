"""Exercise the symbolic channel on boundary tags and overlapping walks.
The two encoders and the decoder calculations are built here.
"""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

from pathlib import Path
import sys, random
import bisect
path=Path(__file__).resolve().parents[1]/'instance'
sys.path.insert(0,str(path.resolve()))
import channel as c, observable as o
rng=random.Random(771905)
def word(x,w,p):
    for a in w: x=p[a][x]
    return x
def cycles(v):
    a=[None]*len(v)
    for x in range(len(v)):
        if a[x]!=None: continue
        seq=[]; t=x
        while t not in seq: seq.append(t); t=v[t]
        for j,z in enumerate(seq): a[z]=j%2
        if len(seq)>1 and len(seq)%2: a[seq[-1]]=2
    assert all(x==v[x] or a[x]!=a[v[x]] for x in range(len(v)))
    return a
def permute(n,p,dec,X):
    # P takes each tree from g(i) to i, reverses exactly the declared paths.
    Y=[bytearray(c.M) for j in range(n)]
    for h,(lo,hi) in enumerate(zip(c.OFFSETS,c.OFFSETS[1:])):
        for i in range(n):
            if h<o.G: y=X[p[h+1][i]][lo:hi]
            else: y=X[i][lo:hi][::(-1 if dec[i][h-o.G] else 1)]
            Y[i][lo:hi]=y
    return [bytes(y) for y in Y]
def unpack(n,p,dec,X):
    # Preimage of transmitted selected word. Use independently reconstructed lookup.
    outs=[{} for _ in range(n)]
    for i in range(n):
        for dest,v in X[i].items():
            h=bisect.bisect_right(c.OFFSETS,dest)-1
            row,src=i,dest
            if h<o.G: row=p[h+1][i]
            elif dec[i][h-o.G]: src=c.OFFSETS[h]+c.OFFSETS[h+1]-1-dest
            assert src not in outs[row]
            outs[row][src]=v
    return outs
def raw(n):
    return rng.randbytes(n).translate(bytes(i&1 for i in range(256)))
def one(n,case):
    p={}
    for g in range(1,64):
        if case==1: s=tuple((t+g)%n for t in range(n))
        elif case==2 and g%3: s=tuple(range(n))
        else: s=tuple(rng.sample(range(n),n))
        p[g]=s; p[-g]=tuple(s.index(t) for t in range(n))
    colours=[(rng.getrandbits(o.R) if case%2 else rng.getrandbits(o.R)&~7) for i in range(n)]
    probes=[tuple(raw(c.K)) for i in range(n)]
    moved=[tuple(int(word(i,w,p)!=i) for w in o.WORDS) for i in range(n)]
    dec=[tuple(colours[i]>>j&1 for j in range(o.R))+moved[i] for i in range(n)]
    data=[[] for i in range(n)]
    allw=o.COLOURS+tuple((w,None) for w in o.WORDS)*2
    for j,(w,r) in enumerate(allw):
        if j<c.READS: a=[x>>r&1 for x in colours]
        elif j<c.READS+c.K: a=[x[j-c.READS] for x in probes]
        else: a=cycles([word(i,w,p) for i in range(n)])
        rows=[[x] for x in a]
        for g in w[::-1]:
            for i,x in enumerate(a): rows[i].append(x)
            a=[a[t] for t in p[g]]
        for i in range(n):
            data[i].append(tuple(rows[i][1:]+[a[i]]))
    tests=[0,1,4*c.M-1,4*c.M,4*c.M+1,c.L-2,c.L-1,3,4*c.OFFSETS[1]+2,4*(c.M//2)]
    masks=[]; tags=[]; rewards=[]
    for i in range(n):
        tag=tests.pop(case%len(tests)) if tests and case<6 else rng.randrange(c.L)
        tags.append(tag)
        src,tgt,reward=c.cell_data(colours[i],probes[i],moved[i],data[i])
        a,b=o.local(lambda w,j:(colours[word(i,w,p)]>>j)&1,lambda w:word(i,w,p)==i)
        assert reward==a-o.PENALTY*b
        rewards.append(reward)
        mask=c.input_mask(tag,src)
        assert c.decode_mask(mask)==src
        m=bytearray(c.M)
        for j in mask: m[j]=1
        masks.append(m)
    Z=permute(n,p,dec,masks)
    V=[raw(c.M) for _ in range(n)]; U=permute(n,p,dec,V)
    read=[]; complement=[]; payload=[]; masked=[]
    for i in range(n):
        z=tuple(t for t,w in enumerate(Z[i]) if w)
        pay=raw(c.W)
        a=c.User1(V[i],U[i],c.M1-1,c.Q+rewards[i]-1,i%2)
        b=c.User2(tags[i],probes[i],colours[i],moved[i],data[i],z,pay,c.M2-1,i%2)
        x,y=c.transmit(a,b)
        assert x[1]==z and x[7]==c.Q+rewards[i]-1 and x[-1]==(1 if i%2 else None)
        assert y[:4]==(tags[i],probes[i],i%2,c.M2-1) and x[5]==y[4]
        read.append(dict(zip(z,y[4]))); complement.append(x[4])
        payload.append(pay); masked.append(y[-1])
    received=unpack(n,p,dec,read)
    for i,r in enumerate(received):
        assert bytes(r[t]^b for t,b in zip(sorted(r),masked[i]))==payload[i]
        it=iter(complement[i])
        recovered=bytes(r[t] if t in r else next(it) for t in range(c.M))
        assert recovered==V[i]
    return n
if __name__=='__main__':
    sizes=[1,7,2,3,5,11,4,8,5,13,3,6,7,5,7,8]
    total=0
    for case,n in enumerate(sizes):
        total+=one(n,case)
        print('blocks',case+1,'letters',total)
    res=dict(blocks=len(sizes),letters=total,bits_of_V=total*c.M,payload_bits=total*c.W)
    print(res)
