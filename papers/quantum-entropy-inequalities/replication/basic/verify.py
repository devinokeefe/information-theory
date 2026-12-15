"""Check the grouped and elementary certificates using only the standard library.

The input tables list the two symmetry sums and a certificate for Lambda >= 7 epsilon.
Lower case is system 1 and upper case is system 2. Empty slots are written '-'.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

base=Path(__file__).resolve().parent
letters='abcdABCD'
all_sites=frozenset(letters)
subsets=[frozenset(a) for n in range(9) for a in combinations(letters,n)]

def seven(h):
    # Case-sensitive labels in strings. Computation entirely from section 7.
    def S(x): return h(frozenset(x))
    def MI(y,z): return S(y)+S(z)-S(y+z)
    def CMI(y,z,c): return S(y+c)+S(z+c)-S(c)-S(y+z+c)
    def gm(y,z,c,d): return MI(y+c,z+d)-MI(c,d)
    XX,PP,QQ='abAB','cd','CD'
    e=gm('c','C','abd','ABD')+gm('d','D','abc','ABC')
    e+=MI('cC','dD')+gm('ab','AB',PP,QQ)
    e+=CMI('C','ABD','abc')+CMI('d','abcC','ABD')
    pairs=['aA','bB','cC','dD']
    w=[S(j)+e for j in pairs]
    L=sum(x-S(site) for j,x in zip(pairs,w) for site in j)
    a,b=S('aA'),S('bB')
    u,v=S('abcC')-e,S('ABdD')-e
    g=S(XX)+sum(S(z) for z in ('ac','bC','Ad','BD'))-a-b-S('cCdD')-u-v+13*L
    z=2*g+2*S(XX)-a-b+2*L
    return e,L,g,z,w[0]

def read(name):
    proof=[]
    for row in (base/name).read_text(encoding='ascii').splitlines():
        coef,op,*items=row.split()
        assert op in ('W','I') and F(coef)>0 and len(items)==3
        a,b,c=(frozenset(t if t!='-' else '') for t in items)
        assert a and (b or op=='W') and a|b|c<=all_sites
        assert not (a&b or a&c or b&c)
        proof.append((F(coef),op,a,b,c))
    return proof

def grouped(op,a,b,c):
    # Tuple of the two positive and two negative entropy coordinates.
    if op=='W': return (a|b,a|c,b,c)
    return (a|c,b|c,c,a|b|c)

def decompose(op,a,b,c):
    if op=='I':
        seen_i=set()
        for i in sorted(a):
            seen_j=set()
            for j in sorted(b):
                yield 'I',frozenset(i),frozenset(j),c|seen_i|seen_j
                seen_j.add(j)
            seen_i.add(i)
    else:
        # Chain the two conditional entropies in opposite orders.
        # Pad the second conditioning set to the complete complement.
        unused=all_sites-(a|b|c)
        earlier=set()
        for i in sorted(a):
            later=a-earlier-{i}
            yield 'W',frozenset(i),b|earlier,c|later|unused
            yield from decompose('I',frozenset(i),unused,c|later)
            earlier.add(i)

def collect(rows,expand):
    result=Counter()
    npositives=0
    for weight,op,a,b,c in rows:
        gen=decompose(op,a,b,c) if expand else [(op,a,b,c)]
        for u,x,y,z in gen:
            if expand:
                assert len(x)==1 and (len(y)==1 if u=='I' else x|y|z==all_sites)
                assert not (x&y or x&z or y&z)
            s,t,m,n=grouped(u,x,y,z)
            result[s]+=weight
            result[t]+=weight
            result[m]-=weight
            result[n]-=weight
            npositives+=1
    result.pop(frozenset(),None)
    return result,npositives

def test(name,what):
    rows=read(name)
    first,_=collect(rows,False)
    second,count=collect(rows,True)
    for key in subsets[1:]:
        beta=seven(lambda x:int(x==key))
        assert first[key]==second[key]==what(*beta),(name,key,first[key],second[key],what(*beta))
    print('PASS',name,len(rows),'grouped terms,',count,'elemental terms, 255 exact coefficients')

def law(s,g,z,w): return (2**s-1)*g+((s-2)*2**(s-1)+1)*z+w

def orbit_seed(index):
    labels={'a':'a','A':'A','b':'b','B':'B','c':'cC','d':'dD','-':''}
    for line in (base/f'six_{index}.txt').read_text(encoding='ascii').splitlines():
        coeff,op,*args=line.split()
        assert F(coeff)>0 and op in ('W','I')
        x,y,z=[frozenset(''.join(labels[letter] for letter in j)) for j in args]
        assert x and (y or op=='W') and not (x&y or x&z or y&z)
        for row in [False,True]:
            for col in ([False,True] if index==1 else [False]):
                def change(t):
                    if row:
                        t=t.translate(str.maketrans('aAbBcCdD','AaBbDdCc'))
                    if col:
                        t=t.translate(str.maketrans('aAbB','bBaA'))
                    return t
                yield F(coeff),op,*[frozenset(change(t) for t in arg) for arg in (x,y,z)]

def common():
    def row(a,b,c=''):
        p,q,r=map(frozenset,(a,b,c))
        assert p and q and not(p&q or p&r or q&r)
        return F(2),'I',p,q,r
    for a,b,c in [('a','C','c'),('b','c','C'),('A','D','d'),('B','d','D')]:
        yield row(a,b,c)
    def gamma(y,z,u,v):
        yield row(y,v,u)
        yield row(z,u,v)
        yield row(y,z,u+v)
    yield from gamma('c','C','abd','ABD')
    yield from gamma('d','D','abc','ABC')
    yield row('cC','dD')
    yield row('ab','CD','cd')
    yield row('AB','cd','CD')
    yield row('C','ABD','abc')
    yield row('d','abcC','ABD')

def compressed(h):
    def S(t): return h(frozenset(t))
    def I(x,y,z=''): return S(x+z)+S(y+z)-S(z)-S(x+y+z)
    gap=I('a','b','cC')+I('A','B','dD')+I('ab','AB','cCdD')+I('cC','dD')-sum(S(i) for i in 'aAbB')
    a,b,r=S('aA'),S('bB'),S('abAB')
    return 4*r+a+b+2*gap,2*r+3*a+2*b+2*gap

if __name__=='__main__':
    test("sharp_3.txt", lambda e,L,g,z,w:L-7*e)
    for i in (1,2):
        proof=list(orbit_seed(i))
        orbit_coeffs,_=collect(proof,True)
        combined=proof+list(common())
        raw,_=collect(combined,False)
        expanded,nums=collect(combined,True)
        for k in subsets[1:]:
            unit=lambda x:int(k==x)
            e,L,g,z,w=seven(unit)
            assert orbit_coeffs[k]==compressed(unit)[i-1]
            assert raw[k]==expanded[k]==[z-26*L-18*e,2*g+w-24*L-19*e][i-1],(i,k)
        print('PASS',i,len(proof),'symmetrized terms,',len(combined),'grouped terms including common part,',nums,'elemental terms, 255 exact coefficients')
    for k in subsets[1:]:
        e,L,g,z,w=seven(lambda x:int(k==x))
        assert 5*law(2,g,z,w)-208*L-76*e == law(3,g,z,w)-112*L+4*(2*g+w-24*L-19*e)
        core = 5*(3*(g-13*L)+z-28*L+w)+127*L-76*e
        assert core == 5*law(2,g,z,w)-208*L-76*e
    print("PASS strengthened index 2 and expanded penalty, 255 exact coefficients")
    # Additional independent check of the repeated-table coefficient 547.
    for k in [u for u in subsets[1:] if u<=set('abcd')]:
        def h(x):
            return int(frozenset(t.lower() for t in x)==k)
        e,L,g,z,w=seven(h)
        def I(x,y,u=''): return h(x+u)+h(y+u)-h(u)-h(x+y+u)
        def H(x,u): return h(x+u)-h(u)
        inc=I('a','b')-I('a','b','c')-I('a','b','d')-I('c','d')
        def M(u): return I('a','b',u)+I('a',u,'b')+I('b',u,'a')-inc
        assert L==8*e and g==-inc+106*e
        R=M('c')+M('d')+I('c','d')+H('a','b')+sum(I('c','d',j)+H(j,'cd') for j in 'ab')
        assert law(2,g,z,w)==R+547*e
        assert 5*law(2,g,z,w)-208*L-76*e==5*R+995*e
    print('PASS exact repetition coefficient identities')

