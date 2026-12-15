"""Independent verifier for LP certificates and actual entropic negative controls."""
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run without -O or -OO to enable every check.")

from itertools import product,combinations
from fractions import Fraction as Q
base=Path(__file__).resolve().parent

def target(case,S):
    def H(x,c):return S(c+x)-S(c)
    def I(x,y):return S(x)+S(y)-S(x+y)
    if case=='edge':
        return H('J','LT')-H('V','LK'),[I('X','G'),I('XG','L'),H('V','X'),
                       H('K','LX'),H('V','GY'),H('T','LGK'),H('Y','JT')]
    return -I('ABU','ST'),[S('A')+S('B')+S('C')+S('D')-S('ABCD'),H('U','AB'),
                          I('A','S'),I('B','T'),H('S','CA'),H('T','DB')]

def verify(case,labels):
    cert=[]
    for row in (base/f'{case}.txt').read_text(encoding='ascii').splitlines():
        weight,op,*data=row.split()
        assert op in ['I','H'] and Q(weight)>0
        data=[x if x!='-' else '' for x in data]
        z=''.join(data)
        assert len(set(z))==len(z) and set(z)<=set(labels)
        assert len(data)==(3 if op=='I' else 2)
        assert len(data[0])==1 and (len(data[1])==1 if op=='I' else len(z)==len(labels))
        cert.append((Q(weight),data))
    for n in range(1,len(labels)+1):
        for A in combinations(labels,n):
            def S(sub):return int(set(sub)==set(A))
            gap,charges=target(case,S)
            total=0
            for weight,data in cert:
                if len(data)==2:
                    i,rest=data
                    total+=weight*(S(i+rest)-S(rest))
                else:
                    i,j,k=data
                    total+=weight*(S(i+k)+S(j+k)-S(k)-S(i+j+k))
            assert total==gap+sum(charges)
    print('PASS',case,len(cert),'exact nonnegative multipliers,',2**len(labels)-1,'coefficients')
    # Each digit codes a linear observation of two independent fair bits:
    # 0 is constant; 1 and 2 are the individual bits; 3 is their XOR.
    witnesses={}
    for code in product(range(4),repeat=len(labels)):
        assignment=dict(zip(labels,code))
        def S(sub):
            obs={assignment[x] for x in sub}-{0}
            return min(2,len(obs))
        gap,charges=target(case,S)
        if gap>=0 or sum(v>0 for v in charges)!=1:continue
        bad=next(i for i,v in enumerate(charges) if v>0)
        assert gap+sum(charges)>=0
        witnesses.setdefault(bad,(''.join(map(str,code)),gap,charges[bad]))
        if len(witnesses)==len(charges):break
    assert len(witnesses)==len(charges)
    print('Negative controls, labels ordered as',labels)
    for i in sorted(witnesses):
        print(' remove charge',i+1,'linear observations, gap, omitted charge',witnesses[i])
if __name__=='__main__':
    verify('edge','XYKGLVTJ')
    verify('vertical','ABCDSTU')
