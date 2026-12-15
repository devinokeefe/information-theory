"""Finite stress tests of §3 and the selector code in §6.3."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

from collections import Counter
from itertools import permutations,combinations_with_replacement
from math import log2, prod
from functools import lru_cache
@lru_cache(None)
def parts_entropy(parts):
    n=sum(parts)
    return log2(n)-sum(k*log2(k) for k in parts)/n
def entropy(events):
    return parts_entropy(tuple(sorted(Counter(events).values())))
def test_entropy():
    pairs=[(c,z) for c in range(4) for z in range(4)]
    count=0
    for law in combinations_with_replacement(pairs,4):
        count+=1
        a=[entropy([v&c for v,u in law]) for c in range(4)]
        b=[entropy([u&c for v,u in law]) for c in range(4)]
        d={(c,z): 2*entropy([((v&c)<<2)+(u&z) for v,u in law])-a[c]-b[z] for c,z in pairs}
        delta=4-a[3]-b[3]
        K=delta+sum(min(d[c,z] for z in range(4)) for c in range(4))/4
        for c,z in pairs:
            for s,t in pairs:
                assert d[c&s,z&t]+d[c|s,z|t] <= d[c,z]+d[s,t]+delta+1e-10
        gap=min(max((P[c]^z).bit_count()-d[c,z] for c,z in pairs) for P in [(0,1,2,3),(0,2,1,3)])
        assert gap<=1353*K+1e-10
    print(f'{count} laws of 4 equiprobable atoms over 2-bit pairs passed all lattice and uniform-mask inequalities.')
def zero_case():
    # For uniform input and bijective output the one-bit partition on an input
    # bit can be matched only to a one-bit output partition. Exhaust all cubes.
    n=0
    valid=0
    for u in permutations(range(8)):
        n+=1
        match=[]
        for b in [1,2,4]:
            for a in [1,2,4]:
                if all(bool(x&b)==bool((u[x]^u[0])&a) for x in range(8)):
                    match.append((b,a))
        if len(match)<3: continue
        assert len(match)==3 and len({a for b,a in match})==3
        valid+=1
        for c in range(8):
            pc=sum(a for b,a in match if c&b)
            for z in range(8):
                d=2*entropy([((x&c)<<3)+(u[x]&z) for x in range(8)])-c.bit_count()-z.bit_count()
                assert d==(pc^z).bit_count()
    assert n==40320 and valid==48
    print('The 40,320 bijections of the 3-cube yield exactly 48 zero-loss signed permutations. All 64 mask comparisons per zero-loss map had the predicted distance.')
def selector():
    n=5
    total=0
    for r in range(4):
        trials=1<<(n*r)
        total+=trials
        failed=[0]*(1<<n)
        for matrix in range(trials):
            code=[0]
            for j in range(r):
                gen=(matrix>>(n*j))&31
                code+=[w^gen for w in code]
            for selector in range(1<<n):
                if any((m&selector)==0 for m in code[1:]): failed[selector]+=1
        for s,bad in enumerate(failed):
            k=s.bit_count()
            assert bad*(1<<k)<=((1<<r)-1)*trials
            good=prod((1<<k)-(1<<i) for i in range(r))*(1<<((n-k)*r))
            assert trials-bad==good
    print(f'Exhausted {total} binary generator matrices of length 5 and dimension parameter 0 to 3 under all 32 selectors. Exact rank counts and union bounds passed.')
if __name__=='__main__':
    test_entropy()
    zero_case()
    selector()
