"""Independent finite tests of mask, tag and chain properties."""
if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

from collections import Counter
from itertools import product, permutations, combinations
from math import log2
from fractions import Fraction
from random import Random
import sys

rng = Random(1913321)
tol = 1e-8


def metric_bijections():
    """All balanced invertible Boolean maps in three bits."""
    n = 3
    size = 1 << n
    cube = range(size)
    wt = int.bit_count
    h = [0] + [-k/size*log2(k/size) for k in range(1,size+1)]
    chars = [[(candidate & x).bit_count() % 2 for x in cube] for candidate in cube]
    coord_perms = [[sum(1 << sigma[i] for i in range(n) if x >> i & 1)
                    for x in cube] for sigma in permutations(range(n))]
    zero = total = 0
    worst_excess = worst_rounding = 0
    for f in permutations(cube):
        d = [[2*sum(h[cnt] for cnt in Counter((v & x, f[v] & y)
                 for v in cube).values()) - wt(x) - wt(y)
              for y in cube] for x in cube]
        g = [min(cube, key=row.__getitem__) for row in d]
        k = sum(min(row) for row in d)/size
        slopes = []
        for j in range(n):
            inp = [(g[x] >> j) & 1 for x in cube]
            slopes.append(min(cube, key=lambda r: sum(x ^ y
                for x, y in zip(inp, chars[r]))))
        lin = [sum(chars[slopes[j]][x] << j for j in range(n)) for x in cube]
        assert max(d[x][lin[x]] for x in cube) <= 26*k + tol
        perm = [None]*n
        left = set(range(n))
        for j,r in enumerate(slopes):
            if wt(r) == 1 and r.bit_length()-1 in left:
                i = r.bit_length()-1
                perm[i] = j
                left.remove(i)
        free = sorted(set(range(n)).difference(perm))
        assert len(left) <= 351*k + tol
        for i,j in zip(sorted(left),free):
            perm[i] = j
        rounded = [sum(1 << perm[i] for i in range(n) if x >> i & 1)
                   for x in cube]
        excess = max(wt(y ^ rounded[x])-d[x][y] for x in cube for y in cube)
        assert excess <= 379*k + tol
        if k < tol:
            assert rounded in coord_perms
            zero += 1
        else:
            worst_excess = max(worst_excess, excess/k)
            worst_rounding = max(worst_rounding, max(d[x][lin[x]] for x in cube)/k)
        total += 1
    assert zero == 48
    print("metric bijections", total, "zero-loss maps",zero,
          "largest observed excess/K",worst_excess, "largest uniform d(C,LC)/K", worst_rounding)


def entropy_deficient():
    """Submodularity corrections on non-product and non-invertible laws."""
    n = 4
    cube = range(1 << n)
    totals = 0
    for trial in range(12):
        v = [rng.choice(cube) for _ in range(53)]
        u = [rng.choice(cube) if trial%3 else x ^ ((x<<1) % 16) for x in v]
        if trial%2:
            v = [x if x<6 else 9 for x in v]
        if trial%4 == 1:
            u = [x & 3 for x in u]
        def ent(c,z):
            return -sum(k/len(v)*log2(k/len(v)) for k in
                Counter((x & c,y & z) for x,y in zip(v,u)).values())
        hv,hu = [ent(i,0) for i in cube], [ent(0,j) for j in cube]
        deficit = 2*n-hv[-1]-hu[-1]
        d = [[2*ent(c,z)-hv[c]-hu[z] for z in cube] for c in cube]
        for c,z,a,b in product(cube, repeat=4):
            assert d[c | a][z | b] <= d[c][z]+d[a][b]+tol
            assert d[c | a][z | b] + d[c & a][z & b] <= d[c][z]+d[a][b]+deficit+tol
            totals += 1
    print("dependent-mask pair inequalities checked",totals)


def boolean_tests():
    n = 4
    cube = range(1 << n)
    compared = 0
    worst = 0
    characters = [sum((((r & x).bit_count() & 1) << x) for x in cube) for r in cube]
    for r,bits in enumerate(characters):
        and_fails = sum(((bits >> (x & y)) ^ ((bits >> x) & (bits >> y))) & 1
                        for x in cube for y in cube)
        assert and_fails >= 64 if r.bit_count() >= 2 else and_fails == 0
    for bits in range(1 << (1 << n)):
        dist = min((bits ^ char).bit_count() for char in characters)
        fails = sum(((bits >> (x ^ y)) ^ (bits >> x) ^ (bits >> y)) & 1
                    for x in cube for y in cube)
        assert 16 * dist <= fails
        if fails:
            worst = max(worst, 16*dist/fails)
        compared += 1
    print("exact Boolean functions",compared,"worst nearest-character/test ratio",worst)


def triple_coupling():
    """Exact perturbation calculations and all combinatorial cases in a reduced tag alphabet."""
    m = 3
    # 4 tags per vertex, 2 nonedge tag groups
    L = 4*m + 4
    tags = list(range(L))
    mate = [(u ^ (2 if u < 4*m else 1)) for u in tags]
    for wanted in product((0,1), repeat=m):
        core = []
        for x,included in enumerate(wanted):
            a,b,c,d = range(4*x,4*x+4)
            if included:
                core += [(a,b,a),(c,d,a),(c,d,b),(c,d,b)]
            else:
                core += [(a,c,a),(b,d,b),(c,a,c),(d,b,d)]
        for a in range(4*m,L,2):
            b = a+1
            core += [(a,b,a),(b,a,b)]
        assert len(core) == L
        assert Counter(t for triple in core for t in triple) == Counter({t:3 for t in tags})
        fixed = [t for triple in core for t in triple] + [v for t in tags for v in (t,mate[t])]
        assert Counter(fixed) == Counter({t:5 for t in tags})
        mask = set()
        for triple in core:
            s = set(triple)
            assert len(s) in (2,3)
            lo,hi = min(s),max(s)
            if lo < 4*m and lo%4==0 and hi == lo+1 and len(s)==2:
                mask.add(lo//4)
            else:
                assert (lo//4 == hi//4 and hi < 4*m) or (lo >= 4*m and hi == mate[lo])
        assert mask == {i for i in range(m) if wanted[i]}
    uniform = Fraction(1,L)
    for a,b in permutations(tags,2):
        p = [uniform]*L
        p[a] -= uniform/6
        p[b] += uniform/6
        free = [uniform+6*(x-uniform) for x in p]
        assert min(free) == 0 and sum(free) == 1
        actual = [Fraction(5,6*L)+f/6 for f in free]
        assert actual == p
    print("triple coupling, all",2**m,"targets and",L*(L-1),"extreme perturbations")


def tag_fill(size, g, half):
    neighbors = [set() for _ in range(size)]
    def edge(i,j):
        neighbors[i].add(j)
        neighbors[j].add(i)
    if g:
        for start,end in ((1,2),(2,g+3),(g+3,size)):
            edge(0,start)
            for i in range(start+1,end):
                edge(i-1,i)
    else:
        for i in range(1,size):
            edge(i-1,i)
    cells = size//(2*half)
    ends = {x for p in range(0,size,half) for x in (p,p+half-1)}
    def independent(mask):
        assert not any(neighbors[x] & mask for x in mask)
    def group(reserved):
        single = len(reserved)==1
        block = reserved | ends
        for x in reserved:
            block.update(neighbors[x])
        seen = set()
        for t in range(4 if single else 2):
            forced = reserved if t == 0 or single and t == 1 else set()
            possible = set()
            per_cell = []
            for cell in range(cells):
                alternatives = []
                for bit in (0,1):
                    got = set()
                    for h in range(2):
                        start = (2*cell+h)*half
                        target = (4 if h==bit else 2) - sum(start<=x<start+half for x in forced)
                        assert target >= 0
                        for x in range(start,start+half):
                            if target == 0:
                                break
                            if x in block or x in seen or neighbors[x] & got:
                                continue
                            got.add(x)
                            target -= 1
                        assert target == 0
                    possible.update(got)
                    alternatives.append(got)
                per_cell.append(alternatives)
            assert not possible & seen
            assert not possible & reserved
            for choice in product(*per_cell):
                full = forced.union(*choice)
                assert len(full) == 6*cells
                independent(full)
            seen.update(possible)
    for x in range(size):
        group({x})
    pairs = 0
    for x,y in combinations(range(size),2):
        if y not in neighbors[x]:
            group({x,y})
            pairs += 1
    print("tag fill",size,"vertices, g",g,"half",half,"singletons",size,"pairs",pairs)


def chains():
    tested = 0
    for n in range(1,12):
        for _ in range(80):
            a,b = (rng.sample(range(n),n) for _ in range(2))
            inva,invb = ([p.index(i) for i in range(n)] for p in (a,b))
            moves = [a,b,inva,invb]
            w = [rng.randrange(4) for _ in range(15)]
            start = [rng.randrange(3) for _ in range(n)]
            chain = start
            for j in reversed(w):
                old = chain
                chain = [old[moves[j][i]] for i in range(n)]
                inp,out = (old,chain) if j<2 else (chain,old)
                assert all(out[moves[j%2+2][i]]==inp[i] for i in range(n))
            for i in range(n):
                k = i
                for j in w:
                    k = moves[j][k]
                assert chain[i] == start[k]
            tested += 1
    print("forward/inverse chain checks",tested)


if __name__ == "__main__":
    if len(sys.argv)==1 or "metric" in sys.argv:
        metric_bijections()
        entropy_deficient()
        boolean_tests()
    if len(sys.argv)==1 or "forest" in sys.argv:
        triple_coupling()
        chains()
        for args in ((200,1,100),(200,63,100),(200,0,100),(442,0,221),(400,63,100)):
            tag_fill(*args)
