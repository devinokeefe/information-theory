"""Exact checks of the four-mask coupling in the proof of Lemma 4.1.

Use three vertex groups and two groups for nonedges. The only mask data
needed are the intersection and disjointness rules for tags in each group.
"""
from collections import Counter
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

M = 3
L = 4*M + 4
LEAVES = 2*L + 4


def pairing(wanted):
    pairs = []
    for j, one in enumerate(wanted):
        a, b, c, d = range(4*j, 4*j+4)
        pairs.extend(((a, b), (c, d)) if one else ((a, c), (b, d)))
    pairs.extend((j, j+1) for j in range(4*M, L, 2))
    return pairs


def disjoint(a, b):
    if a == b:
        return False
    if a >= 4*M or b >= 4*M:
        return a ^ b == 1
    return a // 4 == b // 4 and {a % 4, b % 4} != {0, 1}


def check_tags():
    spare_pairs = pairing([0]*M)
    partner = {x: y for a, b in spare_pairs for x, y in ((a, b), (b, a))}
    changes = 0
    for wanted in product(range(2), repeat=M):
        groups = [(a, b, a, b) for a, b in pairing(wanted)]
        assert len(groups)*4+4 == LEAVES
        forced = set()
        total = Counter(x for group in groups for x in group)
        assert all(total[x] == 2 for x in range(L))
        for a, b, _, _ in groups:
            if disjoint(a, b):
                continue
            assert (a % 4, b % 4) == (0, 1) and a < 4*M
            forced.add(a // 4)
        assert forced == {j for j in range(M) if wanted[j]}
        count = Counter()
        for original in range(L):
            spare = [original, partner[original]]*2
            count.update(spare)
            for pos in range(4):
                kept = spare[:pos] + spare[pos+1:]
                for new in range(L):
                    assert any(disjoint(a, b) for a, b in combinations(kept+[new], 2))
                    changes += 1
        # Count the shuffles at a fixed leaf up to a common factor.
        assert all(count[t] == 4 for t in range(L))
        assert all(L*total[t]+count[t] == LEAVES for t in range(L))
    print("Target masks", 2**M, "one-entry spare-group replacements", changes)


def check_correction():
    # Test every balanced pattern of deviations +/- eta for a single leaf.
    # Its conditional resampling probability is 4/LEAVES^2. The resampling
    # law uses denominator 32L. Marginals use denominator 8*LEAVES^2*L.
    cases = 0
    for positive in combinations(range(L), L//2):
        deviations = [1 if t in positive else -1 for t in range(L)]
        resample = [32+s for s in deviations]
        assert min(resample) > 0 and sum(resample) == 32*L
        for s, value in zip(deviations, resample):
            observed = 8*(LEAVES**2 - 4) + value
            target = 8*LEAVES**2 + s
            assert observed == target
        cases += 1
    assert cases == 12870
    print("Balanced conditional perturbations", cases, "minimum resampling mass 31/512")


if __name__ == "__main__":
    check_tags()
    check_correction()
