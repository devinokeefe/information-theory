"""Exact finite tests for the subset argument and the Gaussian comparisons."""
from fractions import Fraction as F
from itertools import permutations, product
from collections import Counter
from functools import lru_cache


def subset_check():
    # Eight binary strings, all 255 nonempty supports. The tilted distribution
    # has the same support but gives the ith string weight i+1.
    g, d, M, p, C = 3, 2, 2, 4, 3
    space = list(product(range(M), repeat=g))
    subsets = [tuple(i for i in range(g) if b >> i & 1) for b in range(1 << g)]
    count = 0
    for support in range(1, 1 << len(space)):
        for tilted in (False, True):
            raw = {k: ((n + 1) if tilted else 1) * ((support >> n) & 1)
                   for n, k in enumerate(space)}
            law = {k: F(u, sum(raw.values())) for k, u in raw.items()}
            weights = {}
            for B in subsets:
                marg = Counter()
                for k in space:
                    marg[tuple(k[i] for i in B)] += law[k]
                for k in space:
                    m = marg[tuple(k[i] for i in B)]
                    weights[k, B] = m * F(M, C) ** len(B)
            rule = {}
            for k in space:
                den = sum(weights[k, B] for B in subsets)
                assert den >= 1
                for B in subsets:
                    rule[k, B] = weights[k, B] / den
                    cap = weights[k, B] * F(C, M)**g
                    assert law[k] * rule[k, B] <= cap
            for i in range(g):
                totals = Counter()
                for k in space:
                    totals[k[:i]+k[i+1:]] += sum(rule[k, B] for B in subsets if i in B)
                assert max(totals.values()) <= F(M, C)
            A = 2 * F(d)**(1-p)
            W = {k: A**g * (1 + M**g * law[k]) / 2 for k in space}
            for B in subsets:
                block = Counter()
                for k in space:
                    block[tuple(k[i] for i in B)] += W[k] / M**(g-len(B))
                assert max(block.values()) <= A**(g-len(B))
                term = sum(law[k] * rule[k, B] * W[k] *
                           d**(p*(g-len(B))) for k in space)
                assert term <= (2*d*C)**(g-len(B))
            count += 1
    return count


def trace_word(labels):
    # Eight real rank-one projections on dimension four, in two bases.
    # Inner products use the ordered standard and normalized Walsh bases.
    out = F(1)
    for u, v in zip(labels, labels[1:] + labels[:1]):
        if u // 4 == v // 4:
            if u != v:
                return F(0)
        else:
            out *= F((-1)**((u & v) & 3).bit_count(), 2)
    return out


def classes(perm):
    group = {}
    for i in range(len(perm)):
        if i in group:
            continue
        color = len(set(group.values()))
        j = i
        while j not in group:
            group[j] = color
            j = perm[j]
    return tuple(group[i] for i in range(len(perm)))


@lru_cache(None)
def cyclic_average(word):
    # Each formal symbol has its own independent draw. Coincidences are allowed.
    v = len(set(word))
    return sum(trace_word(tuple(z[i] for i in word))
               for z in product(range(8), repeat=v)) / 8**v


def projection_words():
    count = 0
    for ell in range(1, 4):
        for perm in permutations(range(ell)):
            xs = classes(perm)
            ys = classes(tuple((i+1) % ell for i in perm))
            offset = len(set(xs))
            seq = tuple(x for i in range(ell) for x in (ys[i]+offset, xs[i]))
            mean = cyclic_average(seq)
            v = len(set(seq))
            assert abs(mean) <= 4 * F(1, 4)**v
            count += 1
    return count


def centered_wick():
    # Centered transpose of the four qubit Bell projectors. All are diagonal
    # in the Bell basis after partial transpose, with one negative eigenvalue.
    # The four diagonals of 4*(P^Gamma-I/4) are permutations of (-3,1,1,1).
    count = vanished = 0
    for length in (2, 4, 6):
        for perm in permutations(range(length)):
            cycles = classes(perm)
            sizes = tuple(Counter(cycles).values())
            # Fix a diagonal entry. Average over one uniform block per cycle.
            trace = F(4)
            for k in sizes:
                trace *= F((-3)**k + 3, 4)
            if 1 in sizes:
                assert trace == 0
                vanished += 1
            else:
                assert len(sizes) <= length // 2
            for u in (1, 2, 3, 16):
                assert abs(trace) * u**len(sizes) <= 4 * 3**length * u**(length//2)
            count += 1
    return count, vanished


def breeding():
    n = 0
    for r in range(1, 7):
        counts = Counter()
        for z in product((0, 1), repeat=2*r):
            j = z.index(1)+1 if any(z) else 0
            counts[j] += 1
            marked = False
            for i, bit in enumerate(z, 1):
                first = bit * int(not marked)
                assert first == int(j == i)
                marked |= bool(first)
            assert marked == (j != 0)
            n += 1
        assert counts[0] == 1
        assert all(counts[i] == 2**(2*r-i) for i in range(1, 2*r+1))
        assert sum(i*a for i, a in counts.items()) < 2*(4**r-1)
    return n


if __name__ == "__main__":
    print("Random subset rule:", subset_check(), "exact laws")
    print("Projection products:", projection_words(), "Gaussian matchings")
    total, zero = centered_wick()
    print("Centered transpose:", total, "matchings,", zero, "with singletons")
    print("First-error stopping rule:", breeding(), "Bell labels")
    print("PASS (exact)")
