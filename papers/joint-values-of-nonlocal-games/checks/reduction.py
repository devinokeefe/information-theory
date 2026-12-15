"""Finite conditional logic, adaptive binary fibers and endpoint arithmetic."""

from fractions import Fraction as F
from itertools import combinations, product

import numpy as np


def terminals():
    # 0, 1, 2 are possible first levels. 3 denotes a search that never halts.
    # The implications from the first terminal verdict are hypotheses here.
    survives = ties = missing_direction = 0
    reached = set()
    for mode in ["complement", "decidable"]:
        for yes, fp, cp, fm, cm in product([False, True], repeat=5):
            if fp and (not cp or fm) or cp and cm or cm and not fm:
                continue
            for a, r in product(range(4), repeat=2):
                if (r < 3) == yes:
                    continue
                if a < 3 and a <= r and not fp:
                    continue
                if r < a and not cm:
                    continue
                if mode == "complement":
                    if a == 3 and not cp and yes:
                        missing_direction += 1
                    if (a < 3) == cp:
                        continue
                    assert a == 3 or r < a
                    assert cp if yes else cm
                else:
                    if (a < 3) != yes:
                        continue
                    assert fp if yes else cm
                reached.add((mode, yes))
                ties += int(a == r and a < 3)
                survives += 1
    assert reached == set(product(["complement", "decidable"], [False, True]))
    assert not ties and missing_direction > 0
    print(f"{survives} consistent terminal cases spanning membership and nonmembership in both rows")


def register(stage, prefix, side):
    # Each row lists the output position and the mask of the inputs to be added.
    a, b, c, x, y, u, v, z, w = range(9) if side == 0 else reversed(range(9))
    first, second = prefix >> a & 1, prefix >> c & 1
    if first:
        x, y = y, x
    if second:
        u, v = v, u
    return [
        ((a, b), [(a, (1 << a) | (1 << b))]),
        ((c, x), [(c, 1 << c), (x, 1 << x)] if first else [(c, (1 << c) | (1 << x))]),
        ((y,), [(y, 1 << y)] if second else []),
        ((u,), []),
        ((v,), [(v, 1 << v)]),
        ((z,), [] if first else [(z, 1 << z)]),
        ((w,), [(w, 1 << w)] if prefix >> v & 1 else []),
    ][stage]


def sample(value, side, recover=False):
    # With recover=True read the final output and reconstruct all realized maps.
    prefix = used = 0
    path, generators = [], []
    for stage in range(7):
        block, rows = register(stage, prefix, side)
        mask = sum(1 << i for i in block)
        assert not used & mask
        used |= mask
        assert all(j in block and bits & ~mask == 0 for j, bits in rows)
        if recover:
            prefix |= value & mask
        else:
            prefix |= sum(((bits & value).bit_count() % 2) << j for j, bits in rows)
        path.append((block, rows, prefix))
        kernel = [u for u in range(512) if not u & ~mask
                  and all((bits & u).bit_count() % 2 == 0 for _, bits in rows)]
        span, basis = {0}, []
        for u in kernel:
            if u not in span:
                basis.append(u)
                span |= {v ^ u for v in span}
        assert span == set(kernel)
        generators.extend(basis + [0]*(2-len(basis)))
    assert used == 511
    return prefix, path, generators


def fibers():
    seeds = np.arange(512)
    sizes = set()
    moved = 0
    for side in range(2):
        images, translations = [], []
        for seed in range(512):
            q, path, vectors = sample(seed, side)
            assert (q, path, vectors) == sample(q, side, recover=True)
            images.append(q)
            translations.append(vectors)
        labels = np.array(images)
        moves = np.array(translations).T
        elements = []
        for w in moves:
            composed = seeds
            for bit in range(9):
                step = seeds ^ (w & (1 << bit))
                assert np.array_equal(step[step], seeds)
                moved += np.count_nonzero(labels[step] != labels)
                composed = step[composed]
            assert np.array_equal(composed, seeds ^ w)
            assert np.array_equal(labels[composed], labels)
            elements.append(composed)
        for x, y in combinations(elements, 2):
            assert np.array_equal(x[y], y[x])
        # Keep integer numerators through the complete sequence of two-point averages.
        counts = np.eye(512, dtype=np.int64)
        for move in elements:
            counts += counts[move]
        same = labels[:, None] == labels[None, :]
        cardinality = same.sum(axis=1)
        sizes.update(cardinality)
        assert np.array_equal(counts*cardinality[:, None], same*(2**len(elements)))
    assert moved > 0 and len(sizes) > 1
    print(f"1024 seven-level paths and both full averaging matrices checked at {len(sizes)} fiber sizes")


def sections():
    cases = digits = 0
    missing_zero = 0
    for target in [F(0), F(1, 8), F(1, 3), F(7, 16), F(3, 4), F(1)]:
        for h in range(1, 6):
            for y in range(2**h):
                base = F(y, 2**h)
                beta = min(F(1), max(F(0), 2**h*(target-base)))
                for t in range(32):
                    tail = F(t, 32)
                    raw = base + tail/2**h <= target
                    assert (tail == 0 or raw) == (tail <= beta)
                    missing_zero += int(not raw and tail <= beta)
                    cases += 1
        for b in [8, 16]:
            beta, prefix = target, F(0)
            for k in range(5):
                a = min(b-1, int(b*beta))
                next_beta = b*beta-a
                assert 0 <= next_beta <= 1
                for d in range(b):
                    assert (prefix+F(d, b**(k+1)) > target) == (d > a)
                    # Scalar residuals away from the correct continuation.
                    for s in [d+1-b, d+1-a-next_beta if d != a else 0]:
                        assert s <= 0 or d > a
                        if s <= 0:
                            assert F(s) + F(s)**2/b <= 0
                    digits += 1
                prefix += F(a, b**(k+1))
                assert prefix + next_beta/b**(k+1) == target
                beta = next_beta
    assert missing_zero > 0
    print(f"{cases} binary section comparisons and {digits} upper-cut digit tests")


if __name__ == "__main__":
    terminals()
    fibers()
    sections()
    print("Negative controls detected an incomplete search equivalence and a missing zero clause")
    print("Some individual bit flips leave their fiber before the full translation returns")
    print("PASS (integer and rational arithmetic)")
