"""Swapped Bell pairs, orthogonal characters and the allowed failure output."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod

# Use three controls and dimension four for the local shield calculation.
labels, basis = range(3), range(4)
indices = list(product(basis, repeat=3))
size = len(indices)
R = size * 7**3


def eve(u, a, left):
    return left[u], left[:u] + (a,) + left[u+1:]


for u in labels:
    # Tracial K and tracial G give the same joint diagonal after any swap.
    assert {eve(u, a, l) for a in basis for l in indices} == set(product(basis, indices))

shield = {}
for u, v in product(labels, repeat=2):
    seen = set()
    for a, c in product(basis, repeat=2):
        # Sparse numerator after tracing Eve. The Fourier pair is handled below.
        entries = {(l, r) for l in indices for r in indices if eve(u, a, l) == eve(v, c, r)}
        shield[u, v, a, c] = entries
        if u == v:
            assert entries == {(l, l) for l in indices if a == c}
        else:
            assert all(l[u] == r[v] and r[u] == a and l[v] == c for l, r in entries)
            assert not entries & seen
            seen.update(entries)
            assert Q(len(entries) * 7**3, R) == Q(1, 4)

# Without the Fourier pair two reversed controls overlap.
assert shield[0, 1, 0, 0] & shield[1, 0, 0, 0]
pairs = [(0, 0)] + [(u, v) for u in labels for v in labels if u != v]
grams = 0
for k, (u, v), (s, t) in product(range(1, 7), pairs, pairs):
    counts = Counter(k * (x[u] - x[v] - x[s] + x[t]) % 7
                     for x in product(range(7), repeat=3))
    assert counts == ({0: 343} if (u, v) == (s, t) else dict.fromkeys(range(7), 49))
    grams += 1
print(f"{len(shield)} swap matrix units and {grams} character inner products")

# Two sites, nonproduct control amplitudes, other inputs fixed and pure.
# Collect amplitudes in the actual output entries and Fourier characters.
words = list(product(labels, repeat=2))
amp = dict(zip(words, (2, 1, 0, 1, 3, 2, 1, 1, 2), strict=True))
norm = sum(a*a for a in amp.values())
patterns = [(0, 0, 0), (0, 0, 1), (0, 1, 2)]
cases = 0
for outputs in product(patterns, repeat=2):
    y = {u: tuple(table[i] for table, i in zip(outputs, u)) for u in words}
    entries = Counter()
    bounds = {2: 0, 4: 0}  # b^theta at theta = 1/2 and 1
    no_collision = 0
    for u, v in product(words, repeat=2):
        w = amp[u] * amp[v]
        chars = tuple((i, j) if i != j else None for i, j in zip(u, v))
        for cell in product(*(shield[i, j, 0, 0] for i, j in zip(u, v))):
            entries[chars, y[u], y[v], cell] += w
        diff = [i for i in range(2) if u[i] != v[i]]
        for den in bounds:
            bounds[den] += w*w * prod((y[u][i] == y[v][i]) + Q(1, den) for i in diff)
        no_collision += Q(w*w, 4**len(diff))
    # R^2 times the purity, with the common norm^2 denominator removed.
    scaled = Q(sum(v*v for v in entries.values()), size**2)
    assert 0 < scaled / norm**2 <= bounds[4] / norm**2 <= bounds[2] / norm**2
    if outputs == (patterns[-1],) * 2:
        assert scaled == bounds[4]
    if outputs == (patterns[0],) * 2:
        assert scaled > no_collision
    cases += 2
print(f"{cases} two-site purity bounds including merged and injective outputs")

# Now m = r = 1. A uniform invertible map sends a fixed nonzero
# difference to a uniform nonzero vector. Its last coordinate is w.
images = list(product(range(7), repeat=3))
collision = Q(sum(w == 0 for _, _, w in images[1:]), len(images)-1)
assert collision == Q(48, 342) <= Q(1, 7)
for success in (False, True):
    counts = Counter((x, z, w if success else 0) for x, z, w in images)
    allowed = 7 if success else 1
    assert len(counts) == 49 * allowed and set(counts.values()) == {7 // allowed}
    assert {y for _, _, y in counts} == set(range(allowed))
    if not success:
        message = [Q(sum(v for (_, _, y), v in counts.items() if y == i), len(images))
                   for i in range(7)]
        zero = [Q(i < allowed, allowed) for i in range(7)]
        assert message == zero
for j in (0, 1, 3, 8):
    p = Q(1, 7**j)
    penalty = p / 2  # theta = 1/2, b = (2/p)^2
    assert 1 - p + p * collision + penalty <= 1
print(f"Success collision probability {collision}, with a singleton failure alphabet")

# Negative control. Flagged identity with probability alpha, tracial otherwise.
# Set p = alpha = 1/49, theta = 1/98, b = 98^98. Compare equiprobable
# modes 0 and 1. On failure only a padded zero mode can signal through Y.
assert Q(1, 98) <= Q(6, 7 * 49)
marginal = [1 + 7*x for x in message]
assert marginal == [8] + [1]*6
# exp(14 I) for the padded failure branch, then compare 48 I to 2 log 7.
exp14 = Q(14**14, prod(x**x for x in marginal) * 7**7)
assert exp14**48 > 7**28
print("A padded zero mode on failure exceeds the claimed rate in the test channel")
print("PASS (finite-field, integer and rational arithmetic)")
