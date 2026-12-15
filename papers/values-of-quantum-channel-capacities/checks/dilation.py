"""Order of controlled displacements, active slots and a formation isometry."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt

field, modes = range(7), range(1, 7)


def branch(k, i, z, active, reversed_order=False):
    # X^z is the permanent displacement. Apply Z^k to Eve's data last.
    out = (i + z) % 7
    phase = k * (i if reversed_order else out) % 7
    return (k, z), (None if active else k, out), phase


def gram(k, i, t, active, reverse=False):
    # Bob's coherent z,z' entries for the data matrix unit |i><t|.
    entries = {}
    for z, w in product(field, repeat=2):
        a, x, r = branch(k, i, z, active, reverse)
        b, y, s = branch(k, t, w, active, reverse)
        if x == y:
            entries[a[1], b[1]] = (r-s) % 7
    return entries


grams = 0
for k, i, t, active in product(field, field, field, (False, True)):
    expected = {(z, (z+i-t) % 7): 0 for z in field}
    assert gram(k, i, t, active) == expected
    # Distinct controls remain distinguishable at Bob. Eve's record
    # distinguishes them only on inactive branches.
    a, x, _ = branch(k, i, t, active)
    b, y, _ = branch((k+1) % 7, i, t, active)
    assert a != b and (x == y) == active
    grams += 1
assert gram(1, 0, 1, True, True) != gram(0, 0, 1, True)
print(f"{grams} coherent branch matrices, with a reversed-order failure")

# Three controls and classical side information, linear in independent
# uniform x,y,z. Entropies are log_7 of the support sizes.
samples = list(product(field, repeat=3))
families = [
    [(0, x, y, z) for x, y, z in samples],
    [(0, x, x, x) for x, y, z in samples],
    [(x, x, y, (x+y) % 7) for x, y, z in samples],
]
for index, rows in enumerate(families):
    entropies = []
    for active in product(range(2), repeat=3):
        slots = [0] + [i+1 for i, a in enumerate(active) if not a]
        counts = Counter(tuple(row[i] for i in slots) for row in rows)
        assert len(set(counts.values())) == 1
        entropies.append([1, 7, 49, 343].index(len(counts)))
    for p in [Q(1, 7**8), Q(1, 5), Q(6, 7)]:
        mean = sum(p**m.bit_count() * (1-p)**(3-m.bit_count()) * h
                   for m, h in enumerate(entropies))
        endpoints = (1-p)*entropies[0] + p*entropies[-1]
        assert mean >= endpoints and (mean == endpoints) == (index == 0)

# Simulate nonzero permanent flags only from intact (zero-label) slots.
law = [Q(i, 13) for i in (4, 5, 1, 3)]
b = sum(law[2:])
simulated = (1-b) * (b / (1-b))
assert [w*(1-simulated)/(1-b) for w in law[:2]] + [w*simulated/b for w in law[2:]] == law
assert (1-b)*b != simulated
print("9 conditional entropy comparisons and a four-flag simulation")


def squares(n):
    return next(v for v in product(range(isqrt(n)+1), repeat=4) if sum(i*i for i in v) == n)


# Flag weights n_s/13, seven shifts per flag, amplitudes a_{s,r}/91.
weights = (5, 8, 0)
amps = [squares(91*n) for n in weights]
terms = [(s, j, r, a) for s, row in enumerate(amps)
         for r, a in enumerate(row) if a for j in field]
assert sum(a*a for s, j, r, a in terms) == 91**2


def vector(k, i):
    # The right record is the dictionary key. Left, phase and numerator follow.
    return {(s, j, r): ((s, (i+j) % 7), k*(s+1)*j*i % 7, a) for s, j, r, a in terms}


units = 0
for k, i, t in product(modes, field, field):
    left, right = vector(k, i), vector(k, t)
    actual = Counter()
    for key, (u, f, a) in left.items():
        v, g, c = right[key]
        actual[u, v, (f-g) % 7] += Q(a*c, 91**2)
    target = Counter()
    for s, n in enumerate(weights):
        for j in field:
            target[(s, (i+j) % 7), (s, (t+j) % 7), k*(s+1)*j*(i-t) % 7] += Q(n, 91)
    assert actual == target
    units += 1
# Copying the square index to the left changes purity on a basis input.
assert sum(a**4 for row in amps for a in row) < sum((91*n)**2 for n in weights)


def rational_value(counts):
    # The only relation among the seven powers is their sum.
    if len({counts[j] for j in modes}) == 1:
        return counts[0] - counts[1]
    return None


# Both parties carry Fourier tags. There are 6*7 full tagged vectors.
tags = Counter((a+b) % 7 for a, b in product(field, repeat=2))
for (k, i), (h, t) in product(product(modes, field), repeat=2):
    counts = Counter()
    right = vector(h, t)
    for key, (u, f, a) in vector(k, i).items():
        v, g, c = right[key]
        if u == v:
            for tag, mult in tags.items():
                counts[(f-g+(k-h)*tag) % 7] += mult * a*c
    assert rational_value(counts) == 49 * 91**2 * ((k, i) == (h, t))

# Every density entry combines six conjugates at fixed amplitude.
for angle in field:
    assert rational_value(Counter(k*angle % 7 for k in modes)) == (6 if not angle else -1)
assert rational_value(Counter([1])) is None  # a fixed computational mode tag
print(f"{units} reduced matrix units and a rank-42 rational projector with Fourier tags")
print("PASS (finite-field, integer and rational arithmetic)")
