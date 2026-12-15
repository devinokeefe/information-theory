"""Exact independent checks of the dimension-18 endpoint.

Run with Python 3, without -O. All arithmetic is integral or rational.
No outside data or packages are used.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt

if not __debug__:
    raise RuntimeError("Run this certificate with assertions enabled.")

z, b, L = Q(19, 25), Q(7, 25), 10**9
t = Q(1, 10)
x = t*t/2
d = (0, 0, 1)
labels = list(product(range(3), repeat=2))
bits = (0, 1)


def kind(a, c):
    r, i = a
    s, j = c
    if s == r:
        return "minus" if i == j else "plus"
    if (s-r) % 3 == 1:
        return "L00" if (j-i) % 3 == d[r] else "z01"
    return ("L01", "L10", "L11")[(j-i) % 3]


# Each spectral vector is a sparse computational-basis dictionary.
# Eigenvectors are deliberately kept unnormalized. Their norms are
# accounted for explicitly in each contraction.
vp = {(0, 0): 1, (1, 1): 1}
vm = {(0, 0): 1, (1, 1): -1}
spec = {
    "plus": [(Q(1), vp), (z, {(1, 0): 1})],
    "minus": [(b, vm)],
    "L00": [(Q(L), {(0, 0): 1})],
    "L01": [(Q(L), {(0, 1): 1})],
    "L10": [(Q(L), {(1, 0): 1})],
    "L11": [(Q(L), {(1, 1): 1})],
    "z01": [(z, {(0, 1): 1})],
}


def norm2(vec):
    return sum(v*v for v in vec.values())


def a(h):
    return 1+b**h/2+2*z**h+2*L**h


def check_state_and_cycle():
    mult = Counter(kind(u, v) for u, v in product(labels, repeat=2))
    assert mult == Counter(plus=18, minus=9, L00=9, z01=18, L01=9, L10=9, L11=9)
    for h in (1, 2):
        for side in bits:
            marginal = Counter()
            for u, v in product(labels, repeat=2):
                label = (u, v)[side]
                for ev, vec in spec[kind(u, v)]:
                    for ket, bra in product(vec, repeat=2):
                        if ket[1-side] == bra[1-side]:
                            marginal[label, ket[side], bra[side]] += (
                                ev**h * vec[ket] * vec[bra] / norm2(vec)
                            )
            for u, i, j in product(labels, bits, bits):
                assert marginal[u, i, j] == (a(h) if i == j else 0)
    vertices = set(product(bits, labels, bits))
    nbr = {v: set() for v in vertices}
    for u, v in product(labels, repeat=2):
        for ev, vec in spec[kind(u, v)]:
            if ev == L:
                i, j = next(iter(vec))
                lft, rgt = (0, u, i), (1, v, j)
                nbr[lft].add(rgt)
                nbr[rgt].add(lft)
    assert len(nbr) == 36 and all(len(n) == 2 for n in nbr.values())
    seen, stack = set(), [next(iter(vertices))]
    while stack:
        v = stack.pop()
        if v not in seen:
            seen.add(v)
            stack.extend(nbr[v] - seen)
    assert seen == vertices
    print("label multiplicities", dict(mult))
    print("tracial partial traces and connected 36-cycle verified")
    return mult


def one_copy():
    assert a(1) == Q(100000000133, 50)
    assert a(2) == Q(2500000000000000002743, 1250)
    g = a(1)**2 / (18*a(2))
    assert g == Q(10000000026600000017689, 90000000000000000098748)
    # Take the larger absolute eigenvalue of the real 3-by-3 matrix
    # with diagonal -b/2 and all other entries 1/(2(1+z)).
    norm = max(abs(2-b*(1+z)), abs(-1-b*(1+z))) / (2*(1+z))
    mu = z/(2*(1+z)) - norm/2
    assert norm == Q(471, 1100)
    assert mu == Q(1, 550)
    # D <= 17. Both |P-1| and |R-1| are bounded by 19D.
    diag_cost = 18*((1+z)/2 + 19**2*z/(2*(1+z))) + 9*b/2
    k = z/(1+z)
    young_cost = 162*k*k/(2*mu)
    cycle_gain = Q(L, 2*6**2*9)
    margin = cycle_gain - diag_cost - young_cost
    assert diag_cost == Q(312417, 220)
    assert young_cost == Q(731025, 88)
    assert margin == Q(54653323321, 35640) > 1500000
    print("g0", g)
    print("unnormalized one-copy coefficients for D^2 and C", margin, mu/2)
    return g


def side_entry(u1, u2, v1, v2):
    return Q(int((u1, u2) == (v1, v2))) + t*int(
        u1 == u2 and v1 == v2 and u1 != v1
    )


def test_entry(u, v):
    # Computational indices run (A1,B1,A2,B2), so each local H acts
    # between nonconsecutive coordinates.
    return (side_entry(u[0], u[2], v[0], v[2]) *
            side_entry(u[1], u[3], v[1], v[3]))


def tensor_vec(v, w):
    return {i+j: v[i]*w[j] for i, j in product(v, w)}


def compression(k, l):
    evecs = [(a*c, tensor_vec(v, w))
             for (a, v), (c, w) in product(spec[k], spec[l])]
    table = {}
    for (i, (a, v)), (j, (c, w)) in product(enumerate(evecs), repeat=2):
        raw = sum(v[u]*w[q]*test_entry(u, q) for u, q in product(v, w))
        den = norm2(v)*norm2(w)
        if raw:
            # Irrational normalization would never be rounded.
            assert isqrt(den)**2 == den
            raw = raw / isqrt(den)
        table[i, j] = a*c*raw
    return table, [a for a, _ in evecs]


def check_all_blocks(mult):
    sign = {"plus": 1, "minus": -1}
    base = Q(0)
    gain_coeffs = Counter()
    for k, l in product(spec, repeat=2):
        table, eig = compression(k, l)
        expected = {(i, j): eig[i]**2 if i == j else Q(0)
                    for i, j in product(range(len(eig)), repeat=2)}
        if k in sign and l in sign:
            expected[0, 0] *= 1 + sign[k]*sign[l]*x
            if k == l == "plus":
                expected[0, 3] = expected[3, 0] = t*z*z
                assert (expected[0, 0]*expected[3, 3]-expected[0, 3]**2
                        == z**4*(1-x))
                gain_coeffs["outer"] += mult[k]*mult[l]
            else:
                key = "positive" if sign[k]*sign[l] == 1 else "negative"
                gain_coeffs[key] += mult[k]*mult[l]*eig[0]
        assert table == expected, (k, l, table, expected)
        base += mult[k]*mult[l]*sum(eig)
    assert base == (18*a(1))**2
    assert gain_coeffs == Counter(outer=324, positive=81*b*b, negative=324*b)
    print("all 49 pairs of block types verified by direct contraction")


def two_copy(g):
    # Direct squaring, including the nested radical using its lower bound.
    lo_m, lo_p, lo_o = (Q(u, 10**8) for u in (99749686, 100249688, 157826808))
    slacks = (1-x-lo_m**2, 1+x-lo_p**2, 1+x+z**4+2*z*z*lo_m-lo_o**2)
    assert min(lo_m, lo_p, lo_o, *slacks) > 0
    gain = 324*(lo_o-1-z*z) + 324*b*(lo_m-1) + 81*b*b*(lo_p-1)
    assert gain == Q(10213371, 1953125000) > Q(13, 2500)
    f_margin = Q(13, 2500)/(18**3*a(2))
    assert f_margin > Q(445, 10**27)
    assert 2*g*f_margin > Q(99, 10**27)
    # Perturbation rho'=(1-10^-60)rho+10^-60 I/324. The chosen trace
    # distance bound controls the single-copy and two-copy root fidelities.
    e = Q(1, 10**60)
    eta = Q(2, 10**30)
    assert eta*eta >= 4*e
    assert 2*g*f_margin - 6*eta > Q(98, 10**27)
    print("three root squaring slacks", *(str(v) for v in slacks))
    print("unnormalized two-copy gain >", gain)
    print("normalized squared fidelity margin >", Q(99, 10**27))
    print("after perturbation margin >", Q(98, 10**27))


if __name__ == "__main__":
    multiplicities = check_state_and_cycle()
    g0 = one_copy()
    check_all_blocks(multiplicities)
    two_copy(g0)
