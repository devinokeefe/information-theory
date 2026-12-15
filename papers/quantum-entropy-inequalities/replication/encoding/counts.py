"""Exact entropy-count arithmetic, direct eight-system forms and scale checks."""

from collections import Counter
from dataclasses import dataclass
from itertools import product
from math import log2

from model import Model, check


@dataclass(frozen=True)
class LogCount:
    """Log of the formal monomial q^a m^b r0^c. No logarithms are rounded."""
    a: int
    b: int
    c: int

    def __add__(self, other):
        return LogCount(self.a+other.a, self.b+other.b, self.c+other.c)

    def __sub__(self, other):
        return LogCount(self.a-other.a, self.b-other.b, self.c-other.c)

    def __rmul__(self, n):
        return LogCount(n*self.a, n*self.b, n*self.c)


ZERO = LogCount(0, 0, 0)
M = LogCount(0, 1, 0)
R = LogCount(0, 0, 1)
DELTA = M-R


def direct_fibers():
    """Count actual seed images at a fixed A and, separately, at a fixed B."""
    g = Model(1)
    a = {g.point(2): 3, g.point(9): 2, g.point(111): 1}
    b = {g.point(4): 7, g.point(10): 6}
    counts = [Counter() for _ in range(5)]
    seeds = Counter()
    for t, s in product(g.group(), g.S):
        ca, da = g.encode(a, t, s, 0x5b)
        cb, db = g.encode(b, t, s, 0x5b)
        for h, image in zip(counts, (t, ca, (da[0], tuple(da[1].items())),
                                      cb, (db[0], tuple(db[1].items())))):
            h[image] += 1
        seeds[ca[0], da[0]] += 1
    for h in counts:
        check(len(h) == g.m and set(h.values()) == {g.r}, "non-CD pair fibers")
    check(len(seeds) == g.m*g.r and set(seeds.values()) == {1}, "seed fibers")
    print("j=1 AB AC AD BC BD seed_images=171 fiber_size=3 (u,d)_images=513 fiber_size=1")


def coordinates(m, r):
    n = LogCount(m-1, 0, 0)
    singles = {"A": n, "B": n, "C": LogCount(r-1, 0, 1), "D": LogCount(m-r, 1, 0)}
    joint = n+M+R
    check(singles["C"]+singles["D"] == joint, "CD count")

    def entropy(labels):
        if not labels:
            return ZERO
        if len(labels) == 1:
            return singles[next(iter(labels))]
        if len(labels) == 2 and labels != {"C", "D"}:
            return n+M
        return joint

    table = []
    for mask in range(256):
        labels = {v for i, v in enumerate("AABBCCDD") if mask & (1 << i)}
        swapped = {{"C": "D", "D": "C"}.get(x, x) for x in labels}
        # Independent product: the two vectors add, so this is twice the mean.
        value = entropy(labels) + entropy(swapped)
        if not labels:
            target = ZERO
        elif len(labels) == 1:
            target = 2*n if labels <= {"A", "B"} else n+DELTA+2*R
        elif len(labels) == 2 and labels != {"C", "D"}:
            target = 2*(n+DELTA+R)
        else:
            target = 2*(n+DELTA+2*R)
        check(value == target, "section coordinate")
        table.append(value)
    return table


def forms(h):
    """Compute epsilon, Lambda, G, Z, w_A directly on all eight registers."""
    a1, a2, b1, b2, c1, c2, d1, d2 = [1 << i for i in range(8)]
    a, b, c, d = a1|a2, b1|b2, c1|c2, d1|d2
    x1, x2 = a1|b1, a2|b2
    x, p, q = x1|x2, c1|d1, c2|d2

    def info(left, right, cond=0):
        check(not (left & right or (left|right) & cond), "overlap in mutual information")
        return h[left|cond]+h[right|cond]-h[cond]-h[left|right|cond]

    def gamma(left, right, z, w):
        return info(left|z, right|w)-info(z, w)

    pieces = [gamma(c1, c2, x1|d1, x2|d2), gamma(d1, d2, x1|c1, x2|c2),
              info(c, d), gamma(x1, x2, p, q), info(c2, x2|d2, x1|c1),
              info(d1, x1|c, x2|d2)]
    check(all(item == ZERO for item in pieces), "epsilon components")
    eps = sum(pieces, ZERO)
    slack = sum((2*(h[i|j]+eps)-h[i]-h[j] for i, j in
                 ((a1, a2), (b1, b2), (c1, c2), (d1, d2))), ZERO)
    u, v = h[x1|c]-eps, h[x2|d]-eps
    g = (h[x]+h[a1|c1]+h[b1|c2]+h[a2|d1]+h[b2|d2]
         -h[a]-h[b]-h[c|d]-u-v+13*slack)
    z = 2*g+2*h[x]-h[a]-h[b]+2*slack
    check(info(c, d, a) == 2*DELTA and h[c|d]-h[a|b] == 2*R, "x and y")
    return eps, slack, g, z, h[a]+eps


def test():
    direct_fibers()
    rows = []
    first = None
    indices = list(range(1, 65)) + [128, 256]
    for j in indices:
        p = 2**j+1
        length = 2*j*p*p+1
        m = (3*p)**j * length
        r = p**j
        nbits = m.bit_length()
        n = LogCount(m-1, 0, 0)
        check(m == r*(3**j)*length and (1 << (nbits-1)) < m < (1 << nbits), "sizes")
        if j <= 2:
            a = 1 << ((m-1)*nbits)
            c = r << ((r-1)*nbits)
            d = m << ((m-r)*nbits)
            check(c*d == a*m*r, "integer product cardinality")
        result = forms(coordinates(m, r))
        check(result == (ZERO, ZERO, 2*(2*DELTA-R), 12*DELTA, 2*n), "linear forms")
        if r**3 > m**2 and first is None:
            first = j
        if j in (1, 2, 3, 8, 9, 16, 64, 128, 256):
            delta = log2(m//r)
            ratio = (log2(r)/delta-2)/6
            rows.append(f"{j:3d} {nbits:6d} {delta:12.6f} {ratio:12.6f}")
    check(first == 9, "first negative G")
    print(f"symbolic_tables={len(indices)} masks_per_table=256 first_negative_G={first}")
    print("  j q_bits        delta         -G/Z")
    print("\n".join(rows))
    print("counts PASS")


if __name__ == "__main__":
    test()
