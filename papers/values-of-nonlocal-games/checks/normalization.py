"""Exact arithmetic for symmetric binary rules and the final affine adjustment."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import gcd, lcm


def require(test, label):
    if not test:
        raise ArithmeticError(label)


# Real unit vectors with common denominator 65. The perpendicular vector
# gives the other outcome. States are proportional to c|00> + d|11>.
AXES = ((65, 0), (0, 65), (39, 52), (-39, 52), (25, 60), (60, -25))
STATES = ((1, 1), (1, 0), (0, 1), (3, 4), (5, 12))


def axis(index, answer):
    u, v = AXES[index]
    return (-v, u) if answer else (u, v)


@lru_cache(None)
def probability(state, x, a, y, b):
    """Numerator over (c^2+d^2)*65^4. None means an ignored answer."""
    if a is None:
        return sum(probability(state, x, z, y, b) for z in (0, 1))
    if b is None:
        return sum(probability(state, x, a, y, z) for z in (0, 1))
    c, d = state
    u, v = axis(x, a)
    w, z = axis(y, b)
    return (c*u*w + d*v*z)**2


def copies():
    require(all(u*u+v*v == 65**2 for u, v in AXES), "unit vectors")
    # Synthetic signed occurrences test the discrepancy estimate alone.
    # Groups 3 and 4 serve as dummies, and the list includes both orders.
    occurrences = (
        (1, 0, 0, 1, 1), (-1, 1, 1, 0, 0), (1, 0, 1, 1, 0),
        (1, 0, 1, 1, 0), (-1, 1, 1, 2, 0), (1, 2, 0, 1, 0),
        (1, 0, 1, 3, None), (-1, 3, None, 0, 0),
        (1, 3, None, 4, None), (-1, 4, None, 3, None),
    )
    n, count = 5, len(occurrences)
    negatives = sum(sign < 0 for sign, *_ in occurrences)
    c0 = count + 1
    s = 1 + 2*c0 + 2*count
    groups, indices = range(n), range(s)
    table, used = {}, Counter()
    for sign, x, a, y, b in occurrences:
        if x > y:
            x, y, a, b = y, x, b, a
        shift = used[x, y]
        used[x, y] += 1
        for i in indices:
            j = (i + shift) % s
            left, right = (x, i), (y, j)
            require((left, right) not in table and (right, left) not in table, "collision")
            table[left, right] = (sign, a, b)
            table[right, left] = (sign, b, a)
    require(len(table) == 2*s*count, "missing occurrences")
    for (left, right), (sign, a, b) in table.items():
        require(left[0] != right[0], "diagonal occurrence")
        require(table[right, left] == (sign, b, a), "transpose")

    unequal = nonzero = exact = cases = 0
    for trial in range(36):
        identical = trial < 6
        state = STATES[0 if identical else trial % len(STATES)]
        den = sum(c*c for c in state)*65**4

        def setting(side, x, i):
            if identical:
                return (x+trial) % len(AXES)
            return ((i*i+7*trial+side)*(x+2) + 3*side*i + trial*i//5) % len(AXES)

        alice = {(x, i): setting(0, x, i) for x, i in product(groups, indices)}
        bob = {(x, i): setting(1, x, i) for x, i in product(groups, indices)}
        hist_a = [Counter(alice[x, i] for i in indices) for x in groups]
        hist_b = [Counter(bob[x, i] for i in indices) for x in groups]

        def independent(x, a, y, b):
            # Sum over all s^2 copy pairs before the uniform normalization.
            return sum(m*k*probability(state, u, a, v, b)
                       for u, m in hist_a[x].items() for v, k in hist_b[y].items())

        d = sum(independent(x, 0, x, 1)+independent(x, 1, x, 0) for x in groups)
        same = sum(probability(state, alice[x, i], a, bob[x, j], a)
                   for x, i, j, a in product(groups, indices, indices, (0, 1)))
        require(same == n*s*s*den-d, "within-group agreement")
        shifted = 0
        for (left, right), (sign, a, b) in table.items():
            p = probability(state, alice[left], a, bob[right], b)
            shifted += p if sign > 0 else den-p
        f = sum(sign*independent(x, a, y, b) for sign, x, a, y, b in occurrences)
        ft = sum(sign*independent(y, b, x, a) for sign, x, a, y, b in occurrences)
        error = s*shifted - f - ft - 2*s*s*den*negatives
        require(abs(error) <= 2*count*d, "shift discrepancy")
        require(s*d - 2*c0*d - abs(error) >= d, "strict disagreement penalty")
        if identical:
            require(error == d == 0 and f == ft, "identical tracial copies")
            exact += 1
        unequal += f != ft
        nonzero += error != 0
        cases += 1
    require(nonzero and unequal, "missing nonsymmetric examples")
    print(f"Signed rule: {len(table)} assigned ordered pairs, {cases} qubit strategies")
    print(f"Identical tracial copies: {exact} exact scores")
    print("Negative controls: shifted and independent scores can differ, as can the two orders")


def sections():
    sections_seen = words = lower = upper = 0
    for length in range(1, 7):
        size = 1 << length
        for y, den in product(range(size), range(1, 17)):
            for num in range(den+1):
                if gcd(num, den) != 1:
                    continue
                # Target num/den and interval start y/size.
                beta = min(den, max(0, size*num-den*y))
                lower += den*y == size*num
                upper += den*(y+1) == size*num
                sections_seen += 1
                for x in range(32):
                    accepts = x == 0 or (32*y+x)*den < 32*size*num
                    require(accepts == (x == 0 or x*den < 32*beta), "clipped cut")
                    words += 1
    require(lower and upper, "no endpoint sections")
    print(f"Sections: {sections_seen} intervals, {words} five-bit suffix tests")
    print(f"Targets at interval endpoints: {lower} lower, {upper} upper")


def scaling():
    cases = zero = 0
    for den, degree in product(range(2, 37), range(4)):
        for num in range(1, den):
            if gcd(num, den) != 1:
                continue
            alpha = Fraction(num, den)
            for length in range(1, 160):
                size = 1 << length
                lower = Fraction(num*size//den, size)
                slope = Fraction(1, 7*(2*length+2)**degree)
                lam = Fraction(1, size)/slope
                if lam < min(lower, 1-lower):
                    break
            else:
                raise ArithmeticError("prefix search exhausted")
            beta = size*(alpha-lower)
            require(0 <= beta < 1, "section range")
            for offset in (0, Fraction(1, 2), 1-slope):
                v = lower-lam*offset
                require(0 <= v <= 1-lam, "adjustment range")
                require(v+lam*(offset+slope*beta) == alpha, "exact adjustment")
                m = 2*lcm(lam.denominator, v.denominator)
                require(lam*m*m >= m, "diagonal count")
                require((lam*m*m) % 2 == (v*m*m) % 2 == 0, "pair parity")
                cases += 1
                zero += beta == 0
    print(f"Affine adjustment: {cases} rational cases, {zero} zero tails")


def mixing():
    instances = entries = 0
    for den in range(1, 13):
        for a in range(1, den+1):
            for b in range(den-a+1):
                # Play a/den, automatically accept b/den, reject the rest.
                m = 2*den
                run, accept = (a*m*m)//den, (b*m*m)//den
                table = {(i, i): "play" for i in range(m)}
                for k, (i, j) in enumerate(combinations(range(m), 2)):
                    if 2*k < run-m:
                        event = "play"
                    elif 2*k < run-m+accept:
                        event = "accept"
                    else:
                        event = "reject"
                    table[i, j] = table[j, i] = event
                counts = Counter(table.values())
                require(counts["play"] == run and counts["accept"] == accept, "mixing")
                require(counts["reject"] == m*m-run-accept, "reject count")
                require(all(table[i, i] == "play" for i in range(m)), "play diagonal")
                require(all(table[i, j] == table[j, i] for i, j in table), "symmetry")
                entries += len(table)
                instances += 1
    print(f"Index mixing: {instances} symmetric tables, {entries} entries")


if __name__ == "__main__":
    copies()
    sections()
    scaling()
    mixing()
