"""Exact, phase-free Pauli counts for the binary sharing construction."""
from fractions import Fraction
from functools import lru_cache
from itertools import product


def check(condition, *context):
    if not condition:
        raise AssertionError(context)


def generators(x, z, s):
    """Hadamards, nearest-neighbor CNOTs in both directions, and CZs."""
    for i in range(s):
        a = 1 << i
        d = (x ^ z) & a
        yield x ^ d, z ^ d
        if i + 1 < s:
            b = a << 1
            yield x ^ ((x & a) << 1), z ^ ((z & b) >> 1)
            yield x ^ ((x & b) >> 1), z ^ ((z & a) << 1)
            yield x, z ^ ((x & a) << 1) ^ ((x & b) >> 1)


@lru_cache(None)
def orbit(s, p):
    # These gates suffice if the orbit fills its whole nonzero parity class.
    found = {(1, p)}
    todo = list(found)
    while todo:
        for pair in generators(*todo.pop(), s):
            if pair not in found:
                todo.append(pair)
                found.add(pair)
    size = ((1 << (2*s)) + (-1)**p * (1 << s)) // 2 - (p == 0)
    check((0, 0) not in found and len(found) == size, "orbit size", s, p)
    check(all((x & z).bit_count() % 2 == p for x, z in found), "parity", s, p)
    return found


def tables(m, w):
    """Tabulate X -> T X. Invert T^t to get the corresponding Z action."""
    dim = 1 << (m*w)
    mask = (1 << w) - 1
    shifts = range(0, m*w, w)
    xs, zs, supports = [], [None] * dim, []
    for a in range(dim):
        u = last = a & mask
        out = 0
        for shift in shifts[1:]:
            k = (a >> shift) & mask
            out |= (u ^ k) << (shift - w)
            last ^= k
        xs.append(out | (last << ((m-1)*w)))
        supports.append(sum(1 << i for i, b in enumerate(shifts) if (a >> b) & mask))
    for z in range(dim):
        transpose = sum(((z & xs[1 << i]).bit_count() % 2) << i for i in range(m*w))
        zs[transpose] = z
    check(len(set(xs)) == dim and None not in zs, "invertibility", m, w)
    return [supports[x] for x in xs], [supports[z] for z in zs]


def predicted(j, w, p, zero):
    r, s = j+1, 2*j*w
    excess = (1 << (j*w)) if r % 2 else (1 << (r*w)) * zero
    return ((1 << s) + (-1)**p * excess) // 2 - (p == 0 and zero)


def verify(j, w):
    m, s, d = 2*j+1, 2*j*w, 1 << w
    xs, zs = tables(m, w)
    full = (1 << m) - 1
    cuts = [a for a in range(full + 1) if a.bit_count() == j+1]
    sizes = [len(orbit(s, p)) for p in (0, 1)]
    peak = Fraction(0)
    for u, v in product(range(d), repeat=2):
        zero = u == v == 0
        # With tracial K, only K-identity terms survive the input expansion.
        check((xs[u] | zs[v]) == (0 if zero else full), "privacy", j, w, u, v)
        for p in (0, 1):
            hist = [0] * (full + 1)
            for x, z in orbit(s, p):
                hist[xs[(x << w) | u] | zs[(z << w) | v]] += 1
            expected = predicted(j, w, p, zero)
            for cut in cuts:
                hits = sum(n for a, n in enumerate(hist) if not (a & ~cut))
                check(hits == expected, "count", j, w, u, v, p, cut, hits, expected)
            peak = max(peak, Fraction(expected, sizes[p]))
    alpha = Fraction(d*d + 1, d*d * ((1 << s) - 1))
    factor = 1 + (1 << (m*w)) * alpha
    if j >= 2:
        check(peak <= alpha and factor < 2*d, "bounds", j, w, peak, alpha, factor)
        result = f"peak={peak} <= {alpha}, factor={factor} < {2*d}"
    else:
        check(peak > alpha, "negative control", j, w)
        result = f"outside range: peak={peak} > {alpha}"
    print(f"j={j} w={w} cuts={len(cuts)} orbits={sizes} {result}")


if __name__ == "__main__":
    for case in [(2, 1), (3, 1), (2, 2), (4, 1), (1, 2)]:
        verify(*case)
