"""Exact small question laws and linear seed fibres. Standard library only."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def law(edges, content):
    """Count the full detyped law and the independent-erasure component."""
    anchor = len(content)
    n = anchor + 1
    types = range(n)
    graph = set(edges) | {(t, anchor) for t in types} | {(anchor, t) for t in types}
    values = content + [(0, 0, 0, 0)]

    def code(t, backwards):
        mask = sum(1 << j for j in types
                   if ((j, t) if backwards else (t, j)) in graph)
        return (1 << (n + t)) | mask

    outgoing = {code(t, False): t for t in types}
    incoming = {code(t, True): t for t in types}

    def question(own, other, z, codes):
        # These tags are a lossless encoding on each side. A copy recovers
        # the fixed own code and the retained one bit. A dummy retains own.
        if own in codes:
            t = codes[own]
            if (other >> t) & 1:
                return (t, values[t][z])
        return (-1, own)

    raw = Counter()
    words = range(1 << (2 * n))
    for u, v in product(words, repeat=2):
        for z in range(4):
            x = question(u, v, z, outgoing)
            y = question(v, u, z, incoming)
            require((x[0] >= 0 and y[0] >= 0) ==
                    (u in outgoing and v in incoming and
                     (outgoing[u], incoming[v]) in graph), "activation")
            raw[x, y] += 1

    erased = Counter()
    for (i, j), z, left, right in product(edges, range(4), range(2), range(2)):
        a, b = anchor if left else i, anchor if right else j
        erased[(a, values[a][z]), (b, values[b][z])] += 1

    # Common denominator for raw and theta times the embedded law.
    q = 1 << (4 * n)
    total, ideal = sum(raw.values()), sum(erased.values())
    require(total == 4*q and ideal == 16*len(edges), "law sizes")
    require(erased.keys() <= raw.keys(), "support inclusion")
    remainder = [raw[k]*ideal - 4*erased[k] for k in raw]
    require(min(remainder) >= 0, "negative residual mass")
    require(sum(remainder) == 4*(q-1)*ideal, "residual normalization")

    # Negative control. An independent erasure symbol would give a row
    # or column whose conditional law was the opposite marginal.
    mx, my = Counter(), Counter()
    for (x, y), count in raw.items():
        mx[x] += count
        my[y] += count
    require(all(any(raw[x, y]*total != mx[x]*my[y] for y in my)
                for x in mx), "independent row")
    require(all(any(raw[x, y]*total != mx[x]*my[y] for x in mx)
                for y in my), "independent column")
    return total, len(raw), len(erased)


def check_laws():
    loop = [(0, 0)]
    directed = [(0, 0), (1, 1), (0, 1)]
    path = [(i, j) for i, j in product(range(3), repeat=2) if abs(i-j) <= 1]
    data = [
        (loop, [(0, 0, 0, 0)]),
        (directed, [(0, 1, 2, 3), (0, 1, 0, 1)]),
        (path, [(0, 0, 0, 0), (0, 1, 2, 3), (0, 0, 2, 2)]),
        (path, [(0, 1, 0, 1), (0, 1, 2, 3), (0, 0, 2, 2)]),
    ]
    results = [law(edges, vals) for edges, vals in data]
    print("Question laws: {} graphs with contents, {} seeds, {} supported pairs"
          .format(len(data), sum(r[0] for r in results), sum(r[1] for r in results)))
    print("Erased component: {} supported pairs, all residuals normalized"
          .format(sum(r[2] for r in results)))
    print("Negative control: no independent row or column in any full law")


def parity(mask):
    return mask.bit_count() % 2


def kernel(rows, positions):
    """Binary elimination with the first available pivot in each column."""
    rows = list(rows)
    pivots = []
    for i in positions:
        k = len(pivots)
        j = next((j for j in range(k, len(rows)) if rows[j] & (1 << i)), None)
        if j is None:
            continue
        rows[k], rows[j] = rows[j], rows[k]
        for j, row in enumerate(rows):
            if j != k and row & (1 << i):
                rows[j] ^= rows[k]
        pivots.append(i)
    return tuple((1 << i) | sum(1 << p for p, row in zip(pivots, rows)
                             if row & (1 << i))
                 for i in positions if i not in pivots)


def sampler(r, case):
    """Three levels with varying registers, empty levels and rank defects."""
    full = (1 << r) - 1

    @lru_cache(None)
    def node(level, remaining, earlier):
        # All choices here depend only on the earlier outputs and the case.
        tag = (case + 1)*73 + (level + 1)*1207 + earlier*149
        if level == 2:
            mask = remaining
        else:
            mask = (tag ^ (tag >> 4)) & remaining
        positions = tuple(i for i in range(r) if mask & (1 << i))
        rows = tuple(((tag*(2*i+1) + 89*i*i) >> 1) & mask for i in positions)
        basis = kernel(rows, positions)
        return mask, positions, rows, basis + (0,)*(r-len(basis))

    @lru_cache(None)
    def run(z):
        remaining, output, shifts = full, 0, ()
        for level in range(3):
            mask, positions, rows, basis = node(level, remaining, output)
            output |= sum(parity(z & row) << i for i, row in zip(positions, rows))
            remaining ^= mask
            shifts += basis
        require(remaining == 0, "unused coordinate")
        return output, shifts

    return run


def check_fibres():
    fibres_seen = shifts_seen = steps = points = changed = 0
    for r, case in product(range(1, 9), range(8)):
        run = sampler(r, case)
        fibres = defaultdict(set)
        for z in range(1 << r):
            fibres[run(z)[0]].add(z)
        for q, seeds in fibres.items():
            representative = min(seeds)
            translations = run(representative)[1]
            # Count every subset of the padded list by a recurrence.
            counts = Counter({representative: 1})
            for w in translations:
                counts.update({z ^ w: weight for z, weight in counts.items()})
            require(counts.keys() == seeds, "orbit differs from fibre")
            require(sum(counts.values()) == 1 << (3*r), "missing subsets")
            require(len(set(counts.values())) == 1, "nonuniform orbit")
            fibres_seen += 1
            for z in seeds:
                require(run(z)[1] == translations, "basis varies on fibre")
                for j, w in enumerate(translations):
                    y = z
                    for i in range(r):
                        step = run(y)[1][j] & (1 << i)
                        y ^= step
                        require(run(y)[1][j] == w, "control changed")
                        changed += run(y)[0] != q
                        steps += 1
                    require(y == z ^ w and run(y)[0] == q, "wrong translation")
                    shifts_seen += 1
                points += 1
    require(changed > 0, "no intermediate question changes")
    print(f"Conditional maps: 64 maps, {points} seeds, {fibres_seen} fibres")
    print(f"Translations: {shifts_seen} compositions, {steps} elementary steps")
    print("Negative control: some intermediate flips change the question")


if __name__ == "__main__":
    check_laws()
    check_fibres()
