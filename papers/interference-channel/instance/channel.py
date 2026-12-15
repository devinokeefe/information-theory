"""Symbolic alphabet and one-use maps of the deterministic two-user channel.

Run python channel.py to print its finite dimensions. All coordinates and
letter alphabets are zero-based except for the positive permutation names.
Field checks apply to inputs of the specified Python types. No capacity
oracle or optimization is used.
"""
from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from math import comb
from pathlib import Path
import sys

if __name__ == "__main__" and str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
import observable as obs

# Each colour read needs one bit per step. A fixed-point test has one binary
# probe and one three-colour walk, the latter encoded by two wires.
K = len(obs.WORDS)
READS = len(obs.COLOURS)
DECL = obs.R + K
CHAIN_PATHS = tuple(p for p, _ in obs.COLOURS) + obs.WORDS + obs.WORDS
STEPS = Counter()
for index, path in enumerate(CHAIN_PATHS):
    for a in path:
        STEPS[abs(a)] += 1 if index < READS + K else 2
J = 1 + sum(STEPS.values())

# H has one asymmetric tree per generator and a path per declaration bit.
# A cell consists of two halves. Its independent six-set has first-half
# weight four for bit zero and two for bit one.
TREES = tuple(200 * (1 + STEPS[g]) for g in range(1, obs.G + 1))
PATHS = tuple(200 + 2 * j for j in range(DECL))
LENGTHS = TREES + PATHS
OFFSETS = [0]
for length in LENGTHS:
    OFFSETS.append(OFFSETS[-1] + length)
M = OFFSETS[-1]
CELLS = sum(t // 200 for t in TREES) + DECL
W = 6 * CELLS
EDGES = M - len(LENGTHS)
NONEDGES = comb(M, 2) - EDGES
L = 4 * M + 2 * NONEDGES

# Generous integer constants for the linear error estimates in the proof.
LEAVES = 2 * L + 4
ETA_INV = 8 * LEAVES**2 * L
K0 = 64 * M * L**2
K1 = 2**28 * ((2 * LEAVES + 1) * K0 + M * LEAVES * ETA_INV**2)
K2 = 6 * L**2 * K1 + 12 * M * L**4
K3 = K1 + 6 * M * K2
K4 = 2**20 * (J + 2) * K3
Q = 32 * K4
M1 = (5 * L) << (K + W)
M2 = (6 * Q) << M
FRAUD = 8192


def ensure(condition, message):
    if not condition:
        raise ValueError(message)


def in_range(v, bound):
    return isinstance(v, int) and 0 <= v < bound


def neighbours(i):
    """Vertex names within each component start at zero, in arm order."""
    t = bisect_right(OFFSETS, i) - 1
    start, after = OFFSETS[t:t+2]
    if t >= obs.G:
        return tuple(j for j in (i - 1, i + 1) if start <= j < after)
    g = t + 1
    if i == start:
        return start + 1, start + 2, start + 3 + g
    if i == start + 1:
        return (start,)
    first_long = start + 3 + g
    parent = start if i in (start + 2, first_long) else i - 1
    if i + 1 in (first_long, after):
        return (parent,)
    return parent, i + 1


def edges_before(i):
    """Number of undirected edges whose smaller endpoint is less than i."""
    if i == M:
        return EDGES
    t = bisect_right(OFFSETS, i) - 1
    start, after = OFFSETS[t:t+2]
    earlier = start - t
    if start == i:
        return earlier
    if t >= obs.G:
        return earlier + min(i - start, after - start - 1)
    g = t + 1
    return (earlier + 3
            + max(0, min(i, start + g + 2) - (start + 2))
            + max(0, min(i, after - 1) - (start + g + 3)))


def nonedges_before(i):
    return comb(M, 2) - comb(M-i, 2) - edges_before(i)


def nonedge(rank):
    ensure(in_range(rank, NONEDGES), "nonedge rank")
    lo, hi = 0, M
    while hi > lo + 1:
        mid = (lo + hi) // 2
        if nonedges_before(mid) <= rank:
            lo = mid
        else:
            hi = mid
    j = lo + 1 + rank - nonedges_before(lo)
    for x in sorted(neighbours(lo)):
        if lo < x <= j:
            j += 1
    return lo, j


def tag_group(tag):
    ensure(in_range(tag, L), "tag")
    if tag < 4 * M:
        j, which = divmod(tag, 4)
        return ((j,), (j,), (), ()), which
    rank, which = divmod(tag - 4 * M, 2)
    return (nonedge(rank), ()), which


def cells():
    for index, t in enumerate(TREES):
        for start in range(OFFSETS[index], OFFSETS[index + 1], 200):
            yield start, start + 100, start + 200
    for j, t in enumerate(PATHS):
        start = OFFSETS[obs.G + j]
        yield start, start + t // 2, start + t


def input_mask(tag, data):
    """Canonical C. Each group of tags is constructed independently.

    Fillers avoid every forced neighbourhood, every other tag's fillers
    in the cell (under either possible bit), and edges between cells.
    """
    ensure(len(data) == CELLS and not any(b not in (0, 1) for b in data),
           "cell data")
    forced, which = tag_group(tag)
    banned = {j for points in forced for i in points for j in (i, *neighbours(i))}
    selected = []
    for n, (lo, mid, hi) in enumerate(cells()):
        used = set(banned)
        for t, force in enumerate(forced[:which+1]):
            here = {x for x in force if lo <= x < hi}
            used_by_t = set()
            for bit in (0, 1):
                take = set(here)
                forbid = used.copy()
                for origin, stop, size in ((lo, mid, 4 - 2*bit),
                                           (mid, hi, 2 + 2*bit)):
                    need = size - sum(origin <= x < stop for x in here)
                    # Omit both boundary slots of each half for fillers.
                    candidate = origin + 1
                    while need:
                        if candidate >= stop - 1:
                            raise RuntimeError("pool exhausted")
                        if candidate not in forbid:
                            take.add(candidate)
                            forbid.update(neighbours(candidate))
                            need -= 1
                        candidate += 1
                used_by_t.update(take - here)
                if which == t and bit == data[n]:
                    selected.extend(sorted(take))
            used.update(used_by_t)
    return tuple(selected)


def decode_mask(mask):
    """Check that Z is a sorted independent set, and return its cell bits."""
    ensure(len(mask) == W, "mask length")
    present = set(mask)
    ensure(len(present) == W and tuple(sorted(present)) == tuple(mask), "mask order")
    ensure(all(in_range(x, M) for x in mask), "mask vertex")
    ensure(all(present.isdisjoint(neighbours(x)) for x in mask), "adjacent slots")
    data = []
    for j, (lo, mid, hi) in enumerate(cells()):
        part = mask[6*j:6*j+6]
        ensure(lo <= part[0] <= part[-1] < hi, "mask cell count")
        count = sum(x < mid for x in part)
        ensure(count in (2, 4), "half count")
        data.append(int(count == 2))
    return tuple(data)


@dataclass(frozen=True)
class User1:
    v: bytes           # M single-byte bits
    u: bytes           # M single-byte bits
    private: int       # in range(M1)
    bonus: int         # in range(Q+1)
    extra: int         # one bit


@dataclass(frozen=True)
class User2:
    tag: int
    probes: tuple      # K single bits
    colour: int        # R bits of the vertex colour
    moved: tuple       # K declarations
    chains: tuple      # each starts with the source value
    z: tuple           # sorted mask of W slots with the required bits
    payload: bytes     # W single-byte bits
    private: int       # in range(M2)
    selector: int      # one bit


def cell_data(colour, probes, moved, chains):
    """Read the two payloads and all local tests from one input letter."""
    ensure(in_range(colour, 1 << obs.R), "vertex colour")
    ensure(len(probes) == K and len(moved) == K, "probes or declarations")
    ensure(all(in_range(a, 2) for a in (*probes, *moved)), "probe or declaration bit")
    ensure(len(chains) == len(CHAIN_PATHS), "chain count")
    source = [[] for _ in range(obs.G)]
    target = [[] for _ in range(obs.G)]
    reads = {}
    failure = False
    for j, (path, chain) in enumerate(zip(CHAIN_PATHS, chains)):
        trit = j >= READS + K
        ensure(len(chain) == len(path) + 1, "chain length")
        ensure(all(in_range(x, 3 if trit else 2) for x in chain), "chain symbol")
        if j < READS:
            _, field = obs.COLOURS[j]
            ensure(chain[0] == ((colour >> field) & 1), "colour source")
            reads[(path, field)] = chain[-1]
        elif j < READS + K:
            i = j - READS
            ensure(chain[0] == probes[i], "probe source")
            failure |= not moved[i] and chain[0] != chain[-1]
        else:
            i = j - READS - K
            failure |= bool(moved[i]) and chain[0] == chain[-1]
        # path is in walking order. Composition of fields uses reverse order.
        for a, left, right in zip(reversed(path), chain, chain[1:]):
            index = abs(a) - 1
            if a < 0:
                left, right = right, left
            for b in range(1 + int(trit)):
                source[index].append((left >> b) & 1)
                target[index].append((right >> b) & 1)
    src = tuple(bit for row in source for bit in (*row, 0)) + (0,)*DECL
    dst = (tuple(bit for row in target for bit in (*row, 0))
           + tuple((colour >> j) & 1 for j in range(obs.R)) + tuple(moved))
    raw, bad = obs.evaluate(colour, reads, dict(zip(obs.WORDS, moved)))
    return src, dst, raw - obs.PENALTY * bad - FRAUD * int(failure)


def transmit(x, y):
    """Return both outputs of one use, without knowledge of any block code."""
    ensure(isinstance(x.u, bytes) and isinstance(x.v, bytes)
           and len(x.u) == len(x.v) == M and all(b < 2 for b in x.u)
           and all(b < 2 for b in x.v), "raw bits")
    ensure(in_range(x.private, M1) and in_range(x.bonus, Q+1)
           and in_range(x.extra, 2), "first sender symbols")
    ensure(isinstance(y.payload, bytes) and len(y.payload) == W
           and all(b < 2 for b in y.payload)
           and in_range(y.private, M2) and in_range(y.selector, 2),
           "second sender symbols")
    src, dst, reward = cell_data(y.colour, y.probes, y.moved, y.chains)
    ensure(decode_mask(y.z) == dst, "wrong output cell data")
    c = input_mask(y.tag, src)
    size = Q + reward
    keep = bytearray([1]) * M
    for j in c:
        keep[j] = 0
    complement = bytes(b for b, active in zip(x.v, keep) if active)
    uz = bytes(x.u[j] for j in y.z)
    masked = bytes(b ^ x.v[j] for b, j in zip(y.payload, c))
    clipped = x.bonus if x.bonus < size else 0
    first = (c, y.z, y.selector, size, complement, uz, x.private, clipped,
             x.extra if y.selector else None)
    second = (y.tag, y.probes, y.selector, y.private, uz, masked)
    return first, second


def dimensions():
    return dict(counters=obs.H, generators=obs.G, colour_bits=obs.R,
                colour_reads=READS, fixed_tests=K, binary_steps=J-1,
                cells=CELLS, tracks=M, selected=W, tags=L, tag_bits=(L-1).bit_length(),
                bonus_q=Q, private1_max_bits=(M1-1).bit_length(),
                private2_max_bits=(M2-1).bit_length())


if __name__ == "__main__":
    for name, value in dimensions().items():
        print(name, value)
