"""Exact multiplicities for the first positive packed history in Section 2.6.

Each row describes all records of a given duration and age. The root index
within a row ranges over an integer interval. We check the prescribed
injections on those intervals, without materializing the vertex set or
choosing extensions on unconstrained points.
"""
from collections import Counter
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "instance"))
import observable as obs

T = 206
ROOTS = 8**T
POPULATION = obs.PAD_SIZE * ROOTS
WIDTH = [ROOTS // 4**t for t in range(T+1)]


def build_rows():
    """All three data permutations and the register are identities."""
    records = {}
    successful = {}
    used = 0
    for t, copies in enumerate(WIDTH):
        assert copies * 4**t == ROOTS and copies % (2**t) == 0
        counters = (0, t, 0, 0, 0, 0)
        state, term, answer = obs.START, 1, 0
        for s in range(t+1):
            assert counters[:2] == (s, t-s)
            assert min(counters) >= 0 and max(counters) <= t
            records[t, s] = counters
            # Each record and its six disjoint lists have this total size.
            used += copies * (1 + sum(c + 1 for c in counters))
            if s == t:
                if state == obs.DONE:
                    successful[t] = answer
                break
            state, step, term, answer, operation = obs.step(
                state, tuple(c == 0 for c in counters), term, answer, True)
            assert operation in (None, 0, 2, -2, 3, -3, 4, -4)
            assert max(map(abs, step)) <= 1
            counters = tuple(c + v for c, v in zip(counters, step, strict=True))
    assert list(successful) == [10, 24, 41, 61, 84, 110, 139, 171, 206]
    assert list(successful.values()) == [0]*8 + [1]
    assert used <= POPULATION
    return records, used


def check_requests(records):
    incoming = set()
    outgoing = set()
    matches = Counter()
    slot_load = Counter()

    def request(g, source, destination, count, stride, offset, changes):
        # Rank i on the source prefix goes to stride*i + offset in the
        # destination row. Every name uses each source and target row at
        # most once. Different slot labels are separate residue classes.
        assert (g, source) not in outgoing and (g, destination) not in incoming
        outgoing.add((g, source))
        incoming.add((g, destination))
        assert 0 < count <= WIDTH[source[0]]
        assert 0 <= offset < stride
        assert stride*(count-1)+offset < WIDTH[destination[0]]
        if stride > 1:
            slot_load[stride, destination] += count
        for j, delta in changes:
            assert (g, j) in obs.COMPARE and delta in (-1, 0, 1)
            left, right = records[source][j]+1, records[destination][j]+1
            assert right-left == delta
            # Matched suffixes are equal nonempty intervals. Aligning them
            # by translation preserves final flags and successor squares.
            a, b = int(delta < 0), int(delta > 0)
            assert left-a == right-b > 0
            matches[g, j] += count*(left-a)

    signals = Counter()
    for (t, s), counters in records.items():
        copies = WIDTH[t]
        if s < t:
            after = records[t, s+1]
            changes = [(j, after[j]-c) for j, c in enumerate(counters)]
            request(obs.D, (t, s), (t, s+1), copies, 1, 0, changes)
        for g in obs.GENERATORS:
            request(g, (t, s), (t, s), copies, 1, 0, [(obs.S, 0), (obs.U, 0)])
        if s == 0 and t > 0:
            assert WIDTH[t-1] == 4*copies
            for slot, g in enumerate(obs.AGE):
                request(g, (t, s), (t-1, 0), copies, 4, slot, [(obs.U, -1)])
        if t == T:
            # The first 2^s ranks of this row carry the signal.
            signals[s] = 2**s
            assert signals[s] <= copies
            if s < T:
                for slot, g in enumerate(obs.FLOW):
                    request(g, (t, s), (t, s+1), signals[s], 2, slot, [(obs.S, 1)])
    for t in range(T):
        assert slot_load[4, (t, 0)] == WIDTH[t]
    for s in range(1, T+1):
        assert slot_load[2, (T, s)] == signals[s] == 2*signals[s-1]
    assert signals[T] == WIDTH[T] and signals[0] == 1
    assert set(matches) == set(obs.COMPARE)
    assert all(0 < value <= POPULATION for value in matches.values())
    # Each duration-zero root of rank i has a request to point 28*i+d
    # for each d, in any enumeration of records, beads and padding.
    assert len(obs.PAD) == obs.PAD_SIZE == 28
    assert 28*(WIDTH[0]-1)+27 == POPULATION-1
    return len(matches)


def main():
    records, used = build_rows()
    count = check_requests(records)
    print("Duration-age rows", len(records), "comparison families", count)
    print("Records and beads", used)
    print("Unused padding", POPULATION-used)
    print("Population", POPULATION)
    print("One signalled root at duration 206. Mean reward 1/(28*8^206).")


if __name__ == "__main__":
    main()
