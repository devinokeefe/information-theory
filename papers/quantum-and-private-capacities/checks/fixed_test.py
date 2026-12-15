"""Lazy finite Boolean subgroup test in Appendix A.

Calling fixed_test() returns a coroutine. Advance it once with next. For
each signed walk w that is yielded, send in the bit 1 if w moves the point
or 0 if it fixes the point. The Boolean result is StopIteration.value.
The list of queries does not depend on the replies. It includes duplicated
tests. Support is finite, but the entire fixed test is extremely large.

Each walk is a tuple in walking order. Letters are positive integers starting
with 1. A negative sign inverts a letter. The final alphabet has three letters.
No evaluation of a halting oracle or of an infinite supremum is used.
"""
from pathlib import Path
import sys

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
import observable as o

M = o.G + o.R
K = o.PENALTY + 1
NAMES = M + 2


def data_words():
    """Order of the queries for the rescaled 101-generator table."""
    for b in range(o.R):
        yield (o.G + b + 1,)
    for w, b in o.COLOURS:
        yield w + (o.G+b+1,) + o.reverse(w)
    yield from o.WORDS


DATA = tuple(data_words())


def numerator(moved):
    """Rescaled local score times 1025, before the cycle construction."""
    it = iter(moved)
    colour = sum((1-int(next(it))) << i for i in range(o.R))
    reads = {p: 1-int(next(it)) for p in o.COLOURS}
    moved = {w: int(next(it)) for w in o.WORDS}
    z, bad = o.evaluate(colour, reads, moved)
    return z + o.PENALTY*(1-bad)


def cycles(words, number, names, denominator):
    """Implement the Boolean cycle marking construction, returning a bit."""
    r, d = names + 1, names + 2
    good = True
    marks, values = [], []
    for j in range(denominator):
        left, right = (r,)*j, (-r,)*j
        good &= bool((yield left+(r,))) == (j+1 < denominator)
        if not (yield left+(d,)+right):
            marks.append(j)
        bits = []
        for w in words:
            bits.append((yield left+w+right))
        values.append(number(bits))
    return bool(good and len(marks) == 1 and len(set(values)) == 1
                and (-marks[0]) % denominator < values[0])


def compress(script, names):
    """Eligibility at the origin and after every simulated step."""
    def eligible(v):
        ok = True
        for j in range(names):
            t = v + (1,)*j
            ok &= bool((yield t + (3,) + o.reverse(t))) == (j != 0)
        return ok

    valid = yield from eligible(())
    w = next(script)
    while True:
        v = ()
        for g in w:
            j = abs(g)-1
            v += (1,)*j + ((2 if g>0 else -2),) + (-1,)*j
            valid &= (yield from eligible(v))
        bit = yield v
        try:
            w = script.send(bit)
        except StopIteration as result:
            return bool(valid and result.value)


def fixed_test():
    """Return a fresh coroutine for the fixed three-generator predicate."""
    return compress(cycles(DATA, numerator, M, K), NAMES)


def query_counts():
    """Count the queries without expanding their words."""
    data_steps = sum(map(len, DATA))
    count = K * (2+len(DATA))
    outer_steps = sum((j+1) + (2*j+1) + 2*j*len(DATA) + data_steps
                      for j in range(K))
    return count, outer_steps, count + (1+outer_steps)*NAMES


def run(script, moved):
    """Evaluate any one of these finite programs with a movement oracle."""
    try:
        w = next(script)
        while True:
            w = script.send(moved(w))
    except StopIteration as answer:
        return bool(answer.value)


def check():
    """End-to-end small cycle and eligible-slice examples plus exact counts."""
    assert (o.G, o.R, M, K, NAMES) == (63, 38, 101, 1025, 103)
    # All original colours zero. Original permutations are identity.
    replies = [int(any(abs(l)>o.G for l in w)) for w in DATA]
    assert numerator(replies) == 1024
    # All colour bits one encode a type-7 bead. Its final flag is one
    # and the signed local score can be compared to direct evaluation.
    assert numerator([0]*len(DATA)) == (
        lambda z,bad:z + 1024*(1-bad))(*o.local(lambda path,j:1, lambda w:True))
    # Two old points. Generator 1 toggles the point. The numerator is 2/3
    # on movement and 1/3 on fixation. Cover all slices and both inverses.
    for toggle in (True, False):
        result = 0
        names = 3
        for anchor in range(names):
            for layer in range(3):
                def moved(w):
                    x, k, y, d, a = (0,layer,0,0,anchor)
                    for g in w:
                        s = 1 if g > 0 else -1
                        if abs(g) == 1:
                            a = (a+s) % names
                        elif abs(g) == 3:
                            y ^= int(a != 0)
                        elif a == 0:
                            x ^= int(toggle)
                        elif a == 1:
                            k = (k+s) % 3
                        else:
                            d ^= int(k != 0)
                    return int((x,k,y,d,a)!=(0,layer,0,0,anchor))

                def num(bits):
                    assert len(bits) == 2
                    return 1 + int(bool(bits[0]) and bool(bits[1]))

                program = compress(cycles(((1,),(-1,)), num, 1, 3), names)
                result += int(run(program, moved))
        assert result == (2 if toggle else 1)
    # Test the prefix of the actual finite query list.
    it = fixed_test()
    assert next(it) == (3,)
    for j in range(1, NAMES):
        assert it.send(int(j > 1)) == (1,)*j+(3,)+(-1,)*j
    it.close()
    assert len(DATA) == 474
    assert query_counts() == (487900, 500675600, 51570074803)
    print("Universal source: 63 names + 38 colours + 2 cycle names -> 3")
    print("Cycle queries, outer steps, final movement queries:", *query_counts())
    print("Small end-to-end compression and cycle witnesses passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O. Assertions are part of these checks.")
    check()
