"""A 13-counter recognizer and arithmetic checks for the fixed cutoff.

Only standard Python integer and rational arithmetic is used. With
assertions enabled run python -B interpreter.py. To print the complete
transition list pass --list. No data files are needed.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb
import sys

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

P, C, D, N, B, W, R, O, U, V, X, Y, Z = range(13)
NAMES = "PCDNBWROUVXYZ"
REJ = 79


def build():
    # Entry is at 1. Halt is 0. D is the test/decrement opcode and I is
    # increment. J is no-operation. Positive branch comes first.
    entries = {}

    def test(addr, c, pos, zero):
        assert addr not in entries
        entries[addr] = ("D", c, pos, zero)

    def inc(addr, c, jump):
        assert addr not in entries
        entries[addr] = ("I", c, jump)

    def nop(addr, jump):
        assert addr not in entries
        entries[addr] = ("J", None, jump)

    # Check the first input equals one and the third equals the square
    # of the second. Move the code to B and initialize P.
    test(1, P, 2, REJ)
    test(2, P, REJ, 3)
    test(3, C, 4, 6)
    inc(4, N, 5)
    inc(5, B, 3)
    test(6, N, 7, 12)
    test(7, B, 8, 10)
    test(8, D, 9, REJ)
    inc(9, C, 7)
    test(10, C, 11, 6)
    inc(11, B, 10)
    test(12, D, REJ, 13)
    inc(13, P, 80)

    # Halt at P=0. Otherwise copy B to W, restore B and form 3(P-1).
    test(14, P, 15, 0)
    test(15, B, 16, 18)
    inc(16, C, 17)
    inc(17, W, 15)
    test(18, C, 19, 20)
    inc(19, B, 18)
    test(20, P, 21, 24)
    inc(21, N, 22)
    inc(22, N, 23)
    inc(23, N, 20)
    test(24, N, 25, 33)

    # Pop one 2^w(2r+1) field, divide by two repeatedly. After each
    # complete even division increment dest if present. Leave r in W.
    def pop(start, dest, jump):
        i = start
        restore = i+4+int(dest is not None)
        test(i, W, i+1, REJ)
        test(i+1, W, i+2, restore+2)
        inc(i+2, R, i+3)
        test(i+3, W, i+1, i+4)
        if dest is not None:
            inc(i+4, dest, restore)
        test(restore, R, restore+1, i)
        inc(restore+1, W, restore)
        test(restore+2, R, restore+3, jump)
        inc(restore+3, W, restore+2)

    pop(25, None, 24)
    pop(33, O, 42)
    pop(42, U, 51)
    pop(51, V, 60)
    test(60, W, 60, 61)
    for op in range(6):
        test(61+op, O, 62+op if op < 5 else REJ, 67+op)
    for i in range(3):
        inc(67+i, X+i, 73)
        test(70+i, X+i, 73, 76)
    test(73, V, 73, 74)
    test(74, U, 75, 80)
    inc(75, P, 74)
    test(76, U, 76, 77)
    test(77, V, 78, 80)
    inc(78, P, 77)
    nop(79, 79)
    # Reachable invariant checks and timing padding to the exact counts.
    for a, c in enumerate([D, N, W, R, O], 80):
        test(a, c, REJ, a+1)
    for a in range(85, 93):
        nop(a, a+1 if a != 92 else 14)
    return entries


PROGRAM = build()


def run(initial, start=1, limit=2000000, prefix=25):
    regs = list(initial) + [0]*(13-len(initial))
    pc, steps = start, 0
    fetches = []
    seen = set()
    while pc not in (0, REJ):
        if steps >= limit:
            raise RuntimeError((pc, regs, steps))
        if pc == 14:
            assert not any(regs[i] for i in (C, D, N, W, R, O, U, V))
            fetch = (regs[P], *regs[X:Z+1])
            fetches.append(fetch)
            if fetch in seen:
                return "cycle", steps, fetches
            seen.add(fetch)
            if len(fetches) == prefix and fetch[0]:
                return "prefix", steps, fetches
        op, c, *jump = PROGRAM[pc]
        if op == "J":
            pc = jump[0]
        elif op == "I":
            regs[c] += 1
            pc = jump[0]
        elif regs[c] == 0:
            pc = jump[1]
        else:
            regs[c] -= 1
            pc = jump[0]
        steps += 1
    return ("halt" if pc == 0 else "reject"), steps, fetches


def encode(fields):
    code = 0
    for field in reversed(fields):
        code = (2*code+1) << field
    return code


def reference(code):
    # A separate specification evaluator based on the low bit.
    address, counters = 1, [0, 0, 0]
    fetches, seen = [], set()
    for _ in range(25):
        event = (address, *counters)
        fetches.append(event)
        if address == 0:
            return "halt", fetches
        if event in seen:
            return "cycle", fetches
        seen.add(event)
        if len(fetches) == 25:
            return "prefix", fetches
        tail = code
        fields = []
        for _ in range(3*address):
            if not tail:
                return "reject", fetches
            field = (tail & -tail).bit_length()-1
            fields.append(field)
            tail >>= field+1
        op, u, v = fields[-3:]
        if op >= 6:
            return "reject", fetches
        idx = op % 3
        if op < 3:
            counters[idx] += 1
            address = u
        elif counters[idx]:
            counters[idx] -= 1
            address = u
        else:
            address = v
    raise AssertionError("fetch limit")


def check_counts():
    assert set(PROGRAM) == set(range(1, 93))
    assert all(j == 0 or 2 <= j <= 92 for ins in PROGRAM.values() for j in ins[2:])
    assert all(ins[1] in range(13) for ins in PROGRAM.values() if ins[0] != "J")
    kinds = Counter(i[0] for i in PROGRAM.values())
    tests = kinds["D"]
    t = sum(len(ins)-2 for ins in PROGRAM.values())
    assert tests == 52 and t == 144
    p = len(PROGRAM)+2
    a, b, L = 3, 13, 6
    # Enumerate occurrences instead of just inserting the formula for q.
    row_sizes = [(2, 1)]*t + [(L, a+1), (a+1, L)]
    edges = [(i, u, v) for i, (m, n) in enumerate(row_sizes)
             for u, v in product(range(m), range(n))]
    q = len(edges)
    variables = set()
    horizontal = [(0, 1), (1, 0), (2, 3), (3, 2)]
    vertical = [(0, 2), (2, 0), (1, 3), (3, 1)]
    for i in range(4):
        variables.add(("carrier", i))
        variables.update(("mask", i, letter) for letter in range(p))
        variables.update(("test", i, c, h, w) for c, h, w in
                         product(range(b), range(2), range(2)))
    variables.update(("shift", c, pr) for c, pr in product(range(b), vertical))
    variables.update(("edge", e, pr, w) for e, pr, w in
                     product(edges, horizontal, "GVJ"))
    assert (p, q, len(variables)) == (94, 336, 4672)
    cutoff = 4+4*102+20*b+12*(2*200+2*L*(a+1))
    assert (cutoff, cutoff+2) == (6048, 6050)
    D0, E0 = 1024*(a+1)*b, 64*L*(a+1)*b
    assert D0 == 53248 and E0 == 19968
    assert Q(14*E0, L)+16*b+2 <= D0
    print("instruction counts", dict(kinds))
    print("t, p, q, variables, padded variables, relation arity",
          t, p, q, len(variables), cutoff, cutoff+2)
    print("D, E, 14E/L+16b+2", D0, E0, Q(14*E0, L)+16*b+2)


def check_semantics():
    counts = Counter()
    for s in range(101):
        bad = [(0, s, s*s), (2, s, s*s), (1, s, s*s+1)]
        if s:
            bad.append((1, s, s*s-1))
        for wrong in bad:
            assert run(wrong)[0] == "reject"
            counts["bad tuple"] += 1
        status, events = reference(s)
        out, _, actual = run((1, s, s*s))
        assert (out, actual) == (status, events), (s, out, status, actual, events)
        counts["full tuples"] += 1
    # Start at the validated fetch invariant for larger code values.
    def fetch_check(s):
        status, events = reference(s)
        out, _, actual = run((1, 0, 0, 0, s), start=80)
        assert (out, actual) == (status, events), (s, out, status, actual, events)
        counts["fetch cases"] += 1
    for op, u, v in product(range(8), range(3), range(3)):
        fetch_check(encode((op, u, v)))
    for op in range(3):
        # A later test in the same simulated register must take its
        # positive branch and, after decrement, return to zero.
        fetch_check(encode((op, 2, 0, 3+op, 0, 1)))
        fetch_check(encode((op, 2, 0, 3+op, 1, 0)))
    for fields in ((), (3,), (0, 0), (0, 0, 0, 7), (3, 0, 2, 0)):
        fetch_check(encode(fields))
    print("tested invalid input tuples, full input tuples, additional fetch cases",
          counts["bad tuple"], counts["full tuples"], counts["fetch cases"])


def witness_numbers():
    # Code seven has a single triple (0,0,0). Check all the multinomial
    # source counts and the witness ratio with the actual execution time.
    k = encode((0, 0, 0))
    assert k == 7
    g = (1, k, k*k)
    status, T, fetches = run(g)
    assert status == "halt" and fetches == [(1, 0, 0, 0), (0, 1, 0, 0)]
    m, L = sum(g), 6
    def multi(x, y, z):
        return comb(x+y+z, x)*comb(y+z, y)
    values = {}
    for f in product(*(range(j+1) for j in g)):
        values[f] = L**sum(f)*multi(*(j-i for i, j in zip(f, g)))
    for f, w in values.items():
        next_sum = sum(values.get(tuple(u+int(i == c) for i, u in enumerate(f)), 0)
                       for c in range(3))
        assert L*w == next_sum+int(f == g)*L**(m+1)
    readouts = [2*values[tuple(int(i == j) for i in range(3))] for j in range(3)]
    defect = (1-k*k)*readouts[0]+2*k*readouts[1]-readouts[2]
    assert defect == readouts[0] == Q(2*L*multi(*g), m)
    lanes = sum(values.values())+(2**(T+1)-1)*L**(m+1)
    scale = (m+T+3)**13
    ak = Q(m*L**m*2**T, multi(*g))
    ratio = Q(4*lanes*scale, defect)
    assert ak <= ratio <= 6*scale*ak
    print("code, m, T, readouts, P_k", k, m, T, readouts, defect)
    print("exact a_7", ak)
    print("two joint-rank ratio bounds verified")


if __name__ == "__main__":
    if "--list" in sys.argv:
        for addr in sorted(PROGRAM):
            op, c, *jump = PROGRAM[addr]
            print(addr, op, NAMES[c] if c is not None else "-", *jump)
    else:
        check_counts()
        check_semantics()
        witness_numbers()
