"""Assemble and test the thirteen-counter interpreter in interpreter.tex.

Use Python 3.10+ with assertions enabled. Small examples run one counter
step at a time. Decoded runs start after input validation and use arithmetic
shortcuts for loading and reading the program tape. Each simulated instruction
is checked against direct execution of the triples. These finite tests cannot
establish universality or decide arbitrary halting questions.
"""

from itertools import chain, product
from typing import NamedTuple


COUNTERS = "D S T J C P M O A B X0 X1 X2".split()
HALT = "halt"
REJECT = "reject"


class Instruction(NamedTuple):
    """A test has a zero successor and decrements on the other branch.

    Without a zero successor the instruction increments its counter, or
    does nothing if the counter is absent.
    """

    counter: str | None
    successor: str
    zero: str | None = None


def assemble():
    code = {}
    reads = {}
    sizes = []

    def emit(label, counter, successor, zero=None):
        assert label not in code and label != HALT
        code[label] = Instruction(counter, successor, zero)

    def end_block():
        sizes.append(len(code) - sum(sizes))

    def move(label, src, dst, after):
        emit(label, src, label + ".add", after)
        emit(label + ".add", dst, label)

    def copy(label, src, dst, after):
        emit(label, src, label + ".put", label + ".restore")
        emit(label + ".put", dst, label + ".save")
        emit(label + ".save", "C", label)
        move(label + ".restore", "C", src, after)

    def read(label, dst, after):
        reads[label] = (dst, after)
        emit(label, "M", label + ".second", label + ".even")
        emit(label + ".second", "M", label + ".pair", label + ".odd")
        emit(label + ".pair", "C", label)
        emit(label + ".even", dst, label + ".repeat")
        move(label + ".repeat", "C", "M", label)
        move(label + ".odd", "C", "M", after)

    # Test D = 1 and S > 0, restoring S.
    emit("R", "D", "unit", REJECT)
    emit("unit", "D", REJECT, "positive")
    emit("positive", "S", "restore", REJECT)
    emit("restore", "S", "copy_J")
    end_block()

    # Consume S units of T on each of S passes.
    copy("copy_J", "S", "J", "outer")
    emit("outer", "J", "inner", "finish")
    emit("inner", "S", "pay", "restore_S")
    emit("pay", "T", "save", REJECT)
    emit("save", "C", "inner")
    move("restore_S", "C", "S", "outer")
    emit("finish", "T", REJECT, "start")
    emit("start", "P", "fetch")
    end_block()

    # The first test consumes one address unit. Skip the remaining triples.
    emit("fetch", "P", "clear_M", HALT)
    emit("clear_M", "M", "clear_M", "copy_M")
    copy("copy_M", "S", "M", "skip")
    emit("skip", "P", "skip_O", "read_O")
    read("skip_O", "J", "skip_A")
    read("skip_A", "J", "skip_B")
    read("skip_B", "J", "skip")
    read("read_O", "O", "read_A")
    read("read_A", "A", "read_B")
    read("read_B", "B", "dispatch0")
    end_block()

    for opcode in range(6):
        following = f"dispatch{opcode + 1}" if opcode < 5 else REJECT
        action = f"execute{opcode}"
        emit(f"dispatch{opcode}", "O", following, action)
        emit(action, f"X{opcode % 3}", "jump_A", "jump_B" if opcode >= 3 else None)
    end_block()

    for chosen, unused in (("A", "B"), ("B", "A")):
        emit("jump_" + chosen, unused, "jump_" + chosen, "move_" + chosen)
        move("move_" + chosen, chosen, "P", "fetch")
    end_block()

    emit(REJECT, None, REJECT)
    end_block()
    return code, reads, sizes


CODE, READS, SIZES = assemble()
VISITED = set()


def check_counts():
    assert SIZES == [4, 13, 8 + 6 * 8, 12, 6, 1]
    assert len(CODE) == 92 and len(READS) == 6
    assert CODE[REJECT] == Instruction(None, REJECT)
    assert {ins.counter for ins in CODE.values()} == set(COUNTERS) | {None}
    edges = set()
    for label, ins in CODE.items():
        assert (ins.counter is None) == (label == REJECT)
        edges.add((label, ins.successor))
        if ins.zero is not None:
            assert ins.zero != ins.successor
            edges.add((label, ins.zero))
    assert {target for _, target in edges} == (set(CODE) - {"R"}) | {HALT}
    tests = sum(ins.zero is not None for ins in CODE.values())
    p, t, b = len(CODE) + 2, len(edges), len(COUNTERS)  # Add halt and Y.
    assert (tests, p, t, b) == (52, 94, 144, 13)
    assert t == len(CODE) + tests

    # Each transition has two edges. The two readout rows have L(a+1) each.
    a, L = 3, 6
    row_edges = 2 * t + 2 * L * (a + 1)
    n = 4 + 4 * p + 20 * b + 12 * row_edges
    budget = 840 + 4 * 102 + 24 * 200
    assert n == 840 + 4 * p + 24 * t == 4672
    assert p <= 102 and t <= 200 and n <= budget == 6048
    print(f"{len(CODE)} nonhalting instructions, {tests} tests, p = {p}, t = {t}")
    print(f"{row_edges} row edges, {n} classical variables, bound {budget}")
    return edges


def registers(**values):
    assert values.keys() <= set(COUNTERS) and all(x >= 0 for x in values.values())
    return dict.fromkeys(COUNTERS, 0) | values


def run(c, pc, stops, limit, *, decoded=False):
    """Execute at least one step. Exhausting the budget is always a test failure."""
    for _ in range(limit):
        if decoded and pc == "clear_M":
            assert c["C"] == 0
            c["M"] = c["S"]
            pc = "skip"
        elif decoded and pc in READS:
            m = c["M"]
            assert c["C"] == 0 and m > 0
            dst, pc = READS[pc]
            head = (m & -m).bit_length() - 1
            c[dst] += head
            c["M"] = m >> (head + 1)
        else:
            reg, target, zero = CODE[pc]
            if zero is not None:
                if c[reg]:
                    c[reg] -= 1
                else:
                    target = zero
            elif reg is not None:
                c[reg] += 1
            VISITED.add((pc, target))
            pc = target
        if pc in stops:
            return pc
    raise AssertionError(f"Step budget exhausted at {pc}")


def check_macros():
    # Compare both tape shortcuts to the actual instructions on small inputs.
    for s, m in product(range(1, 17), range(17)):
        for decoded in (False, True):
            c = registers(S=s, M=m, P=2, J=7)
            run(c, "clear_M", {"skip"}, 128, decoded=decoded)
            assert c == registers(S=s, M=s, P=2, J=7)
    for label, (dst, after) in READS.items():
        for head, tail in product(range(6), range(8)):
            before = registers(M=(2 * tail + 1) << head, P=2)
            before[dst] = 3
            expected = before | {"M": tail, dst: 3 + head}
            for decoded in (False, True):
                c = before.copy()
                run(c, label, {after}, 4096, decoded=decoded)
                assert c == expected
        # With no field left the first test finds zero on every pass.
        c = registers()
        for count in range(1, 4):
            run(c, label, {label}, 3)
            assert c == registers(**{dst: count})

    for d, s, t in product(range(3), range(9), range(82)):
        c = registers(D=d, S=s, T=t)
        stop = run(c, "R", {REJECT, "fetch"}, 1024)
        if d == 1 and s > 0 and t == s * s:
            assert stop == "fetch" and c == registers(S=s, P=1)
        else:
            assert stop == REJECT
            before = c.copy()
            run(c, REJECT, {REJECT}, 1)
            assert c == before


def encode(program):
    tape = 0
    for field in reversed(tuple(chain.from_iterable(program))):
        tape = (2 * tape + 1) << field
    return tape


def compare(program, steps, *, decoded=False):
    """Compare the registers at every return to fetch with a three-counter run."""
    s = encode(program)
    if decoded:
        c = registers(S=s, P=1)
    else:
        assert 0 < s <= 448
        c = registers(D=1, S=s, T=s * s)
        run(c, "R", {"fetch"}, 1_500_000)
        assert c == registers(S=s, P=1)
    x, address, ignored = [0, 0, 0], 1, 0
    for _ in range(steps):
        stop = run(c, "fetch", {HALT, REJECT, "fetch"}, 40_000, decoded=decoded)
        if address == 0:
            assert stop == HALT
            return HALT, x
        opcode, u, v = program[address - 1]
        if opcode > 5:
            assert stop == REJECT
            return REJECT, x
        assert stop == "fetch"
        ignored += sum(map(sum, program[: address - 1]))
        remainder = encode(program[address:])
        if opcode < 3:
            x[opcode] += 1
            address = u
        elif x[opcode - 3] == 0:
            address = v
        else:
            x[opcode - 3] -= 1
            address = u
        assert c == registers(
            S=s, J=ignored, P=address, M=remainder, X0=x[0], X1=x[1], X2=x[2]
        )
    return "running", x


def verify():
    edges = check_counts()
    VISITED.clear()
    check_macros()
    assert compare([(0, 0, 0)], 2) == (HALT, [1, 0, 0])
    assert compare([(3, 0, 0)], 2) == (HALT, [0, 0, 0])
    assert compare([(0, 2, 0), (0, 0, 0)], 3) == (HALT, [2, 0, 0])
    assert compare([(6, 0, 0)], 1) == (REJECT, [0, 0, 0])
    assert compare([(0, 1, 0)], 8) == ("running", [8, 0, 0])

    # An incomplete triple reaches an empty field. Unused data are harmless.
    c = registers(D=1, S=1, T=1)
    run(c, "R", {"read_A"}, 128)
    assert c["M"] == 0
    c = registers(D=1, S=15, T=225)  # Four zero fields, only three read.
    run(c, "R", {HALT}, 4096)
    assert c == registers(S=15, M=1, X0=1)

    # Zero, increment, positive decrement and increment leave each counter
    # equal to one, testing both branches of all three simulated decrements.
    large = [
        (3, 1, 2), (0, 3, 1), (3, 4, 0), (0, 5, 1),
        (4, 1, 6), (1, 7, 1), (4, 8, 0), (1, 9, 1),
        (5, 1, 10), (2, 11, 1), (5, 12, 0), (2, 0, 1),
    ]
    assert compare(large, 13, decoded=True) == (HALT, [1, 1, 1])
    # Address 4 decrements once, revisits itself and jumps back to 3.
    # The invalid opcode at address 2 is skipped on every pass.
    backward = [(0, 4, 0), (6, 0, 0), (1, 0, 0), (3, 4, 3)]
    assert compare(backward, 5, decoded=True) == (HALT, [0, 1, 0])

    # All one- and two-triple programs with legal opcodes and addresses.
    # A run still active after eight fetches is just a matching prefix.
    checked = 0
    for length in (1, 2):
        addresses = range(length + 1)
        triples = product(range(6), addresses, addresses)
        for program in product(triples, repeat=length):
            compare(program, 8, decoded=True)
            checked += 1
    assert checked == 2940
    assert VISITED == edges, edges - VISITED
    print(f"All {len(edges)} transitions exercised across runs and macro tests.")
    bits = encode(large).bit_length()
    print(f"Decoded runs matched the {bits}-bit program and the backward jump.")
    print(f"Matched {checked} short programs for up to eight decoded fetches each.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions")
    verify()
