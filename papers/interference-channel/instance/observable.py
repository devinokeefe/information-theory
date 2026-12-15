"""A finite local score on coloured permutation graphs.

The actor has G letter permutations numbered 1,...,G. Paths in this module
are tuples of signed letter numbers in walking order. Negative means inverse.
Each vertex carries R bits, packed little endian in an integer.

All arithmetic, including path discovery, uses Python's standard library.
"""
from itertools import count

# Clock s, remaining u, enumeration J, working X, scratch R, quotient B.
S, U, J, X, SCR, B = range(6)
H = 6
PAD_SIZE = 4 * (H + 1)
PENALTY = 1024

# Sixteen ordinary program states. A transition can change several counters,
# always by at most one each. No branch of the control examines a test bit.
START, COPY, RESTORE, MORE = range(4)
DIV = 4                      # DIV+r for 0 <= r <= 9
MOVE, DONE = 14, 15

# Global permutation names. Each occurrence of a name denotes the same map.
_letter = count(1)
D, A, BGEN, C, W = [next(_letter) for _ in range(5)]
GENERATORS = (A, BGEN, C)
DIGIT_LETTER = (0, A, -A, BGEN, -BGEN, C, -C)
F = tuple(next(_letter) for _ in range(H))
AGE = tuple(next(_letter) for _ in range(4))
FLOW = tuple(next(_letter) for _ in range(2))
PAD = tuple(next(_letter) for _ in range(PAD_SIZE))
COMPARE = (
    [(D, j) for j in range(H)]
    + [(g, j) for g in GENERATORS for j in (S, U)]
    + [(g, U) for g in AGE]
    + [(g, S) for g in FLOW]
)
ZIP = {pair: next(_letter) for pair in COMPARE}
G = next(_letter) - 1

# Vertex fields: integer triples are offset and width, not enumerated tables.
KIND = (0, 3)        # 0 unused, 1 record, 2+j bead for counter j
FIRST = (3, 1)
END = (4, 1)
CONTROL = (5, 4)
TERM = (9, 1)        # conjunction under construction
ANSWER = (10, 1)     # disjunction
SIGNAL = (11, 1)
AGE_SLOT = (12, 2)
FLOW_SLOT = (14, 1)
PAD_SLOT = (15, 5)
ACTIVE = {pair: (20 + i, 1) for i, pair in enumerate(COMPARE)}
R = 20 + len(COMPARE)
RECORD = 1


def step(state, zero, term, answer, fixes):
    """Return (next state, increments, next term, next answer, operation).

    The last entry is None for hold, 0 for reset, or a signed letter for
    left composition. zero[j] says the j-th counter is zero.
    """
    inc = [1, -1, 0, 0, 0, 0]
    operation = None
    if state == START:
        inc[J] = 1
        state, term, answer, operation = COPY, 1, 0, 0
    elif state == COPY:
        if zero[J]:
            state = RESTORE
        else:
            inc[J], inc[X], inc[SCR] = -1, 1, 1
    elif state == RESTORE:
        if zero[SCR]:
            state = MORE
        else:
            inc[SCR], inc[J] = -1, 1
    elif state == MORE:
        state = DONE if zero[X] else DIV
    elif DIV <= state < DIV + 10:
        digit = state - DIV
        if not zero[X]:
            inc[X] = -1
            if digit == 9:
                inc[B] = 1
            state = DIV + (digit + 1) % 10
        else:
            if digit <= 6:
                operation = DIGIT_LETTER[digit]
            elif digit == 7:
                term = int(term and fixes)
            elif digit == 8:
                term = int(term and not fixes)
            else:
                answer, term = int(answer or term), 1
            state = MOVE
    elif state == MOVE:
        if zero[B]:
            state = MORE
        else:
            inc[B], inc[X] = -1, 1
    elif state == DONE:
        state = START
    else:
        raise ValueError("invalid state")
    return state, tuple(inc), term, answer, operation


def reverse(path):
    return tuple(-x for x in reversed(path))


def simplify(path):
    out = []
    for x in path:
        if out and out[-1] == -x:
            out.pop()
        else:
            out.append(x)
    return tuple(out)


def local(bit, fixed):
    """Return (raw reward, violation indicator) at one point.

    bit(path, index) gives a single colour bit. fixed(path) says whether the
    walk returns. All queries are evaluated, even for disabled implications.
    """
    def field(path, desc):
        low, width = desc
        return sum(int(bit(simplify(path), low + j)) << j for j in range(width))

    def equal(left, right):
        return bool(fixed(simplify(left + reverse(right))))

    errors = []

    def require(guard, assertion):
        if guard and not assertion:
            errors.append(1)

    def rec(path):
        return field(path, KIND) == RECORD

    def bead(path, j):
        return field(path, KIND) == 2 + j

    def final(path):
        return bool(field(path, END))

    kind = field((), KIND)
    record = kind == RECORD
    zero = [final((f,)) for f in F]
    for j, f in enumerate(F):
        first_ok = bead((f,), j) & bool(field((f,), FIRST))
        next_ok = bead((f,), j) & (not field((f,), FIRST))
        require(record, first_ok)
        require((kind == j + 2) & (not final(())), next_ok)

    root = record and zero[S]
    terminal = record and zero[U]
    forward = record and not terminal
    state = field((), CONTROL)
    term = field((), TERM)
    answer = field((), ANSWER)
    signal = field((), SIGNAL)
    fixes = equal((W,), ())
    require(root, all(zero[2:]) and (state, term, answer, fixes) == (START, 1, 0, True))
    require(record and not root, rec((-D,)) & (not final((-D, F[U]))))
    new_state, inc, nt, na, op = step(state, zero, term, answer, fixes)
    observed = (field((D,), CONTROL), field((D,), TERM), field((D,), ANSWER))
    require(forward, rec((D,)) & (observed == (new_state, nt, na)))
    images = {None: (W, D), 0: (D,)}
    for code in DIGIT_LETTER[1:]:
        images[code] = (W, D, code)
    for cmd, path in images.items():
        require(forward and op == cmd, equal((D, W), path))
    for g in GENERATORS:
        require(record, rec((g,)))
        require(forward, equal((D, g), (g, D)))

    for i, g in enumerate(AGE):
        require(root and not terminal,
                rec((g,)) & final((g, F[S])) & (field((g,), AGE_SLOT) == i))
    for i, g in enumerate(PAD):
        require(root and terminal, field((g,), PAD_SLOT) == i)
    require(terminal and signal, state == DONE and answer == 1)
    for i, g in enumerate(FLOW):
        require(forward and signal,
                rec((g,)) & bool(field((g,), SIGNAL)) & (field((g,), FLOW_SLOT) == i))

    for g, j in COMPARE:
        pair = (g, j)
        z, f, active = ZIP[pair], F[j], ACTIVE[pair]
        if g == D:
            enabled, change = forward, inc[j]
        elif g in GENERATORS:
            enabled, change = record, 0
        elif g in AGE:
            enabled, change = root and not terminal, -1
        else:
            enabled, change = forward and signal, 1
        require(enabled and change == -1, not zero[j])
        require(enabled and change == 1, not final((g, f)))
        # Query all three possible displacements, keeping the actual guard.
        for delta in (-1, 0, 1):
            a = (f, f) if delta < 0 else (f,)
            b = (g, f, f) if delta > 0 else (g, f)
            require(enabled and change == delta,
                    bool(field(a, active)) & equal(a + (z,), b))

        on = (kind == 2 + j) & bool(field((), active))
        require(on, bead((z,), j) & (final(()) == final((z,))))
        require(on and not final(()),
                bool(field((f,), active)) & equal((f, z), (z, f)))

    return int(root and signal), int(bool(errors))


def query_list():
    """The list of fields to be moved and of walk fixed-point tests."""
    colour, checks = set(), set()

    def bit(path, index):
        if path:
            colour.add((path, index))
        return 0

    def fixed(path):
        if path:
            checks.add(path)
        return True

    local(bit, fixed)
    return tuple(sorted(colour)), tuple(sorted(checks))


COLOURS, WORDS = query_list()


def evaluate(packed, reads, moved):
    """Evaluate the local predicate given its reports, with no graph access."""
    def getbit(path, j):
        return reads[(path, j)] if path else (packed >> j) & 1

    def check(path):
        return True if not path else not moved[path]

    return local(getbit, check)


if __name__ == "__main__":
    print("Counters, permutations and bits of colour:", H, G, R)
    print("Transported colour bits and fixed-point tests:", len(COLOURS), len(WORDS))
    print("Total transmitted steps:", sum(len(p) for p, _ in COLOURS)
          + 3 * sum(map(len, WORDS)))
    print("Maximum path length:", max(map(len, WORDS)))
