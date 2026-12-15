"""Cross-check the six-counter program against direct decimal commands."""
import observable as o

IDENTITY = tuple(range(5))
PERMS = ((0, 2, 3, 4, 1), (3, 2, 1, 0, 4), (1, 2, 3, 4, 0))
DIRECT = {}
for index, perm in enumerate(PERMS):
    DIRECT[2*index+1] = perm
    DIRECT[2*index+2] = tuple(perm.index(k) for k in IDENTITY)


def by_digits(j, start):
    """Interpret a decimal word on one point, without a counter program."""
    y, conjunction, disjunction = start, True, False
    for symbol in reversed(str(j)):
        if symbol == "0":
            y = start
        elif symbol == "7":
            conjunction = conjunction and (y == start)
        elif symbol == "8":
            conjunction = conjunction and (y != start)
        elif symbol == "9":
            disjunction = disjunction or conjunction
            conjunction = True
        else:
            y = DIRECT[int(symbol)][y]
    return y, conjunction, disjunction


def one_run(j, start):
    """Run one integer, including its START command. Stop on entry to DONE."""
    budget = 10*j+100
    counters = (0, budget, j-1, 0, 0, 0)
    # Deliberately stale register and bits to check initialization.
    y, term, answer = (start+1) % len(IDENTITY), 0, 1
    control = o.START
    for tick in range(1, budget+1):
        zero = tuple(x == 0 for x in counters)
        control, delta, term, answer, cmd = o.step(control, zero, term, answer, y == start)
        counters = tuple(x+d for x, d in zip(counters, delta, strict=True))
        assert min(counters) >= 0 and counters[:2] == (tick, budget-tick)
        if cmd == 0:
            y = start
        elif cmd is not None:
            perm = PERMS[abs(cmd)-2]
            y = perm[y] if cmd > 0 else perm.index(y)
        if control == o.DONE:
            assert counters[2:] == (j, 0, 0, 0)
            assert (y, term, answer) == by_digits(j, start)
            nxt = o.step(control, tuple(x == 0 for x in counters), term, answer, y == start)
            assert nxt == (o.START, (1, -1, 0, 0, 0, 0), term, answer, None)
            return tick
    raise AssertionError("No DONE state in test budget")


def check():
    completion = []
    cases = list(range(1, 100)) + list(range(970, 990)) + [9719, 9801]
    for j in cases:
        durations = {one_run(j, x) for x in IDENTITY}
        assert len(durations) == 1
        if j <= 9:
            completion.append((completion[-1]+1 if completion else 0) + durations.pop())
    assert completion == [10, 24, 41, 61, 84, 110, 139, 171, 206]
    print("First nine completion times:", *completion)
    print("Decimal-command comparisons:", len(cases)*len(IDENTITY))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O. Assertions are part of these checks.")
    check()
