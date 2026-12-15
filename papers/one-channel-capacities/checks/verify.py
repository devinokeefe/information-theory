"""Reproduce the finite tests in Parts Vâ€“VI. Use python -I -B -W error checks/verify.py.
No packages are required. These tests do not verify the asymptotic proofs.
"""
import sys
from pathlib import Path
here = str(Path(__file__).resolve().parent)
if here not in sys.path:
    sys.path.insert(0, here)
import pencils
import observable as obs
import witness as wt
if not __debug__:
    raise RuntimeError("Run without -O. The checks require assertions.")

def check_generator():
    generators = wt.both({obs.A: (1, 2, 0), obs.BGEN: (2, 1, 0),
                          obs.C: (1, 0, 2)})
    index = 0
    first = []
    # Includes nonconstant moved and fixed tests 981 and 973.
    for counter, state, term, answer, register in wt.schedule(generators):
        if state != obs.DONE:
            continue
        index += 1
        assert counter[2:] == (index, 0, 0, 0)
        assert answer == wt.interpret(index, generators)
        if index < 10:
            first.append(counter[0])
        if index >= 982:
            break
    assert first == [10, 24, 41, 61, 84, 110, 139, 171, 206]
    assert wt.interpret(973, generators) == (0, 1, 0)
    assert wt.interpret(981, generators) == (1, 1, 1)
    assert wt.interpret(983, generators) == (1, 0, 1)
    print("Counter outputs match direct programs 1 through", index)


def check_model():
    graph = wt.truncation()
    perms = graph.complete()
    n = len(graph.colours)
    for i in range(n):
        assert wt.score_at(i, perms, graph.colours) == (0, 0), i
    print("All local checks pass at each of", n, "truncation vertices")
    # Introduce an illegal terminal signal and a broken list.
    r = graph.levels[0][0][0]
    graph.field(r, obs.SIGNAL, 1)
    assert wt.score_at(r, perms, graph.colours) == (1, 1)
    graph.field(r, obs.SIGNAL, 0)
    a = graph.levels[2][0][1]
    b = graph.lists[a, obs.U][0]
    graph.field(b, obs.FIRST, 0)
    assert wt.score_at(a, perms, graph.colours) == (0, 1)
    graph.field(b, obs.FIRST, 1)
    # Inactivate the second matched bead on a continuation.
    c = graph.levels[2][1][0]
    left, right = graph.lists[c, obs.S]
    graph.field(right, obs.ACTIVE[obs.D, obs.S], 0)
    assert wt.score_at(left, perms, graph.colours) == (0, 1)
    # A single longer history. Its root has no duration packing, and its
    # absent branching signal above the accepting leaf is deliberate.
    solo = wt.Model()
    end = solo.histories(206, {g: (0,) for g in obs.GENERATORS})
    assert len(end) == 1
    solo.field(end[0], obs.SIGNAL, 1)
    q = solo.complete()
    for state, group in enumerate(solo.levels[206]):
        assert wt.score_at(group[0], q, solo.colours) == (0, int(state == 0))
    print("Three corruptions detected and an isolated accepting history checked")


if __name__ == "__main__":
    pencils.verify()
    assert (obs.H, obs.G, obs.R) == (6, 63, 38)
    print("Local rule uses 63 permutations and 38 colour bits.")
    check_generator()
    check_model()
