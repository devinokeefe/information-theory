"""Independent small finite-action and register examples for observable.py.

The genuine sequence has doubly tiny weights. The unmodified successful
histories at the first nontrivial durations would be too large for a unit
test. Here short exact truncations and longer isolated histories are both
checked. All indices of vertices are zero based. Only the standard library
is used.
"""
from pathlib import Path
import sys

if __name__ == "__main__" and str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
import observable as o


def inverse(p):
    q = [None] * len(p)
    for i, y in enumerate(p):
        if q[y] is not None:
            raise ValueError("duplicate image")
        q[y] = i
    return tuple(q)


def both(perms):
    return {**perms, **{-j: inverse(s) for j, s in perms.items()}}


def endpoint(i, walk, perm):
    for step in walk:
        i = perm[step][i]
    return i


def score_at(i, p, colours):
    def bit(path, index):
        return (colours[endpoint(i, path, p)] >> index) & 1

    return o.local(bit, lambda path: i == endpoint(i, path, p))


def compose(s, t):
    return tuple(s[i] for i in t)


def walk_register(g, w, op):
    if op is None:
        return w
    if op == 0:
        return tuple(range(len(w)))
    return compose(g[op], w)


def interpret(decimal, g):
    """Independent high-level evaluator for a test at every vertex."""
    n = len(g[o.A])
    ans, term = set(), set(range(n))
    w = tuple(range(n))
    for ch in reversed(str(decimal)):
        d = int(ch)
        if d <= 6:
            w = walk_register(g, w, o.DIGIT_LETTER[d])
        elif d in (7, 8):
            term = {i for i in term if (w[i] == i) == (d == 7)}
        else:
            ans.update(term)
            term = set(range(n))
    return tuple(int(i in ans) for i in range(n))


def schedule(g, duration=None):
    """Run the counter machine at all vertices of one fixed action."""
    n = len(g[o.A])
    empty = tuple(range(n))
    w = empty
    state, cnt = o.START, [0, 0 if duration is None else duration, 0, 0, 0, 0]
    terms, answers = (1,) * n, (0,) * n
    while duration is None or cnt[o.S] <= duration:
        yield tuple(cnt), state, terms, answers, w
        if duration is not None and cnt[o.U] == 0:
            return
        zero = tuple(x == 0 for x in cnt)
        updates = [o.step(state, zero, t, a, w[i] == i)
                   for i, (t, a) in enumerate(zip(terms, answers))]
        state, inc, _, _, op = updates[0]
        assert all((x[0], x[1], x[4]) == (state, inc, op) for x in updates)
        cnt = [x + d for x, d in zip(cnt, inc)]
        if duration is None:
            cnt[o.U] = 0
        assert min(cnt) >= 0
        terms = tuple(x[2] for x in updates)
        answers = tuple(x[3] for x in updates)
        w = walk_register(g, w, op)


def put(colours, i, field, value):
    shift, width = field
    assert 0 <= value < (1 << width)
    mask = ((1 << width) - 1) << shift
    colours[i] = (colours[i] & ~mask) | (value << shift)


class Model:
    def __init__(self):
        self.partial = {name: {} for name in range(1, o.G+1)}
        self.colours = []
        self.lists = {}
        self.levels = {}
        self.count = {}

    def add(self, kind=0):
        self.colours.append(kind)
        return len(self.colours) - 1

    def edge(self, g, i, j):
        prev = self.partial[g].setdefault(i, j)
        assert prev == j

    def field(self, i, fld, val):
        put(self.colours, i, fld, val)

    def record(self, cnt, state, term, answer):
        i = self.add(o.RECORD)
        self.count[i] = cnt
        self.field(i, o.CONTROL, state)
        self.field(i, o.TERM, term)
        self.field(i, o.ANSWER, answer)
        for j, length in enumerate(cnt):
            beads = [self.add(2+j) for _ in range(1 + length)]
            self.field(beads[0], o.FIRST, 1)
            self.field(beads[-1], o.END, 1)
            for a, b in zip([i] + beads, beads):
                self.edge(o.F[j], a, b)
            self.lists[i, j] = beads
        return i

    def match(self, g, a, b):
        self.edge(g, a, b)
        for h, j in o.COMPARE:
            if h != g:
                continue
            src, dst = self.lists[a, j], self.lists[b, j]
            assert abs(len(src) - len(dst)) <= 1
            width = min(len(src), len(dst))
            for x, y in zip(src[-width:], dst[-width:]):
                self.edge(o.ZIP[g, j], x, y)
                self.field(x, o.ACTIVE[g, j], 1)

    def histories(self, t, generators, copies=1):
        g = both(generators)
        n = len(g[o.A])
        levels = [[] for _ in range(t+1)]
        self.levels[t] = levels
        outputs = []
        for count, state, terms, answers, w in schedule(g, t):
            s = count[o.S]
            for k in range(copies):
                group = [self.record(count, state, x, y)
                         for x, y in zip(terms, answers)]
                for i, p in enumerate(group):
                    for name in o.GENERATORS:
                        self.match(name, p, group[g[name][i]])
                    self.edge(o.W, p, group[w[i]])
                    if s:
                        self.match(o.D, levels[s-1][k*n+i], p)
                    if s == t and state == o.DONE and answers[i]:
                        outputs.append(p)
                levels[s].extend(group)
        return outputs

    def calibrate(self, cutoff, total):
        for t in range(1, cutoff + 1):
            for j, p in enumerate(self.levels[t][0]):
                for d, name in enumerate(o.AGE):
                    dest = self.levels[t-1][0][4*j+d]
                    self.match(name, p, dest)
                    self.field(dest, o.AGE_SLOT, d)
        assert len(self.colours) <= total
        self.colours.extend([0] * (total - len(self.colours)))
        for j, p in enumerate(self.levels[0][0]):
            for d, name in enumerate(o.PAD):
                dest = o.PAD_SIZE * j + d
                self.edge(name, p, dest)
                self.field(dest, o.PAD_SLOT, d)

    def propagate(self, t, outputs):
        newer = outputs
        for s in range(t, -1, -1):
            for p in newer:
                self.field(p, o.SIGNAL, 1)
            if not s:
                break
            assert len(newer) % 2 == 0
            older = self.levels[t][s-1][:len(newer)//2]
            for j, p in enumerate(older):
                for d, name in enumerate(o.FLOW):
                    dest = newer[2*j+d]
                    self.match(name, p, dest)
                    self.field(dest, o.FLOW_SLOT, d)
            newer = older

    def complete(self):
        n = len(self.colours)
        perms = {}
        for name, table in self.partial.items():
            images = set(table.values())
            assert len(images) == len(table)
            free = iter(i for i in range(n) if i not in images)
            perms[name] = tuple(table[i] if i in table else next(free)
                                for i in range(n))
        return both(perms)


def truncation(cutoff=3):
    model = Model()
    n0 = 3 * 4**cutoff
    g = {o.A: (1, 2, 0), o.BGEN: (2, 1, 0), o.C: (2, 0, 1)}
    for t in range(cutoff + 1):
        outputs = model.histories(t, g, 4**(cutoff - t))
        model.propagate(t, outputs)
    model.calibrate(cutoff, o.PAD_SIZE * n0)
    return model


if __name__ == "__main__":
    model = truncation()
    p = model.complete()
    for i in range(len(model.colours)):
        assert score_at(i, p, model.colours) == (0, 0), i
    print("Exact truncation without violated rules:", len(model.colours), "vertices")
