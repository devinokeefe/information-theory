#!/usr/bin/env python3
"""Integer Shannon certificates for a two-counter, two-extension-depth instance.

Run with Python 3.9 or later. No input files, optimizer, or external packages.
Entropy coordinates are frozensets of variable names. DEL stands for the
whole nonnegative sum delta. All equality checks survive Python -O.
"""

from collections import Counter
from dataclasses import dataclass
from itertools import product


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def variables(*items):
    out = set()
    for x in items:
        if isinstance(x, str):
            out.add(x)
        else:
            out.update(x)
    return frozenset(out)


class Form(dict):
    """Sparse integer linear combination of joint entropies."""
    def __add__(self, other):
        result = Form(self)
        for k, v in other.items():
            result[k] = result.get(k, 0) + v
            if not result[k]:
                del result[k]
        return result

    def __sub__(self, other):
        return self + (-1)*other

    def __rmul__(self, n):
        require(isinstance(n, int), n)
        return Form((k, n*v) for k, v in self.items() if n*v)


def total(forms):
    return sum(forms, Form())


def joint(s):
    return Form({s: 1}) if s else Form()


def H(a, c=()):
    """Nonnegative classical conditional entropy."""
    return joint(variables(a, c)) - joint(variables(c))


def I(a, b, c=()):
    """Nonnegative classical conditional mutual information."""
    return H(a, c) - H(a, variables(b, c))


def reduced(a, small, large):
    """H(a|small) - H(a|large) by conditioning."""
    require(variables(small) <= variables(large), 'conditioning inclusion')
    return I(a, variables(large)-variables(small), small)


def subadd(groups, given=()):
    """Sum of H(group|given) minus joint conditional entropy."""
    before = variables(given)
    proof = Form()
    for g in groups:
        proof += reduced(g, given, before)
        before = variables(before, g)
    return proof


def same(name, lhs, rhs):
    diff = lhs - rhs
    if diff:
        raise ValueError((name, 'coefficient mismatch', len(diff), next(iter(diff.items()))))


DEL = Form({None: 1})  # symbolic coefficient, expanded via the compiler below
B, A, L = 2, 2, 4
E = 64*L*(A+1)*B
counters = (1, 2)
sites = (1, 2, 3, 4)
letters = 'RITDNHY'
origin = (0, 0)


def add(f, d):
    return tuple(x+y for x, y in zip(f, d))


def difference(target, source):
    return tuple(t-s for t, s in zip(target, source))


def unit(c):
    return (int(c == 1), int(c == 2))


def other(i):
    return (2, 1, 4, 3)[i-1]


def vertical(i):
    return (3, 4, 1, 2)[i-1]


@dataclass(frozen=True)
class Slot:
    letter: str
    offset: tuple = origin
    guard: tuple = ()

    def grade(self, f):
        return add(f, self.offset)

    def enabled(self, f):
        if not self.guard:
            return True
        op, c = self.guard
        return (self.grade(f)[c-1] == 0) == (op == 'U')


@dataclass(frozen=True)
class Row:
    name: str
    src: tuple
    dst: tuple

    def edge(self, p, q):
        return f'{self.name}.{p}.{q}'

    def incoming(self, q):
        return [self.edge(p, q) for p in range(len(self.src))]

    def outgoing(self, p):
        return [self.edge(p, q) for q in range(len(self.dst))]


def machine(name, p, q, d=origin, guard=()):
    return Row(name, (Slot(p, origin, guard),)*2, (Slot(q, d),))


ys = (Slot('Y'),)*L
right = (Slot('Y', (1, 0)), Slot('Y', (0, 1)), Slot('R'))
reverse = tuple(Slot('Y', unit(c), ('W', c)) for c in counters) + (Slot('R'),)
rows = (
    machine('inc1', 'R', 'I', (1, 0)),
    machine('inc2', 'I', 'T', (0, 1)),
    machine('zero1', 'T', 'D', guard=('U', 1)),
    machine('dec1', 'T', 'T', (-1, 0), ('W', 1)),
    machine('zero2', 'D', 'N', guard=('U', 2)),
    machine('dec2', 'D', 'D', (0, -1), ('W', 2)),
    machine('nop', 'N', 'H'),
    Row('forward', ys, right),
    Row('reverse', reverse, ys),
)
edges = {row.edge(p, q): difference(t.offset, s.offset) for row in rows
         for p, s in enumerate(row.src) for q, t in enumerate(row.dst)}
require(len(edges) == 2*7+2*L*(A+1), 'edge count')


def X(i): return f'X{i}'
def mask(p, i): return f'{p}:{i}'
def test(op, c, k, i): return f'{op}{c}{k}:{i}'
def shift(c, i): return f'L{c}:{i}'  # directed vertical(i) -> i
def G(e, i): return f'G:{e}:{i}'     # directed i -> other(i)
def V(e, i): return f'V:{e}:{i}'
def J(e, i): return f'J:{e}:{i}'     # belongs to target other(i)


def F(s, i):
    data = [mask(s.letter, i)]
    if s.guard:
        op, c = s.guard
        data.append(test(op, c, 0, i))
    return variables(data)


def arrivals(row, q, i, omit=None):
    return variables([J(e, i) for e in row.incoming(q) if e != omit])


def edge_tuple(row, e, q, i):
    j = other(i)
    return variables(mask(row.dst[q].letter, j), arrivals(row, q, i, e),
                     [test('W', c, 0, j) for c in counters if edges[e][c-1] == 1])


def bundle_parents(i):
    out = {}
    for k in (i, other(i)):
        for c, op, u in product(counters, 'UW', (0, 1)):
            out[test(op, c, u, k)] = variables(X(k))
        for e in edges:
            out[G(e, k)] = variables(X(i), X(other(i)))
    return out


def bundle(i):
    return variables(X(i), X(other(i)), bundle_parents(i))


def compiler():
    """Original delta summands, including distinct source and target slots."""
    carriers = [X(i) for i in sites]
    yield subadd(carriers)
    for i in sites:
        j, m = other(i), vertical(i)
        for p in letters:
            yield H(mask(p, i), X(i))
        for c in counters:
            l = shift(c, i)
            yield H(l, variables(X(m), X(i)))
            yield I(l, X(i))
            yield H(X(m), variables(l, X(i)))
            for op in 'UW':
                for u in (0, 1):
                    yield H(test(op, c, u, i), X(i))
                old, new = test(op, c, 1, i), test(op, c, 0, m)
                yield H(new, variables(old, l))
                yield H(old, variables(new, l))
        for e, ds in edges.items():
            g = G(e, i)
            yield H(V(e, i), X(i))
            yield H(J(e, i), X(j))
            yield H(g, variables(X(i), X(j)))
            yield I(g, X(i))
            yield H(V(e, i), variables(X(j), g))
            for c, op in product(counters, 'UW'):
                d = ds[c-1]
                u = max(0, -d)
                yield H(test(op, c, u+d, j), variables(test(op, c, u, i), g))
            for c in counters:
                yield H(G(e, m), variables(g, shift(c, i), shift(c, j)))
        for row in rows:
            for p, s in enumerate(row.src):
                vs = [V(e, i) for e in row.outgoing(p)]
                yield H(X(i), variables(F(s, i), vs))
                for q in range(len(row.dst)):
                    e = row.edge(p, q)
                    yield H(edge_tuple(row, e, q, i), variables(F(s, i), G(e, i)))
            for q, t in enumerate(row.dst):
                yield H(X(j), variables(mask(t.letter, j), arrivals(row, q, i)))


terms = list(compiler())
inventory = Counter(frozenset(t.items()) for t in terms)
root = variables(*(s for t in terms for s in t))
require(len(root) == 4+4*len(letters)+20*B+12*len(edges), 'variable count')



# Each local map embeds an original marginal in the extended variable list.
# A depth-d draw keeps exactly its old bundle fixed and adds new variables.
@dataclass
class Draw:
    c: int
    d: int
    i: int
    old: frozenset
    past: frozenset
    names: dict
    shifts: frozenset


paths = {}
draws = []
history = root
for depth, counter in product((1, 2), counters):
    old_site = 1 if depth == 1 else 3
    prev = None if depth == 1 else paths[counter, depth-1]
    names = {v: v if prev is None else prev.names[v] for v in bundle(old_site)}
    old = variables(names.values())
    fresh = variables(bundle(vertical(old_site)),
                      [shift(counter, k) for k in (old_site, other(old_site))])
    names.update({v: f'{counter}.{depth}/{v}' for v in fresh})
    new = variables(names[v] for v in fresh)
    require(old <= history and not new & history, 'copy freshness')
    require(len(set(names.values())) == len(names), 'injective marginal')
    ls = variables(names[shift(counter, k)] for k in (old_site, other(old_site)))
    item = Draw(counter, depth, old_site, old, history, names, ls)
    draws.append(item)
    paths[counter, depth] = item
    history |= new


def ls(r):
    return variables(*(d.shifts for d in draws if d.d <= r))


def rename(t, context):
    if context is None:
        return t
    return Form((variables(context.names[v] for v in s), n) for s, n in t.items())


def payment(context, *losses):
    """delta - sum(losses), with no summand paid twice from the same delta."""
    required = Counter(frozenset(t.items()) for t in losses)
    missing = required - inventory
    require(not missing, ('not in delta', missing))
    return DEL - total(rename(t, context) for t in losses)


def leakage(d):
    """One full delta pays for I(two new shifts : entire previous history)."""
    i, j = d.i, other(d.i)
    x, y, m, n = [X(k) for k in (i, j, vertical(i), vertical(j))]
    a, b = shift(d.c, i), shift(d.c, j)
    parents = bundle_parents(i)
    xy, ab = variables(x, y), variables(a, b)
    # Total correlation, two shift independences, two shift recoveries,
    # and every old test/label recovery are distinct delta summands.
    used = [subadd([X(k) for k in sites]), I(a, x), I(b, y),
            H(a, variables(m, x)), H(b, variables(n, y))]
    used.extend(H(v, par) for v, par in parents.items())
    paid = payment(d, *used)
    # Remove within-track correlations. Forget m,n after adjoining a,b.
    slack = I(x, m) + I(y, n)
    slack += reduced(m, variables(a, x), ab | xy)
    slack += reduced(n, variables(b, y), variables(ab, xy, m))
    slack += H(ab, variables(xy, m, n)) + I(x, y) + I(a, b)
    # Adjoin the rest of the old bundle.
    seen = xy
    for v, par in parents.items():
        slack += reduced(v, par, seen)
        seen = variables(seen, v)
    slack += H(seen, xy | ab)
    paid += rename(slack, d)
    same('bundle leakage', paid, DEL-I(d.shifts, d.old))
    # The only signed copy equality: the new draw is conditionally
    # independent of its past given *exactly* this old bundle.
    paid -= I(d.shifts, d.past-d.old, d.old)
    same('past leakage', paid, DEL-I(d.shifts, d.past))
    return paid


leaks = {(d.c, d.d): leakage(d) for d in draws}


def extend(a, obs, low, high):
    """Charge for adding the shifts between two prefixes to a condition."""
    cond, proof = variables(obs, ls(low)), Form()
    for d in draws:
        if low < d.d <= high:
            require(variables(a, cond) <= d.past, 'prefix required')
            proof += leaks[d.c, d.d] + I(d.shifts, cond) + I(d.shifts, d.past, variables(a, cond))
            cond |= d.shifts
    n = B*(high-low)
    same('padding', proof, n*DEL+H(a, cond)-H(a, variables(obs, ls(low))))
    return proof


def at(c, depth, v):
    return v if depth == 0 else paths[c, depth].names[v]


def site(i, depth):
    return i if depth % 2 == 0 else vertical(i)


def hat(i, c, depth, op):
    return at(c, depth, test(op, c, 0, site(i, depth)))


def K(i, letter, g):
    return variables(mask(letter, i),
                     [hat(i, c, g[c-1], 'U') for c in counters],
                     [hat(i, c, h, 'W') for c in counters for h in range(g[c-1])])


class Recovery:
    """Compose actual compiler recoveries by conditioning and the chain rule."""
    def __init__(self, start):
        self.start = self.seen = variables(start)
        self.proof, self.n = Form(), 0

    def step(self, need, parents, context=None):
        f = H(need, parents)
        self.proof += payment(context, f)
        if context is not None:
            need = variables(context.names[x] for x in variables(need))
            parents = variables(context.names[x] for x in variables(parents))
        self.proof += reduced(need, parents, self.seen)
        self.seen = variables(self.seen, need)
        self.n += 1

    def finish(self, goal, cap):
        require(variables(goal) <= self.seen, 'incomplete recovery')
        require(self.n <= cap, 'recovery over budget')
        proof = self.proof + H(self.seen, variables(self.start, goal))
        same('recovery', proof, self.n*DEL-H(goal, self.start))
        return proof, self.n


def source_observation(i, s, g, r):
    rec = Recovery(variables(X(i), ls(r)))
    rec.step(mask(s.letter, i), X(i))
    for c, end in enumerate(g, 1):
        for h in range(end+1):
            k = site(i, h)
            if h:
                rec.step(X(k), variables(X(vertical(k)), shift(c, vertical(k))), paths[c, h])
            op = 'U' if h == end else 'W'
            rec.step(test(op, c, 0, k), X(k), paths.get((c, h)))
    return rec.finish(K(i, s.letter, g), 1+B*(2*r+1))


def transport(row, p, q, i, f, r):
    s, t, e = row.src[p], row.dst[q], row.edge(p, q)
    j, g, gp = other(i), s.grade(f), t.grade(f)
    rec = Recovery(variables(K(i, s.letter, g), G(e, i), ls(r)))
    rec.step(edge_tuple(row, e, q, i), variables(F(s, i), G(e, i)))
    for c, delta in enumerate(edges[e], 1):
        # Each target W at depth l and its terminal U use the label at
        # depth l-max(delta,0). An increment supplies W(0) at the root.
        end = gp[c-1]
        for level in range(max(0, delta), end+1):
            h = level-max(0, delta)
            k, z = site(i, h), site(j, h)
            if h:
                old = vertical(k)
                rec.step(G(e, k), variables(G(e, old), shift(c, old), shift(c, other(old))),
                         paths[c, h])
            op = 'U' if level == end else 'W'
            if delta < 0:
                rec.step(test(op, c, 1, k),
                         variables(test(op, c, 0, vertical(k)), shift(c, k)), paths[c, h+1])
            rec.step(test(op, c, max(0, delta), z),
                     variables(test(op, c, max(0, -delta), k), G(e, k)), paths.get((c, h)))
            if delta > 0:
                rec.step(test(op, c, 0, vertical(z)),
                         variables(test(op, c, 1, z), shift(c, z)), paths[c, h+1])
    goal = variables(K(j, t.letter, gp), arrivals(row, q, i, e))
    return rec.finish(goal, 1+B*(3*r+2))




def pass_via(a, b, condition, parents):
    """Proof of delta + H(b|condition) - H(a|condition) given a <- parents."""
    rec = Recovery(variables(b, condition))
    rec.step(a, parents)
    paid, _ = rec.finish(a, 1)
    return paid + H(b, variables(a, condition))


def change(a, old, new):
    """H(new|old) + H(a|new) - H(a|old) is nonnegative."""
    return H(new, variables(a, old)) + I(a, old, new)


def edge_cost(row, p, q, i, f, r, source):
    j, e = other(i), row.edge(p, q)
    s, t = row.src[p], row.dst[q]
    x, y, v, z, g = X(i), X(j), V(e, i), J(e, i), G(e, i)
    k, kp, l = K(i, s.letter, s.grade(f)), K(j, t.letter, t.grade(f)), ls(r)
    old, new = variables(k, l), variables(kp, arrivals(row, q, i, e), l)
    gx = variables(old, g)
    # Conditioning the departure on its horizontal label is inexpensive.
    paid, nk = source
    paid += payment(None, I(g, x)) + payment(None, H(v, x)) + extend(g, x, 0, r)
    paid += I(g, old) + I(g, x, variables(v, old))
    paid += H(k, variables(g, x, l)) + H(v, variables(g, x, old)) + I(v, old, x)
    n = nk + 2 + B*r
    same('departure', paid, n*DEL-I(v, g, old))
    # Recover V via X_j. Then exchange the conditioning tuples and use J.
    paid += pass_via(v, y, gx, variables(y, g))
    observation, nt = transport(row, p, q, i, f, r)
    paid += observation + change(y, gx, new)
    paid += pass_via(y, z, new, variables(mask(t.letter, j), arrivals(row, q, i)))
    n += 2+nt
    same('edge', paid, n*DEL+H(z, new)-H(v, old))
    return paid, n


def value(i, slot, f):
    g = slot.grade(f)
    return H(X(i), variables(K(i, slot.letter, g), ls(max(g))))


def row_proof(row, f, r):
    proof, n, target = Form(), 0, Form()
    for i in (1, 2):
        j = other(i)
        for p, s in enumerate(row.src):
            g = s.grade(f)
            k = K(i, s.letter, g)
            old = variables(k, ls(r))
            vs = [V(e, i) for e in row.outgoing(p)]
            proof += extend(X(i), k, max(g), r)
            proof += pass_via(X(i), vs, old, variables(F(s, i), vs)) + subadd(vs, old)
            n += B*(r-max(g))+1
            source = source_observation(i, s, g, r)
            for q in range(len(row.dst)):
                contribution, charge = edge_cost(row, p, q, i, f, r, source)
                proof += contribution
                n += charge
            target -= value(i, s, f)
        for q, t in enumerate(row.dst):
            # Every arrival was conditioned on all other incoming arrivals.
            # Keep the preceding ones, then combine by the chain rule.
            g = t.grade(f)
            kp = K(j, t.letter, g)
            full = variables(kp, ls(r))
            prior = full
            rec = Recovery(variables(X(j), full))
            for e in row.incoming(q):
                z = J(e, i)
                proof += reduced(z, prior, variables(full, arrivals(row, q, i, e)))
                prior = variables(prior, z)
                rec.step(z, X(j))
            js = arrivals(row, q, i)
            paid, cost = rec.finish(js, len(js))
            proof += paid + H(X(j), prior) + reduced(X(j), variables(kp, ls(max(g))), full)
            n += cost
            target += value(j, t, f)
    cap = E*(1+max(f))
    require(n <= cap, 'row budget')
    same('complete row', proof, target + n*DEL)
    return n


def neighbor(c):
    """Check both signs for the neighboring readout in the same extension."""
    positive, negative, difference_form = Form(), Form(), Form()
    for i in (1, 2):
        old = variables(mask('Y', i), test('U', c, 1, i), test('W', c, 0, i),
                        [test('U', d, 0, i) for d in counters if d != c])
        new = K(i, 'Y', unit(c))
        u, v = variables(old, ls(1)), variables(new, ls(1))
        local, remote = test('U', c, 1, i), test('U', c, 0, vertical(i))
        for start, end, take, give in ((u, v, local, remote), (v, u, remote, local)):
            rec = Recovery(start)
            rec.step(give, variables(take, shift(c, i)), paths[c, 1])
            paid, _ = rec.finish(end, 1)
            paid += change(X(i), start, end)
            if start == u:
                positive += paid + extend(X(i), old, 0, 1)
            else:
                negative += paid + reduced(X(i), old, u)
        difference_form += H(X(i), old)-value(i, Slot('Y', unit(c)), origin)
    require(2*(B+1) <= 16*B+2, 'neighbor budget')
    same('M-s upper', positive, 2*(B+1)*DEL-difference_form)
    same('s-M upper', negative, 2*DEL+difference_form)


def verify_rows():
    print(f'Compiled {len(root)} variables, {len(edges)} edges, {len(terms)} delta summands.')
    print(f'Checked {len(draws)} conditional-copy leakage bounds, one delta each.')
    cases = Counter()
    comparisons = 0
    budgets = []
    for row in rows:
        for f in product(range(3), repeat=2):
            if not all(s.enabled(f) for s in row.src):
                continue
            if not all(0 <= x <= 2 for s in row.src+row.dst for x in s.grade(f)):
                continue
            r = min(2, max(f)+1)
            require(all(max(s.grade(f)) <= r for s in row.src+row.dst), 'prefix coverage')
            budgets.append(row_proof(row, f, r))
            cases[row.name] += 1
            comparisons += 2*len(row.src)*len(row.dst)
    require(tuple(cases[row.name] for row in rows) == (6, 6, 3, 6, 3, 6, 9, 4, 4), 'case count')
    print(f'Checked {len(budgets)} rows and {comparisons} directed edge instances.')
    print(f'Maximum row charge {max(budgets)} delta. E = {E}.')
    for c in counters:
        neighbor(c)
    print('Both readouts verified in both signs. Charges 6 and 2, allowed 34.')



# Independent finite-law tests. A tuple of binary masks records the rows
# of a linear observation of a common vector of independent fair bits.
def rank(vectors):
    pivots = {}
    for v in vectors:
        while v:
            k = v.bit_length()
            if k not in pivots:
                pivots[k] = v
                break
            v ^= pivots[k]
    return len(pivots)


def xor(u, v):
    return tuple(x ^ y for x, y in zip(u, v))


def observations(x, mode):
    # x[i] has three independent bits. Everything except the specified
    # masks, arrivals, departures and labels follows a default rule.
    val = {}
    for i in sites:
        j = other(i)
        val[X(i)] = x[i]
        for p in letters:
            val[mask(p, i)] = x[i]
        if mode == 'live':
            val[mask('N', i)] = x[i][1:]
            val[mask('H', i)] = x[i][2:]
        if mode == 'square':
            val[mask('H', i)] = ()
        if mode == 'duplicate':
            val[mask('H', i)] = x[i][1:]
        for c in counters:
            a, b, z = x[i]
            pad = x[i]
            if mode == 'reuse':
                pad = (0, 0, 0) if c == 1 else (a, 0, 0)
            if mode == 'square' and c == 2:
                pad = (b, a, z) if i <= 2 else (z, b, a)
            val[shift(c, i)] = xor(x[vertical(i)], pad)
            for op, k in product('UW', (0, 1)):
                val[test(op, c, k, i)] = ()
            if mode == 'square' and c == 2:
                val[test('U', c, 0, i)] = (a,)
                val[test('U', c, 1, i)] = (pad[0],)
        for e in edges:
            val[G(e, i)], val[V(e, i)], val[J(e, i)] = x[j], (), ()
            if mode == 'live' and e == 'zero2.0.0':
                val[J(e, i)] = x[j]
            if e.startswith('nop.'):
                p = int(e.split('.')[1])
                if mode == 'live':
                    mixed = list(x[j])
                    mixed[p] ^= x[i][0]
                    val[G(e, i)] = tuple(mixed)
                    val[V(e, i)] = (x[i][0],)
                    val[J(e, i)] = (x[j][p],)
                if mode == 'square' and p == 0:
                    if i in (1, 3):
                        val[G(e, i)] = x[j][:2]
                    val[J(e, i)] = x[j]
                if mode == 'duplicate':
                    val[J(e, i)] = (x[j][0],)
    require(set(val) == root, 'linear assignment must be complete')
    return val


def example(mode, reuse=False):
    cursor = 0

    def fresh():
        nonlocal cursor
        cursor += 3
        return tuple(1 << (cursor-k) for k in (1, 2, 3))

    val = observations({i: fresh() for i in sites}, mode)
    for d in draws:
        sample = {}
        for i in sites:
            if X(i) in d.names and d.names[X(i)] in d.old:
                sample[i] = val[d.names[X(i)]]
            elif reuse and d.c == 2 and d.d == 1:
                # Deliberate violation of conditional freshness.
                sample[i] = val[paths[1, 1].names[X(i)]]
            else:
                sample[i] = fresh()
        require(rank(v for i in sites for v in sample[i]) == 12, 'wrong draw marginal')
        local = observations(sample, mode)
        for v, name in d.names.items():
            if name in val:
                require(val[name] == local[v], 'old bundle changed')
            val[name] = local[v]

    def evaluate(form):
        return sum(n*rank(w for v in s for w in val[v]) for s, n in form.items())

    bad = [(t, n) for t in terms if (n := evaluate(t))]
    if mode == 'square':
        missing = H(G('nop.0.0', 1),
                    variables(G('nop.0.0', 3), shift(2, 3), shift(2, 4)))
        require(bad == [(missing, 1)], 'square must be the sole positive deficit')
    else:
        require(not bad, 'positive deficit in control')
    for d in draws:
        copy_error = evaluate(I(d.shifts, d.past-d.old, d.old))
        require(copy_error == (6 if reuse and (d.c, d.d) == (2, 1) else 0),
                'unexpected conditional-copy residual')
    return evaluate


def controls():
    f = (2, 2)
    nop = next(row for row in rows if row.name == 'nop')
    evaluate = example('live')
    s = [sum(evaluate(value(i, Slot(p), f)) for i in (1, 2)) for p in ('N', 'H')]
    require(s == [2, 4], 'positive saturation')
    print('Positive control: delta = 0 and 2 s(N,(2,2)) = s(H,(2,2)) = 4.')

    # A second-square failure in the second counter blocks the depth-two U.
    evaluate = example('square')
    e = nop.edge(0, 0)
    target = variables(K(2, 'H', f), arrivals(nop, 0, 1, e))
    given = variables(K(1, 'N', f), G(e, 1), ls(2))
    require(evaluate(H(target, given)) == 1, 'missing square not detected')
    print('Negative control: omitting one second-square recovery leaves 1 bit unknown.')

    # Each separate draw retains its correct marginal. Sharing the two
    # new carriers across counters reveals one old bit on each track.
    good, broken = example('reuse'), example('reuse', reuse=True)
    for i in (1, 2):
        leak = I(X(i), ls(1))
        require((good(leak), broken(leak)) == (0, 1), 'shared randomness not detected')
    print('Negative control: sharing draws leaks 1 bit per track despite delta = 0.')

    # Without conditioning on the other arrivals the chain bound fails.
    evaluate = example('duplicate')
    for i in (1, 2):
        j = other(i)
        cond = variables(K(j, 'H', f), ls(2))
        wrong = total(H(J(e, i), cond) for e in nop.incoming(0))
        right = total(H(J(e, i), variables(cond, arrivals(nop, 0, i, e)))
                      for e in nop.incoming(0))
        require((evaluate(right), evaluate(H(X(j), cond)), evaluate(wrong)) == (0, 1, 2),
                'duplicate arrivals not detected')
    print('Negative control: dropping other arrivals gives 2 bits against a 1-bit bound.')


if __name__ == '__main__':
    verify_rows()
    controls()
