"""Finite checks for Sections 11 and 13.

Run python -I -B -W error checks/compile_check.py.
Use k=1,2 independently of the row parameter a. All rank computations
expand into the prime field. The mean comparisons use exact rational
arithmetic. No dimension threshold or asymptotic conclusion is tested.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import prod
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O. The checks require assertions.")

rng = Random(6369073181)
bits = (0, 1)
# Three representatives, one triangular request. The letter at the three
# occurrences can be identical. Four separate links and five shared signs.
IDENTITY, A, B, FIRST, SECOND, TARGET, RELAY = range(7)
ARMS = range(7)


def links(req):
    i, j, target = req
    return ((FIRST, RELAY), (RELAY, i), (SECOND, j), (TARGET, target))


def probes(req):
    return (
        links(req)
        + ((FIRST, TARGET),)
        + tuple(tuple(v for v in (IDENTITY, A, B) if M >> v & 1) for M in range(1, 8))
    )


def assignment(n):
    p = []
    for v in ARMS:
        w = list(range(n))
        rng.shuffle(w)
        p.append(tuple(w))
    return p


# GF(7^k) for k=1,2. Pack x+uy as x+7y with u^2=-1.
def mul(a, b):
    x, y = a % 7, a // 7
    r, s = b % 7, b // 7
    return (x * r - y * s) % 7 + 7 * ((x * s + y * r) % 7)


def plus(a, b):
    return (a % 7 + b % 7) % 7 + 7 * ((a // 7 + b // 7) % 7)


def unit(n, j):
    return [int(i == j) for i in range(n)]


def erow(col, e=1):
    return [mul(e, v) for v in col]


def addrow(a, b):
    return [plus(u, v) for u, v in zip(a, b)]


def linearly_independent_vectors(n, q):
    # Elementary row additions, row scalings and swaps preserve independence.
    t = [unit(n, i) for i in range(n)]
    for _ in range(n):
        i, j = rng.sample(range(n), 2)
        t[i] = addrow(t[i], erow(t[j], rng.randrange(q)))
        t[j] = erow(t[j], rng.randrange(1, q))
    rng.shuffle(t)
    return t


def kprod(u, v):
    return [mul(x, y) for x in u for y in v]


class SparseRank:
    """Ordinary Gaussian elimination modulo seven, no field-rank shortcuts."""

    def __init__(self):
        self.piv = {}

    def add(self, t):
        while t:
            i = min(t)
            z = t[i]
            if i not in self.piv:
                inv = pow(z, -1, 7)
                self.piv[i] = {p: (v * inv) % 7 for p, v in t.items()}
                return
            for p, v in self.piv[i].items():
                a = (t.get(p, 0) - z * v) % 7
                if a:
                    t[p] = a
                elif p in t:
                    del t[p]

    def __len__(self):
        return len(self.piv)


def direct(n, a, k, P, data, newprobes):
    # Basis columns for the ambient direct sum of all A and B slots.
    # Compute rank(S)-rank(DS), where the kernel of D consists of the
    # graph packets B_{v,P_v x}=eta_{v,x} A_{v,x}.
    # Each data[v,y] records F, G, H^0, E and the active bridge at that slot.
    q = 7**k
    d = 4 * a
    Z = [unit(a, j) for j in range(2)]
    e = unit(4, 0)
    S = SparseRank()
    DS = SparseRank()
    Pinv = [[P[v].index(y) for y in range(n)] for v in ARMS]
    # Random Bell signs in prime field, independently on each edge.
    eta = [[rng.choice((1, 6)) for x in range(n)] for v in ARMS]

    def insert(entries):
        S0 = {}
        D0 = {}
        for side, v, y, vector in entries:
            addr = d * ((side * 7 + v) * n + y)
            x = y if side == 0 else Pinv[v][y]
            addr2 = d * (v * n + x)
            c = 7 - eta[v][x] if side == 0 else 1
            for p, t in enumerate(vector):
                if t:
                    S0[addr + p] = t
                    D0[addr2 + p] = plus(D0.get(addr2 + p, 0), mul(c, t))
        for h in (1, 7) if k == 2 else (1,):

            def expand(V):
                out = {}
                for j, z in V.items():
                    b = mul(z, h)
                    if b % 7:
                        out[k * j] = b % 7
                    if b // 7:
                        out[k * j + 1] = b // 7
                return out

            S.add(expand(S0))
            DS.add(expand(D0))

    for v in ARMS:
        for y in range(n):
            f, g, h, en, bri = data[v, y]
            # z,z' are the first two basis rows. These U avoid their span.
            U = [
                [rng.randrange(q), rng.randrange(q)] + w
                for w in linearly_independent_vectors(a - 2, q)[: a // 2]
            ]
            if h:
                v1 = linearly_independent_vectors(3, q)[0]
                V = [e, [rng.randrange(q)] + v1]
            else:
                V = [
                    [rng.randrange(q)] + w
                    for w in linearly_independent_vectors(3, q)[:2]
                ]
            for u in U:
                for j in range(4):
                    insert([(0, v, y, kprod(u, unit(4, j)))])
            for i in range(a):
                for w in V:
                    insert([(1, v, y, kprod(unit(a, i), w))])
                if en:
                    insert([(1, v, y, kprod(unit(a, i), e))])
            # Deliberately insert even generators already retained by bases.
            if f:
                for i in range(d):
                    insert([(0, v, y, unit(d, i))])
            if g:
                for i in range(d):
                    insert([(1, v, y, unit(d, i))])
            if v == FIRST and bri:
                insert([(1, FIRST, y, kprod(Z[0], e)), (0, SECOND, y, kprod(Z[1], e))])
    for y, V in enumerate(newprobes):
        if V:
            insert([(0, v, y, kprod(Z[0], e)) for v in V])
    return len(S) - len(DS)


def prediction(n, a, k, P, data, newprobes):
    # Compute the candidate expressions in Section 11. Use the actual masks at each endpoint.
    units = 0

    def edge(v, x):
        f = data[v, x][0]
        _, g, h, en, bri = data[v, P[v][x]]
        return f, g, en, bri, int(f or g or h or en)

    for x in range(n):
        for v in ARMS:
            f, g, en, bri, w = edge(v, x)
            units += (a // 2) * (1 + f) * (2 + en + g * (2 - en))
        fi, gi, ei, bi, wi = edge(FIRST, x)
        fj, gj, ej, bj, wj = edge(SECOND, P[FIRST][x])
        units += bi * ((fi or gi) * wj - gi * fj)

        def outer(v):
            if v == FIRST:
                return wi + (1 - fi) * (1 - gi) * bi * wj
            return edge(v, x)[4]

        V = newprobes[x]
        if V:
            units += prod(outer(v) for v in V) - prod(edge(v, x)[0] for v in V)
    return k * units


def explore_ranks():
    count = 0
    stats = Counter()
    # Exhaust every full pair status in a triangle at a self-intersection.
    # Distinguish H^0, enlargement, a bridge and nothing.
    n = 1
    P = assignment(n)
    a = 4
    k = 1
    for fi, gi, fj, gj, fl, gl in product(bits, repeat=6):
        for wi in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]:
            for wj, wl in product(bits, repeat=2):
                d = {(v, 0): (0, 0, 0, 0, 0) for v in ARMS}
                d[FIRST, 0] = (fi, gi, *wi)
                d[SECOND, 0] = (fj, gj, wj, 0, 0)
                d[TARGET, 0] = (fl, gl, wl, 0, 0)
                V = [(FIRST, TARGET)]
                exact = direct(n, a, k, P, d, V)
                cand = prediction(n, a, k, P, d, V)
                assert exact == cand, (P, d, V, exact, cand)
                count += 1
    assert count == 1024
    print("GF(7) coincident triangle cases", count, flush=True)
    for step in range(310):
        n = rng.choice([1, 2, 2, 3, 3, 4])
        a = rng.choice([4, 6])
        k = 1 + step % 2
        req = tuple(rng.choice((IDENTITY, A, B)) for _ in range(3))
        P = assignment(n)
        d = {}
        for v in ARMS:
            choices = [(0, 0, 0), (1, 0, 0), (0, 1, 0)]
            if v == FIRST:
                choices.extend([(0, 0, 1)] * 4)
            for x in range(n):
                f = int(rng.randrange(4) == 0)
                g = int(rng.randrange(4) == 0)
                d[v, x] = (f, g, *rng.choice(choices))
        V = [rng.choice(((),) + probes(req)) for x in range(n)]
        # Force a first-edge bridge to enter a successor carrying its own probe.
        if n > 1 and step % 3:
            x = 0
            y = 1
            PP = list(P[FIRST])
            j = PP.index(y)
            PP[j], PP[x] = PP[x], PP[j]
            P[FIRST] = tuple(PP)
            V[x] = rng.choice(((FIRST, TARGET), (FIRST, RELAY)))
            V[y] = (SECOND, req[1])
            d[FIRST, y] = (d[FIRST, y][0], 0, 0, 0, 1)
            d[FIRST, x] = (0, *d[FIRST, x][1:])
            stats["overlap"] += 1
        exact = direct(n, a, k, P, d, V)
        cand = prediction(n, a, k, P, d, V)
        assert exact == cand, (n, a, k, P, d, V, exact, cand)
        stats["GF(%s)" % (7**k)] += 1
    assert stats["GF(7)"] == stats["GF(49)"] == 155 and stats["overlap"] > 0
    print(
        "sampled direct ranks",
        stats["GF(7)"],
        "over GF(7),",
        stats["GF(49)"],
        "over GF(49),",
        stats["overlap"],
        "forced overlaps",
    )


@lru_cache(None)
def local_atoms(is_first, sig, q, f, u):
    # Set tau=1/32. Each arm has at most four signs, including the
    # private sign when all three occurrences use one representative.
    assert abs(sig) <= 4

    # Exact integer frequencies for independent Bernoulli draws and a
    # mutually exclusive categorical choice among no change, enlargement and bridge.
    # Count H^0 by its plane probability. Both active and inactive choices
    # are represented even when the offer is absent.
    def wt(x, y):
        return y.numerator if x else y.denominator - y.numerator

    h = Q(1, q * q + 1)
    totals = Counter()
    for F, G, H0, Eon, Jon in product(bits, repeat=5):
        base = wt(F, f) * wt(G, f) * wt(H0, h) * wt(Eon, u) * wt(Jon, u)
        nE = (1 - H0) * (8 + sig)
        nJ = (1 - H0) * 8 * int(is_first)
        assert 0 <= nE and 0 <= nJ and nE + nJ <= 32
        for oe, oj, p in [(0, 0, 32 - nE - nJ), (1, 0, nE), (0, 1, nJ)]:
            E = Eon * oe
            Jb = Jon * oj
            if p * base:
                assert E + Jb + H0 <= 1
                totals[F, G, E, Jb, int(bool(F or G or H0 or E))] += base * p
    den = 32 * (f.denominator * u.denominator) ** 2 * h.denominator
    assert sum(totals.values()) == den
    return tuple(totals.items()), den


@lru_cache(None)
def raw_conditional(kind, sig, q, f, u):
    # Sum the displayed rank expressions over all possible atoms.
    # Direct rank tests above compare them to independent elimination.
    atoms = [
        local_atoms(kind in ("bridge", "with_succ") and i == 0, s, q, f, u)
        for i, s in enumerate(sig)
    ]
    den = prod(d for t, d in atoms)
    total = 0
    for row in product(*(t for t, d in atoms)):
        d = [r for r, w in row]
        freq = prod(w for r, w in row)
        if kind == "base":
            F, G, E, Jb, W = d[0]
            v = (1 + F) * (2 + E + G * (2 - E))
        elif kind == "bridge":
            F, G, E, Jb, W = d[0]
            Fj, Gj, Ej, Jj, Wj = d[1]
            v = Jb * ((F or G) * Wj - G * Fj)
        elif kind == "with_succ":
            F, G, E, Jb, W = d[0]
            Fj, Gj, Ej, Jj, Wj = d[1]
            Fx, Gx, Ex, Jx, Wx = d[2]
            v = (W + (1 - F) * (1 - G) * Jb * Wj) * Wx - F * Fx
        else:
            assert kind == "plain"
            v = prod(r[4] for r in d) - prod(r[0] for r in d)
        total += v * freq
    return Q(total, den)


@lru_cache(None)
def sign_hist(req, addresses, private):
    # Distinguish a shared sign at one position from the same sign index
    # drawn independently at another position. Private signs are read at
    # the probe's source, which can itself coincide with a destination.
    incidence = links(req) + ((SECOND, TARGET), (IDENTITY,), (A,), (B,))
    factors = [
        tuple((y, i) for i, V in enumerate(incidence) if v in V) for v, y in addresses
    ]
    pv = tuple((x, 5 + v) for v, x in private)
    pool = sorted(set(pv).union(*factors))
    out = Counter()
    for vals in product((-1, 1), repeat=len(pool)):
        z = dict(zip(pool, vals))
        sig = tuple(sum(z[a] for a in V) for V in factors)
        Xi = prod(z[a] for a in pv)
        out[sig, Xi] += 1
    assert sum(out.values()) == 2 ** len(pool)
    return tuple(out.items()), 2 ** len(pool)


def raw_moments(kind, req, addresses, private, q, f, u):
    hist, N = sign_hist(req, tuple(addresses), tuple(private))
    p = Q(0)
    r = Q(0)
    for (sig, xi), mult in hist:
        v = raw_conditional(kind, sig, q, f, u) * mult
        p += v
        r += v * xi
    return p / N, r / N


def phi(nu, b):
    # Fixed integer endpoint tables on the eight Boolean inputs.
    left = [1, -4, 2, 0, -2, 3, 1, -5]
    right = [-3, 0, 4, -2, 4, -3, 3, -1]
    j = sum(b[v] << v for v in (IDENTITY, A, B))
    return (1 - nu) * left[j] + nu * right[j]


def mon_coefficient(V, nu, pen):
    val = Q(0)
    for a in product(bits, repeat=len(V)):
        b = [0, 0, 0]
        for j, v in enumerate(V):
            b[v] = a[j]
        val += (-1) ** (len(V) - sum(a)) * phi(nu, b)
    if V == (IDENTITY,):
        val += pen
    return val


def test_means(n, req, P, q, f, u, params):
    # Compare unconditional averages with the proposed closed formula for
    # every contribution. Then compare the complete compiled deficit,
    # including the constant offset, to the penalized table pointwise.
    k = 1 if q == 7 else 2
    a = 4
    h = Q(1, q * q + 1)
    d = (1 - h) * u / 4
    D = (1 - f) ** 2 * d
    H = 1 - (1 - f) ** 2 * (1 - h - d)
    eps = (1 - f) ** 2 * (1 - h) * u / 32
    base = k * (a // 2) * (1 + f) * (2 + 2 * f + (1 - f) * d)
    bridge = k * d * ((2 * f - f * f) * H - f * f)
    p = 1 + 2 * 5 * 3**3
    pp = p + 1
    link = pp / eps**2
    tri = p / (D * eps**2)
    probes0 = probes(req)
    reps = probes0[5:]
    maxB = {
        V: max(abs(mon_coefficient(V, Q(i), p)) for i in bits) / eps ** len(V)
        for V in reps
    }
    mu = 1 / (1 + 4 * link + tri + 2 * sum(maxB.values()))
    lam = k * u * mu
    const = H**2 - f * f
    common = (
        7 * base
        + bridge
        + lam
        * (
            link * (4 * const + D * H**2)
            + tri * (const + D * H**2)
            + sum(maxB[V] * (H ** len(V) - f ** len(V)) for V in reps)
        )
    )
    terms = 0
    for x in range(n):
        nu = params[x]
        zp = [int(P[v][x] == x) for v in (IDENTITY, A, B)]
        off = common - lam * (phi(nu, (0, 0, 0)) - 2 * p - 4 * pp)
        obj = phi(nu, zp) - p * (1 - zp[IDENTITY])
        total = Q(0)

        def at(v, x=x):
            return (v, P[v][x])

        for v in ARMS:
            val, _ = raw_moments("base", req, (at(v),), (), q, f, u)
            val *= k * (a // 2)
            assert val == base, (v, x, val, base)
            total += val
            terms += 1
        edge_i = at(FIRST)
        succ = at(SECOND, P[FIRST][x])
        val, _ = raw_moments("bridge", req, (edge_i, succ), (), q, f, u)
        assert k * val == bridge
        total += k * val
        terms += 1
        for v, w in links(req):
            if v == FIRST:
                kind = "with_succ"
                idx = (edge_i, succ, at(w))
            else:
                kind = "plain"
                idx = (at(v), at(w))
            val, _ = raw_moments(kind, req, idx, (), q, f, u)
            ok = int(P[v][x] == P[w][x])
            exp = const + eps**2 * ok + (v == FIRST) * D * H**2
            assert val == exp, (x, v, w, val, exp)
            total += lam * link * val
            obj -= pp * (1 - ok)
            terms += 1
        val, _ = raw_moments("with_succ", req, (edge_i, succ, at(TARGET)), (), q, f, u)
        ok = int(P[SECOND][P[FIRST][x]] == P[TARGET][x])
        assert val == const + D * H**2 + D * eps**2 * ok
        total += lam * tri * val
        obj -= p * (1 - ok)
        terms += 1
        for V in reps:
            idx = [at(v) for v in V]
            private = [(v, x) for v in V]
            unsigned, weighted = raw_moments("plain", req, idx, private, q, f, u)
            b = mon_coefficient(V, nu, p) / eps ** len(V)
            for sign in (-1, 1):
                exp = (
                    H ** len(V)
                    - f ** len(V)
                    + sign * eps ** len(V) * prod(zp[v] for v in V)
                )
                val = unsigned + sign * weighted
                assert val == exp, (x, V, sign, val, exp)
                total += lam * ((maxB[V] + sign * b) / 2) * val
                terms += 1
        assert total == off + lam * obj, (x, total, off + lam * obj)
        for signs in product((-1, 1), repeat=3):
            ps = [mu * link] * 4 + [mu * tri]
            for V in reps:
                b = mon_coefficient(V, nu, p) / eps ** len(V)
                for sign in (-1, 1):
                    ps.append(
                        mu
                        * (maxB[V] + sign * b)
                        / 2
                        * (1 + sign * prod(signs[v] for v in V))
                    )
            assert min(ps) >= 0 and sum(ps) < 1
    return terms


def compare_means():
    terms = 0
    positions = 0
    # The first request is the actual formal inverse request for A.
    # The other synthetic triples exercise repeated names and collisions.
    for req in (
        (A, B, IDENTITY),
        (IDENTITY, A, B),
        (A, A, A),
        (B, A, B),
        (IDENTITY, B, B),
        (A, IDENTITY, A),
        (IDENTITY, IDENTITY, IDENTITY),
    ):
        for q, f, u in [(7, Q(1, 3), Q(2, 7)), (49, Q(2, 5), Q(1, 8))]:
            for n in (1, 2, 3, 3):
                params = [Q(0), Q(1), Q(5, 11)][:n]
                P = assignment(n)
                if n == 2:
                    P[FIRST] = P[SECOND] = (1, 0)
                    P[TARGET] = (0, 1)
                terms += test_means(n, req, P, q, f, u, params)
                positions += n
    assert terms == 3402 and positions == 126
    print(
        "exact rank means",
        terms,
        "terms,",
        positions,
        "pointwise compiled deficits,",
        positions * 8,
        "conditional laws",
        flush=True,
    )


def affine():
    # Hold the outer draws fixed, flip all instances of a specified
    # parameter and compare direct ranks at all subsets of positions.
    # The two types on a nonempty monomial set offer the same line.
    n = 3
    a = 4
    k = 1
    req = (A, A, A)
    P = assignment(n)
    P[FIRST] = (1, 2, 0)
    P[SECOND] = (2, 1, 0)
    scenarios = []
    for v in ARMS:
        scenarios.append(("E", v))
    scenarios.append(("bridge", FIRST))
    for V in probes(req):
        scenarios.append(("probe", V))
    for v in ARMS:
        for z in ("F", "G"):
            scenarios.append((z, v))
    tests = 0
    for kind, u in scenarios:
        masks = {}
        V = [None] * n
        for v in ARMS:
            for x in range(n):
                F, G = rng.choice(bits), rng.choice(bits)
                H, E, Jb = rng.choice(
                    [(0, 0, 0), (0, 1, 0), (1, 0, 0)] + [(0, 0, 1)] * (3 * (v == FIRST))
                )
                if kind in ("F", "G"):
                    E = Jb = 0
                if v == u and kind == "E":
                    H = Jb = 0
                if v == u and kind == "bridge":
                    H = E = 0
                masks[v, x] = (F, G, H, E, Jb)
        if kind not in ("F", "G"):
            V = [rng.choice(probes(req)) for _ in range(n)]
        old = rng.getstate()
        dims = {}
        for chosen in product(bits, repeat=n):
            d = dict(masks)
            v2 = list(V)
            for x, on in enumerate(chosen):
                if kind == "probe":
                    v2[x] = u if on else None
                else:
                    t = list(d[u, x])
                    t[{"F": 0, "G": 1, "E": 3, "bridge": 4}[kind]] = on
                    d[u, x] = tuple(t)
            rng.setstate(old)
            dims[chosen] = direct(n, a, k, P, d, v2)
        zero = dims[0, 0, 0]
        increments = [dims[tuple(unit(n, i))] - zero for i in range(n)]
        for key, t in dims.items():
            assert t == zero + sum(x * y for x, y in zip(key, increments)), (
                kind,
                u,
                key,
                t,
            )
            tests += 1
    assert tests == 272 and len(scenarios) == 34
    print(
        "exact separate affinity",
        tests,
        "masks in",
        len(scenarios),
        "schedules",
        flush=True,
    )


def penalties():
    # Integer Hamming counts. No denominator or large-penalty rounding.
    tested_l = 0
    tested_r = 0
    maxima = []
    for n in (1, 2, 3):
        perms = list(permutations(range(n)))
        d = list(range(len(perms)))
        assert perms[0] == tuple(range(n))
        mul = [
            [perms.index(tuple(g[h[x]] for x in range(n))) for h in perms]
            for g in perms
        ]
        dist = [[sum(i != j for i, j in zip(g, h)) for h in perms] for g in perms]
        inv = [row.index(0) for row in mul]
        # Exercise each triple of named values and each occurrence triple,
        # including the detour through the intermediate permutation.
        p = 1 + 2 * 6 * 3**7
        for i, j, target, r, gi, gj, gl in product(d, repeat=7):
            failures = dist[i][r] + dist[r][gi] + dist[j][gj] + dist[target][gl]
            change = dist[mul[gj][gi]][gl] - dist[mul[j][i]][target]
            assert abs(change) <= failures
            assert (p + 1) * failures - p * change >= failures
            tested_l += 1
        # Seven names for the identity, G, H, their inverses, X=GG and Y=HX.
        # The two inverse requests target the identity. Choose a separate source
        # reward table at each position. Skip the intermediate word X.
        tables = [[rng.randrange(-6, 7) for i in range(64)] for x in range(n)]
        # Read the identity, both generators and inverses, and HGG.
        slots = (0, 1, 2, 3, 4, 6)
        bit = [
            [[int(g[x] == x) << b for g in perms] for b in range(len(slots))]
            for x in range(n)
        ]

        def score(perm):
            return sum(
                tab[sum(row[perm[i]] for row, i in zip(rows, slots))]
                for rows, tab in zip(bit, tables)
            )

        for klass in product((-1, 1), repeat=n):
            allowed = [
                z for z in d if all(klass[perms[z][x]] == klass[x] for x in range(n))
            ]
            best_genuine = -(10**9)
            best_penalized = -(10**9)
            for g, h in product(allowed, repeat=2):
                x0 = mul[g][g]
                y0 = mul[h][x0]
                corrected = (0, g, h, inv[g], inv[h], x0, y0)
                assert set(corrected) <= set(allowed)
                reward = score(corrected)
                best_genuine = max(best_genuine, reward)
                for o, i, j, x, y in product(allowed, repeat=5):
                    current = (o, g, h, i, j, x, y)
                    fail = (
                        dist[0][o]
                        + dist[mul[i][g]][o]
                        + dist[mul[j][h]][o]
                        + dist[x0][x]
                        + dist[mul[h][x]][y]
                    )
                    delta = sum(dist[z1][z2] for z1, z2 in zip(current, corrected))
                    assert delta <= 3**7 * fail
                    value = score(current) - p * fail
                    assert reward >= value + fail
                    best_penalized = max(best_penalized, value)
                    tested_r += 1
            assert best_genuine == best_penalized
            maxima.append((n, klass, best_genuine))
    assert tested_l == 280065 and tested_r == 560900 and len(maxima) == 14
    print(
        "penalty test counts",
        tested_l,
        "link corrections,",
        tested_r,
        "name corrections,",
        len(maxima),
        "sign strings",
        flush=True,
    )


def rank_controls():
    # An active bridge can transmit a nonzero probe through two edges.
    # Removing either addition kills this gain. A bridge or a probe
    # already present in full slots must leave the intersection unchanged.
    n = 1
    a = 4
    k = 1
    P = assignment(n)
    d = {(v, 0): (0, 0, 0, 0, 0) for v in ARMS}
    for v in (SECOND, TARGET):
        d[v, 0] = (0, 0, 1, 0, 0)

    def gain(bridge, on):
        d[FIRST, 0] = (*d[FIRST, 0][:4], bridge)
        mask = [(FIRST, TARGET) if on else ()]
        r = direct(n, a, k, P, d, mask)
        assert r == prediction(n, a, k, P, d, mask)
        return r

    baseline = gain(0, 0)
    assert gain(1, 0) == gain(0, 1) == baseline
    assert gain(1, 1) == baseline + 1
    d[FIRST, 0] = (0, 1, 0, 0, 0)
    d[SECOND, 0] = (1, 0, 1, 0, 0)
    assert gain(1, 0) == gain(0, 0)
    d[FIRST, 0] = (1, 0, 0, 0, 0)
    d[TARGET, 0] = (1, 0, 1, 0, 0)
    assert gain(0, 1) == gain(0, 0)
    print("bridge transmission and two redundancy controls passed")


if __name__ == "__main__":
    explore_ranks()
    compare_means()
    affine()
    penalties()
    rank_controls()
