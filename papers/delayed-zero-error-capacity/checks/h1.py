"""Exact, standard-library checks for the 21-input channel and one helper."""

import json
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, lcm
from pathlib import Path


D = 21
SECTORS = 338
WIDTH = 2*D + D*comb(D, 2)
OUTPUT = SECTORS * WIDTH
POINTS = list(product(range(3), repeat=2))
PAIRS = {pair: i for i, pair in enumerate(combinations(range(D), 2))}


# Sparse matrices use (row, column) keys. Lexicographic order is row-major.
def eye(d):
    return {(i, i): 1 for i in range(d)}


def transpose(a):
    return {(j, i): v for (i, j), v in a.items()}


def add_scaled(a, b, t=1):
    for key, v in b.items():
        a[key] = a.get(key, 0) + t*v
        if not a[key]:
            del a[key]


def kron(a, b, size_b):
    return {(i*size_b+k, j*size_b+l): x*y
            for (i, j), x in a.items() for (k, l), y in b.items()}


def reduce_row(a, pivots):
    a = a.copy()
    for p, row in pivots.items():
        if p in a:
            add_scaled(a, row, -a[p])
    return a


def rref(rows):
    """Return nonzero rows in order of their normalized pivots."""
    pivots = {}
    for a in rows:
        a = reduce_row(a, pivots)
        if not a:
            continue
        p = min(a)
        scale = F(1)/a[p]
        new = {k: v*scale for k, v in a.items()}
        for old in pivots.values():
            if p in old:
                add_scaled(old, new, -old[p])
        pivots[p] = new
    assert all(min(a) == p and a[p] == 1 and a.keys() & pivots.keys() == {p}
               for p, a in pivots.items())
    return dict(sorted(pivots.items()))


def integers(a):
    """Return denominator and sparse integer numerator."""
    den = lcm(*(x.denominator for x in a.values()))
    return den, {ij: x.numerator * (den//x.denominator) for ij, x in a.items()}


def helper_graph():
    w = json.loads(Path(__file__).with_name("helper.json").read_text(encoding="utf-8"))
    rows = [list(map(F, row)) for row in w["W"]]
    assert len(rows) == 15 and all(len(row) == 6 for row in rows)
    gram, t = {}, []
    for offset in range(0, 15, 3):
        x, y, z = rows[offset:offset+3]
        for a, b in product(((x, y), (y, z)), repeat=2):
            block = {(i, j): a[0][i]*b[0][j] + a[1][i]*b[1][j]
                     for i, j in product(range(6), repeat=2)}
            block = {ij: v for ij, v in block.items() if v}
            t.append(block)
            if a == b:
                add_scaled(gram, block)
    assert gram == eye(6)
    reduced = rref(t)
    assert len(reduced) == 20
    perp = []
    for q in product(range(6), repeat=2):
        if q not in reduced:
            row = {p: -v[q] for p, v in reduced.items() if q in v}
            row[q] = 1
            perp.append(row)
    assert len(perp) == 16
    return t, perp


def lam(alpha):
    return F((-1)**alpha[0], 3**alpha[1])


def lattice():
    # Monomials are indexed by alpha - beta up to the common degree shift.
    coeff = {}
    for i, a in enumerate(POINTS):
        for j, b in enumerate(POINTS):
            delta = (a[0]-b[0], a[1]-b[1])
            coeff.setdefault(delta, {})[i, j] = lam(b)
    g = [eye(9), *coeff.values()]
    assert len(g) == len(rref(g)) == 26
    return g


def lift(perp):
    units = [{ij: 1} for ij in product(range(6), repeat=2)]
    rows = [kron(eye(2), e, 6) for e in units]
    rows += [kron({ij: 1}, a, 6) for ij in product(range(2), repeat=2) for a in perp]
    basis = rref(rows)
    assert len(basis) == 84 and not reduce_row(eye(12), basis)
    return list(basis.values())


def join(first, g):
    rows = first + [{(i+12, j+12): v for (i, j), v in a.items()} for a in g]
    rows += [{(i, j): 1} for i in range(D) for j in range(D) if (i < 12) != (j < 12)]

    def projected(sign):
        for a in rows:
            b = a.copy()
            add_scaled(b, transpose(a), sign)
            yield b

    basis = []
    for sign in (1, -1):
        part = rref(projected(sign))
        assert all(a.get((j, i)) == sign*v for a in part.values()
                   for (i, j), v in a.items())
        if sign == 1:
            assert not reduce_row(eye(D), part)
        basis.extend(part.values())
    assert len(basis) == len(rows) == 326
    return basis + [{} for _ in range(SECTORS - len(basis))]


def graph():
    """Canonical list H, symmetric RREF then skew RREF then twelve zeros."""
    return join(lift(helper_graph()[1]), lattice())


def kraus_pairs(basis=None):
    """Yield sector number and its two (denominator, numerator dict) matrices.

    Row indices are global. The common denominator clears H and the scalar
    factor (1+c) simultaneously, using H=A/q and c=sum(A_ij^2)/q^2.
    """
    if basis is None:
        basis = graph()
    for s, h in enumerate(basis):
        q, a = integers(h)
        norm = sum(v*v for v in a.values())
        base = s*WIDTH
        left = {(base+i, i): 1 for i in range(D)}
        right = {}
        for (i, j), v in a.items():
            top = 2*q*v
            right[base+i, j] = top
            for l in range(D):
                if j == l:
                    continue
                pair = (j, l) if j < l else (l, j)
                row = base + D + i*len(PAIRS) + PAIRS[pair]
                right[row, l] = top if j < l else -top
        tail = q*q - norm
        if tail:
            for j in range(D):
                right[base + WIDTH - D + j, j] = tail
        yield s, (26, left), (26*(q*q+norm), right)


def kraus_entries():
    """Stream every nonzero (operator, output, input, Fraction), zero-based."""
    for s, left, right in kraus_pairs():
        for k, (den, values) in enumerate((left, right)):
            for (row, col), v in values.items():
                yield 2*s+k, row, col, F(v, den)


def gram(a, b):
    """Sparse A^T B of actual integer numerators."""
    by_row = {}
    for (row, col), v in b.items():
        by_row.setdefault(row, []).append((col, v))
    out = {}
    for (row, i), v in a.items():
        for j, w in by_row.get(row, ()):
            out[i, j] = out.get((i, j), 0) + v*w
    return {ij: v for ij, v in out.items() if v}


def check_coordinates(s, h, da, a, db, b):
    """Decode occupied rows and check the wedge signs as well as their norms."""
    offset = s*WIDTH
    assert da == 26 and a == {(offset+i, i): 1 for i in range(D)}
    q, v = integers(h)
    norm = sum(t*t for t in v.values())
    assert db == 26*(q*q+norm)
    # Each nonzero H_ij contributes one top entry and D-1 wedge entries.
    assert len(b) == D*len(h) + D*(q*q != norm)
    pairs = sorted(PAIRS)
    for (row, col), value in b.items():
        r = row - offset
        if r < D:
            assert value == 2*q*v.get((r, col), 0)
        elif r < WIDTH-D:
            i, p = divmod(r-D, comb(D, 2))
            j, l = pairs[p]
            wedge = v.get((i, j), 0)*(col == l) - v.get((i, l), 0)*(col == j)
            assert value == 2*q*wedge
        else:
            assert r == WIDTH-D+col and value == q*q-norm


def check_kraus(basis):
    assert WIDTH == 4452 and OUTPUT == 1_504_776
    assert len(basis) == 338 and all(basis[:326]) and not any(basis[326:])
    total = nonzeros = 0
    for s, (da, a), (db, b) in kraus_pairs(basis):
        check_coordinates(s, basis[s], da, a, db, b)
        for den, entries in ((da, a), (db, b)):
            assert isinstance(den, int) and den > 0
            assert all(row//WIDTH == s and 0 <= col < D and isinstance(v, int) and v
                       for (row, col), v in entries.items())
            nonzeros += len(entries)
            total += F(1, 676)
        # Different sectors have disjoint row supports by the check above.
        for den, num in ((da, a), (db, b)):
            assert den % 26 == 0
            assert gram(num, num) == {(i, i): (den//26)**2 for i in range(D)}
        h = basis[s]
        ab, ba = gram(a, b), gram(b, a)
        c = sum(v*v for v in h.values())
        restored = {ij: F(676*v, 2*da*db)*(1+c) for ij, v in ab.items()}
        assert restored == h and ba == transpose(ab)
        # Mixing each pair to (A +/- tau B)/sqrt(2), with tau=1 or i,
        # gives orthogonal ranges iff tau A^T B = conjugate(tau) B^T A.
        sign = 1 if h == transpose(h) else -1
        assert ba == {ij: sign*v for ij, v in ab.items()}
    assert total == 1
    return nonzeros


def check_bell(basis, t):
    """Compress every restricted H tensor T by I_2 tensor vec(I_6)/sqrt(6)."""
    first = [{ij: v for ij, v in h.items() if max(ij) < 12} for h in basis]
    first = [integers(h)[1] for h in first if h]
    assert len(first) == 84
    seen_scalar = False
    for x, y in product(first, [integers(h)[1] for h in t]):
        # Omit only a common nonzero scalar, including the Bell factor 1/6.
        out = [[0, 0], [0, 0]]
        for (i, j), v in x.items():
            out[i//6][j//6] += v*y.get((i % 6, j % 6), 0)
        assert out[0][0] == out[1][1] and out[0][1] == out[1][0] == 0
        seen_scalar |= bool(out[0][0])
    assert seen_scalar
    return len(first)*len(t)


def check_lattice(g, n):
    """Test the code with n copies of G and one noiseless (n+1)-level input."""
    weights = {1: (1, 1), 2: (3, 2, 3)}[n]
    small = list(product(range(2), repeat=2))
    blocks = {}
    for i in range(n):
        for j in range(n+1):
            target = F(1, 2*j-(2*i+1))
            delta, = [beta for beta in small if lam(beta) == target]
            # Encode alpha as alpha+delta_ij in the j-th side branch.
            idx = [POINTS.index((a+delta[0], b+delta[1])) for a, b in small]
            assert len(set(idx)) == 4
            for k, h in enumerate(g):
                blocks[i, j, k] = {(u, v): h[x, y] for u, x in enumerate(idx)
                                   for v, y in enumerate(idx) if (x, y) in h}
    # The noiseless graph is scalar. Orthogonal j labels leave only diagonal
    # terms, each weighted by the square of its encoding amplitude.
    for word in product(range(len(g)), repeat=n):
        out = {}
        for j, w in enumerate(weights):
            term = eye(1)
            for i, k in enumerate(word):
                term = kron(term, blocks[i, j, k], 4)
            add_scaled(out, term, F(w, sum(weights)))
        assert out == ({} if any(word) else eye(4**n))
    return len(g)**n


def check_iteration():
    dims = [4]  # one Bell-assisted qubit followed by the one-use lattice code
    for k in range(1, 257):
        prev = dims[-1]
        d = 16*(prev//3)
        # d >= (16/3) prev - 32/3. The shift below absorbs the floor loss.
        assert 3*(13*d-32) >= 16*(13*prev-32)
        assert 3**k * (13*d-32) >= 20 * 16**k
        dims.append(d)
    return dims


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled.")
    t, perp = helper_graph()
    first, g = lift(perp), lattice()
    basis = join(first, g)
    sym = sum(bool(h) and h == transpose(h) for h in basis)
    skew = sum(bool(h) and h != transpose(h) for h in basis)
    assert (sym, skew) == (165, 161)
    print(f"Dimensions: T={len(t)}, Tperp={len(perp)}, lift={len(first)}, G={len(g)}")
    print(f"Graph: {sym} symmetric + {skew} skew = {sym+skew}, 12 zero pads")
    count = check_kraus(basis)
    assert count == 62790
    print(f"Kraus: {2*SECTORS} operators, {OUTPUT} x {D}, {count} nonzero entries")
    print("Products: trace preserving, graph recovered, orthogonal after pair mixing")
    print(f"Bell: {check_bell(basis, t)} scalar compressions, code dimension 2")
    print(f"Lattice: {check_lattice(g, 1)} and {check_lattice(g, 2)} compressions, "
          "code dimensions 4 and 16")
    dims = check_iteration()
    print(f"Iteration: {len(dims)-1} steps, first dimensions {dims[:6]}")


if __name__ == "__main__":
    main()
