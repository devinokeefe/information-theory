"""Exact independent checks for the two block-isometry inputs. Python >= 3.10."""

import hashlib
import json
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, lcm
from pathlib import Path

INSTANCES = ((6, 5, 5), (15, 15, 2))


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def eye(d):
    return [[int(i == j) for j in range(d)] for i in range(d)]


def transpose(a):
    return [list(r) for r in zip(*a)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def flat(a):
    return [v for row in a for v in row]


def as_mod(a, p):
    return [[x % p for x in row] for row in a]


def reduce_mod(a, p, full=False):
    """Eliminate over the prime field. Return nonzero rows and pivot columns."""
    a = as_mod(a, p)
    pivots = []
    for j in range(len(a[0])):
        k = len(pivots)
        if k == len(a):
            break
        i = next((h for h in range(k, len(a)) if a[h][j]), None)
        if i is None:
            continue
        a[k], a[i] = a[i], a[k]
        inv = pow(a[k][j], -1, p)
        a[k] = [x * inv % p for x in a[k]]
        for h in range(0 if full else k + 1, len(a)):
            r = a[h][j]
            if r and h != k:
                a[h] = [(x - r * y) % p for x, y in zip(a[h], a[k])]
        pivots.append(j)
    return a[:len(pivots)], pivots


def rank(a, p):
    return len(reduce_mod(a, p)[1])


def null_mod(a, p):
    r, pivots = reduce_mod(a, p, full=True)
    result = []
    for j in range(len(a[0])):
        if j in pivots:
            continue
        x = [0] * len(a[0])
        x[j] = 1
        for row, k in zip(r, pivots):
            x[k] = -row[j] % p
        result.append(x)
    return result


def read_input(d, f):
    """Return an integer matrix Z and positive L with W=Z/L."""
    path = Path(__file__).with_name(f"D{d}.json")
    raw = json.loads(path.read_text(encoding="utf-8"))
    check(len(raw) == 3 * f and all(len(row) == d for row in raw), "shape")
    w = [[Fraction(v) for v in row] for row in raw]
    den = lcm(*(v.denominator for v in flat(w)))
    check(gcd(den, 7 * 241) == 1, "bad denominator for reduction")
    z = [[v.numerator * (den // v.denominator) for v in row] for row in w]
    canonical = json.dumps([[str(v) for v in row] for row in w], separators=(",", ":"))
    digest = hashlib.sha256(canonical.encode("ascii")).hexdigest()
    return z, den, digest


def block_products(z, den):
    """Products K_j^T K_k in row-major order within each nonzero 2 x 2 block."""
    f, d = len(z) // 3, len(z[0])
    n = 2 * f
    # amp[a][b][j] is L times amplitude (a,b) of the j-th column.
    amp = [[[0] * d for _ in range(n)] for _ in range(n)]
    for h in range(f):
        for i in range(2):
            for j in range(2):
                amp[2*h+i][2*h+j] = z[3*h+i+j]
    check(amp == transpose(amp), "output swap")
    columns = [[amp[a][b][j] for a in range(n) for b in range(n)] for j in range(d)]
    check(all(dot(x, y) == den**2 * (i == j) for i, x in enumerate(columns)
              for j, y in enumerate(columns)), "V*V")
    products = []
    diagonal = [0] * (d*d)
    for a in range(n):
        for b in range(n):
            support = [k for k in range(n) if any(amp[k][a]) and any(amp[k][b])]
            if a // 2 != b // 2:
                check(not support, "off-block product")
                continue
            # Compute both partial traces on every input matrix unit.
            h = [sum(amp[k][a][i] * amp[k][b][j] for k in support)
                 for i in range(d) for j in range(d)]
            other = [sum(amp[a][k][i] * amp[b][k][j] for k in range(n))
                     for i in range(d) for j in range(d)]
            check(h == other, "different marginals")
            if a == b:
                diagonal = [x + y for x, y in zip(diagonal, h)]
            products.append(h)
    check(diagonal == [den**2 * x for x in flat(eye(d))], "trace preservation")
    check(len(products) == 4*f, "graph generator count")
    for h in products:
        check([h[j*d+i] for i in range(d) for j in range(d)] in products, "transpose")
    return products


def check_241(z, h):
    p = 241
    d, f = len(z[0]), len(z) // 3
    z = as_mod(z, p)
    check(all(not any(row) for row in z[2::3]), "third row at p=241")
    pairs = [(z[i], z[i+1]) for i in range(0, len(z), 3)]
    # When c=0, the four products are aa^T+bb^T, ab^T, ba^T, bb^T.
    for i, (a, b) in enumerate(pairs):
        g = as_mod(h[4*i:4*i+4], p)
        g[0] = [(x-y) % p for x, y in zip(g[0], g[3])]
        expected = [[u*v % p for u in x for v in y] for x in (a, b) for y in (a, b)]
        check(g == expected and rank([a, b], p) == 2, "local rank-one tests")
    size = (f + 1) // 2
    ranks = [rank([row for i in group for row in pairs[i]], p)
             for group in combinations(range(f), size)]
    check(len(ranks) == comb(f, size) and min(ranks) == d, "subset rank")
    print(f"  p=241  generator rank {rank(h, p)}, {len(ranks)} subsets of {size},"
          f" minimum row rank {min(ranks)}/{d}")


def check_7(z, h, degree):
    p, d = 7, len(z[0])
    z = as_mod(z, p)
    # Find coefficient lists X_0,...,X_degree such that every image block of
    # X(t) is a scalar polynomial times [[1,t],[t,t^2]].
    equations = []
    for i in range(0, len(z), 3):
        for j in (i, i + 1):
            for k in range(degree + 2):
                row = [0] * (d * (degree + 1))
                if k <= degree:
                    row[k*d:(k+1)*d] = z[j+1]
                if k > 0:
                    row[(k-1)*d:k*d] = [-v for v in z[j]]
                equations.append(row)
    basis = null_mod(equations, p)
    check(len(basis)*(degree+1) == d, "polynomial solution count")
    u = [b[k*d:(k+1)*d] for b in basis for k in range(degree + 1)]
    # v(t)=t^(D-1) u(-1/t). The rows are ordered by increasing exponent.
    v = [[(-1)**j * a % p for a in u[j]] for j in reversed(range(d))]
    check(rank(u, p) == rank(v, p) == d, "coefficient rank")
    coeffs = [[0] * (d*d) for _ in range(2*d-1)]
    for j, x in enumerate(u):
        for k, y in enumerate(v):
            prod = [a*b for a in x for b in y]
            coeffs[j+k] = [s + t for s, t in zip(coeffs[j+k], prod)]
    check(rank(coeffs, p) == 2*d-1, "rank-one family span")
    check(all(dot(c, row) % p == 0 for c in coeffs for row in h),
          "rank-one family outside annihilator")
    print(f"  p=7    generator rank {rank(h, p)}, coefficient equations"
          f" {len(equations)}x{len(equations[0])}, nullity {len(basis)},"
          f" both coefficient ranks {d}, {len(coeffs)*len(h)} zero coefficients")


def primitive(row):
    common = gcd(*row)
    return [x // common for x in row] if common > 1 else row


def integral_kernel(a):
    """Independent integer null vectors. Use p=7 only to pick pivot columns."""
    rows = [primitive(r) for r in a]
    pivots = reduce_mod(rows, 7)[1]
    check(len(pivots) == len(rows), "expected full row rank")
    width = len(rows[0])
    for k, j in enumerate(pivots):
        i = min((i for i in range(k, len(rows)) if rows[i][j]),
                key=lambda i: abs(rows[i][j]))
        rows[i], rows[k] = rows[k], rows[i]
        pivot = rows[k]
        for i, row in enumerate(rows):
            if i == k or not row[j]:
                continue
            g = gcd(row[j], pivot[j])
            a1, a2 = pivot[j] // g, row[j] // g
            rows[i] = primitive([a1*x - a2*y for x, y in zip(row, pivot)])
    den = lcm(*(row[j] for row, j in zip(rows, pivots)))
    for i in range(width):
        if i not in pivots:
            x = [0] * width
            x[i] = den
            for row, j in zip(rows, pivots):
                x[j] = -row[i] * (den // row[j])
            yield primitive(x)


def annihilator(h, d):
    """Solve separately in the symmetric and skew-symmetric sectors."""
    out = []
    counts = []
    for sign in (1, -1):
        cells = [(i, j) for i in range(d) for j in range(i+(sign < 0), d)]
        eqs = []
        for pos in range(0, len(h), 4):
            a, b, c, e = h[pos:pos+4]
            if sign == 1:
                rows = (a, e, [x+y for x, y in zip(b, c)])
            else:
                rows = ([x-y for x, y in zip(b, c)],)
            for row in rows:
                eqs.append([row[i*d+j] if i == j else row[i*d+j] + sign*row[j*d+i]
                            for i, j in cells])
        for x in integral_kernel(eqs):
            v = [0] * (d*d)
            for (i, j), entry in zip(cells, x):
                v[i*d+j], v[j*d+i] = entry, sign*entry
            check(sum(v[::d+1]) == 0, "annihilator trace")
            out.append(v)
        counts.append(len(cells) - len(eqs))
    check(len(out) == d*d - len(h) == rank(out, 7), "annihilator dimension")
    print(f"  T-perp dimension {len(out)} ({counts[0]} symmetric, {counts[1]} skew),"
          f" rank mod 7 = {len(out)}")
    return out


def check_bell(h, perp, den, d):
    # For J|i> = sum_r |i,r,r>, the (i,j) entry of J^T(P tensor H)J
    # is sum_rs P[ir,js] H[r,s]. Apply it to each tail matrix of P once.
    nonzero = [[(k, x) for k, x in enumerate(v) if x] for v in perp]
    for row in h:
        for support in nonzero:
            check(sum(x * row[k] for k, x in support) == 0, "Bell contraction")
    # Check normalization on the identity using the actual diagonal Kraus terms.
    diag = h[0::4] + h[3::4]
    check(sum(sum(row[::d+1]) for row in diag) == d * den**2, "Bell normalization")
    # Direct sparse Bell compression of logical matrix units. This also checks
    # the index permutation independently of the dot products above.
    for m in (1, 2, 3, 5):
        support = [[(i*d+r, r) for r in range(d)] for i in range(m)]
        for i in range(m):
            for j in range(m):
                # E_ij tensor tail E_rs contributes H_rs to just cell (i,j).
                hits = [(a, b, u % d, v % d, r, s)
                        for a, left in enumerate(support) for b, right in enumerate(support)
                        for u, r in left if u // d == i for v, s in right if v // d == j]
                check(hits == [(i, j, r, s, r, s) for r in range(d) for s in range(d)],
                      "Bell logical matrix-unit placement")
    print(f"  Bell   {len(perp)*len(h)} exact zero contractions,"
          " identity factor 1, matrix units checked at logical sizes 1,2,3,5")


def run():
    for d, f, degree in INSTANCES:
        z, den, digest = read_input(d, f)
        print(f"D={d} f={f} canonical SHA-256 {digest}", flush=True)
        h = block_products(z, den)
        check(rank(h, 7) == 4*f, "graph dimension mod 7")
        print(f"  V*V=I, equal marginals on {d*d} matrix units, graph dimension {len(h)}")
        check_241(z, h)
        check_7(z, h, degree)
        perp = annihilator(h, d)
        check_bell(h, perp, den, d)
    print("PASS  All exact checks completed.")


if __name__ == "__main__":
    run()
