"""Independent finite checks of a flagged two-sender channel. Run with Python 3."""

import math
import os
from decimal import Decimal as D, localcontext
from functools import reduce
from itertools import product

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


H = np.array([[1, 1], [1, -1]]) / math.sqrt(2)
TOL = 2e-12


def h(x):
    assert 0 <= x <= 1
    if x in (0, 1):
        return 0.0
    return -(x*math.log(x) + (1-x)*math.log1p(-x)) / math.log(2)


def numerators(n):
    """Rows are Bob's basis, columns are AC. The first axis labels Eve."""
    q = np.zeros((6, 8, 4), complex)
    for a, c, x in product(range(2), repeat=3):
        q[x, 2*x+c, 2*a+c] = (-1)**(a*x)
        for y in range(2):
            z = (-1)**(a+c)
            q[2+2*x+y, 4+2*x+y, 2*a+c] = (-1)**(a*x+c*y) * (n + 1j*z)
    # The two flag sectors have denominators 2 and sqrt(8(n^2+1)).
    return q


def exact_ghz(n, k):
    """All entries and intermediate integer products here are below 2^53."""
    assert 1 <= k == n <= 4 or (k == 1 and 1 <= n <= 4096)
    q = numerators(n)
    den = 8 * (n*n + 1)
    v = q.reshape(6, 32)
    choi = (den//4) * v[:2].T @ v[:2].conj() + v[2:].T @ v[2:].conj()
    assert np.array_equal(choi, choi.round())
    assert np.array_equal(np.trace(choi.reshape(8, 4, 8, 4), axis1=0, axis2=2),
                          den * np.eye(4))
    # Orthogonal Bob supports make the complementary channel classical.
    support = np.any(q != 0, axis=2)
    assert np.all(support.sum(axis=0) == 1)
    blocks = [matrix[mask] for matrix, mask in zip(q, support)]
    for event in product(range(6), repeat=k):
        m = sum(e >= 2 for e in event)
        # GHZ fixes each sender's column across uses. Keep the two references.
        psi = np.ones((1, 4), complex)
        for e in event:
            psi = (psi[:, None, :] * blocks[e]).reshape(-1, 4)
        norm = int(np.vdot(psi, psi).real)
        assert norm * 2**(2*k+m) == 4 * 4**(k-m) * den**m
        x, y = 1, 0
        for _ in range(m):
            x, y = n*x-y, x+n*y
        # Trace and determinant determine both eigenvalues of each qubit.
        for ref in (1, 2):
            mat = np.moveaxis(psi.reshape(-1, 2, 2), ref, 0).reshape(2, -1)
            g = mat @ mat.conj().T
            det = g[0, 0]*g[1, 1] - g[0, 1]*g[1, 0]
            assert g.trace() == norm
            assert det == (16*x*x*y*y if ref == 1 or m == k else norm**2//4)
        bob = psi @ psi.conj().T
        expected = np.zeros_like(bob)
        expected[0, 0] = norm if m == k else norm//2
        if m < k:
            expected[-1, -1] = norm//2
        assert np.array_equal(bob, expected)
    return 6**k


def dense(n, k, a, c):
    """Apply the full Stinespring matrix and take four bipartite entropies."""
    d = 2**k
    w = numerators(n)
    w[:2] /= 2
    w[2:] /= math.sqrt(8 * (n*n+1))
    w = reduce(np.kron, [w.reshape(48, 4)] * k)
    axes = np.arange(4*k).reshape(2, k, 2).transpose(0, 2, 1).ravel()
    w = w.reshape([6, 8]*k + [2, 2]*k).transpose(axes).reshape(6**k, 8**k, d, d)
    psi = np.einsum("ebij,ri,sj->ebrs", w, a, c, optimize=True)

    def entropy(side):
        other = tuple(j for j in range(4) if j not in side)
        rows = math.prod(psi.shape[j] for j in side)
        u = psi.transpose(side + other).reshape(rows, -1)
        p = np.linalg.svd(u, compute_uv=False)**2
        assert abs(p.sum() - 1) < TOL
        return -(p[p > 0] * np.log2(p[p > 0])).sum()

    return np.array([entropy((1, 3)), entropy((1, 2)), entropy((1,))]) - entropy((0,))


def branch_entropy(mats):
    """Sum p(event) S(conditional reduced state) over the event axis."""
    eig = np.linalg.svd(mats, compute_uv=False)**2
    p = eig.sum(axis=-1, keepdims=True)
    # Log differences stay finite even for subnormal singular-value squares.
    logp = np.log2(p, where=p > 0, out=np.zeros_like(p))
    logeig = np.log2(eig, where=eig > 0, out=np.zeros_like(eig))
    return (eig * (logp - logeig)).sum(axis=(-1, -2))


def conditional(n, k, a, c):
    """Apply phases and X projections for every flag pattern, with no Eve array."""
    d = 2**k
    z = 1 - 2 * np.array(list(product(range(2), repeat=k)))
    psi = a[:, None, :, None] * c[None, :, None, :]
    hx = reduce(np.kron, [H]*k)
    values = np.zeros(3)
    for flags in product(range(2), repeat=k):
        phase = np.exp(1j * math.atan(1/n) * ((z * flags) @ z.T))
        hy = reduce(np.kron, [H if flag else np.eye(2) for flag in flags])
        out = np.einsum("xa,rsac,yc->xyrs", hx, psi*phase, hy, optimize=True)
        measured = sorted(range(1, k+1), key=lambda i: -flags[i-1])
        out = out.reshape(d, *([2]*k), len(a), len(c)).transpose(0, *measured, k+1, k+2)
        out = out.reshape(d * 2**sum(flags), d // 2**sum(flags), len(a), len(c))
        assert abs(np.vdot(out, out).real - 1) < TOL
        # Given the complete event, R_A R_C B_remaining is pure.
        for j, axis in enumerate((2, 3, 1)):
            mats = np.swapaxes(out, 1, axis).reshape(len(out), out.shape[axis], -1)
            values[j] += branch_entropy(mats)
    return values/d


def random_root(rng, shape):
    x = rng.standard_normal(shape) + 1j*rng.standard_normal(shape)
    return x / np.linalg.norm(x, axis=(-2, -1), keepdims=True)


def ghz(k):
    return np.eye(2**k)[[0, -1]] / math.sqrt(2)


def ghz_values(n, k):
    t = math.atan(1/n)
    ent = [h(math.sin(m*t)**2) for m in range(k+1)]
    ia = math.fsum(math.comb(k, m) * e for m, e in enumerate(ent)) / 2**k
    return np.array([ia, 1-2.**(-k) + ent[-1]/2**k, 1-2.**(-k)])


def small_blocks():
    rng = np.random.default_rng(51927)
    dense_errors, ghz_errors, gaps = [], [], []
    for k in range(1, 6):
        d = 2**k
        g = ghz(k)
        # Pair a coherent cat in the X basis with a nearly rank-one root.
        cat = g @ reduce(np.kron, [H]*k)
        skew = np.diag([1., 1j*1e-6]) @ cat
        skew /= np.linalg.norm(skew)
        cases = [(g, g), (skew, cat), (cat, skew)]
        for r, s in [(1, 2), (3, 2), (2, 3)]:
            cases.append((random_root(rng, (r, d)), random_root(rng, (s, d))))
        if k <= 4:
            cases += [(np.eye(d)/math.sqrt(d),)*2,
                      (random_root(rng, (d, d)), random_root(rng, (d, d)))]
        for n in (math.ceil(math.sqrt(2)*k), 16, 4096):
            for j, (a, c) in enumerate(cases):
                values = conditional(n, k, a, c)
                assert np.all(np.isfinite(values))
                if k <= 2:
                    dense_errors.append(max(abs(values - dense(n, k, a, c))))
                if j == 0:
                    ghz_errors.append(max(abs(values - ghz_values(n, k))))
                assert min(values) >= -TOL
                assert values[0] + values[1] >= values[2] - TOL
                for b in (k, k+1):
                    q = (b*math.atan(1/n))**2
                    if q < .5:
                        gaps.append((h(q) + k*q - values[0], n, k, b, j))
    assert max(dense_errors + ghz_errors) < TOL
    assert min(gaps)[0] > TOL
    gap, n, k, b, _ = min(gaps)
    print(f"Direct comparisons: {len(dense_errors)} isometry, {len(ghz_errors)} GHZ, "
          f"max error < {TOL:g}")
    print(f"Block bounds: {len(gaps)} checks, min slack {gap:.6e} (n={n}, k={k}, b={b})")


def one_use():
    # Root columns in the X basis. Vary the outcome bias and complex overlap.
    def root(p, overlap):
        return [[math.sqrt(p), overlap * math.sqrt(1-p)],
                [0, math.sqrt((1-p) * (1-abs(overlap)**2))]]

    grid = np.array([root(p, z)
                     for p in (.5, .499, .25, 1e-8, .75, 1-1e-8, 0., 1.)
                     for z in (0., .001, .7, -.7, .7j, -.7j, 1-1e-8, 1., 1j)])
    rng = np.random.default_rng(9301)
    a = np.concatenate([np.repeat(grid, len(grid), axis=0), random_root(rng, (4096, 2, 2))])
    c = np.concatenate([np.tile(grid, (len(grid), 1, 1)), random_root(rng, (4096, 2, 2))])
    margins, count = [], 0
    for n in (2, 3, 4, 8, 16, 64, 256, 4096):
        assert exact_ghz(n, 1) == 6
        # Tune destructive interference in outcome ++, then perturb the overlap.
        p = 1/(n+1)
        aa = np.concatenate([a, [root(p, 1j), root(p, (1-1e-8)*1j)]])
        cc = np.concatenate([c, [root(p, 1.), root(p, 1-1e-8)]])
        psi = aa[:, :, None, :, None] * cc[:, None, :, None, :]
        # In the X basis ZZ flips both outcome indices. Flag 0 contributes zero.
        out = (n*psi + 1j*psi[..., ::-1, ::-1]) / math.sqrt(n*n+1)
        assert np.linalg.norm(out[-2, :, :, 0, 0]) < 1e-15
        vals = branch_entropy(out.reshape(-1, 2, 2, 4).transpose(0, 3, 1, 2)) / 2
        assert np.all(np.isfinite(vals))
        for j in (0, 87, -3, -1):
            assert abs(vals[j] - dense(n, 1, aa[j] @ H, cc[j] @ H)[0]) < TOL
        bound = h(1/(1+n*n))/2
        assert abs(vals[0] - bound) < TOL
        trial_gap = bound - vals[1:].max()
        assert trial_gap > 0
        margins.append((trial_gap, n))
        count += len(vals)
    gap, n = min(margins)
    assert gap > 0 and n == 4096
    # Check the closest pair independently. One X distribution is (.499,.501),
    # the other uniform, and all X columns are orthogonal within each sender.
    p, u = D(".499"), D(1)/(1+n*n)
    fine_gap = (h_decimal(p + u*(1-2*p)) - h_decimal(p))/2
    assert fine_gap > 0 and abs(gap - float(fine_gap)) < 1e-15
    print(f"One use: {count} pairs, 8 equality witnesses, "
          f"min other slack {fine_gap:.6e} (n={n})")


def h_decimal(x):
    assert 0 <= x <= 1
    if x in (0, 1):
        return D(0)
    return -(x*x.ln() + (1-x)*(1-x).ln()) / D(2).ln()


def binomial(n):
    """All terms, with complex powers of (n+i)/sqrt(n^2+1) via real recurrences."""
    s = D(1) / D(1+n*n).sqrt()
    c = n*s
    x, y = D(1), D(0)
    p = D(2)**(-n)
    ia = mass = D(0)
    for m in range(n+1):
        hm = h_decimal(y*y)
        ia += p*hm
        mass += p
        if m < n:
            x, y = c*x-s*y, s*x+c*y
            p = p*(n-m)/(m+1)
    assert abs(mass-1) < D("1e-55") and abs(x*x+y*y-1) < D("1e-55")
    return ia, hm


def angle(n):
    """Alternating arctangent series, used only for n >= 32."""
    assert n >= 32
    x = term = D(1)/n
    for j in range(1, 26):
        term /= -n*n
        x += term/(2*j+1)
    return x


def long_blocks():
    x = term = D(".5")
    for j in range(1, 26):
        term *= -D(".25") / (2*j*(2*j+1))
        x += term
    limit = h_decimal(x*x)
    a_slack, c_slack, sum_slack, excess = [], [], [], []
    separations = []
    quarter = D(".25")
    for n in (1, 2, 3, 4, 8, 32, 128, 512, 2048, 8192, 32768):
        ia, last = binomial(n)
        tiny = D(2)**(-n)
        # Avoid subtracting rounded numbers close to 1 for I_C - I_sum.
        excess.append(tiny*last)
        a_slack.append(ia-quarter)
        c_slack.append(1-quarter-tiny*(1-last))
        sum_slack.append(1-2*quarter-tiny)
        if n <= 8:
            assert abs(float(ia) - ghz_values(n, n)[0]) < TOL
        if n < 32:
            continue
        print(f"  {n:5d}  {ia:.10f}  {abs(ia-limit):.6e}")
        rate = quarter/n
        for b in (1, 2, 4, 8):
            q = (b*angle(n))**2
            assert q < D(".5")
            # Divide the bound by k. The common ceiling is attained at k=1
            # for the expression h(q)/k + q and bounds all convex mixtures.
            ceiling = h_decimal(q) + q
            separations.append((rate-ceiling, n, b, rate/ceiling))
    assert min(a_slack) > 0 and min(c_slack) > 0 and min(excess) > 0
    assert min(sum_slack) == 0 and min(sum_slack[1:]) > 0
    assert abs(ia-limit) < D(".0001")
    print(f"Limit {limit:.10f}, min block slacks A={min(a_slack):.6f}, "
          f"C={min(c_slack):.6f}, sum=0 (next {min(sum_slack[1:]):.6f})")
    print(f"Min I_C minus sum: {min(excess):.6e}")
    positive = [row for row in separations if row[0] > 0]
    delta, n, b, _ = min(positive)
    assert all((gap > 0) == (n >= 128*b*b) for gap, n, b, _ in separations)
    print(f"Strict separations: {len(positive)}/{len(separations)}, "
          f"min gap {delta:.6e} (n={n}, b={b})")
    print("Ratios at n=32768 for b=1,2,4,8: " +
          " ".join(f"{r:.6f}" for _, n, b, r in positive if n == 32768))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so checks are enabled.")
    print("Exact GHZ branches:", sum(exact_ghz(n, n) for n in range(1, 5)))
    small_blocks()
    with localcontext() as ctx:
        ctx.prec = 64
        one_use()
        print("      n  I_A           abs error to limit")
        long_blocks()
