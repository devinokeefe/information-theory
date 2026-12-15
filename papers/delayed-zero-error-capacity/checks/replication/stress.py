"""Floating-point controls. Run exact.py separately for the algebraic checks."""

import json
import os
from fractions import Fraction
from pathlib import Path

# Tiny repeated eigenproblems are faster with a single BLAS thread.
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

SEED = 20261215
TOL = 1e-10
ALERT = 1e-12


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def err(x):
    return float(np.max(np.abs(x)))


def load(d, f):
    path = Path(__file__).with_name(f"D{d}.json")
    rows = json.loads(path.read_text(encoding="utf-8"))
    w = np.array([[float(Fraction(v)) for v in row] for row in rows])
    k = np.zeros((2*f, 2*f, d))
    for i, (a, b, c) in enumerate(w.reshape(f, 3, d)):
        k[2*i:2*i+2, 2*i:2*i+2] = [[a, b], [b, c]]
    all_h = np.einsum("api,bpj->abij", k, k)
    trace_error = err(np.trace(all_h, axis1=0, axis2=1) - np.eye(d))
    h = all_h.reshape(-1, d*d)
    h = h[np.any(h, axis=1)]
    _, s, right = np.linalg.svd(h, full_matrices=True)
    check(len(s) == 4*f and s[-1] > TOL and trace_error < TOL, "helper reconstruction")
    t, perp = np.split(right.reshape(d*d, d, d), [len(s)])
    print(f"  helper  s_min={s[-1]:.9e}  condition={s[0]/s[-1]:.6f}"
          f"  trace error={trace_error:.3e}")
    return all_h, t, perp


def partner(perp, m):
    d = perp.shape[-1]
    units = np.eye(m*m).reshape(m*m, m, m)
    return np.concatenate([np.eye(m*d)[None] / np.sqrt(m*d),
                           np.array([np.kron(e, a) for e in units for a in perp])])


def physical_channel(p, helper):
    """Construct a trace-preserving channel and check the full joint error Gram."""
    n, _, d, _ = helper.shape
    size = p.shape[-1]
    m = size // d
    q = 1
    while q * (q-1) // 2 < len(p)-1:
        q += 1
    # The off-diagonal block perturbation has Frobenius norm 1/2 before /q.
    scale = 0.5 / np.sqrt(2 * (len(p)-1))
    g = np.eye(q*size).reshape(q, size, q, size)
    for i, j, a in zip(*np.triu_indices(q, 1), p[1:]):
        g[i, :, j, :] = scale * a
        g[j, :, i, :] = scale * a.T
    g = g.reshape(q*size, q*size) / q
    k = np.linalg.cholesky(g).T
    gram = k.T @ k
    gram_error = err(gram - g)
    gram = gram.reshape(q, size, q, size)
    trace_error = err(np.trace(gram, axis1=0, axis2=2) - np.eye(size))
    check(max(gram_error, trace_error) < TOL, "partner reconstruction")
    # Compress each actual Kraus-product pair against |Omega_D>.
    blocks = gram.reshape(q, m, d, q, m, d).transpose(0, 3, 1, 4, 2, 5)
    joint = blocks.reshape(-1, d*d) @ helper.reshape(-1, d*d).T / d
    joint = joint.reshape(q, q, m, m, n, n).transpose(2, 3, 0, 4, 1, 5)
    joint = joint.reshape(m, m, q*n, q*n)
    lam = np.trace(joint, axis1=0, axis2=1) / m
    residual = max(err(joint[i, j] - (lam if i == j else 0))
                   for i in range(m) for j in range(m))
    min_ev = np.linalg.eigvalsh(lam)[0]
    check(residual < TOL and abs(np.trace(lam)-1) < TOL and min_ev > -TOL,
          "Knill-Laflamme test")
    print(f"  m={m}     partner Kraus count={q}, joint count={q*n},"
          f" TP error={trace_error:.3e}, Gram error={gram_error:.3e}")
    print(f"          KL residual={residual:.3e}, trace error={abs(np.trace(lam)-1):.3e},"
          f" min eigenvalue={min_ev:.6e}")


def effective(rng, t, perp):
    """Direct complex compressions on a noncommutative operator system in M_3."""
    d, m = t.shape[-1], 3
    a = np.eye(m)
    b = np.diag([1, 0, -1])
    c = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    e = 1j * np.array([[0, 0, 0], [0, 0, 1], [0, -1, 0]])
    system = np.array([a, b, c, e])
    bell = np.kron(np.eye(m), np.eye(d).reshape(-1, 1)/np.sqrt(d))

    def normal(shape):
        return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

    def compress(x, y):
        return bell.T @ np.kron(x, y) @ bell

    largest = max(err(compress(np.kron(s, np.eye(d)), np.eye(d)) - s) for s in system)
    for _ in range(12):
        tails = normal((len(system), d, d))
        first = np.einsum("kij,kab->iajb", system, tails)
        other = np.einsum("kij,kab->iajb", normal((len(perp), m, m)), perp)
        h = np.einsum("k,kab->ab", normal(len(t)), t)
        result = compress((first + other).reshape(m*d, m*d), h)
        expected = np.einsum("kij,kab,ab->ij", system, tails, h) / d
        largest = max(largest, err(result - expected))
    check(largest < TOL, "effective graph")
    print(f"  M_3     four basis recoveries, 12 complex combinations, max error={largest:.3e}")


def transfer(b):
    """Matrix of X -> sum_B B X B^T for a real orthonormal basis."""
    d = b.shape[-1]
    rows = b.reshape(-1, d*d)
    check(err(rows @ rows.T - np.eye(len(rows))) < TOL, "basis orthogonality")
    p = (rows.T @ rows).reshape(d, d, d, d).transpose(0, 2, 1, 3).reshape(d*d, d*d)
    check(err(p - p.T) < TOL, "transpose closure")
    return p


def kernel(maps, y):
    """For fixed y the objective is x* kernel(maps,y) x, including complex x,y."""
    n = len(maps)
    dims = tuple(int(round(np.sqrt(len(p)))) for p in maps)
    interleave = tuple(k for j in range(n) for k in (j, n+j))
    rows = tuple(range(0, 2*n, 2)) + tuple(range(1, 2*n, 2))
    rho = np.outer(y.conj(), y).reshape(2*dims).transpose(interleave)
    rho = rho.reshape(tuple(d*d for d in dims))
    for k, p in enumerate(maps):
        rho = np.moveaxis(np.tensordot(p, rho, axes=(1, k)), 0, k)
    return rho.reshape(tuple(d for d in dims for _ in range(2))).transpose(rows).reshape(len(y), -1)


def direct_overlap(b, n, x, y):
    """Project x y^T directly, postponing the squaring to avoid cancellation."""
    d = b.shape[-1]
    order = tuple(k for j in range(n) for k in (j, n+j))
    w = np.outer(x, y).reshape((d,) * (2*n)).transpose(order).reshape((d*d,) * n)
    for k in range(n):
        w = np.moveaxis(np.tensordot(b.reshape(-1, d*d), w, axes=(1, k)), 0, k)
    return float(np.linalg.norm(w))


def power(v, n):
    result = v
    for _ in range(n - 1):
        result = np.kron(result, v)
    return result


def polish(b, x, y):
    """One-use Gauss-Newton correction on the two projective tangent spaces."""
    for _ in range(30):
        u = np.linalg.qr(x[:, None], mode="complete")[0][:, 1:]
        v = np.linalg.qr(y[:, None], mode="complete")[0][:, 1:]
        f = (b @ y) @ x
        jac = np.column_stack(((b @ y) @ u, (x @ b) @ v))
        step = np.linalg.lstsq(jac, -f, rcond=None)[0]
        if np.linalg.norm(step) < 1e-13:
            break
        dx, dy = np.split(step, 2)
        for j in range(20):
            a, c = x + u @ dx / 2**j, y + v @ dy / 2**j
            a /= np.linalg.norm(a)
            c /= np.linalg.norm(c)
            if np.linalg.norm((b @ c) @ a) < np.linalg.norm(f):
                x, y = a, c
                break
        else:
            break
    return x, y


def flagged(v, d, n, flag):
    """Insert the same logical label before each D-dimensional factor."""
    out = np.zeros((2, d) * n, dtype=v.dtype)
    out[(flag, slice(None)) * n] = v.reshape((d,) * n)
    return out.ravel()


def stress(rng, label, b, schedule, reference=None):
    """Alternate smallest-eigenvector minimizations from real and complex starts."""
    q = transfer(b)
    d = b.shape[-1]
    scores = {}
    for n, starts, sweeps in schedule:
        maps = (q,) * n
        best = np.inf
        if reference is not None:
            target, a, c = reference[n]
            best_x, best_y = flagged(a, d//2, n, 0), flagged(c, d//2, n, 1)
            best = direct_overlap(b, n, best_x, best_y)
            check(abs(best - target) < TOL, "distinct logical labels")
        for k in range(starts):
            if n > 1 and k == 0:
                base_loss, base_x, base_y = scores[1]
                x, y = power(base_x, n), power(base_y, n)
                trial = direct_overlap(b, n, x, y)
                check(abs(trial - base_loss**n) < TOL, "tensor product control")
                if trial < best:
                    best, best_x, best_y = trial, x, y
            else:
                y = rng.standard_normal(d**n)
                if k % 2:
                    y = y + 1j * rng.standard_normal(d**n)
                y /= np.linalg.norm(y)
            prev = np.inf
            for _ in range(2*sweeps):
                val, vec = np.linalg.eigh(kernel(maps, y))
                check(val[0] <= prev + TOL, "loss increased")
                prev = val[0]
                x, y = y, vec[:, 0]
            loss = direct_overlap(b, n, x, y)
            check(abs(loss**2 - prev) < TOL, "final loss")
            if n == 1:
                direct = np.linalg.norm(x @ (b @ y).T)
                check(abs(loss - direct) < TOL, "direct one-use overlap")
                if reference is None:
                    x, y = polish(b, x, y)
                    loss = direct_overlap(b, n, x, y)
                    check(loss <= direct + TOL, "one-use correction")
            if loss < best:
                best, best_x, best_y = loss, x, y
        scores[n] = best, best_x, best_y
        print(f"  {label:<8}n={n}  starts={starts:2}  sweeps={sweeps:2}"
              f"  smallest norm={best:.9e}  square={best**2:.9e}"
              + ("  tiny square" if best**2 < ALERT else ""))
    return scores


def run():
    print(f"NumPy {np.__version__}, PCG64 seed={SEED}, tol={TOL:.0e}, alert={ALERT:.0e}")
    rng = np.random.Generator(np.random.PCG64(SEED))
    for d, f in ((6, 5), (15, 15)):
        print(f"D={d} f={f}", flush=True)
        helper, t, perp = load(d, f)
        p = partner(perp, 2)
        physical_channel(p, helper)
        effective(rng, t, perp)
        bell = np.eye(d).ravel()/np.sqrt(d)
        control = abs(bell @ kernel((transfer(perp), transfer(t)), bell) @ bell)
        check(control < TOL, "known zero on mixed product")
        print(f"  mixed   squared Bell overlap (absolute roundoff)={control:.3e}")
        schedule = ([(1, 48, 50), (2, 12, 40), (3, 6, 30)] if d == 6
                    else [(1, 48, 50), (2, 6, 30)])
        stress(rng, "T", t, schedule)
        ref = stress(rng, "T-perp", perp, schedule)
        short = [(1, 24, 40)] + ([(2, 6, 30)] if d == 6 else [])
        stress(rng, "P_2", p, short, reference=ref)
    print("PASS  All numerical controls completed. Search minima are upper bounds only.")


if __name__ == "__main__":
    run()
