"""Reusable local-factor searches. No symmetry or reality constraint between labs."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize

if not __debug__:
    raise SystemExit("Run without -O. These checks use Python assertions.")


def adj(x):
    return x.swapaxes(-1, -2).conj()


def spectral(vecs, vals):
    return (vecs*vals[..., None, :]) @ adj(vecs)


def power_factor(x, beta):
    """Return A=P**beta for a local state P, plus the adjoint derivative.

    P may be a full matrix or a list of flag blocks. Its trace is global.
    Every P occurs by choosing X=P**(beta/2) in the map below.
    """
    c = x @ adj(x)
    s, v = np.linalg.eigh(c)
    s = np.maximum(s, 0)
    r = 1 / beta
    n = (s**r).sum()
    a = c / n**beta

    def back(ga):
        ga = (ga + adj(ga))/2
        gc = ga - spectral(v, s**(r-1)) * (np.vdot(ga, c).real / n)
        return (2 / n**beta) * (gc @ x)

    return a, back


def power_trace(sqrt_rho, product, alpha):
    """Differentiate Tr[(sqrt(rho) product sqrt(rho))**alpha].

    sqrt_rho and product may be batched. Only derivative eigenvalues are
    floored for stability. A substantial negative eigenvalue is an error.
    """
    m = sqrt_rho @ product @ sqrt_rho
    ev, vec = np.linalg.eigh((m+adj(m))/2)
    scale = max(float(np.max(ev)), 1e-280)
    if ev.min() < -1e-10 * scale:
        raise ArithmeticError(f"PSD test failed: {ev.min()} at scale {scale}")
    f = np.maximum(ev, 0)**alpha
    df = alpha * np.maximum(ev, 1e-14 * scale)**(alpha-1)
    g = sqrt_rho @ spectral(vec, df) @ sqrt_rho
    return f.sum(), g


def hadamard_model(sqrt_rho, alpha):
    """Maximally correlated support |i,i>."""
    def value(a, b):
        f, g = power_trace(sqrt_rho, a*b, alpha)
        return f, g*b.conj(), g*a.conj()
    return value


def signs(n):
    s = np.array([[1.]])
    while len(s) < n:
        s = np.block([[s, s], [s, -s]])
    assert n == len(s)
    return s


def root_blocks(n, u):
    """Sqrt of omega, restricted to |i,x>|j,x>, indexed by i,j,x."""
    p, m = np.sqrt(u), np.sqrt(1-u)
    sig = signs(n)
    x = np.zeros((n, n, 2, 2))
    x[..., 0, 0] = x[..., 1, 1] = (p + m)/(2*n)
    x[..., 0, 1] = x[..., 1, 0] = (p - m)*sig/(2*n)
    return x


def flag_model(n, u, alpha, dense=False):
    """Full local matrices when dense, otherwise independent PSD flag blocks."""
    roots = root_blocks(n, u)
    if not dense:
        def value(a, b):
            f, g = power_trace(roots, a[:, None]*b[None, :], alpha)
            ga = (g*b[None, :].conj()).sum(axis=1)
            gb = (g*a[:, None].conj()).sum(axis=0)
            return f, ga, gb
    else:
        i, j, x = np.indices((n, n, 2)).reshape(3, -1)
        ia = 2*i + x
        ib = 2*j + x
        root = np.zeros((2*n*n, 2*n*n))
        for k, block in enumerate(roots.reshape(-1, 2, 2)):
            root[2*k:2*k+2, 2*k:2*k+2] = block
        ix_a, ix_b = np.ix_(ia, ia), np.ix_(ib, ib)

        def value(a, b):
            ax = a[ix_a]
            bx = b[ix_b]
            f, g = power_trace(root, ax*bx, alpha)
            ga, gb = np.zeros_like(a), np.zeros_like(b)
            np.add.at(ga, ix_a, g * bx.conj())
            np.add.at(gb, ix_b, g * ax.conj())
            return f, ga, gb
    return value


def pack(x):
    return np.ascontiguousarray(x, dtype=np.complex128).view(float).ravel()


def objective(value, alpha, shape):
    beta = (1-alpha)/alpha

    def fg(w):
        x, y = w.view(np.complex128).reshape((2,) + shape)
        a, da = power_factor(x, beta)
        b, db = power_factor(y, beta)
        f, ga, gb = value(a, b)
        return -f, -pack(np.stack([da(ga), db(gb)]))
    return fg


def factor_objective(root, a, support=None):
    """SVD before squaring for stability near rank-deficient local tests.

    The local state is (X X*)**r / Tr[(X X*)**r], r=a/(1-a).
    Each support row uses X_ia tensor Y_ib for its local indices.
    """
    rows = len(root)
    if support is None:
        d = rows
    else:
        d, ia, ib = support
    r = a/(1-a)

    def normalization(x):
        s, v = np.linalg.eigh(x @ adj(x))
        s = np.maximum(s, 0)
        n = (s**r).sum()
        return n, (spectral(v, s**(r-1)) @ x)/n

    def fg(w):
        x, y = w.view(np.complex128).reshape(2, d, d)
        nx, gx = normalization(x)
        ny, gy = normalization(y)
        multiplier = (nx*ny)**(a-1)
        xa, yb = (x, y) if support is None else (x[ia], y[ib])
        xy = (xa[:, :, None]*yb[:, None, :]).reshape(rows, d*d)
        mat = root @ xy
        u, s, vh = np.linalg.svd(mat, full_matrices=False)
        f = (s**(2*a)).sum() * multiplier
        g = (u * (s**(2*a-1))) @ vh
        g = (root @ g).reshape(rows, d, d) * multiplier
        rx = np.einsum("ijk,ik->ij", g, yb.conj())
        ry = np.einsum("ijk,ij->ik", g, xa.conj())
        if support is None:
            dx, dy = rx-f*gx, ry-f*gy
        else:
            dx, dy = -f*gx, -f*gy
            np.add.at(dx, ia, rx)
            np.add.at(dy, ib, ry)
        return -f, -2*a*pack(np.stack([dx, dy]))
    return fg


def starts(shape, count, rng):
    """Complex, diagonal, low-rank and nearly pure starts in both labs."""
    ident = np.broadcast_to(np.eye(shape[-1]), (2,) + shape)
    for k in range(count):
        kind = k % 8
        if kind == 0:
            # A small perturbation of the tracial state.
            r = rng.normal(size=ident.shape) + 1j*rng.normal(size=ident.shape)
            z = ident + 0.02*r/np.sqrt(shape[-1])
        elif kind in (1, 2):
            # Wishart states of varying ranks, with a full-rank perturbation.
            r = rng.normal(size=ident.shape) + 1j*rng.normal(size=ident.shape)
            if kind == 2:
                r[..., max(1, shape[-1]//3):] = 0
            z = r + 0.003*ident
        elif kind == 3:
            z = rng.normal(size=ident.shape)
        elif kind in (4, 5):
            r = np.exp(rng.uniform(-2, 2, size=ident.shape[:-1]))
            if kind == 4:
                r[1] = r[0]
            z = r[..., None]*ident
        elif kind == 6:
            z = np.broadcast_to(np.ones(ident.shape[-2:]), ident.shape).copy()
            z = z + ident*rng.uniform(.005, .5)
        else:
            r = rng.normal(size=ident.shape) + 1j*rng.normal(size=ident.shape)
            z = r
            z[1] = z[0].conj() + 0.01*z[1]
        yield z.astype(complex)


@dataclass
class Result:
    best: float
    status_failures: int
    max_iter: int
    check_error: float
    values: list


def run(value, alpha, shape, candidates, check=True, maxiter=400):
    fg = objective(value, alpha, shape)
    return run_factors(fg, candidates, check, maxiter)


def run_factors(fg, candidates, check=True, maxiter=400):
    vals = []
    errors = []
    bad = iters = 0
    for k, x in enumerate(candidates):
        x = x.copy().astype(complex)
        x[0] /= np.linalg.norm(x[0])
        x[1] /= np.linalg.norm(x[1])
        w = pack(x)
        f0, g = fg(w)
        if check and k == 0:
            rng = np.random.default_rng(18721)
            for _ in range(3):
                direction = rng.normal(size=w.size)
                direction /= np.linalg.norm(direction)
                h = 2e-6
                diff = (fg(w+h*direction)[0]-fg(w-h*direction)[0])/(2*h)
                errors.append(abs(diff - np.dot(direction, g)))
            assert max(errors) < 1e-7, errors
        res = minimize(fg, w, jac=True, method="L-BFGS-B",
                       options={"gtol": 1e-10, "ftol": 1e-14, "maxiter": maxiter, "maxls": 50})
        vals.append(max(-f0, -res.fun))
        bad += not res.success
        iters = max(iters, res.nit)
    assert np.isfinite(vals).all()
    return Result(max(vals), bad, iters, max(errors, default=0.), vals)
