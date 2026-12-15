"""Finite-N numerical checks for the signed Bell-flag example."""

from itertools import chain

import numpy as np

from interior import WITNESS_T, decimal_values
from search import adj, factor_objective, flag_model, pack, run, run_factors, signs, spectral, starts

# N=1 is a control with no flag randomization.
ORDERS = (".501", ".505", ".51", ".525", ".55", ".60", ".64", ".66", ".666")
SIZES = (1, 2, 4, 8, 16, 32)


def density_power(p, exponent):
    s, v = np.linalg.eigh(p)
    return spectral(v, np.maximum(s, 0)**exponent)


def explicit_root(n, u):
    # Columns in full tensor order (i,x;j,y), built without compressed matrices.
    cols = []
    for i, j in np.ndindex(n, n):
        sign = (-1)**((i & j).bit_count())
        for lam, phase in [(u, sign), (1-u, -sign)]:
            c = np.zeros((2*n, 2*n))
            c[2*i, 2*j] = 1
            c[2*i+1, 2*j+1] = phase
            cols.append(c.ravel()*np.sqrt(lam/2)/n)
    return np.stack(cols)


def validate(n, a, u, w, rng):
    root = explicit_root(n, u)
    state = (root.T @ root).reshape([2*n]*4)
    for i in [0, 1]:
        marginal = np.trace(state, axis1=i, axis2=i+2)
        assert np.max(abs(marginal-np.eye(2*n)/(2*n))) < 1e-14
    beta = (1-a)/a
    for _ in range(2):
        shape = (2, 2*n, 2*n)
        x = rng.normal(size=shape)+1j*rng.normal(size=shape)
        p = x @ adj(x)
        p /= np.trace(p, axis1=-1, axis2=-2)[:, None, None]
        left, right = density_power(p, beta/2)
        sv = np.linalg.svd(root @ np.kron(left, right), compute_uv=False)
        direct = (sv**(2*a)).sum()
        dense = flag_model(n, u, a, dense=True)(*density_power(p, beta))[0]
        assert abs(direct-dense) < 3e-13
        blocks = np.stack([p[:, 2*i:2*i+2, 2*i:2*i+2] for i in range(n)], axis=1)
        pinched = flag_model(n, u, a)(*density_power(blocks, beta))[0]
        assert dense <= pinched+3e-13
    if n == 2:
        # Tensor-order columns are A1,B1,A2,B2. The local parity biases
        # use A1,A2 and B1,B2 independently.
        index = np.indices([2*n]*4).reshape(4, -1)
        pa = 1-2*((index[0]+index[2])%2)
        pb = 1-2*((index[1]+index[3])%2)
        test = ((1+float(WITNESS_T)*pa)*(1+float(WITNESS_T)*pb)/(2*n)**4)**(beta/2)
        sv = np.linalg.svd(np.kron(root, root)*test, compute_uv=False)
        assert abs((sv**(2*a)).sum()-w) < 1e-13


def structured(n, dense, rng):
    for scale in [.03, .35, 1.5, 5.]:
        b = rng.choice([-1., 1.], size=n)
        a = (signs(n)@b)/np.sqrt(n)
        c = np.tanh(scale*np.stack([a, b]))
        x = np.broadcast_to(np.eye(2), (2, n, 2, 2)).copy()
        x[..., 0, 1] = x[..., 1, 0] = c
        if dense:
            z = np.zeros((2, 2*n, 2*n))
            for i in range(n):
                z[:, 2*i:2*i+2, 2*i:2*i+2] = x[:, i]
            yield z
        else:
            yield x


def fit(n, a, u, dense, rng):
    shape = (2*n, 2*n) if dense else (n, 2, 2)
    count = 16 if n <= 4 else 8
    candidates = chain(starts(shape, count, rng), structured(n, dense, rng))
    return run(flag_model(n, u, a, dense=dense), a, shape, candidates, maxiter=1600)


def fit_pair(a, u, w, rng):
    """N=2 two-copy search, with completely free 16x16 local factors."""
    shape = (16, 16)
    beta = (1-a)/a
    # Each column of the one-copy support is a computational ket in the
    # (Alice, Bob) order. The rows are weighted Bell eigenvectors.
    columns = explicit_root(2, u)
    cols = np.flatnonzero(np.any(columns, axis=0))
    ia, ib = np.divmod(cols, 4)
    pair_a = (4*ia[:, None]+ia[None, :]).ravel()
    pair_b = (4*ib[:, None]+ib[None, :]).ravel()
    # The factor objective takes a Hermitian square root on the support.
    # Convert the weighted eigenvectors to it using their normalized rows.
    c = columns[:, cols]
    root = (c/np.linalg.norm(c, axis=1, keepdims=True)).T @ c
    fg = factor_objective(np.kron(root, root), a, (16, pair_a, pair_b))
    parity = np.kron([1., -1., 1., -1.], [1., -1., 1., -1.])
    diagonal = (1+float(WITNESS_T)*parity)/16
    x = np.diag(diagonal**(beta/2))
    assert abs(fg(pack([x, x]))[0]+w) < 1e-13
    candidates = chain(starts(shape, 8, rng), [np.stack([x, x])])
    return run_factors(fg, candidates, maxiter=1600)


def main():
    rng = np.random.default_rng(53482)
    pair_rng = np.random.default_rng(331847)
    pairs = []
    print("alpha N best_block-G best_dense-G W(.95)-max(G,found)^2 failures")
    total, failed, maxerr = 0, 0, 0.
    terminal = []
    for order in ORDERS:
        a = float(order)
        u, g, w, _ = map(float, decimal_values(order))
        for n in SIZES:
            if n in [2, 4]:
                validate(n, a, u, w, rng)
            results = [fit(n, a, u, False, rng)]
            if n in [2, 4]:
                results.append(fit(n, a, u, True, rng))
            total += sum(len(r.values) for r in results)
            errors = sum(r.status_failures for r in results)
            failed += errors
            maxerr = max(maxerr, max(r.check_error for r in results))
            best = max([g]+[r.best for r in results])
            delta = w-best**2
            dense_gap = f"{results[1].best-g:+.7e}" if len(results) == 2 else "     -        "
            print(f"{order:>5s} {n:2d} {results[0].best-g:+.7e} {dense_gap} {delta:+.9e} {errors}")
            if n == max(SIZES):
                terminal.append(delta)
            if n == 2:
                pair_fit = fit_pair(a, u, w, pair_rng)
                pairs.append((order, pair_fit, best, w))
    print(f"Starts={total}, optimizer status failures={failed}, derivative mismatch <= {maxerr:.3g}")
    print(f"Smallest N={max(SIZES)} fixed-witness minus best fitted square: {min(terminal):+.8e}")
    print("Dense N=2 two-copy fits: alpha fitted_pair-W(.95) fitted_pair-best_single^2")
    for order, pair_fit, best, w in pairs:
        print(f"{order:>5s} {pair_fit.best-w:+.8e} {pair_fit.best-best**2:+.8e}")
    print(f"Pair starts={sum(len(r.values) for _,r,_,_ in pairs)}, "
          f"optimizer status failures={sum(r.status_failures for _,r,_,_ in pairs)}, "
          f"derivative mismatch <= {max(r.check_error for _,r,_,_ in pairs):.3g}")
    print("Finite-N fits give lower bounds on g_alpha. The displayed deltas are not certificates.")


if __name__ == "__main__":
    main()
