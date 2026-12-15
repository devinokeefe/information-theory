"""Sampling identities and qubit inequalities for Proposition 8.1.

Run with python -B -W error checks/haar_rigidity.py from the package root.
Requires Python 3.10+, NumPy and SciPy. The program tests finite instances only.
"""

import os
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, log

# Ask common numerical backends to use a single thread for these small matrices.
os.environ.update(
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
    BLIS_NUM_THREADS="1",
)

import numpy as np
from numpy.linalg import eigvalsh, norm
from scipy.integrate import quad
from scipy.special import xlogy

if not __debug__:
    raise RuntimeError("Run with assertions enabled. Remove the -O or -OO option.")

rng = np.random.default_rng(251215)
ln2 = log(2.0)
cH = 1 - 1 / (2 * ln2)


def subsets(data):
    items = list(data)
    for k in range(len(items) + 1):
        for s in combinations(items, k):
            yield frozenset(s)


def law(n, k, t):
    return t**k * (1 - t) ** (n - k)


def derivative(n, k, t):
    return law(n, k, t) * (k / t - (n - k) / (1 - t))


def second(n, k, t):
    return law(n, k, t) * ((k / t - (n - k) / (1 - t)) ** 2 - k / t**2 - (n - k) / (1 - t) ** 2)


def check_exact_sampling():
    # Sampling a deterministic set function isolates the combinatorics from information theory.
    t, s, gamma = F(5, 11), F(3, 8), F(2, 13)
    for n in range(1, 7):
        data = frozenset(range(n))
        values = {S: F(int(rng.integers(-30, 31)), 7) for S in subsets(data)}
        first = sum(derivative(n, len(S), t) * y for S, y in values.items())
        inc = sum(
            law(n - 1, len(S), t) * (values[S | {i}] - values[S])
            for i in data
            for S in subsets(data - {i})
        )
        assert first == inc
        sec = sum(second(n, len(S), t) * y for S, y in values.items())
        paired = sum(
            law(n - 2, len(S), t)
            * (values[S | {i, j}] - values[S | {i}] - values[S | {j}] + values[S])
            for i in data
            for j in data - {i}
            for S in subsets(data - {i, j})
        )
        assert sec == paired

        # Compare direct marked-set derivatives to omitted-site increments.
        def testvalue(R, T):
            return values[R] * values[T] + values[R | T]

        tagged = sum(
            law(n, len(R), gamma)
            * derivative(n - len(R), len(T), t / (1 - gamma))
            / (1 - gamma)
            * testvalue(R, T)
            for R in subsets(data)
            for T in subsets(data - R)
        )
        omitted = sum(
            law(n - 1, len(R), gamma)
            * law(n - 1 - len(R), len(T), t / (1 - gamma))
            * (testvalue(R, T | {j}) - testvalue(R, T))
            for j in data
            for R in subsets(data - {j})
            for T in subsets(data - R - {j})
        )
        assert tagged == omitted
        # Compare the exact polynomial integral with the random order weight.
        for k in range(n):
            integral = sum(F((-1) ** r * comb(n - 1 - k, r), k + r + 1) for r in range(n - k))
            randomorder = F(factorial(k) * factorial(n - 1 - k), factorial(n))
            assert integral == randomorder
            assert n * comb(n - 1, k) * integral == 1
        for m in range(1, 5):
            lhs = sum(
                law(n, len(U), s) * law(m, len(V), t) * (i + j + 1 + sum(U) + sum(V))
                for U in subsets(data)
                for V in subsets(range(m))
                for i in data - U
                for j in set(range(m)) - V
            )
            rhs = (
                (1 - s)
                * (1 - t)
                * sum(
                    law(n - 1, len(U), s) * law(m - 1, len(V), t) * (i + j + 1 + sum(U) + sum(V))
                    for i in data
                    for j in range(m)
                    for U in subsets(data - {i})
                    for V in subsets(set(range(m)) - {j})
                )
            )
            assert lhs == rhs
    print("Exact sampling derivatives, marking, pair omission and random-order weights passed.")


def w(u):
    x = np.clip(np.array(u, dtype=float), 0, 1)

    def antider(y):
        return 0.5 * xlogy(y * y, y) - 0.25 * y * y

    num = antider(1 + x) - antider(1 - x)
    near = x * x / (6 * ln2) + x**4 / (60 * ln2) + x**6 / (210 * ln2)
    return np.where(x < 1e-3, near, num / (2 * np.maximum(x, 1e-3) * ln2))


def check_entropy():
    grid = np.unique(
        np.r_[
            np.linspace(0, 1, 1501),
            np.geomspace(1e-10, 1e-2, 30),
            1 - np.geomspace(1e-10, 1e-2, 30),
        ]
    )
    d = (xlogy(1 + grid, 1 + grid) + xlogy(1 - grid, 1 - grid)) / (2 * ln2)
    y = w(grid)
    c0 = 1 / (6 * ln2)
    assert np.all(y - cH * d >= (1 / 3 - cH) / (2 * ln2) * grid**2 * (1 - grid**2) - 1e-12)
    assert np.all(y >= c0 * grid**2 - 1e-12)
    assert np.all(cH - y >= c0 * (1 - grid**2) - 1e-12)
    assert np.all(cH - y <= (1 - grid) / (2 * ln2) + 1e-12)
    err = 0.0
    for u in [0, 1e-8, 0.003, 0.2, 0.5, 0.95, 0.999999, 1]:
        val = quad(
            lambda z: xlogy(1 + u * z, 1 + u * z) / (2 * ln2),
            -1,
            1,
            epsabs=1e-14,
            epsrel=1e-13,
            limit=150,
        )[0]
        err = max(err, abs(val - w(u)))
    assert err < 1e-11
    print(f"Entropy bounds on {len(grid)} radii and independent quadrature, max error {err:.3g}")


X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1.0, -1.0])
P = np.stack((X, Y, Z))
eye = np.eye(2)


def random_density(d, rank):
    x = rng.normal(size=(d, rank)) + 1j * rng.normal(size=(d, rank))
    rho = x @ x.T.conj()
    return rho / rho.trace().real


def pure(v):
    v = np.asarray(v, dtype=complex) / norm(v)
    return np.outer(v, v.conj())


def partial_first(rho):
    d = rho.shape[-1] // 2
    return np.trace(rho.reshape(*rho.shape[:-2], 2, d, 2, d), axis1=-4, axis2=-2)


def measurement(rho, x):
    d = rho.shape[-1] // 2
    effects = eye + np.einsum("ij,jab->iab", x, P)
    return np.einsum("iab,bkad->ikd", effects, rho.reshape(2, d, 2, d))


def entropy(rho):
    p = np.maximum(0, eigvalsh(rho))
    return -np.sum(xlogy(p, p), axis=-1) / ln2


def sphere(nz, nphi):
    z, wz = np.polynomial.legendre.leggauss(nz)
    z = np.repeat(z, nphi)
    phi = np.tile(np.arange(nphi) * 2 * np.pi / nphi, nz)
    u = np.sqrt(1 - z * z)
    return np.stack([u * np.cos(phi), u * np.sin(phi), z], axis=1), np.repeat(wz, nphi) / (2 * nphi)


def check_inverse_erasure():
    x, weights = sphere(22, 38)
    maxerr = 0.0
    minslack = 2.0
    trials = [random_density(8, r) for r in [1, 2, 3, 8] for _ in range(6)]
    trials.extend(
        [
            np.kron(pure([1, 0, 0, 1]), eye / 2),
            np.eye(8) / 8,
            pure([1, 0, 0, 0, 0, 0, 0, 1]),
            np.kron(pure([0, 1]), np.eye(4) / 4),
        ]
    )
    for rho in trials:
        un = measurement(rho, x)
        density = np.trace(un, axis1=1, axis2=2).real
        inv = (eye + 3 * np.einsum("ij,jab->iab", x, P)) / 2
        reconstructed = np.einsum("i,iab,ikd->akbd", weights, inv, un).reshape(8, 8)
        maxerr = max(maxerr, norm(reconstructed - rho))
        post = un / density[:, None, None]
        kd = partial_first(rho)
        hol = entropy(kd) - np.sum(weights * density * entropy(post))
        holeD = entropy(partial_first(kd)) - np.sum(
            weights * density * entropy(partial_first(post))
        )
        cap = 0.5 * (1 - entropy(rho) + entropy(kd))
        minslack = min(minslack, cap - hol, cap - (hol - holeD))
    assert maxerr < 1e-12 and minslack > -1e-10
    print(f"Inverse on a four-dimensional reference, max error {maxerr:.3g}")
    print(
        f"Erasure and conditional erasure comparison on {len(trials)} states, min slack {minslack:.3g}"
    )


def check_pairs():
    x, wt = sphere(40, 48)
    tpauli = np.array([[np.kron(p, q) for q in P] for p in P])
    A = np.array([np.kron(p, eye) for p in P])
    B = np.array([np.kron(eye, p) for p in P])
    states = [random_density(4, r) for r in range(1, 5) for _ in range(40)]
    states.extend([np.eye(4) / 4, pure([1, 0, 0, 1]), pure([1, 0, 0, 0])])
    states.extend([pure([1.0, 0.0, 0.0, 10.0 ** (-i)]) for i in range(1, 8)])
    states.extend(
        [np.kron(random_density(2, i), random_density(2, j)) for i, j in product([1, 2], repeat=2)]
    )
    maxgap = maxpost = 0.0
    for rho in states:

        def mean(matrix):
            return np.einsum("...ab,ba->...", matrix, rho).real

        a, b = mean(A), mean(B)
        C = mean(tpauli) - np.outer(a, b)
        assert norm(C, ord=2) < 1 + 1e-12
        H = C @ C.T
        z = np.sum((x @ C) ** 2, axis=1)
        q = np.trace(H) / 3
        gap = wt @ (z * (1 - z))
        exact = (np.trace(H) * np.trace(np.eye(3) - H) + 2 * np.trace(H @ (np.eye(3) - H))) / 15
        maxgap = max(maxgap, abs(gap - exact), abs(wt @ z - q))
        assert gap >= 0.6 * q * (1 - q) - 1e-12
        assert (rho @ rho).trace().real * 4 >= 1 + 3 * q + (norm(a) - norm(b)) ** 2 - 1e-11
        un = measurement(rho, x)
        den = np.trace(un, axis1=1, axis2=2).real
        posterior = np.einsum("iab,cba->ic", un, P).real / den[:, None]
        formula = b + x @ C / (1 + x @ a)[:, None]
        maxpost = max(maxpost, np.max(np.abs(posterior - formula)))
        sq = np.sum(posterior**2, axis=1)
        l2 = (wt * den) @ sq - b @ b
        l4 = (wt * den) @ (sq**2) - (b @ b) ** 2
        info = (wt * den) @ w(np.sqrt(sq)) - w(norm(b))
        assert l2 >= -1e-12 and l4 >= -1e-12 and l4 <= 6 * l2 + 1e-11
        assert l2 <= 8 * ln2 * info + 1e-10
        assert abs(l2 - wt @ (z / den)) < 1e-11
        lam, U = np.linalg.eigh(rho)
        psi = U[:, -1]
        V, s, Wh = np.linalg.svd(psi.reshape(2, 2))
        bell = pure((V @ Wh).reshape(4))
        eigerror = 1.5 * (1 - q)
        bound = eigerror + np.sqrt(2) * (norm(a) + eigerror)
        distance = np.sum(abs(eigvalsh(rho - bell)))
        assert distance <= bound + 1e-11
    assert maxgap < 1e-11 and maxpost < 1e-10
    print(
        f"Moment, purity and Bell tests on {len(states)} states, max quadrature residual {maxgap:.3g}"
    )
    print(
        f"Conditional Bloch formula versus direct partial trace, max coordinate error {maxpost:.3g}"
    )


def check_gram():
    for _ in range(40):
        d = 25
        m, n = 10, 8

        def draw(k):
            D = np.concatenate([np.linalg.qr(rng.normal(size=(d, 3)))[0] for _ in range(k)], axis=1)
            u, s, v = np.linalg.svd(D, full_matrices=False)
            clipped = (u * np.minimum(s, 1)) @ v
            diff4 = norm((D - clipped).T @ (D - clipped), "fro") ** 2
            assert diff4 <= norm(D.T @ D - np.eye(3 * k), "fro") ** 2 + 1e-10
            return D, clipped

        A, a = draw(m)
        B, b = draw(n)
        C = A.T @ B
        W = a.T @ b
        assert norm(W, 2) < 1 + 1e-12
        blocks = np.sum(C.reshape(m, 3, n, 3) ** 2, axis=(1, 3))
        rows = blocks.sum(axis=1).argsort()[-2:]
        columns = blocks.sum(axis=0).argsort()[-3:]
        mask = np.zeros_like(blocks, dtype=bool)
        mask[rows, :] = True
        mask[:, columns] = True
        assert (
            blocks[mask].sum()
            <= 6 * (len(rows) + len(columns)) + 2 * norm(C - W, "fro") ** 2 + 1e-10
        )
    print("Adaptive row and column bounds on 40 pairs of real Gram factors passed")


if __name__ == "__main__":
    check_exact_sampling()
    check_entropy()
    check_inverse_erasure()
    check_pairs()
    check_gram()
