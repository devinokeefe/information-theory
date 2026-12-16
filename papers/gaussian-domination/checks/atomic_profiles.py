"""Matrix measures on [-1,1], symplectic realization and conditional entropy.

The quadratures are ordered Q1, P1, ..., with vacuum covariance I/2.
Run from the paper directory with python -B -W error checks/atomic_profiles.py
"""

import numpy as np


def J(n):
    return np.kron(np.eye(n), [[0., 1.], [-1., 0.]])


def close(a, b, tol=2e-10):
    np.testing.assert_allclose(a, b, rtol=0, atol=tol)


def from_thermal_rows(rows, x):
    """Read off positive atoms from the physical rows of a symplectic map."""
    C = J(len(rows) // 2) @ rows
    z = (C[:, ::2] + 1j*C[:, 1::2]) / np.sqrt(2*x)
    masses = np.einsum("ik,jk->kij", z, z.conj())
    return np.r_[x, -x], np.concatenate((masses, masses.conj()))


def check_moments(x, mu, V):
    j = J(len(V) // 2)
    close(mu.sum(axis=0), 2*j @ V @ j.T)
    close(np.einsum("k,kij->ij", x, mu), -1j*j)
    close(mu, mu.conj().transpose(0, 2, 1))
    assert np.min(np.linalg.eigvalsh(mu)) > -2e-11
    for t in x:
        close(mu[x == t].sum(axis=0), mu[x == -t].sum(axis=0).conj())


def spread(x, mu, edges):
    """Split mass linearly between adjacent grid points, including x = 0."""
    assert edges % 2 == 1
    grid = np.arange(-edges, edges+1, 2) / edges
    out = np.zeros((len(grid), *mu.shape[1:]), complex)
    for t, mass in zip(x, mu):
        k = min(edges-1, np.searchsorted(grid, t, side="right")-1)
        weight = (t-grid[k]) / (grid[k+1]-grid[k])
        out[k] += (1-weight)*mass
        out[k+1] += weight*mass
    assert np.min(abs(grid)) > 0.
    return grid, out


def symplectic_completion(rows):
    """Pair rows of a basis of the skew-orthogonal complement."""
    d, n = rows.shape
    j = J(n // 2)
    close(rows @ j @ rows.T, J(d // 2))
    basis = np.linalg.qr((rows @ j).T, mode="complete")[0][:, d:].T
    parts = [rows]
    while len(basis):
        pairing = basis @ j @ basis.T
        i, k = np.unravel_index(np.argmax(abs(pairing)), pairing.shape)
        scale = pairing[i, k]
        assert i != k and abs(scale) > 1e-9
        a = basis[i] / np.sqrt(abs(scale))
        b = basis[k] * np.sign(scale) / np.sqrt(abs(scale))
        parts.append(np.stack((a, b)))
        basis = np.delete(basis, [i, k], axis=0)
        basis = basis - np.outer(basis @ j @ b, a) + np.outer(basis @ j @ a, b)
    S = np.vstack(parts)
    close(S @ j @ S.T, j)
    return S


def realize(x, mu):
    """Build physical rows -J C using one thermal mode per rank-one term."""
    assert np.all(x != 0.)
    blocks, variances = [], []
    for t, mass in zip(x, mu):
        if t < 0.:
            continue
        vals, vecs = np.linalg.eigh(mass)
        for scale, col in zip(vals, vecs.T):
            if scale > 1e-12:
                z = np.sqrt(scale)*col
                blocks.append(np.sqrt(2*t)*np.column_stack((z.real, z.imag)))
                variances.extend([0.5/t, 0.5/t])
    C = np.hstack(blocks)
    S = symplectic_completion(-J(len(C)//2) @ C)
    return (S * variances) @ S.T


def profile(x, mu, v):
    kernel = 2*x*x / (1+v[:, None]*x)
    return np.linalg.inv(np.einsum("vk,kij->vij", kernel, mu))


def schur(W, d, v):
    K = W - 0.5j*v[:, None, None]*J(len(W)//2)
    if d == len(W):
        return K
    return (K[:, :d, :d] - K[:, :d, d:]
            @ np.linalg.solve(K[:, d:, d:], K[:, d:, :d]))


def entropy(W):
    if not len(W):
        return 0.
    L = np.linalg.cholesky(W)
    n = len(W)//2
    nu = np.linalg.eigvalsh(1j*L.T @ J(n) @ L)[n:]
    assert min(nu) >= 0.5-2e-10
    m = nu[nu > 0.5+1e-12]-0.5
    return np.sum((m+1)*np.log1p(m) - m*np.log(m))


def main():
    # Three modes, with a pure factor on the physical marginal. Mix that
    # factor with the next signal after coupling the latter to the memory.
    L = np.array([[1.2, 0., 0.], [0., 1., .45], [0., -.2, 1.1]])
    S = np.zeros((6, 6))
    S[::2, ::2], S[1::2, 1::2] = L, np.linalg.inv(L).T
    S[:4] = np.kron([[.8, .6], [-.6, .8]], np.eye(2)) @ S[:4]
    S[2:4] = np.array([[.6, -.8], [.8, .6]]) @ S[2:4]
    close(S @ J(3) @ S.T, J(3))
    thermal = np.array([1., .4, .75])
    W = (S * np.repeat(.5/thermal, 2)) @ S.T
    V = W[:4, :4]
    assert abs(min(np.linalg.eigvalsh(V + .5j*J(2)))) < 1e-11
    x, mu = from_thermal_rows(S[:4], thermal)
    check_moments(x, mu, V)
    probes = np.array([-.97, -.6, -.12, 0., .3, .75, .96])
    direct = profile(x, mu, probes)
    close(direct, schur(W, 4, probes))
    # The determinant alone would miss a conjugation error.
    assert np.max(abs(direct - schur(W, 4, -probes))) > .1

    slack = np.diag([.21, .08, .17, .11])
    with_zero = np.concatenate((mu, (2*J(2) @ slack @ J(2).T)[None]))
    nodes = np.r_[x, 0.]
    check_moments(nodes, with_zero, V+slack)
    close(profile(nodes, with_zero, probes), direct)

    # Check the physical covariance, Schur identity and Williamson entropy
    # for the input data, then for grid splits with and without slack.
    cases = [(x, mu, V)]
    for points, masses, target in [(x, mu, V), (nodes, with_zero, V+slack)]:
        errors = []
        for edges in (5, 13, 39):
            grid, out = spread(points, masses, edges)
            check_moments(grid, out, target)
            cases.append((grid, out, target))
            errors.append(np.max(abs(profile(grid, out, probes) - direct)))
        assert errors[-1] < .1*errors[0]

    z, weight = np.polynomial.legendre.leggauss(180)
    v, weight = np.tanh(11*z), 5.5*weight/np.cosh(11*z)**2
    for atoms, masses, target in cases:
        joint = realize(atoms, masses)
        close(joint[:4, :4], target)
        close(profile(atoms, masses, probes), schur(joint, 4, probes))
        logdet = np.linalg.slogdet(profile(atoms, masses, v))[1]
        close(2 + .5*(weight @ logdet), entropy(joint)-entropy(joint[4:, 4:]), 2e-7)

    print("Both matrix moments, reflection and zero-atom padding passed.")
    print("7 Gaussian realizations passed the covariance, Schur and entropy checks.")
    print("The reversed pencil sign failed the matrix comparison as expected.")


if __name__ == "__main__":
    main()
