"""Numerical checks of the marginal in Section 41 and the state in Section 45.

Requires NumPy. The partial transpose includes Bob's coherent flag and data.
"""
from itertools import product

import numpy as np

D = 7
ATOL = 2e-11


def check_close(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=ATOL, rtol=0)


def weyls(mode):
    """W[a,b] = zeta^(mode*a*b/2) X[a] Z[mode*b] in F_7."""
    zeta = np.exp(2j * np.pi / D)
    z = np.arange(D)
    result = []
    for a, b in product(range(D), repeat=2):
        mat = np.zeros((D, D), dtype=complex)
        mat[(z + a) % D, z] = zeta ** ((mode * b * (z + 4 * a)) % D)
        result.append(mat)
    return np.stack(result)


def marginal_check(ws):
    # Vectorize the symmetric blocks with coordinates (Y, Z, x).
    f = np.zeros((2 * D, 2 * D, D**2), dtype=complex)
    f[:D, D:] = ws.transpose(1, 2, 0)
    f[D:, :D] = ws.transpose(2, 1, 0)
    f /= np.sqrt(2 * D)
    flat = f.reshape(-1, D**2)
    check_close(flat.conj().T @ flat, np.eye(D**2))
    check_close(f, f.swapaxes(0, 1))

    # Feed an entangled input with a three-dimensional reference.
    rng = np.random.default_rng(417)
    shape = (D**2, 3)
    psi = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
    psi /= np.linalg.norm(psi)
    rho_r = psi.T @ psi.conj()
    out = f @ psi

    # The computational bits on Y and Z are perfectly anticorrelated.
    probs = np.sum(abs(out.reshape(2, D, 2, D, 3)) ** 2, axis=(1, 3, 4))
    check_close(probs, [[0, 0.5], [0.5, 0]])

    # Discard Y, then Z_d. The remaining Z_2 and R are independent.
    rho_zr = np.einsum("iyr,izs->yrzs", out, out.conj())
    rho_bit_r = np.trace(rho_zr.reshape(2, D, 3, 2, D, 3), axis1=1, axis2=4)
    check_close(rho_bit_r.reshape(6, 6), np.kron(np.eye(2) / 2, rho_r))

    # Average all fresh displacements on Z_d without moving the other bit.
    rho_zr = rho_zr.reshape(6 * D, 6 * D)
    twirl = np.zeros_like(rho_zr)
    for w in ws:
        unitary = np.kron(np.eye(2), np.kron(w, np.eye(3)))
        twirl += unitary @ rho_zr @ unitary.conj().T / len(ws)
    check_close(twirl, np.kron(np.eye(2 * D) / (2 * D), rho_r))


def shield_check(ws):
    # Nonredundant local supports. Alice's retained branch has one label.
    # The erased branch has one label per Weyl. Bob has BOTH a bit and data.
    a_dim, b_dim = 1 + len(ws), 2 * D
    v = np.zeros((a_dim, b_dim, D), dtype=complex)
    v[0, :D] = np.eye(D)
    v[1:, D:] = ws / D
    v = v.reshape(a_dim * b_dim, D) / np.sqrt(2)
    check_close(v.conj().T @ v, np.eye(D))
    rho = v @ v.conj().T / D
    blocks = rho.reshape(a_dim, b_dim, a_dim, b_dim)
    pt = blocks.transpose(0, 3, 2, 1).reshape(rho.shape)
    check_close(pt, pt.conj().T)
    check_close(np.trace(pt), 1)
    norm = np.abs(np.linalg.eigvalsh(pt)).sum()
    check_close(norm, 5)
    return rho.shape[0], norm


if __name__ == "__main__":
    for mode in range(1, D):
        basis = weyls(mode)
        marginal_check(basis)
        size, norm = shield_check(basis)
        print(f"mode {mode}: marginals pass, {size} x {size} transpose norm {norm:.9f}")
