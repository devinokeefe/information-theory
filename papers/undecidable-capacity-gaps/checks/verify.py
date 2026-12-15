"""Finite checks for the public-list and exact-block identities.

Run with Python 3 and NumPy. The second-moment identity is checked by integer
arithmetic. No test decides a capacity or needs a hard channel instance.
"""
import os
from itertools import product
from math import log2

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np


def require(test, name):
    if not test:
        raise ArithmeticError(name)


def unitary_list():
    d, L = 2, 2
    I = np.eye(d, dtype=np.int64)
    U = [np.roll(I, a, axis=0) @ np.diag(signs)
         for a in range(d) for signs in product([1, -1], repeat=d)]
    superops = [np.kron(u, u) for u in U]
    M = np.array([sum(vec) for vec in product(superops, repeat=L)])
    # M[f] = L G_f, R = d times the tracial projector
    R = np.outer(I.ravel(), I.ravel())
    N = len(M)
    require(np.array_equal(d*M.sum(axis=0), L*N*R), "Tracial mean")
    Z = d*M - L*R
    gram = np.einsum('fji,fjk->ik', Z, Z)
    require(np.array_equal(gram, N*L*d*(d*np.eye(d*d, dtype=np.int64)-R)), "Centered second moment")
    print("Exact tracial mean and centered second moment passed for", N, "lists.")

    G, Z, R = M/L, Z/(L*d), R/d
    v = np.array([1, -2j, 1+3j, -2+2j], dtype=complex)
    v = v / np.linalg.norm(v)
    rho = np.outer(v, np.conj(v)).reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(4, 4)
    require(np.linalg.matrix_rank(v.reshape(2, 2)) == 2, "Schmidt rank")

    def apply(A, B):
        return np.einsum('fij,gkl,jl->fgik', A, B, rho, optimize=True)
    Y = apply(G, G)
    Yexp = apply(R[None], R[None])+apply(Z, R[None])+apply(R[None], Z)+apply(Z, Z)
    require(np.allclose(Y, Yexp, atol=1.e-13, rtol=0), "Subset expansion")

    def as_mats(T):
        return T.reshape(-1, 2, 2, 2, 2).transpose(0, 1, 3, 2, 4).reshape(-1, 4, 4)
    # Independently average the four joint pure states for each pair of lists.
    snapshots = np.empty((len(U), len(U), 4, 4), dtype=complex)
    for a, b in product(range(len(U)), repeat=2):
        psi = np.kron(U[a], U[b]) @ v
        snapshots[a, b] = np.outer(psi, np.conj(psi))
    indices = np.array(list(product(range(len(U)), repeat=L)))
    direct = sum(snapshots[indices[:, None, i], indices[None, :, j]]
                 for i, j in product(range(L), repeat=2)) / L**2
    require(np.allclose(direct.reshape(-1, 4, 4), as_mats(Y), atol=1.e-13, rtol=0),
            "Direct unitary average")
    spectra = np.linalg.eigvalsh(as_mats(Y))
    require(np.min(spectra) > -1.e-12, "Negative spectrum")
    require(np.allclose(spectra.sum(axis=1), 1, atol=1.e-12, rtol=0), "Unit trace")
    spectra = np.maximum(spectra, 0)
    ent = -(spectra * np.log2(np.maximum(spectra, 1.e-300))).sum(axis=1).mean()
    centered = np.linalg.svd(as_mats(apply(Z, Z)), compute_uv=False)
    print("Direct average and subset expansion passed for all", N*N, "pairs with an entangled input.")
    for alpha in [1.2, 1.5, 2]:
        s = 1-1/alpha
        k = 2**(1-2*s)*L**(-s)
        def norm(sv):
            return np.mean((sv**alpha).sum(axis=1))**(1/alpha)
        require(norm(centered) <= k*k+1.e-12, "Interpolation")
        bound = 2+log2(norm(spectra))/s
        require(2-ent <= bound+1.e-12, "Jensen bound")
        require(bound <= 2*log2(1+k*d**s)/s+1.e-12, "Subset bound")
        print("alpha = %3.1f   joint entropy deficit %.9f   Jensen bound %.9f" %
              (alpha, 2-ent, bound))


def loss():
    # Synthetic superadditive scores chi_k = 2 floor(k/3). These test
    # the algebra only. They are not claimed to be physically realizable.
    n, p, m, base = 4, 0.57, 3, 0.29
    z = 2/3-base
    top = 2**(z/p)
    capacity = base + p*log2(m-1+top)
    sample = list(product(range(m), repeat=n))
    counts = np.array([s.count(0) for s in sample])
    b = np.array([max(2*(k//3)-k*base for k in range(w+1)) for w in counts])
    require(np.all(z*counts-b > -1.e-13), "Negative digit loss")
    weights = np.array([(j*j+31*j+9) % 73 + 1 for j in range(len(sample))], float)
    weights /= weights.sum()
    prior = top**counts/(m-1+top)**n

    def sublaw(q, J):
        a = np.zeros(m**sum(J))
        for s, x in zip(sample, q):
            code = 0
            for digit, keep in zip(s, J):
                if keep:
                    code = code*m+digit
            a[code] += x
        return a
    score = n*base+weights@b
    gap = weights@(z*counts-b)
    for J in product([0, 1], repeat=n):
        prob = p**sum(J)*(1-p)**(n-sum(J))
        u, v = sublaw(weights, J), sublaw(prior, J)
        score -= prob*(u@np.log2(u))
        gap += prob*(u@np.log2(u/v))
    err = abs(n*capacity-score-gap)
    require(err < 1.e-12, "Loss identity")
    x = top/(m-1+top)
    lower = -p**n*log2(1-n*x*(1-x)**(n-1)*(1-2**(-z/p**n)))
    require(0 < lower <= gap, "Lower bound")
    print("Finite deficit identity passed for", len(sample),
          "strings and", 2**n, "subsets.")
    print("Discrepancy below 1e-12, deficit %.8f, lower bound %.8f." % (gap, lower))


if __name__ == "__main__":
    unitary_list()
    loss()
