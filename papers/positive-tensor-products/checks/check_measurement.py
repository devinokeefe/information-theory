"""Finite examples for the common measurement and its outcome reduction."""

import os
from functools import reduce
from itertools import combinations, permutations

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from numpy.linalg import eigh, eigvalsh, norm

TOL = 2.0e-9


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def adjoint(a):
    return np.swapaxes(a.conj(), -1, -2)


def frame(d):
    basis = np.eye(d, dtype=complex)
    vectors = list(basis) + [
        (basis[j] + phase * basis[k]) / np.sqrt(2)
        for j, k in combinations(range(d), 2)
        for phase in (1, -1, 1j, -1j)
    ]
    return np.array(vectors) / np.sqrt(2 * d - 1)


def entropy(state):
    spectrum = np.maximum(eigvalsh(state), 0.0)
    return -np.sum(spectrum * np.log(np.maximum(spectrum, 1.0e-200)), axis=-1)


def coordinates(effects):
    d = effects.shape[-1]
    i, j = np.triu_indices(d, 1)
    return np.column_stack(
        (
            np.diagonal(effects, axis1=1, axis2=2).real,
            effects[:, i, j].real,
            effects[:, i, j].imag,
        )
    )


def compress(effects, score):
    """Eliminate positive dependencies in parallel blocks of D**2+2 columns."""
    d = effects.shape[-1]
    data = np.column_stack(
        (coordinates(effects), score / max(abs(score).max(), 1.0e-20))
    )
    width = d * d + 2
    weights = np.ones(len(data))
    active = np.arange(len(data))
    while len(active) >= width:
        end = len(active) // width * width
        blocks = active[:end].reshape(-1, width)
        # Last left singular vector is orthogonal to each column of the data.
        null = np.linalg.svd(data[blocks], full_matrices=True)[0][:, :, -1]
        null *= np.where(null.max(axis=1) > 0, 1.0, -1.0)[:, None]
        step = np.full_like(null, np.inf)
        np.divide(weights[blocks], null, out=step, where=null > 0)
        winner = np.argmin(step, axis=1)
        weights[blocks] -= step.min(axis=1)[:, None] * null
        weights[blocks[np.arange(len(blocks)), winner]] = 0.0
        require(weights.min() >= -1.0e-10, "negative elimination weight")
        active = active[weights[active] > 0]
    return effects[active] * weights[active, None, None]


def trial(g, d, n):
    # g is a purification with indices R, string of n local sites, environment.
    g = g / norm(g)
    D = g.shape[0]
    v = g.reshape(D, -1)
    rho = v @ adjoint(v)
    w, u = eigh(rho)
    keep = w > 1.0e-11
    inv = (u[:, keep] / np.sqrt(w[keep])) @ adjoint(u[:, keep])
    projection = u[:, keep] @ adjoint(u[:, keep])
    vecs = frame(d)
    size = len(vecs)
    require(norm(adjoint(vecs) @ vecs - np.eye(d)) < TOL, "tomography normalization")
    amplitudes = (reduce(np.kron, [vecs] * n).conj() @ g).transpose(1, 0, 2)
    states = amplitudes @ adjoint(amplitudes)
    effects = inv @ states @ inv
    effects[0] += np.eye(D) - projection
    require(norm(effects.sum(axis=0) - np.eye(D)) < TOL, "measurement normalization")

    def information(block, local, measurement):
        probs = np.maximum(np.einsum("ab,mba->m", rho, measurement).real, 0.0)
        result = np.zeros(len(measurement))
        ok = probs > 1.0e-13
        cond = (
            np.einsum("aibj,mba->mij", block, measurement[ok]) / probs[ok, None, None]
        )
        values, basis = eigh(local)
        log_local = (basis * np.log(np.maximum(values, 1.0e-100))) @ adjoint(basis)
        result[ok] = probs[ok] * (
            -np.einsum("mij,ji->m", cond, log_local).real - entropy(cond)
        )
        return result

    total = np.zeros(len(effects))
    marginals = []
    for i in range(n):
        m = np.moveaxis(g.reshape((D,) + (d,) * n + (-1,)), i + 1, 1).reshape(D * d, -1)
        pair = m @ adjoint(m)
        block = pair.reshape(D, d, D, d)
        local = np.trace(block, axis1=0, axis2=2)
        marginals.append((block, local))
        distance = np.sum(abs(eigvalsh(pair - np.kron(rho, local))))

        def coarse(array):
            return (
                np.moveaxis(array.reshape((size,) * n + (D, D)), i, 0)
                .reshape(size, -1, D, D)
                .sum(axis=1)
            )

        letters = coarse(states)
        coarse_effects = coarse(effects)
        probabilities = np.trace(letters, axis1=1, axis2=2).real
        delta = letters - probabilities[:, None, None] * rho
        delta_norm = np.sum(abs(eigvalsh(delta)), axis=1)
        require(
            distance <= 2 * d * d * (2 * d - 1) * delta_norm.max() + TOL,
            "reconstruction",
        )
        covariance = (
            np.einsum("xab,xba->x", letters, coarse_effects).real - probabilities**2
        )
        square = np.einsum("xab,xba->x", delta @ inv, delta @ inv).real
        require(np.max(abs(covariance - square)) < TOL, "covariance identity")
        require(np.all(covariance >= delta_norm**2 - TOL), "trace distance bound")
        info = information(block, local, effects)
        require(info.sum() >= np.max(covariance**2) / 2 - TOL, "information bound")
        total += info
    compressed = compress(effects, total)
    require(0 < len(compressed) <= D * D + 1, "number of records")
    require(norm(compressed.sum(axis=0) - np.eye(D)) < TOL, "compressed normalization")
    require(eigvalsh(compressed).min() > -TOL, "positive effects")
    new_total = sum(
        information(block, local, compressed).sum() for block, local in marginals
    )
    require(abs(total.sum() - new_total) < TOL, "aggregate information")
    return n, n * size, len(effects), len(compressed)


def main():
    rng = np.random.default_rng(310493)
    records = []
    for j in range(30):
        d, n, D = ((2, 3, 3), (2, 4, 2), (2, 3, 5), (3, 2, 3), (3, 3, 4))[j % 5]
        shape = D, d**n, 1 + j % 6
        g = rng.normal(size=shape) + 1j * rng.normal(size=shape)
        if j % 3 == 0:
            g[-1] = 0
        if j % 3 == 1:
            g[-1] *= 0.015
        if j % 4 == 0:
            g[:, 1:, :] *= 0.03
        records.append(trial(g, d, n))
    flag = np.zeros((2, 16, 2))
    flag[:, 0, 0] = [1, 1]
    flag[:, -1, 1] = [1, -1]
    records.append(trial(flag, 2, 4))
    alternating = np.zeros((3, 3, 3))
    for index in permutations(range(3)):
        alternating[index] = np.linalg.det(np.eye(3)[list(index)])
    records.append(trial(alternating.reshape(3, 9, 1), 3, 2))
    sites, letters, before, after = zip(*records)
    print(f"States: {len(records)}, sites: {sum(sites)}, site outcomes: {sum(letters)}")
    print(f"Largest initial measurement: {max(before)} outcomes")
    print("Each compressed measurement has at most dim(R)^2 + 1 outcomes.")
    print("Covariance, information and compression checks passed.")


if __name__ == "__main__":
    main()
