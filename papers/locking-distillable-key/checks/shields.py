"""Finite matrix checks for the private state and its partial transpose."""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

from itertools import product
from math import sqrt
import numpy as np

TOL = 2e-11
GAP = 1e-6


def same(x, y):
    np.testing.assert_allclose(x, y, atol=TOL, rtol=0)


def positive(x):
    same(x, x.conj().T)
    assert np.linalg.eigvalsh(x)[0] >= -TOL


def tensor(*factors):
    result = np.array([[1]])
    for x in factors:
        result = np.kron(result, x)
    return result


def pt(x, dims):
    """Interleaved pairs A,B. Exchange Bob's row and column indices."""
    n = len(dims)
    order = list(range(2 * n))
    for i in range(1, n, 2):
        order[i], order[n+i] = order[n+i], order[i]
    return x.reshape(dims * 2).transpose(order).reshape(x.shape)


def group(x, dims):
    """Regroup the interleaved pairs by laboratory."""
    n = len(dims)
    axes = list(range(0, n, 2)) + list(range(1, n, 2))
    return x.reshape(dims * 2).transpose(axes + [n+i for i in axes]).reshape(x.shape)


def twist(word):
    # Construct by permuting computational words. Pair 11 changes sign.
    n = len(word)
    result = np.zeros((4**n, 4**n), dtype=np.int64)
    for col, pairs in enumerate(product(range(4), repeat=n)):
        row, sign = 0, 1
        for digit, bit in zip(pairs, word):
            if bit:
                digit = (0, 2, 1, 3)[digit]
                if digit == 3:
                    sign = -sign
            row = 4*row + digit
        result[row, col] = sign
    return result


def private_state(words):
    msize, n = len(words), len(words[0])
    d = 4**n
    dims = (msize, msize) + (2, 2)*n
    total = msize*msize*d
    identity = np.eye(d, dtype=np.int64)
    twists = [twist(word) for word in words]
    # The column index of the amplitude matrix belongs to Eve.
    psi = np.zeros((msize, msize, d, d), dtype=np.int64)
    for k, v in enumerate(twists):
        psi[k, k] = v
    for k, l in product(range(msize), repeat=2):
        # Scaled Eve states after measuring both keys, including wrong keys.
        np.testing.assert_array_equal(psi[k, l].T @ psi[k, l], (k == l)*identity)
    # Keep Alice's key quantum and trace Bob's key and both shields.
    ae = psi.transpose(0, 3, 1, 2).reshape(msize*d, -1)
    np.testing.assert_array_equal(ae @ ae.T, np.eye(msize*d, dtype=np.int64))
    amplitude = psi.reshape(total, d)
    ideal = (amplitude @ amplitude.T) / (msize*d)
    pad = np.zeros_like(ideal)
    clean = np.zeros_like(ideal)
    bad = np.zeros_like(ideal)
    trace_cost = 0.0

    def rows(k, l):
        start = (k*msize+l)*d
        return slice(start, start+d)

    for k, l in product(range(msize), repeat=2):
        here, there = rows(k, l), rows(l, k)
        if k == l:
            clean[here, here] = identity
            continue
        active = [u ^ v for u, v in zip(words[k], words[l])]
        h = sum(active)
        relative = twists[k] @ twists[l].T
        np.testing.assert_array_equal(relative, twist(active))
        a = pt(relative, dims[2:])
        proj = tensor(*(np.diag([1, 0, 0, 1]) if t else np.eye(4, dtype=np.int64)
                        for t in active))
        np.testing.assert_array_equal(a, a.T)
        np.testing.assert_array_equal(a.T @ a, 2**h * proj)
        np.testing.assert_array_equal(a @ proj, a)
        np.testing.assert_array_equal(pt(proj, dims[2:]), proj)
        assert int(proj.trace()) == d // (2**h)
        modulus = sqrt(2**h) * proj
        _, s, vh = np.linalg.svd(a)
        same((vh.T * s) @ vh, modulus)
        same(modulus.trace()/d, 2**(-h/2))
        trace_cost += 2**(-h/2) / msize
        pad[here, here] = bad[here, here] = modulus
        bad[here, there] = a
    pad, clean, bad = (x / (msize*d) for x in (pad, clean, bad))
    same([ideal.trace(), clean.trace(), pad.trace(), bad.trace()],
         [1, 1, trace_cost, trace_cost])
    state = (ideal + pad) / (1 + trace_cost)
    partial = pt(state, dims)
    same(partial, (clean + bad)/(1 + trace_cost))
    same(pt(partial, dims), state)
    same([state.trace(), partial.trace()], [1, 1])
    for matrix in (ideal, pad, clean, bad, state, partial):
        positive(matrix)
    # Halving the padding leaves a negative eigenvalue.
    assert np.linalg.eigvalsh(pt(ideal + pad/2, dims))[0] < -GAP
    return state, clean, bad, trace_cost, dims


def depolarize(x, msize, party, alpha):
    d = x.shape[0] // msize**2
    blocks = x.reshape(msize, msize, d, msize, msize, d)
    reduced = np.trace(blocks, axis1=party, axis2=party+3)
    other = msize*d
    tracial = np.eye(msize)/msize
    mixed = np.kron(tracial, reduced.reshape(other, other))
    if party == 1:
        mixed = mixed.reshape(blocks.shape).transpose(1, 0, 2, 4, 3, 5)
    return (1-alpha)*x + alpha*mixed.reshape(x.shape)


def mask(x, alice, bob, alpha):
    d = x.shape[0] // 4
    for side in range(2):
        x = depolarize(x, 2, side, alpha)
    total = np.zeros_like(x, dtype=complex)
    for a, b in product(alice, bob):
        u = tensor(a, b, np.eye(d))
        same(u.conj().T @ u, np.eye(len(x)))
        total += u @ x @ u.conj().T
    return total / (len(alice)*len(bob))


def signal(masks, k, alpha):
    kept = sum(np.outer(u[:, k], u[:, k].conj()) for u in masks) / len(masks)
    return (1-alpha)*kept + alpha*np.eye(2)/2


def paths(x, y, local):
    # Bob sends one bit. Alice measures conditionally and sends a bit.
    # Bob's last measurement depends on both messages.
    j = np.arange(local)
    u = np.exp(2j*np.pi*np.outer(j, j)/local) / sqrt(local)
    w = u * (1j**j)
    weights = (j+1)/(local+1)
    kraus = [u @ np.diag(np.sqrt(r)) @ w for r in (weights, 1-weights)]
    same(sum(k.conj().T @ k for k in kraus), np.eye(local))
    ordinary, conjugated, unchanged = [], [], []

    def effects(t):
        basis = u * np.exp(1j*t*j)
        return [basis.conj().T @ np.diag((j % 2) == v) @ basis for v in (0, 1)]

    def probability(state, a, b):
        value = np.einsum("ij,ji->", state, np.kron(a, b))
        assert abs(value.imag) < TOL and value.real >= -TOL
        return value.real

    for s, k in enumerate(kraus):
        for t, a in enumerate(effects(0.6 + s)):
            for b in effects(0.9 + 2*s + t):
                original = k.conj().T @ b @ k
                altered = k.T @ b.conj() @ k.conj()
                same(altered, original.T)
                ordinary.append(probability(x, a, original))
                conjugated.append(probability(y, a, altered))
                unchanged.append(probability(y, a, original))
    same(sum(ordinary), 1)
    same(ordinary, conjugated)
    assert np.max(np.abs(np.subtract(ordinary, unchanged))) > GAP
    return len(ordinary)


def rotations(state, clean, bad, cost, dims):
    assert dims[:2] == (2, 2)
    alpha = 1/5
    alice = [np.eye(2), np.array([[1, 1j], [1j, 1]])/sqrt(2)]
    bob = [np.eye(2), np.array([[1, 1], [1j, -1j]])/sqrt(2)]
    conj = [b.conj() for b in bob]
    masked = mask(state, alice, bob, alpha)
    partial = pt(masked, dims)
    d = len(state)//4
    good = sum(tensor(signal(alice, k, alpha), signal(bob, k, alpha).conj(),
                      np.eye(d)/d) for k in range(2))/2
    same(mask(clean, alice, conj, alpha), good)
    residual = mask(bad, alice, conj, alpha)
    same(partial, (good+residual)/(1+cost))
    same([good.trace(), residual.trace(), partial.trace()], [1, cost, 1])
    for matrix in (good, residual, masked, partial):
        positive(matrix)
    assert np.max(np.abs(good - mask(clean, alice, bob, alpha))) > GAP
    return paths(group(masked, dims), group(partial, dims), 2**(1+len(dims[2:])//2))


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    cases = [((0,), (1,)), ((0, 0), (1, 1)), tuple(product((0, 1), repeat=2)),
             ((0,), (0,), (1,), (1,))]
    count = pairs = 0
    for words in cases:
        data = private_state(words)
        pairs += len(words)*(len(words)-1)
        if len(words) == 2:
            count += rotations(*data)
    print(f"{len(cases)} private states and {pairs} ordered padding blocks checked")
    print("Exact integer checks passed for the measured key, Eve and modulus squares")
    print("PPT and transpose mixtures passed with one and two shield pairs")
    print(f"Complex rotations and conjugated instruments matched on {count} paths")
    print("Negative controls detected reduced padding and missing conjugations")
    print("PASS (absolute tolerance 2e-11, negative-control gap above 1e-6)")


if __name__ == "__main__":
    main()
