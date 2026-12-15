"""Masks, compressed second moments, binary tests and higher Haar moments."""

from fractions import Fraction as F
from itertools import combinations, permutations, product

import numpy as np


TOL = 2e-11
rng = np.random.default_rng(3651)


def close(left, right):
    assert np.max(np.abs(left-right)) < TOL


def frame(n, rank):
    matrix = rng.normal(size=(n, rank)) + 1j*rng.normal(size=(n, rank))
    return np.linalg.qr(matrix)[0]


def masks():
    m = 8
    bases = [frame(m, m) for _ in range(8)]
    count = 0
    gap = 0
    for t in range(4):
        for lost in range(2**t):
            groups = {}
            for c in range(2**t):
                groups.setdefault(c & ~lost, []).append(bases[c])
            h = len(groups)
            size = 2**lost.bit_count()
            rho = np.zeros((m, m*h, m*h), complex)
            for b, group in enumerate(groups.values()):
                sl = slice(m*b, m*(b+1))
                for w in group:
                    rho[:, sl, sl] += np.einsum("ik,jk->kij", w, w.conj())/2**t
            close(h*rho.sum(axis=0), np.eye(m*h))
            close(np.trace(rho, axis1=1, axis2=2), np.ones(m))
            v = frame(m*h, 1)[:, 0]
            posterior = h*np.einsum("i,kij,j->k", v.conj(), rho, v).real
            close(posterior.sum(), 1)
            best = 0
            for a in [1, 2]:
                for subset in combinations(range(m), a):
                    overlap = max((np.linalg.norm(x[:, subset].conj().T @ y[:, subset], 2)
                                   for group in groups.values()
                                   for x, y in combinations(group, 2)), default=0)
                    actual = np.linalg.eigvalsh(h*rho[list(subset)].sum(axis=0))[-1]
                    assert actual <= (1+(size-1)*overlap)/size + TOL
                    gap = max(gap, actual - 1/size)
                    best = max(best, actual)
                    count += 1
            assert np.minimum(posterior, 4/m).sum() >= 1-best-TOL
    assert gap > 1e-3
    print(f"{count} mask list bounds over 15 erasure patterns")


def orbit():
    i = np.eye(2)
    x, y, z = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])
    paulis = [np.kron(a, b) for a, b in product([i, x, y, z], repeat=2)][1:]
    axes = []
    for a, b in product(paulis, repeat=2):
        if np.array_equal(a @ b, -b @ a):
            for s, t in product([-1, 1], repeat=2):
                axes.append([s*a, -1j*s*t*(a @ b), t*b])
    h = np.einsum("uab,kuij->kaibj", [x, y, z], axes)/np.sqrt(3)
    assert len(h) == 480
    vec = np.eye(4).ravel()
    traceless = np.eye(16)-np.outer(vec, vec)/4
    for a, b in product(range(2), repeat=2):
        rows = h[:, a, :, b, :].reshape(len(h), 16)
        close(rows.T @ rows.conj()/len(h), (8-4*(a == b))/45*traceless)
    tests = h.reshape(len(h), 8, 8)
    p = (np.eye(8)+np.sqrt(3)*tests)/4
    close(p @ p, p)
    close(p.mean(axis=0), np.eye(8)/4)
    return paulis, traceless, tests


def compressed():
    paulis, traceless, tests = orbit()
    codes = [np.eye(4).reshape(16, 1)/2, frame(16, 2),
             np.stack([np.roll(np.eye(4), j, 0).ravel()/2 for j in range(4)], 1)]
    gap = 0
    for code in codes:
        # Hilbert-Schmidt orthogonality removes the signs and cross terms of the axes.
        vals = [np.linalg.norm(code.conj().T @ np.kron(a, b) @ code)**2
                for a, b in product(paulis, repeat=2)]
        exact = 0
        for u, v in product(code.T, repeat=2):
            y = np.outer(u, v.conj()).reshape(4, 4, 4, 4).transpose(0, 2, 1, 3)
            exact += (8/15)**2 * np.linalg.norm(traceless @ y.reshape(16, 16) @ traceless)**2
        close(4*np.mean(vals), exact)
        assert exact <= code.shape[1]**2 + TOL
        embed = np.kron(np.eye(4), code).reshape(2, 2, 4, 4, -1)
        embed = embed.transpose(0, 2, 1, 3, 4).reshape(64, -1)
        for i, j in rng.integers(0, len(tests), size=(12, 2)):
            def compress(a, b):
                return embed.conj().T @ np.kron(a, b) @ embed

            eye = np.eye(8)
            h1, h2, both = compress(tests[i], eye), compress(eye, tests[j]), compress(tests[i], tests[j])
            gap = max(gap, np.linalg.norm(both - h1 @ h2))
            state = np.linalg.eigh(h1 - h2 + both)[1][:, -1]
            moments = [state.conj() @ h @ state for h in [h1, h2, both]]
            p, q = [(eye+np.sqrt(3)*tests[k])/4 for k in (i, j)]
            law = np.array([(state.conj() @ compress(a, b) @ state).real
                            for a, b in product([eye-p, p], [eye-q, q])])
            assert law.min() >= -TOL
            close(law.sum(), 1)
            close((law**2 / (np.array([9, 3, 3, 1])/16)).sum(),
                  1 + np.linalg.norm(moments)**2)
    assert gap > 1e-3
    print("480 Clifford projectors, 3 compressed covariance tests and 36 Parseval tests")


def cycles(a, b):
    permutation = [a.index(x) for x in b]
    unseen = set(b)
    n = 0
    while unseen:
        i = min(unseen)
        n += 1
        while i in unseen:
            unseen.remove(i)
            i = permutation[i]
    return n


def twirl(p, e):
    # Solve the permutation Gram system for the Haar twirl of a cyclic shift on d=2.
    perms = list(permutations(range(p)))
    shift = perms[0][1:] + (0,)
    rows = [[F((2*e)**cycles(a, b)) for b in perms] +
            [F(2**cycles(a, shift)*e**cycles(a, perms[0]))] for a in perms]
    for i, row in enumerate(rows):
        pivot = row[i]
        rows[i] = [x/pivot for x in row]
        for j, other in enumerate(rows):
            if j != i:
                rows[j] = [x-other[i]*y for x, y in zip(other, rows[i])]
    return [row[-1] for row in rows]


if __name__ == "__main__":
    masks()
    compressed()
    for order in [2, 3, 4]:
        coeff = twirl(order, 64)
        assert sum(map(abs, coeff)) < F(2, 2**(order-1))
    assert sum(twirl(3, 2)) == F(7, 10) > F(1, 2)
    print("Exact Haar coefficient bounds checked at orders 2, 3 and 4")
    print("Negative controls detected missing overlaps, premature compression and too small e")
    print("PASS (exact Haar coefficients and absolute tolerance 2e-11 elsewhere)")

