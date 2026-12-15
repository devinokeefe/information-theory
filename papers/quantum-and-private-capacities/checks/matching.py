"""Finite tests of matching, diagnosis and transport in Sections 9 to 11.

Run with python -B -W error checks/matching.py from the package root.
Requires Python 3.10+ and NumPy. The program tests finite instances only.
"""

import os
from itertools import combinations, permutations, product
from math import log, sqrt

# Ask common numerical backends to use a single thread for these small matrices.
os.environ.update(
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
    BLIS_NUM_THREADS="1",
)

import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled. Remove the -O or -OO option.")

rng = np.random.default_rng(434552042)
ID2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1.0, -1.0])
axes = np.stack([X, Y, Z])
G = np.stack([ID2, 1j * X, 1j * Y, 1j * Z])
signs = (-1, 1)
w_list = list(product(range(3), signs))
eff = np.stack([(ID2 + s * axes[a] / 2) / 6 for a, s in w_list])
Yeff = np.stack([(ID2 + s * Y) / 2 for s in signs])
tol = 2e-11


def close(A, B):
    e = np.max(np.abs(A - B))
    assert e < tol, (e, A, B)


def unitary():
    Q, R = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
    return Q @ np.diag(np.diag(R) / abs(np.diag(R)))


def frames():
    count, comparisons = 0, 0
    for swap, j in product([False, True], range(20)):
        L, R = unitary(), unitary()
        B = np.stack([A.reshape(-1) for A in G]).T / sqrt(2)
        U = np.kron(L, R)
        if swap:
            U = U[:, [0, 2, 1, 3]]
        links = U.T / 2
        signs_applied = B.conj().T @ links
        ideal = np.stack([L @ (A.conj().T if swap else A.conj()) @ R.T for A in G])
        close(signs_applied, ideal.reshape(4, 4) / sqrt(8))
        close(G.conj(), Y @ G @ Y)
        for c, d in combinations(range(4), 2):
            for control in product(signs, repeat=2):
                v0 = control[0] * ideal[c]
                v1 = control[1] * ideal[d]
                # The pattern's two signs cancel the controls up to a common sign.
                beta = np.stack([v0, control[0] * control[1] * v1]) / 2
                for half in [0, 1]:
                    a = np.moveaxis(beta, 1 + half, 1).reshape(4, 2)
                    rho = a @ a.conj().T
                    J = ideal[c] @ ideal[d].conj().T if half == 0 else ideal[c].T @ ideal[d].conj()
                    close(rho[:2, 2:], J / 4)
                    v = np.trace(axes @ J, axis1=1, axis2=2) / (2j)
                    close(v.imag, 0)
                    close(np.linalg.norm(v), 1)
                    close(rho, (np.eye(4) - np.kron(Y, sum(v[:, None, None] * axes))) / 4)
                    kernel = np.empty((6, 2))
                    for w, (axis, s) in enumerate(w_list):
                        for e, y in enumerate(signs):
                            k = 6 * np.trace(np.kron(Yeff[e], eff[w]) @ rho)
                            close(k, (1 - s * y * v[axis] / 2) / 2)
                            kernel[w, e] = k.real
                    close(kernel.sum(axis=1), 1)
                    gap = np.abs(kernel - 1 / 2).sum() / 6
                    close(gap, np.abs(v).sum() / 6)
                    assert gap >= 1 / 6 - tol
                    another = rng.random((6, 2))
                    another /= another.sum(axis=1)[:, None]
                    cross_gap = np.abs(kernel[:, None] - another[None, :]).sum() / 36
                    assert cross_gap >= 1 / 6 - tol
                    count += 1
        J = ideal @ ideal[0].conj().T
        Jt = ideal.transpose(0, 2, 1) @ ideal[0].conj()
        close(J @ ideal[0], ideal[0] @ Jt.transpose(0, 2, 1))
        for t in [0.0, 1e-10, 1e-6, 1e-3, 0.1, 1.0, 2.0]:
            A, B1 = unitary(), unitary()
            A = A @ np.diag(np.exp(1j * t * np.array([1, -1]))) @ A.conj().T
            B1 = B1 @ np.diag(np.exp(1j * t * np.array([2, -2]))) @ B1.conj().T
            new = np.exp(1j * rng.random() * 6) * (A @ ideal @ B1)
            C = new @ new[0].conj().T
            Ct = new.transpose(0, 2, 1) @ new[0].conj()
            V = new[0] @ ideal[0].conj().T
            scalar = np.trace(V) / 2
            close((J @ V @ J.conj().transpose(0, 2, 1)).mean(axis=0), scalar * ID2)
            phase = 1 if abs(scalar) < 1e-20 else scalar / abs(scalar)

            def maxop(arr):
                return max(np.linalg.norm(x, 2) for x in arr)

            error = max(maxop(J - C), maxop(Jt - Ct))
            assert maxop(new - phase * ideal) <= 5 * error + tol
            comparisons += 1
    print(f"Verified {count} signed kernels across both routed halves.")
    print(f"Checked {comparisons} phase estimates for pairs of frames.")


def H(a):
    a = np.ravel(a)
    a = a[a > 0]
    return -sum(a * np.log2(a))


def mutual(p):
    return H(p.sum(axis=1)) + H(p.sum(axis=0)) - H(p)


def posterior():
    tests = 0
    for scale in [1e-6, 0.01, 0.1, 1, 50]:
        for _ in range(12):
            # B=(W',D_I), W' is two six-ary letters.
            p = np.exp(-rng.exponential(size=(36, 3, 4)) * min(scale, 20))
            p /= p.sum()
            b = p.sum(axis=2)
            # Joint law of two posterior samples at the same data B.
            joint = p[:, :, :, None] * p[:, :, None, :] / b[:, :, None, None]
            close(joint.sum(axis=2), p)
            close(joint.sum(axis=3), p)
            ipair = mutual(joint.reshape(108, 16))
            ising = mutual(p.reshape(108, 4))
            assert ipair <= 2 * ising + tol
            no_prefix = joint.sum(axis=1).reshape(36, 16)
            margW = no_prefix.sum(axis=1)
            D = np.log2(36) - H(no_prefix) + H(no_prefix.sum(axis=0))
            close(D, np.log2(36) - H(margW) + mutual(no_prefix))
            assert D <= np.log2(36) - H(margW) + 2 * ising + tol
            # Each matching is a permutation of two sites.
            kernels = rng.random((4, 2, 6, 3))
            kernels /= kernels.sum(axis=-1)[..., None]
            perms = rng.integers(0, 2, size=4)
            values = np.zeros((36, 4, 4))
            for left, m in product(range(4), repeat=2):
                for i in range(2):
                    A = kernels[left, i]
                    B = kernels[m, i]
                    k = np.indices((6, 6)).reshape(2, 36)
                    values[:, left, m] += abs(A[k[i ^ perms[left]]] - B[k[i ^ perms[m]]]).sum(
                        axis=-1
                    )
            with_data = (values * no_prefix.reshape(36, 4, 4)).sum()
            with_uniform = (values.mean(axis=0) * no_prefix.sum(axis=0).reshape(4, 4)).sum()
            assert abs(with_data - with_uniform) <= 4 * sqrt(max(0, 4 * D * log(2))) + tol
            tests += 1
    print(f"Checked posterior sampling and uniform replacement for {tests} joint laws.")

    # Enumerate all random orders, every prefix length, and direct next-site sums.
    for N in range(6):
        p = rng.random((2, 3) + (2,) * N)
        p /= p.sum()

        def information(S):
            a = p.sum(axis=tuple(i + 2 for i in range(N) if i not in S))
            return mutual(a.reshape(2, -1))

        orders = tuple(permutations(range(N)))
        total = information(range(N)) - information(())
        for eta in [0.04, 0.5, 0.81]:
            if N == 0:
                close(total, 0.0)
                continue
            r = int(np.ceil(eta * N))
            direct, weighted = 0.0, 0.0
            for perm in orders:
                for a in range(r):
                    prefix = perm[:a]
                    base = information(prefix)
                    direct += sum(information(prefix + (j,)) - base for j in perm[a:])
                    weighted += (N - a) * (information(perm[: a + 1]) - base)
            direct /= len(orders) * r
            weighted /= len(orders) * r
            close(direct, weighted)
            assert direct <= total / eta + tol
    print("Prefix averages verified for all permutations through N=5.")


def dummy():
    N = 5
    edges = list(combinations(range(N), 2))
    cliques = [list(e) + [N + 2 * i, N + 2 * i + 1] for i, e in enumerate(edges)]
    D = N * N
    deg = np.bincount(np.ravel(cliques), minlength=D)
    B = np.stack([M.ravel() for M in G]).T / sqrt(2)
    product_effects = np.stack([np.kron(a, b) for a, b in product(eff, repeat=2)])
    close(product_effects.sum(axis=0), np.eye(4))
    for E in product_effects:
        close(np.linalg.eigvalsh(E)[[0, -1]], np.array([1 / 144, 1 / 16]))
    for rep in range(16):
        # entangled state on a logical 4-clique, physical D,
        # computational prefix qubit and adaptive sparse qubit.
        A = rng.normal(size=(4, D, 2, 2)) + 1j * rng.normal(size=(4, D, 2, 2))
        A /= np.linalg.norm(A)
        if rep == 0:
            A[:] = 0
            A[0, N, 0, 0] = 1
        fills = np.zeros(36)
        defect = np.zeros(36)
        delta_by_record = 0.0
        q = []
        for idx, c in enumerate(cliques):
            K = A[:, c] / np.sqrt(deg[c])[None, :, None, None]
            rows = K.reshape(16, 4)
            state = rows @ rows.conj().T
            q.append(np.trace(state).real)
            # Fix the 36 estimated projections across all analytical records.
            ideal = rng.normal(size=(36, 16)) + 1j * rng.normal(size=(36, 16))
            ideal /= np.linalg.norm(ideal, axis=1)[:, None]
            defect += q[-1] - np.sum((ideal.conj() @ state) * ideal, axis=1).real
            accumulated = np.zeros_like(state)
            signs_ph = np.diag([1.0, rng.choice(signs), 1.0, 1.0])
            for k in range(2):
                # measurement at the sparse qubit uses both prefix k and edge c
                U = unitary()
                for h in range(2):
                    v = K[:, :, k, :] @ U[:, h].conj()
                    p = np.linalg.norm(v) ** 2
                    accumulated += np.outer(v.ravel(), v.ravel().conj())
                    R = v @ (B @ signs_ph).T
                    marginal = R.T @ R.conj()
                    actual_p = np.trace(product_effects @ marginal, axis1=1, axis2=2).real
                    assert np.all(actual_p >= p / 144 - tol) and np.all(actual_p <= p / 16 + tol)
                    fills += actual_p
                    delta_by_record += p - np.mean(abs(ideal.conj() @ v.ravel()) ** 2)
            close(accumulated, state)
        close(sum(q), 1.0)
        close(fills.sum(), 1.0)
        close(delta_by_record, defect.mean())
        assert fills @ defect <= 9 / 4 * defect.mean() + tol
        assert defect.mean() <= 4 * fills @ defect + tol
        assert max(abs(np.array(q) - 1 / len(q))) <= 16 * sqrt(defect.min()) + tol
    print(f"Checked {16 * len(edges) * 36} combinations of states, edges and dummy values.")


def consistency_and_walks():
    N = 5
    edges = list(combinations(range(N), 2))
    cliques = [list(e) + [N + 2 * i, N + 2 * i + 1] for i, e in enumerate(edges)]
    degrees = np.bincount(np.ravel(cliques))
    # Test near-perfect input including the exact endpoint.
    for z in [0.0, 1e-11, 1e-8, 1e-5, 0.01, 0.5, 1.0]:
        perturbation = rng.normal(size=N * N) + 1j * rng.normal(size=N * N)
        psi = np.sqrt(degrees) + z * perturbation
        psi /= np.linalg.norm(psi)
        q = []
        defect = 0.0
        for c in cliques:
            amps = psi[c] / np.sqrt(degrees[c])
            q.append(np.linalg.norm(amps) ** 2)
            defect += q[-1] - abs(amps.sum() / 2) ** 2
        close(sum(q), 1)
        assert max(abs(np.array(q) - 1 / 10)) <= 16 * sqrt(max(defect, 0)) + tol
    # Compare endpoint phase equations and triangle tests on every cochain.
    count = 0
    for cochain in product(signs, repeat=len(edges)):
        edge = dict(zip(edges, cochain))
        flat = all(
            edge[a, b] * edge[b, c] * edge[a, c] == 1 for a, b, c in combinations(range(N), 3)
        )
        line = np.array([1] + [edge[0, v] for v in range(1, N)])
        has_phase = all(line[v] / line[w] == edge[v, w] for v, w in edges)
        assert has_phase == flat
        count += int(has_phase)
    assert count == 2 ** (N - 1)
    print(f"Found {count} integrable central cochains among all 1024 assignments.")
    # Use noncommuting generators and test every word including the empty one.
    h = 13
    pp = {u: rng.permutation(h) for u in [1, 2]}
    pp.update({-u: np.argsort(pp[u]) for u in [1, 2]})
    tally = 0
    for length in range(6):
        for word in product([1, -1, 2, -2], repeat=length):
            walk = np.arange(h)
            for s in word:
                walk = pp[s][walk]
            b0 = rng.integers(0, 6, size=h)
            correct = [b0]
            for s in word[::-1]:
                correct.append(correct[-1][pp[s]])
            close(correct[-1], b0[walk])
            noisy = np.stack(correct)
            noisy[1:] += rng.binomial(1, 0.07, size=(length, h))
            bad = set()
            for step, s in enumerate(word[::-1], 1):
                if s > 0:
                    logical = noisy[step]
                    physical = noisy[step - 1]
                else:
                    logical = noisy[step - 1]
                    physical = noisy[step]
                for site in np.where(logical != physical[pp[abs(s)]])[0]:
                    bad.add((abs(s), site))
            assert (noisy[-1] != b0[walk]).sum() <= length * len(bad)
            moved = np.flatnonzero(walk != np.arange(h))
            mult = np.bincount(np.r_[moved, walk[moved]], minlength=h)
            assert max(mult) <= 2
            tally += 1
    print(f"Checked transport and probe multiplicity for {tally} words including the empty word.")


if __name__ == "__main__":
    frames()
    posterior()
    dummy()
    consistency_and_walks()
