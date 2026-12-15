"""Probe coherence and removal of key and label reports in Section 12.

Run with python -B -W error checks/private_converse.py from the package root.
Requires Python 3.10+ and NumPy. The program tests finite instances only.
"""

import itertools as it
import math
import os
from collections import defaultdict
from fractions import Fraction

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

rng = np.random.default_rng(172910)
BITS = (0, 1)
ID2, W, Y, Z = map(
    lambda a: np.array(a, complex),
    ([[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]),
)
PAULI = (ID2, W, Y, Z)
phases = (1, 1j, -1, -1j)
signs = (-1, 1)
tol = 1e-9
results = defaultdict(lambda: [0, 0.0])


def equal(a, b, label):
    err = float(np.max(np.abs(np.asarray(a) - np.asarray(b))))
    assert err < tol, (label, err)
    results[label][0] += 1
    results[label][1] = max(results[label][1], err)


def leq(a, b, label):
    assert a <= b + tol, (label, a, b)
    results[label][0] += 1
    results[label][1] = max(results[label][1], float(a - b))


def dagger(x):
    return x.T.conj()


def kron(*factors):
    x = np.ones((1, 1), complex)
    for f in factors:
        x = np.kron(x, f)
    return x


def complex_random(shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def random_state(dim, rank):
    f = complex_random((dim, rank))
    x = f @ dagger(f)
    return x / np.trace(x)


def concentrate(blocks):
    # Use skewed weights to challenge uniform-branch assumptions.
    w = rng.dirichlet(0.35 * np.ones(len(blocks)))
    return {key: w[i] * state for i, (key, state) in enumerate(blocks.items())}


def keep(rho, ids):
    n = int(round(math.log2(rho.shape[0])))
    kept = list(ids)
    rest = [i for i in range(n) if i not in kept]
    shape = [2] * (2 * n)
    order = kept + rest + [i + n for i in kept + rest]
    a, b = 2 ** len(kept), 2 ** len(rest)
    x = rho.reshape(shape).transpose(order).reshape(a, b, a, b)
    return np.trace(x, axis1=1, axis2=3)


def S(rho):
    p = np.linalg.eigvalsh(rho)
    assert p.min() >= -tol
    p = p[p > 1e-13]
    return float(-np.sum(p * np.log2(p)))


def cond_qubit(blocks):
    # Last qubit conditioned on the others and classical block index.
    n = int(round(math.log2(blocks[0].shape[0])))
    return sum(S(r) - S(keep(r, range(n - 1))) for r in blocks)


def conditional(labels, records, states):
    # H(labels|records,quantum), with unnormalized joint blocks.
    full = defaultdict(int)
    marginal = defaultdict(int)
    for x, y, rho in zip(labels, records, states):
        full[(x, y)] += rho
        marginal[y] += rho
    return sum(map(S, full.values())) - sum(map(S, marginal.values()))


def polar(x):
    u, s, v = np.linalg.svd(x, full_matrices=False)
    return u @ v, (dagger(v) * s) @ v, s.sum()


def norm(x):
    return float(np.linalg.svd(x, compute_uv=False).sum())


def w2(t):
    p = t / (1 + t)
    return 2 * t - (1 + t) * sum(x * math.log2(x) for x in (p, 1 - p) if x > 0)


def coherence_and_paid():
    # Arbitrarily entangled K,H,Z_extra,G,J,Q. The last case has a zero
    # probability sign at the identity setting on a coherent key.
    for rank in (1, 2, 11, 31, 64, 0):
        rho = (
            random_state(64, rank)
            if rank
            else kron((ID2 + W) / 2, (ID2 + Y) / 2, random_state(16, 5))
        )
        A, B, M = rho[:32, :32], rho[32:, 32:], rho[:32, 32:]
        deph = np.block([[A, M * 0], [M * 0, B]])
        equal(norm(rho - deph), 2 * norm(M), "key off-diagonal distance")
        leq(norm(M), 0.5, "key positivity bound")
        for b in BITS:
            P = kron(np.diag([int(k == b) for k in BITS]), np.eye(16))
            R = np.eye(32) - P
            fixed = {}
            for v in PAULI:
                V = kron(np.eye(8), v, ID2)
                for s in signs:
                    fourier = 0
                    for z in phases:
                        F = R + z * P @ V
                        measurement = np.hstack((np.eye(32), s * F)) / np.sqrt(2)
                        T = measurement @ rho @ dagger(measurement)
                        expected = (
                            A + F @ B @ dagger(F) + s * M @ dagger(F) + s * F @ dagger(M)
                        ) / 2
                        equal(T, expected, "probe sign blocks")
                        inactive = keep(R @ T @ R, [2, 3, 4])
                        equal(
                            inactive, fixed.setdefault(s, inactive), "common opposite control block"
                        )
                        fourier += z * T / 2
                    D = (R @ B + s * M) @ P
                    equal(fourier, D @ dagger(V), "probe Fourier coefficient")
                    U, absD, dn = polar(D)
                    Up, absp, pn = polar(keep(D, [0, 1, 2]))
                    loss = max(0, dn - pn)
                    left = D - kron(Up, np.eye(4)) @ absD
                    leq(norm(left), np.sqrt(2 * loss * dn), "polar factor before partial trace")
                    leq(norm(keep(absD, [0, 1, 2]) - absp), np.sqrt(2 * loss * dn), "polar modulus")
                    _, absV, _ = polar(fourier)
                    equal(absV, V @ absD @ dagger(V), "right Pauli modulus")
                    twirled = (
                        sum(kron(np.eye(8), g, ID2) @ absD @ kron(np.eye(8), g, ID2) for g in PAULI)
                        / 4
                    )
                    if v is not ID2:
                        equal(
                            keep(kron(Up, np.eye(4)) @ twirled @ dagger(V), [0, 1, 2]),
                            0,
                            "traceless Pauli cancellation",
                        )

        # Paid and ordinary comparison with J traced out, keeping H coherent.
        sig = [keep(A, [0, 1, 2, 4]), keep(B, [0, 1, 2, 4])]
        paid, paid_deph = [], []
        for s in signs:
            measurement = np.hstack((np.eye(32), s * kron(np.eye(16), W))) / np.sqrt(2)
            paid.append(keep(measurement @ rho @ dagger(measurement), [0, 1, 2, 4]))
            paid_deph.append(keep(measurement @ deph @ dagger(measurement), [0, 1, 2, 4]))
            F = kron(np.eye(8), W)
            equal(paid_deph[-1], (sig[0] + F @ sig[1] @ F) / 2, "paid after dephasing")
        distance = sum(norm(a - b) for a, b in zip(paid, paid_deph)) / 2
        leq(distance, norm(M), "paid distance contraction")
        ordinary = cond_qubit(sig)
        ordinary_less = cond_qubit([keep(r, [2, 3]) for r in sig])
        leq(ordinary, ordinary_less, "ordinary strong subadditivity")
        leq(ordinary, cond_qubit(paid_deph), "dephased paid lower bound")
        leq(ordinary, cond_qubit(paid) + w2(norm(M)), "paid comparison")


def prefix_laws():
    p, nu = Fraction(1, 16), Fraction(2, 5)
    law = {"o": p, "r": p, "p": p, "-": 1 - 3 * p}
    for h in (1, 2, 3):
        observed, forced = defaultdict(Fraction), defaultdict(Fraction)
        for roles in it.product(law, repeat=h):
            for perm in it.permutations(range(h)):
                for marks in it.product(BITS, repeat=h):
                    weight = math.prod(law[t] for t in roles) / math.factorial(h)
                    weight *= math.prod(nu if m else 1 - nu for m in marks)
                    prefix = []
                    for i in perm:
                        role = roles[i]
                        contributes = role in ("o", "p") or (role == "r" and marks[i])
                        if contributes:
                            others = roles[:i] + roles[i + 1 :]
                            key = i, role, others, perm, marks[:i] + marks[i + 1 :], tuple(prefix)
                            observed[key] += weight
                        if role == "o" or (role == "r" and marks[i]):
                            prefix.append((i, role))
        for i in range(h):
            for other in it.product(law, repeat=h - 1):
                for marks in it.product(BITS, repeat=h - 1):
                    for perm in it.permutations(range(h)):
                        weight = Fraction(1, h * math.factorial(h))
                        weight *= math.prod(law[t] for t in other)
                        weight *= math.prod(nu if m else 1 - nu for m in marks)
                        ro = other[:i] + ("-",) + other[i:]
                        m = marks[:i] + (0,) + marks[i:]
                        prefix = tuple(
                            (j, ro[j])
                            for j in perm[: perm.index(i)]
                            if ro[j] == "o" or (ro[j] == "r" and m[j])
                        )
                        for role in ("o", "p", "r"):
                            key = i, role, other, perm, marks, prefix
                            forced[key] += weight * p * h * (nu if role == "r" else 1)
        assert forced == observed
        results["exact prefix identities"][0] += len(observed)


def key_removal():
    h = 3
    strings = list(it.product(BITS, repeat=h))
    for rank in (1, 3, 16, 0):
        # G,Q_1,Q_2,Q_3. Correlated theta, unshifted k and quantum registers.
        # At rank zero every key is a deterministic parity of theta.
        states = concentrate(
            {
                (t, k): random_state(16, max(1, rank))
                for t, k in it.product(strings, repeat=2)
                if rank or k == (sum(t) % 2,) * h
            }
        )
        theta, raw = map(list, zip(*states))
        blocks = list(states.values())
        G = [keep(r, [0]) for r in blocks]
        loss, deficit, singles = 0, 0, 0
        for coins in strings:
            y = [tuple(k[i] ^ (coins[i] * t[i]) for i in range(h)) for t, k in states]
            Qo = [keep(r, [0] + [i + 1 for i, c in enumerate(coins) if not c]) for r in blocks]
            R = [0] * len(y)
            loss += conditional(y, R, G) - conditional(y, R, Qo)
            deficit += h - conditional(theta, y, blocks)
            for i in range(h):
                side = [t[:i] + t[i + 1 :] for t in y]
                yi = [t[i] for t in y]
                th = [t[i] for t in theta]
                shifted = [[k[i] ^ (b * t[i]) for t, k in states] for b in BITS]
                d0, d1 = [1 - conditional(th, list(zip(side, z)), blocks) for z in shifted]
                current = 1 - conditional(yi, side, blocks)
                leq(current, d0 + (1 - coins[i]) * d1, "two key shifts")
                singles += current
        leq(loss, singles, "dropping all key reports")
        leq(singles, 2 * deficit, "summed key deficits")


def label_removal():
    h = 2
    kinds, prior = ("a", "b", "e", "-"), dict(a=1 / 16, b=1 / 8, e=5 / 16)
    prior["-"] = 1 / 2
    shifts = list(it.product(range(4), repeat=h))
    labels = list(it.product(BITS, repeat=h))
    for rank in (1, 5, 0):
        # Arbitrary correlated state on zeta,f,G,Q_1,Q_2 before branching.
        states = concentrate(
            {
                (z, f): random_state(8, max(1, rank))
                for z, f in it.product(shifts, labels)
                if rank or f == (sum(z) % 2,) * h
            }
        )
        loss, deficit, singles = 0.0, 0.0, 0.0
        for roles in it.product(kinds, repeat=h):
            weight = math.prod(prior[c] for c in roles)
            new_records, all_records, zeta, side = [], [], [], []
            for (z, f), state in states.items():
                for x in it.product(*[(0,) if c == "a" else BITS for c in roles]):
                    factors, full, new = [ID2], [], []
                    for i, c in enumerate(roles):
                        if c == "a":
                            factors.append(ID2)
                            outcome = f[i]
                        elif c == "b":
                            factors.append(np.array([[1, (-1) ** x[i]]]) / math.sqrt(2))
                            outcome = (2 * f[i] + x[i] + z[i]) % 4
                        else:
                            factors.append(ID2[x[i] : x[i] + 1])
                            outcome = f[i] if c == "e" else None
                        full.append(outcome)
                        new.append(None if c == "e" else outcome)
                    T = kron(*factors)
                    side.append(T @ state @ dagger(T))
                    zeta.append(z)
                    new_records.append(tuple(new))
                    all_records.append(tuple(full))
            equal(sum(map(np.trace, side)), 1, "trace after all test types")
            G = [keep(r, [0]) for r in side]
            deficit += weight * (2 * h - conditional(zeta, all_records, side))
            loss += weight * (
                conditional(all_records, new_records, G)
                - conditional(all_records, new_records, side)
            )
            for i, c in enumerate(roles):
                if c == "e":
                    observations = [f[i] for f in all_records]
                    rest = [f[:i] + f[i + 1 :] for f in all_records]
                    singles += weight * (1 - conditional(observations, rest, side))
        leq(loss, singles, "dropping all unused labels")
        leq(singles, 5 * deficit, "weighted label deficits")


if __name__ == "__main__":
    prefix_laws()
    coherence_and_paid()
    key_removal()
    label_removal()
    for key, (n, err) in sorted(results.items()):
        print(f"{key:<40} {n:>5} checks, max residual {err:.3g}")
