"""Finite checks for thinning, local decoding and entropy estimates in Sections 5 to 7.

Run with python -B -W error checks/decoder.py from the package root.
Requires Python 3.10+ and NumPy. The program tests finite instances only.
"""

import os
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial, prod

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

RNG = np.random.default_rng(76451388)
TOL = 2e-11


def check_cuts():
    # Actual chain versus default experiment on complete discrete contexts.
    for h, g, beta in [(2, 2, F(1, 7)), (4, 1, F(3, 19)), (3, 2, F(1, 100003))]:
        q = beta * (1 - beta) / (2 * g)
        u = beta**2 / 3
        d = 1 - beta * (1 - beta) - u
        p = (beta * beta - u) / d
        assert d * (1 - p) == 1 - beta and u + d * p == beta * beta
        # 0 = default, g+1 = reward, j and -j active tests.
        settings = {0: 1 - beta, g + 1: beta * beta}
        settings.update({j: q for j in range(-g, g + 1) if j})
        assert sum(settings.values()) == 1
        sample = defaultdict(F)
        actual = defaultdict(F)
        for row in product(settings, repeat=h):
            w = prod(settings[i] for i in row)
            for x in range(h):
                flags = row[:x] + row[x + 1 :]
                active = [g * y + v - 1 for y, v in enumerate(row) if y != x and 1 <= v <= g]
                for j in range(g):
                    if row[x] not in (0, j + 1):
                        continue
                    i = g * x + j
                    # Both reduced order laws are uniform on these symbols.
                    pivot = -1 if row[x] == 0 else i
                    for order in permutations(active + [pivot]):
                        earlier = tuple(sorted(order[: order.index(pivot)]))
                        key = (i, flags, earlier)
                        (sample if row[x] == 0 else actual)[key] += w / factorial(len(order))
        assert sample.keys() == actual.keys()
        assert all(actual[k] * (1 - beta) == sample[k] * q for k in sample)
        print(
            f"Cut h={h}, g={g}, beta={beta} matched all {len(sample)} context probabilities exactly."
        )


def random_state(d, rank=None):
    if rank is None:
        rank = d
    x = RNG.standard_normal((d, rank)) + 1j * RNG.standard_normal((d, rank))
    a = x @ x.conj().T
    return a / np.trace(a)


def entropy(a):
    vals = np.linalg.eigvalsh(a)
    assert vals.min() >= -TOL
    vals = vals[vals > 1e-14]
    return -float(vals @ np.log2(vals))


def cq_entropy(d):
    return sum(entropy(v) for v in d.values())


def aggregate(d, key):
    out = defaultdict(int)
    for k, v in d.items():
        out[key(k)] += v
    return out


def check_shifted():
    # Arbitrary correlated cq instances. Entropy is computed in bits.
    for r in range(128):
        s = (2, 3, 4, 5)[r % 4]
        weights = RNG.dirichlet(np.full(s * s, 0.4))
        states = {
            k: w * random_state(3, 1 + r % 3) for k, w in zip(product(range(s), repeat=2), weights)
        }
        total = cq_entropy(states)
        side = entropy(sum(states.values()))
        moy = cq_entropy(aggregate(states, lambda k: k[0]))
        mos = cq_entropy(aggregate(states, lambda k: sum(k) % s))
        d0 = np.log2(s) - total + moy
        d1 = np.log2(s) - total + mos
        assert min(d0, d1) >= -TOL
        assert np.log2(s) - moy + side <= d0 + d1 + TOL
        assert np.log2(s) - mos + side <= d0 + TOL
    print("Shifted records verified for 128 classical-quantum instances.")


def read_test(s, z, f, rho):
    # Original output indices Q_1, Q_2, B. Both Q and B are qubits.
    out = defaultdict(int)
    ops = {
        "a": [(np.eye(2), None)],
        "b": [(np.array([[1, (-1) ** x]]) / np.sqrt(2), x) for x in (0, 1)],
        "d": [(np.eye(2)[x : x + 1], None) for x in (0, 1)],
    }
    for choices in product(*(ops[t] for t in s)):
        m = np.kron(np.kron(choices[0][0], choices[1][0]), np.eye(2))
        labels = tuple(
            f[i] if t == "a" else (2 * f[i] + choices[i][1] + z[i]) % 4
            for i, t in enumerate(s)
            if t != "d"
        )
        out[labels] += m @ rho @ m.conj().T
    return out


def check_thinning():
    p_a, p_b = 0.18, 0.32
    c = max((p_a + p_b) / p_a, p_a / p_b)
    # A generic instrument before reporting the labels. Tests act on the
    # same state and differ only by an X readout and public shift.
    for trial in range(8):
        labels = list(product(product(range(4), repeat=2), product(range(2), repeat=2)))
        weights = RNG.dirichlet(np.full(len(labels), 0.5))
        original = {
            (z, f): w * random_state(8, trial % 4 + 1) for (z, f), w in zip(labels, weights)
        }
        if trial == 0:
            # Arbitrary classical Z-basis correlations, perfectly hidden public data.
            qs = sum(
                w * np.kron(np.diag(np.eye(4)[k]), random_state(2))
                for k, w in enumerate(RNG.dirichlet(np.ones(4)))
            )
            original = {(z, f): qs / len(labels) for z, f in labels}
        values = {}
        for s in product("abd", repeat=2):
            joint = defaultdict(int)
            for (z, f), rho in original.items():
                for observed, sub in read_test(s, z, f, rho).items():
                    joint[z, observed] += sub
            marginal = aggregate(joint, lambda t: t[1])
            assert abs(np.trace(sum(marginal.values())) - 1) < TOL
            qm = 2 ** s.count("a")
            side = {k: v.reshape(qm, 2, qm, 2).trace(axis1=0, axis2=2) for k, v in marginal.items()}
            DP = 4 - cq_entropy(joint) + cq_entropy(marginal)
            DQ = cq_entropy(marginal) - cq_entropy(side)
            values[s] = np.array([DP, DQ])

        def avg(a, b):
            rates = {"a": a, "b": b, "d": 1 - a - b}
            return sum(rates[s[0]] * rates[s[1]] * v for s, v in values.items())

        initial = avg(p_a, p_b)
        if trial == 0:
            assert abs(initial[0]) < TOL
        for aa, bb in product([0, 0.15, 0.65, 1], repeat=2):
            new = avg(aa * p_a, bb * p_b)
            assert new[0] <= initial[0] + TOL
            assert new[1] <= initial[1] + c * initial[0] + TOL
    print("Thinning verified for 8 two-use inputs and 16 retention choices each.")


ID2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1]).astype(complex)
G = np.stack([ID2, 1j * X, 1j * Y, 1j * Z])
BELL = ID2.reshape(-1) / np.sqrt(2)


def assert_same(a, b):
    assert np.linalg.norm(a - b) <= TOL, (np.shape(a), np.shape(b), np.linalg.norm(a - b))


def sign_hermitian(a):
    vals, u = np.linalg.eigh(a)
    return u @ np.diag(np.where(vals < 0, -1, 1)) @ u.conj().T


def check_orientation():
    group = list(product(range(2), repeat=4))
    gens = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]

    def mul(g, h):
        central = g[0] + h[0] + sum(g[i] * h[j] for i in range(1, 4) for j in range(1, i + 1))
        return (central % 2,) + tuple((a + b) % 2 for a, b in zip(g[1:], h[1:]))

    for g, h, j in product(group, repeat=3):
        assert mul(mul(g, h), j) == mul(g, mul(h, j))
    for turn, J in enumerate([G.conj(), G.conj().transpose(0, 2, 1)]):
        assert_same(J[1] @ J[2] @ J[3], (-1) ** turn * ID2)

        def rep(g):
            res = (-1) ** g[0] * ID2
            for b in (1, 2, 3):
                if g[b]:
                    res = res @ J[b]
            return res

        D = np.vstack([rep(g) / 4 for g in group])
        assert_same(D.conj().T @ D, ID2)
        for b, u in enumerate(gens, 1):
            # Coefficient at g is the coefficient at g*u before permutation.
            R = np.eye(16)[[group.index(mul(g, u)) for g in group]]
            assert_same(D @ J[b], np.kron(R, ID2) @ D)
        # Logical columns with spectator. Decoded qubit has tracial marginal.
        cols = np.array([j / (2 * np.sqrt(2)) for j in J])
        for first, second in combinations(range(4), 2):
            W = cols[[first, second]].reshape(4, 2) * np.sqrt(2)
            rho = W @ W.conj().T
            XQ = np.kron(X, ID2)
            R = rho.reshape(2, 2, 2, 2)
            assert_same(R[0, :, 0, :], ID2 / 4)
            assert_same(R[0, :, 1, :], -R[1, :, 0, :])
            assert_same(rho + XQ @ rho @ XQ, np.eye(4) / 2)
            assert abs(np.sum(np.abs(np.linalg.eigvalsh(rho - XQ @ rho @ XQ))) - 2) < TOL
            DY = sign_hermitian(np.einsum("ij,jkil->kl", Y, R))
            assert_same(cols[second], 1j * DY @ cols[first])
        mapped = np.einsum("bij,bkl->ijkl", G / np.sqrt(2), cols)
        if turn:
            mapped = mapped.transpose(1, 0, 2, 3)
        assert_same(
            mapped.reshape(4, 4).reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(4, 4),
            np.outer(BELL, BELL),
        )
    print(
        "16-element group, 6 intertwining tests, 12 signed columns and both orientations verified."
    )


def check_inversion():
    # Three toy cliques, N=3 suffices for this local identity.
    cliques = [(0, 1, 3, 4), (0, 2, 5, 6), (1, 2, 7, 8)]
    n = 9
    words = []
    for _ in range(n):
        exclude = set(words) | {a ^ b ^ c for a, b, c in combinations(words, 3)}
        words.append(next(x for x in range(128) if x not in exclude))
    signs = np.array([[(-1) ** ((first & w).bit_count()) for first in words] for w in range(128)])
    pair_chars = np.stack([signs[:, a] * signs[:, b] for a, b in combinations(range(n), 2)], axis=1)
    assert_same(pair_chars.sum(0), np.zeros(36))
    assert_same(pair_chars.T @ pair_chars, 128 * np.eye(36))
    random_input = random_state(n * 3).reshape(n, 3, n, 3)
    total = 0
    for sector, c in enumerate(cliques):
        for li, lj in combinations(c, 2):
            target = sorted([li, lj])
            support = set(target)
            for other in cliques:
                if other == c:
                    continue
                missing = 2 - len(support.intersection(other))
                support.update(other[2 : 2 + missing])
            assert all(len(support.intersection(other)) == 2 for other in cliques)
            row = np.zeros(n, dtype=int)
            row[target[1]] = 1
            supported = sorted(support)
            # A single arbitrary label-dependent vertex-sign assignment on all letters.
            delta = RNG.choice([-1, 1], size=n)
            C = random_input * delta[:, None, None, None] * delta[None, None, :, None]
            T = np.zeros((128, 2, n))
            for first in supported:
                T[:, row[first], first] = np.sqrt(2) * signs[:, first]
            out = np.einsum("sai,ikjl,sbj->sakbl", T, C, T, optimize=True)
            marginal = out[:, 0, :, 0, :] + out[:, 1, :, 1, :]
            xdata = out[:, 0, :, 1, :] + out[:, 1, :, 0, :]
            for first, second in combinations(supported, 2):
                use = marginal if row[first] == row[second] else xdata
                value = np.einsum("s,skl->kl", signs[:, first] * signs[:, second], use) / 128
                assert_same(value, 2 * (C[first, :, second, :] + C[second, :, first, :]))
                total += 1
    print(f"Sign inversion verified on {total} pairs with three-dimensional side information.")


def check_prefix():
    cases = 0
    for r in range(8):
        sites = set(range(r))

        def d(i, B):
            return F((2 * i + 1) * (1 + sum(x + 1 for x in B)), 200)

        def a(i, B):
            return F((3 * i + 5 * len(B) + sum(x + 1 for x in B)) % 23, 23)

        def mean(xs):
            xs = list(xs)
            return sum(xs, F()) / len(xs)

        def bar(fun, k):
            return mean(fun(i, B) for B in combinations(sites, k) for i in sites - set(B))

        dd = [bar(d, k) for k in range(r)]
        aa = [bar(a, k) for k in range(r)]
        assert dd == sorted(dd)
        for eta in [F(1, 100), F(1, 4), F(1, 2), F(3, 4), F(99, 100)]:
            subset_size = int((1 - eta) * r)
            actual = mean(
                sum(d(i, set(B) - {i}) for i in B) for B in combinations(sites, subset_size)
            )
            if subset_size > 0:
                assert actual == subset_size * dd[subset_size - 1]
            assert actual <= sum(dd) / eta
            L = int(eta * r)
            actual = mean(
                mean(sum(a(i, B) for i in sites - set(B)) for B in combinations(sites, k))
                for k in range(L + 1)
            )
            assert actual == sum((r - k) * aa[k] for k in range(L + 1) if k < r) / (L + 1)
            assert actual <= sum(aa) / eta
            cases += 1
    print(
        f"Subset and prediction weights match in {cases} exact cases including no available slot."
    )


if __name__ == "__main__":
    check_cuts()
    check_shifted()
    check_thinning()
    check_orientation()
    check_inversion()
    check_prefix()
