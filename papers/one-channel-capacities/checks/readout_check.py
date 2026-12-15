"""Boolean alignment, row and column estimates, and terminal tests in Sections 28 and 29.

Boolean, rank and probability checks use integers or rational arithmetic.
The last two tests use floating-point matrices, singular values and Fourier transforms.
"""

import itertools as it
from fractions import Fraction
from math import floor, ceil, comb
import numpy as np
from field7 import P as p, sym, rank, eye, inv, equal

rng = np.random.default_rng(281291)


def rand(*shape):
    return rng.integers(p, size=shape, dtype=np.int64)


def cube(n):
    numbers = np.arange(2**n)
    positions = np.arange(n)
    rows = (numbers[:, None] >> positions[None, :]) & 1
    H = 1 - 2 * ((rows @ rows.T) % 2)
    return numbers, rows, H


def align(table, c):
    v, x, H = c
    n = x.shape[1]
    pi = x[table]
    intersection = v[:, None] & v[None, :]
    X = v[:, None] ^ v[None, :]

    def distance(a, b):
        return np.count_nonzero(a != b, axis=-1)

    err_int = distance(pi[intersection], pi[:, None, :] & pi[None, :, :]).max()
    err_xor = distance(pi[X], pi[:, None, :] ^ pi[None, :, :]).max()
    err_size = np.abs(pi.sum(1) - x.sum(1)).max()
    d = max(Fraction(int(err_int), 3), Fraction(int(err_xor), 5), int(err_size))
    # Frequency sum is evaluated as an integer with a known denominator.
    f = 1 - 2 * pi
    freq = H @ f
    equal_cubes = (f[X] * f[:, None, :] * f[None, :, :]).sum((0, 1)) * len(v)
    np.testing.assert_array_equal((freq**3).sum(0), equal_cubes)
    Q = x[freq.argmax(0)]
    linear = (x @ Q.T) % 2
    err = distance(linear, pi)
    assert Fraction(int(err.sum()), len(x)) <= 5 * d
    assert int(err.max()) <= 15 * d
    assert int(np.max(np.abs(linear.sum(1) - x.sum(1)))) <= 16 * d
    discr = distance(linear[intersection], linear[:, None, :] & linear[None, :, :])
    assert int(discr.max()) <= 48 * d
    weights = Q.sum(1)
    assert int((weights > 1).sum()) <= 192 * d
    assert int((weights == 0).sum()) <= 16 * d
    unique = {}
    for j, row in enumerate(Q):
        if weights[j] == 1:
            unique.setdefault(row.argmax(), j)
    assert n - len(unique) <= 208 * d
    rest_in = sorted(set(range(n)) - set(unique))
    rest_out = sorted(set(range(n)) - set(unique.values()))
    unique.update(zip(rest_in, rest_out))
    perm = np.zeros_like(Q)
    for i, j in unique.items():
        perm[j, i] = 1
    assert int(distance(x @ perm.T, pi).max()) <= 223 * d
    return not d


def boolean_checks():
    c = cube(2)
    tables = [np.array(a) for a in it.product(range(4), repeat=4)]
    exact = sum(align(t, c) for t in tables)
    assert exact == 2
    count = len(tables)
    for n in (3, 4, 5):
        c = cube(n)
        for _ in range(90):
            v, x, H = c
            pi = x[:, rng.permutation(n)].copy()
            m = rng.integers(0, n * len(v) + 1)
            toggles = rng.choice(n * len(v), m, replace=False)
            pi.flat[toggles] = 1 - pi.flat[toggles]
            table = pi @ (1 << np.arange(n))
            exact += align(table, c)
            count += 1
    return count, exact


def signed_checks():
    total = 0
    for n in range(1, 6):
        ident = eye(n)
        for perm in it.permutations(range(n)):
            for signs in it.product((1, -1), repeat=n):
                Q = ident[list(perm)] * np.array(signs)[:, None]
                D = ident - Q
                distance = np.count_nonzero(np.any(D != 0, axis=1))
                assert rank(D) * 2 >= distance
                J = sym(2)
                assert rank(np.kron(D, J)) == 2 * rank(D)
                total += 1
    return total


def row_column_trial(n, b):
    d = n * b
    T = np.kron(eye(n), sym(b))
    A = eye(n)[rng.permutation(n)] * rng.choice([-1, 1], n)[:, None]
    P = np.kron(A, eye(b))
    for _ in range(1000):
        C = (P + rand(d, 2) @ rand(2, d)) % p
        if rank(C) == d:
            break
    else:
        raise AssertionError("No invertible perturbation found.")
    D = inv(C).T
    G = np.kron(np.diag(rng.integers(0, 2, n)), eye(b))
    Gi = P.T @ G @ P
    equal((C - P) @ Gi, -C @ (D - P).T @ G @ P)
    equal((D - P) @ Gi, -D @ (C - P).T @ G @ P)
    equal(T @ G @ (C - P), G @ (T @ C - D @ T) + G @ (D - P) @ T)
    cutrank = rank(G @ (D - P))
    defect = rank(C.T @ T @ C - T)
    assert rank((C - P) @ Gi) <= cutrank
    assert rank((D - P) @ Gi) <= cutrank + defect
    assert rank(G @ (C - P)) <= cutrank + defect


def one_sided_countercheck():
    # A shear is invisible on good output rows but changes a good input.
    ident = eye(2)
    G = np.diag([1, 0])
    C = ident.copy()
    C[1, 0] = 1
    assert rank(G @ (C - ident)) == 0
    assert rank((C - ident) @ G) == 1
    assert rank(G @ (inv(C).T - ident)) == 1


def sample_tail():
    # Row spaces are independent lines, so the sampled rank on s active
    # sites equals a sum of s independent Bernoulli(1-7^-b) gains.
    count = 0
    for n in range(1, 21):
        for b in range(1, 6):
            for h in [Fraction(j, 8) for j in range(1, 8 * n // 3 + 1)]:
                theta = b * h
                if n - floor(3 * h) <= theta:
                    continue
                N = ceil(theta)
                for ignored in range(floor(h) + 1):
                    s = n - ignored
                    good = p**b - 1
                    prob = Fraction(
                        sum(comb(s, k) * good**k for k in range(ceil(theta / 4))),
                        p ** (b * s),
                    )
                    # Raise the claimed probability inequality to the fourth power.
                    assert prob**4 <= Fraction(2 ** (4 * N), p ** (3 * N))
                    count += 1
    return count


def graph_cross_checks():
    # L_c is the first ordinary symplectic pair on a two-qudit site.
    # L_infty uses the diagonal pair in these two qudits. Its cross
    # pairing with L_c is nonsingular. The following columns span the
    # zero-character graph spaces for the two terminals.
    def idx(a, b, c, d):
        return (a % p) * p**3 + (b % p) * p**2 + (c % p) * p + d % p

    blocks = {}
    for s in (-1, 1):
        V = np.zeros((p**4, p**2))
        W = V.copy()
        for a, b, x in it.product(range(p), repeat=3):
            V[idx(s * x, a, x, b), a * p + b] = 1 / np.sqrt(p)
            W[idx(a + s * x, -a + s * x, b + x, -b + x), a * p + b] = 1 / np.sqrt(p)
        for F in (V, W):
            np.testing.assert_allclose(F.T @ F, eye(p * p), rtol=0, atol=1e-13)
        blocks[s] = (V, W)
    for s, t in it.product((-1, 1), repeat=2):
        V = blocks[s][0]
        W = blocks[t][1]
        sing = np.linalg.svd(V.T @ W, compute_uv=False)
        if s == t:
            np.testing.assert_allclose(
                sing, np.r_[1.0, np.zeros(p * p - 1)], rtol=0, atol=1e-13
            )
        else:
            np.testing.assert_allclose(sing, np.full(p * p, 1 / p), rtol=0, atol=1e-13)
    return 4


def joint_undo_checks():
    # The two pairs of commuting shifts measure all four shift labels
    # in this small example. Fourier-conjugate the shifts so that they
    # become diagonal. The phases indexed by any subgroup still have
    # their normalized character expansion with absolute sum one.
    x = np.array(list(it.product(range(p), repeat=4)))
    test = rng.normal(size=len(x)) + 1j * rng.normal(size=len(x))
    test /= np.linalg.norm(test)
    count = 0
    for s in (-1, 1):
        bell = np.all((x[:, :2] + s * x[:, 2:]) % p == 0, axis=1).astype(float) / p
        vals = (bell * test).reshape((p, p, p, p))
        # All tested coordinate labels span the whole shift subspace.
        max_overlap = np.max(np.abs(np.fft.ifftn(vals))) * p**4
        assert np.max(np.abs(vals)) <= max_overlap + 1e-12
        # Evaluate all branch coefficients by the inverse transform.
        np.testing.assert_allclose(np.fft.fftn(np.fft.ifftn(vals)), vals, rtol=0, atol=1e-12)
        count += p**4
    return count


if __name__ == "__main__":
    total, exact = boolean_checks()
    print(
        "Boolean maps", total, "including all 256 two-bit maps, exact across all sizes", exact
    )
    print("signed relative permutations", signed_checks())
    one_sided_countercheck()
    print("shear with zero good-row rank and good-column rank one")
    count = 0
    for n, b, _ in it.product(range(1, 6), (2, 4), range(25)):
        row_column_trial(n, b)
        count += 1
    print("good-column transpose trials", count)
    print("exact sampled-rank tails with rational thresholds", sample_tail())
    print("complementary terminal graph pairs", graph_cross_checks())
    print("joint branches and sign choices", joint_undo_checks())
