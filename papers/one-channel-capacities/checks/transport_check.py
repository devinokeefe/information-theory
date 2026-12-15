"""Tests for Sections 23, 26 and 27.

All matrix and rank tests use F_7. The graph characters are checked with
complex floating-point arithmetic and a three-dimensional free factor.
"""

from itertools import product
import numpy as np
from field7 import P as p, eye, sym, rank, inv, kernel, basis, equal, block

rng = np.random.default_rng(261272)


def rand(*shape):
    return rng.integers(p, size=shape, dtype=np.int64)


def altbasis(B):
    # Columns S give S^T B S = J.
    d = B.shape[0]
    assert rank(B) == d
    X = eye(d)
    left, right = [], []
    while X.shape[1]:
        a = X[:, 0]
        f = (a @ B @ X) % p
        j = np.flatnonzero(f)[0]
        b = (X[:, j] * pow(int(f[j]), -1, p)) % p
        left.append(a)
        right.append(b)
        X = (X - np.outer(a, X.T @ B @ b) - np.outer(b, a @ B @ X)) % p
        X = basis(X)
    S = np.column_stack(left + right)
    equal(S.T @ B @ S, sym(d))
    return S


def proj(U, J):
    return (U @ inv(U.T @ J @ U) @ U.T @ J) % p


def trans(J):
    v = rand(J.shape[0], 1)
    S = (eye(J.shape[0]) + rand(1)[0] * v @ (v.T @ J)) % p
    equal(S.T @ J @ S, J)
    return S


def special_trial(d, upper):
    # The kept V is the first summand, with Z_V the second.
    ident = eye(d)
    J = sym(d)
    form = block(J, J)
    Z = eye(2 * d)[:, d:]
    K = sym(d // 2)
    T = K.copy()
    for _ in range(1000):
        F = rand(d // 2, d // 2)
        if rank(F) == d // 2:
            break
    else:
        raise AssertionError("No invertible block found.")
    T = (F.T @ T @ F) % p
    h = d // 2
    M = ident * (1 if upper else 2)
    if upper:
        M[:h, h:] = K
    else:
        M[h:, :h] = -2 * T
    M = M % p
    B = (J @ M) % p
    equal(B, -B.T)
    L = inv(altbasis(B))
    equal(L.T @ J @ L, B)
    U = np.vstack([L, ident])
    W = kernel(U.T @ form)
    Pz = proj(Z, form)
    R = Z.T @ Pz @ W % p
    reverse = inv(W.T @ form @ W) @ W.T @ form @ Z % p
    equal(R, W[d:])
    H = R @ reverse % p
    equal(H, M @ inv(ident + M))
    equal(inv(ident - H) - ident, M)
    Hrev = reverse @ R % p
    equal(Hrev, inv(R) @ H @ R)
    Mrev = (inv(ident - Hrev) - ident) % p
    equal(Mrev, inv(R) @ M @ R)
    lam = 1 if upper else 2
    equal((Mrev - lam * ident) @ (Mrev - lam * ident), 0)
    for A in (M, Mrev):
        u = (A - ident) % p
        equal(3 * u @ u - 2 * u @ u @ u, ident * (0 if upper else 1))
    # A rank-one graph change may cross a degenerate intermediate matrix.
    # Only the original and final projection must exist.
    for _ in range(100):
        L1 = (L + rand(d, 1) @ rand(1, d)) % p
        U1 = np.vstack([L1, ident])
        if rank(U1.T @ form @ U1) == d and rank(L1) == d:
            break
    else:
        raise AssertionError("candidate failure")
    M1 = (inv(J) @ L1.T @ J @ L1) % p
    assert rank(M1 - M) <= 2 * rank(L1 - L)
    P = proj(U1, form)
    assert rank(P - proj(U, form)) <= 2 * rank(L1 - L)
    # End-point symplecticity can fail for the literal conjugate.
    C = F
    Fstar = block(C, inv(C).T)
    equal(Fstar.T @ J @ Fstar, J)
    G = inv(R) @ Fstar @ R % p
    JW = W.T @ form @ W % p
    equal(inv(R).T @ JW @ inv(R), J @ inv(H))
    assert rank(G.T @ JW @ G - JW) == rank(Fstar @ H - H @ Fstar)
    if upper:
        # The explicit small-rank example at infinity in Section 27.
        C0 = eye(h)
        C0[0, 0] = 2
        F0 = block(C0, inv(C0).T)
        equal(F0.T @ J @ F0, J)
        assert rank(C0 - eye(h)) == 1 and rank(F0 - ident) == 2
        conjugate = inv(R) @ F0 @ R % p
        assert rank(conjugate - ident) == 2
        assert rank(conjugate.T @ JW @ conjugate - JW) == rank(F0 @ H - H @ F0) == 2
    # Projection rank changes under small symplectic changes of both halves.
    S = trans(form)
    Q = trans(form)
    PZ1 = proj(S @ Z, form)
    projloss = rank((S @ Pz - PZ1 @ Q) @ W)
    bound = rank((S - eye(2 * d)) @ Z) + rank(PZ1 - Pz) + rank((Q - eye(2 * d)) @ W)
    assert projloss <= bound
    assert rank(PZ1 - Pz) <= 2 * (rank(np.column_stack((S @ Z, Z))) - d)
    return rank(G.T @ JW @ G - JW) > 0, upper


def direction_trial(d):
    J = sym(d)
    h = d // 2
    ident = eye(d)
    A, B = ident.copy(), ident.copy()
    for _ in range(4):
        A = trans(J) @ A % p
        B = trans(J) @ B % p
    r = int(rand(1)[0] % (h + 1))
    cut = int(rand(1)[0] % (h - r + 1))
    # There are r pure labels on each side and cut unpaired remaining
    # first-half coordinates. The latter make the partial graph degenerate.
    ids = list(range(r, h)) + list(range(h + r + cut, d))
    DA = np.vstack([A[:, :r], np.zeros((d, r), dtype=np.int64)])
    DB = np.vstack([np.zeros((d, r), dtype=np.int64), B[:, :r]])
    graph = np.vstack([A[:, ids], B[:, ids]])
    D = np.column_stack((DA, DB, graph))
    form = block(J, -J)
    equal(D.T @ form @ D, 0)
    assert rank(D) == d - cut
    assert rank(D[:d]) == d - r - cut
    assert rank(D[d:]) == d - r - cut
    partial = graph[d:]
    assert partial.shape[1] - rank(partial.T @ J @ partial) == cut
    F = A @ inv(B) % p
    equal(F.T @ J @ F, J)
    Gamma = np.vstack([F, ident])
    common = d + rank(D) - rank(np.column_stack([D, Gamma]))
    assert common >= d - 2 * r - 2 * cut
    # Two restrictions agreeing on large common supports.
    S = trans(J)
    D2 = block(S, ident) @ D % p
    pairing = rank(D.T @ form @ D2)
    common = rank(D) + rank(D2) - rank(np.column_stack([D, D2]))
    assert common >= d - 3 * cut - pairing
    return int(cut > 0), int(r > 0)


def path_checks():
    c, inf, zero, one, mix = -1, 7, 0, 1, "E"
    lines = [c, inf, zero, one, 2, 3, 4, 5]
    short = [[inf, zero, t] for t in (inf, zero, one, mix)]
    long = [inf, zero, mix, one, inf, zero]
    counts = []
    for path, extra in [(q, False) for q in short] + [(long, False), (long, True)]:
        seq = [(x,) for x in lines]
        for excursion in path:
            for returning in (False, True):

                def ok(x, y):
                    if x == y:
                        return False
                    if excursion == one:
                        return x == one if returning else y == one
                    if excursion == mix:
                        return {x, y} in ({c, inf}, {c, zero})
                    return {x, y} == {c, excursion}

                seq = [t + (z,) for t in seq for z in lines if ok(t[-1], z)]
        if extra:
            seq = [t + (z,) for t in seq for z in lines if {t[-1], z} == {c, inf}]
        counts.append(len(seq))
        if path == long:
            for t in seq:
                assert all(t[j] == c for j in range(0, 13, 2))
                assert t[5] in (inf, zero)
                assert [t[j] for j in (1, 3, 7, 9, 11)] == [inf, zero, one, inf, zero]
                if extra:
                    assert t[13] == inf
    assert counts == [1, 1, 7, 2, 2, 2]
    return counts


def wire_checks():
    count = 0
    for u, v, e in product(range(5), repeat=3):
        if e > min(u, v) or u + v - e > 4:
            continue
        s = min(u, v) - e
        wires = (e, max(u - v, 0), max(v - u, 0), 4 - u - v + e)
        assert sum(wires) == 4 - 2 * s
        assert (s == 2) == (u == v == 2 and e == 0)
        assert s <= 2
        count += 1
    return count


def character_checks():
    # Bell system plus a free factor. The common isotropic direction
    # fixes the second Weyl coordinate, with 7 graph refinements.
    w = np.exp(2j * np.pi / p)
    bell = np.zeros((p, p, p), dtype=np.complex128)
    for b, x in product(range(p), repeat=2):
        bell[b, x, x] = w ** (b * x) / np.sqrt(p)
    v = bell.reshape(p, -1)
    np.testing.assert_allclose(v.conj() @ v.T, np.eye(p), rtol=0, atol=3e-14)
    graph_projector = v.T @ v.conj()
    common = np.diag([int(i == j) for i, j in product(range(p), repeat=2)])
    np.testing.assert_allclose(graph_projector, common, rtol=0, atol=3e-14)
    test = rng.normal(size=(p * p, 3)) + 1j * rng.normal(size=(p * p, 3))
    test /= np.linalg.norm(test)
    overlaps = np.linalg.norm(v.conj() @ test, axis=1)
    assert max(overlaps) >= np.linalg.norm(common @ test) / np.sqrt(p) - 1e-13
    for x in bell:
        np.testing.assert_allclose(x.conj().T @ x, np.eye(p) / p, rtol=0, atol=3e-14)
    return len(bell)


if __name__ == "__main__":
    print("wire dimensions", wire_checks())
    print("surviving paths per site", path_checks())
    print("orthogonal graph characters", character_checks())
    trials = [
        special_trial(d, upper)
        for d, upper, _ in product((4, 8, 12), (False, True), range(30))
    ]
    print("special projection and perturbation trials", len(trials))
    assert any(failed for failed, _ in trials)
    print(
        "direct conjugates with nonzero symplectic defect",
        sum(failed for failed, _ in trials),
    )
    print("rank-two conjugation controls at infinity", sum(upper for _, upper in trials))
    trials = [direction_trial(d) for d, _ in product((2, 4, 6, 8, 10, 12), range(75))]
    print("isotropic direction trials", len(trials))
    assert any(a for a, b in trials)
    print("degenerate restricted graphs", sum(a for a, b in trials))
    print("nonzero pure-coordinate kernels", sum(b for a, b in trials))
