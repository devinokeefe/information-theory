"""Scalar plane diagnostics for the four-coordinate tests over F_7.

Enumerate projective coefficient matrices and two-planes by reduced row
echelon bases. All determinants here are over the prime field. A scalar
specialization is an algebraic test on coefficients only.
"""

from itertools import product, combinations
from collections import Counter
import numpy as np


def det(A):
    n = A.shape[-1]
    if n == 1:
        return A[..., 0, 0] % 7
    if n == 2:
        return (A[..., 0, 0] * A[..., 1, 1] - A[..., 1, 0] * A[..., 0, 1]) % 7
    return (
        sum(
            (-1) ** i * A[..., i, 0] * det(np.delete(A[..., 1:], i, axis=-2))
            for i in range(n)
        )
        % 7
    )


def planes(n=4, r=2):
    for pivots in combinations(range(n), r):
        changes = [
            (i, j) for i, a in enumerate(pivots) for j in range(a + 1, n) if j not in pivots
        ]
        for vals in product(range(7), repeat=len(changes)):
            A = np.eye(n, dtype=np.int64)[list(pivots)]
            for (i, j), v in zip(changes, vals):
                A[i, j] = v
            yield A


def reduced(P, Q):
    return (
        np.array([[-2, 3, 1, P], [3, 0, 1, 2], [1, 1, 0, 2], [Q, 2, 2, P + Q]], np.int64) % 7
    )


def adj(A):
    return (
        np.array(
            [
                [
                    (-1) ** (i + j) * det(np.delete(np.delete(A, j, axis=0), i, axis=1))
                    for j in range(4)
                ]
                for i in range(4)
            ]
        )
        % 7
    )


def singular_combos(inverse):
    As = np.array(list(planes(4, 1))).reshape(-1, 2, 2)
    assert len(As) == 400
    for p, q in product(range(7), repeat=2):
        A = reduced(p, q)
        if inverse:
            if not det(A):
                continue
            # Clearing the nonzero determinant preserves all rank tests.
            B = adj(A)
            assert not np.any((A @ B - det(A) * np.eye(4, dtype=np.int64)) % 7)
            A = B
        As = As[det(np.einsum("nab,aibj->nij", As, A.reshape(2, 2, 2, 2))) == 0]
    print("inverse" if inverse else "direct", "exceptional coefficients", As.tolist())
    if inverse:
        assert As.tolist() == [[[1, 0], [0, 4]]]
        A = reduced(1, 2)
        assert det(A) and (adj(A)[0, 0] + 4 * adj(A)[2, 2]) % 7
    else:
        assert As.tolist() == [[[1, 0], [2, 1]], [[1, 2], [0, 1]]]


lines = list(planes(2, 1))


def projective_index(v):
    return next(i for i, w in enumerate(lines) if not det(np.vstack([w, v])))


def singular_planes(M, target, expected):
    X = np.array(list(planes()))
    assert len(X) == 2850
    for p, q in product(range(7), repeat=2):
        if len(X) == 0:
            break
        Y = np.einsum("nab,ij->naibj", X, np.eye(2, dtype=np.int64)).reshape(-1, 4, 8)
        Z = Y @ np.kron(M, reduced(p, q)) @ Y.swapaxes(-1, -2)
        X = X[det(Z % 7) == 0]
    counts = Counter()
    for U in X:
        sis = np.array([x @ U for x in lines]).reshape(-1, 2, 2) % 7
        ss = sis[det(sis) == 0]
        if len(ss) == 8:
            a = ss[0].T[np.any(ss[0].T, axis=1)][0]
            assert not a @ M @ a % 7
            for x in ss:
                assert not det(np.vstack([a, x.T[np.any(x.T, axis=1)][0]]))
            counts["outer isotropic"] += 1
        else:
            assert len(ss) == 2
            indices = []
            for x in ss:
                a = x.T[np.any(x.T, axis=1)][0]
                r = x[np.any(x, axis=1)][0]
                indices.append((projective_index(a), projective_index(r)))
            (i, r), (j, s) = indices
            assert i != j and {r, s} == {6, target}
            a, b = lines[i][0], lines[j][0]
            xy = (a @ M @ b) % 7
            xx = (a @ M @ a) % 7
            yy = (b @ M @ b) % 7
            assert xy and xx and yy
            theta = 4 if target == 7 else 3
            assert (xx * yy - theta * xy**2) % 7 == 0
            assert det(np.vstack([a, b])) and r != s
            counts["secant"] += 1
    print(
        "outer matrix",
        M.tolist(),
        "isotropic",
        counts["outer isotropic"],
        "secant",
        counts["secant"],
    )
    assert [counts["outer isotropic"], counts["secant"]] == expected


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print("400 coefficient lines, 2850 planes, 49 scalar settings")
    singular_combos(False)
    singular_combos(True)
    singular_planes(np.array([[1, 1], [1, 0]]), 7, [2, 12])
    singular_planes(np.array([[3, 1], [1, -1]]), 7, [2, 12])
    singular_planes(np.array([[4, 1], [1, -1]]), 0, [0, 16])
