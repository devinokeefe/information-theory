"""Finite checks of the uniform memory bound. Run with NumPy and assertions."""
import numpy as np

L = np.array([[0, -1j], [1j, 0]])
I = np.eye(2)
TOL = 3e-10


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=TOL)


def info(T, E, v):
    F = T @ E
    return 2 * F.conj().T @ np.linalg.solve(np.eye(len(T)) + v * T, F)


def compress(x, C, alpha):
    # x repeats each point once per row of its weight factor C.
    P = np.prod(1 + x[:, None] * alpha, axis=1)
    H = np.hstack([(x**k / P)[:, None] * C for k in range(len(alpha) + 1)])
    assert np.linalg.matrix_rank(H) == H.shape[1]
    U = np.linalg.qr(H)[0]
    T = U.conj().T @ (x[:, None] * U)
    E = U.conj().T @ C
    close(E.conj().T @ E, C.conj().T @ C)
    close(E.conj().T @ T @ E, L)
    return T, E


def ranks(T, E):
    # One rank per distinct positive atom. Equal eigenvalues form one block.
    z, U = np.linalg.eigh(T)
    close(z, -z[::-1])
    assert z[-1] <= 1 + TOL
    good = np.flatnonzero(z > 1e-10)
    blocks = np.split(good, 1 + np.flatnonzero(np.diff(z[good]) > 1e-10))
    out = []
    for k in blocks:
        C = U[:, k].conj().T @ E
        W = C.conj().T @ C
        negative = U[:, len(T)-1-k].conj().T @ E
        close(negative.conj().T @ negative, W.conj())
        rank = np.linalg.matrix_rank(W, tol=1e-12)
        if rank:
            out.append(int(rank))
    return out


def weighted():
    # Each positive mass is paired with its conjugate. Only the endpoint
    # pair contributes to the first moment, which is exactly L.
    points = [1, 1-2**-12, 2/3, 1/3, 1/9]
    W = [I + L/2] + [np.array([[j+1, 1], [1, 2]]) / 4 for j in range(4)]
    assert np.linalg.norm(W[0] @ W[1] - W[1] @ W[0]) > 0.1
    x = np.repeat(np.r_[points, -np.array(points)], 2)
    C = np.vstack([np.linalg.cholesky(w).conj().T for w in W])
    C = np.vstack([C, C.conj()])
    X = np.diag(x)
    alpha = np.tanh(np.array([-3, -1, 1, 3])/6)  # log(1/epsilon) = 1
    T, E = compress(x, C, alpha)
    assert ranks(T, E) == [1] * 5
    wrong = compress(x, C, np.zeros(4))
    B = np.column_stack([np.ones(9), np.linspace(-2, 2, 9)])
    for v in np.r_[np.linspace(-0.99, 0.99, 17), 1-2**-12, -1+2**-12, alpha]:
        G = info(X, C, v)
        H = info(T, E, v)
        R = np.linalg.inv(np.linalg.cholesky(G))
        lo, hi = np.linalg.eigvalsh(R @ H @ R.conj().T)
        b = np.prod((v-alpha)/(1-v*alpha))
        assert 1-b*b-TOL <= lo <= hi <= 1+TOL
        # Heterodyne, apply B, add independent unit noise in nine outputs.
        noise = np.eye(9) + B @ (I-v*L) @ B.T / 2
        logs = [np.linalg.slogdet(noise + B @ np.linalg.solve(A, B.T))[1]
                for A in (G, H)]
        assert logs[1]-logs[0] <= -2*np.log1p(-b*b) + TOL
        if v in alpha:
            close(H, G)
    v = alpha[-1]
    assert np.linalg.norm(info(*wrong, v) - info(X, C, v)) > 1e-6
    print("23 matrix and output bounds and four interpolation nodes passed.")
    print("Five positive rank-one atoms use one signal and four memory modes.")
    print("Omitting the rational denominator broke interpolation as expected.")


def zero_atom():
    # n = 1. The zero atom I and endpoint masses (I +/- L)/2 span
    # four dimensions. Work in coordinates adapted to the constants E.
    E = np.vstack([np.sqrt(2)*I, np.zeros_like(I)])
    for t, expected in [(0, [1]), (2**-20, [1, 1]), (2/3, [2]),
                        (1-2**-12, [1, 1]), (1, [1])]:
        K = np.array([[1, t-1], [t-1, 1-3*t]]) / 2
        T = np.kron(K, L)
        close(E.T @ E, 2*I)
        close(E.T @ T @ E, L)
        assert ranks(T, E) == expected
        if t > 0:
            assert np.linalg.matrix_rank(T) == 4
            assert sum(expected)-1 <= 1
        else:
            z, U = np.linalg.eigh(T)
            C = U[:, abs(z) < 1e-10].conj().T @ E
            close(C.conj().T @ C, I)
            # Splitting the zero mass into two half masses costs rank two.
            assert sum(expected) + np.linalg.matrix_rank(I/2) - 1 == 2
    # At segment parameter u, the endpoint pair has masses
    # ((1+u)I +/- L)/2 and the zero mass is (1-u)I.
    x = np.repeat([1, -1, 0], 2)
    for u, expected in [(2**-14, [1, 1]), (1-2**-12, [1, 1]), (1, [2])]:
        F = np.linalg.cholesky(((1+u)*I+L)/2).conj().T
        C = np.vstack([F, F.conj(), np.sqrt(1-u)*I])
        T, E = compress(x, C, np.zeros(1))
        assert ranks(T, E) == expected
    for slack, expected in [(0, 1), (2**-30, 2)]:
        assert np.linalg.matrix_rank(((1+slack)*I+L)/2, tol=1e-12) == expected
    print("Zero removal, a repeated positive eigenvalue and endpoint ranks passed.")
    print("Directly splitting the zero atom requires two memory modes, over budget.")


if __name__ == "__main__":
    weighted()
    zero_atom()
