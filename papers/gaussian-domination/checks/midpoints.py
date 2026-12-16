"""Check noncommuting geometric midpoints and Gaussian channel transfer.

Run from the paper directory with python -B -W error checks/midpoints.py
"""

import numpy as np

J = np.array([[0., 1.], [-1., 0.]])
I = np.eye(2)
Z = np.diag([1., -1.])


def blocks(P, Q):
    zero = np.zeros((len(P), len(Q)))
    return np.block([[P, zero], [zero.T, Q]])


def close(P, Q):
    np.testing.assert_allclose(P, Q, atol=3e-10, rtol=0)


def psd(P):
    close(P, P.conj().T)
    assert np.linalg.eigvalsh(P).min() >= -3e-10


def root(P):
    w, U = np.linalg.eigh(P)
    assert w.min() > 0.
    return (U*np.sqrt(w)) @ U.conj().T


def geometric(P, Q):
    A = root(P)
    R = np.linalg.inv(A)
    return A @ root(R @ Q @ R) @ A


def logdet(P):
    assert np.linalg.eigvalsh(P).min() > 0.
    return np.linalg.slogdet(P)[1]


def schur(V, v):
    K = V - .5j*v*np.kron(np.eye(len(V)//2), J)
    return K[:2, :2] - K[:2, 2:] @ np.linalg.solve(K[2:, 2:], K[2:, :2])


def pair(a, b, cross):
    V = np.block([[a*I, cross], [cross.T, b*I]])
    psd(V + .5j*blocks(J, J))
    return V


def midpoint(P, Q):
    G = geometric(P, Q)
    close(G @ np.linalg.solve(P, G), Q)
    close(2*logdet(G), logdet(P)+logdet(Q))
    psd(np.block([[P, G], [G, Q]]))
    A, H = P, Q
    for _ in range(8):
        A, H = (A+H)/2, 2*np.linalg.inv(np.linalg.inv(A)+np.linalg.inv(H))
    close(A, G)
    close(H, G)
    return G


def physical_means(V1, V2, v):
    # Retain both memory modes. Keeping the other port as a memory as well
    # switches the arithmetic mean to the harmonic mean.
    close(V1[:2, :2], V2[:2, :2])
    zero = np.zeros_like(I)
    R = np.block([[I/np.sqrt(2), zero, I/np.sqrt(2), zero],
                  [zero, I, zero, zero],
                  [zero, zero, zero, I],
                  [I/np.sqrt(2), zero, -I/np.sqrt(2), zero]])
    mixed = R @ blocks(V1, V2) @ R.T
    return schur(mixed[:6, :6], v), schur(mixed, v)


def channels():
    passive = np.hstack((.8*I, .6*I))
    active = np.hstack((np.sqrt(1.5)*I, np.sqrt(.5)*Z))
    # A canonical pair followed by one commuting quadrature of the other port.
    hybrid = np.vstack((passive, [.6, 0., -.8, 0.]))
    return [
        (passive, np.zeros_like(I), J),
        (active, np.zeros_like(I), J),
        (.7*passive, .49*I, J),
        (hybrid, np.zeros((3, 3)), blocks(J, np.zeros((1, 1)))),
        (passive, .5*I, np.zeros_like(J)),  # heterodyne
        (np.array([[.5, .1, .3, -.4]]), np.zeros((1, 1)), np.zeros((1, 1))),
    ]


def main():
    choices = [
        (pair(1.6, 1.4, np.diag([.81, -.24])),
         pair(1.6, 1.1, np.array([[.22, -.17], [.52, .3]]))),
        (pair(1.3, 1.6, np.array([[.25, .46], [-.16, .52]])),
         pair(1.3, 1.7, np.diag([.55, -.68]))),
    ]
    noncommuting = 0.
    arithmetic_excess = 0.
    strict_output_gap = 0.
    for v in np.linspace(-.96, .96, 17):
        inputs = []
        for V1, V2 in choices:
            P, Q = schur(V1, v), schur(V2, v)
            arith, harm = physical_means(V1, V2, v)
            close(arith, (P+Q)/2)
            close(harm, 2*np.linalg.inv(np.linalg.inv(P)+np.linalg.inv(Q)))
            noncommuting = max(noncommuting, np.linalg.norm(P @ Q-Q @ P))
            inputs.append((P, Q, midpoint(P, Q)))

        left, right, mid = (blocks(X, Y) for X, Y in zip(*inputs))
        for B, H, omega in channels():
            delta = omega-B @ blocks(J, J) @ B.T
            psd(H-.5j*delta)
            assert np.linalg.eigvalsh(B @ B.T+H).min() > .1

            def transfer(D):
                return B @ D @ B.T+H-.5j*v*delta

            P, Q, G = map(transfer, (left, right, mid))
            psd(np.block([[P, G], [G, Q]]))
            psd(geometric(P, Q)-G)
            target = (logdet(P)+logdet(Q))/2
            gap = target-logdet(G)
            assert gap >= -3e-10
            strict_output_gap = max(strict_output_gap, gap)
            # Arithmetic averaging has the wrong direction for this log bound.
            bad = logdet(transfer((left+right)/2))-target
            arithmetic_excess = max(arithmetic_excess, bad)

    assert noncommuting > .01
    assert strict_output_gap > .001
    assert arithmetic_excess > .001
    print("34 non-scalar midpoints passed the iteration and determinant checks.")
    print("102 quantum, hybrid and classical channel comparisons passed.")
    print("An arithmetic midpoint violated the log bound as expected.")


if __name__ == "__main__":
    main()
