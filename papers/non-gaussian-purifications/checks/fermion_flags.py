"""Finite Fock-space checks for an even flagged purification of a Gaussian state.

Run with python -B -W error checks/fermion_flags.py
"""

from itertools import product
from math import log, log1p, sqrt

import numpy as np

P = 1/4
ETA = 3040/5041
R = 23/284  # Each of Bob's two normal modes has this occupation.
TOL = 2e-10


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0., atol=TOL)


def tensor(items):
    out = np.array(1.)
    for x in items:
        out = np.kron(out, x)
    return out


def h(x):
    return -x*log(x)-(1-x)*log1p(-x)


def entropy(rho):
    close(rho.T, rho)
    close(np.trace(rho), 1.)
    p = np.linalg.eigvalsh(rho)
    assert p.min() > -TOL
    p = p[p > 1e-14]
    return -p @ np.log(p)


def occupied(psi, count):
    """Rows of binary mode labels and their amplitudes, omitting zero rows."""
    i = np.flatnonzero(psi)
    return (i[:, None] >> np.arange(count-1, -1, -1)) & 1, psi[i]


def reorder(bits, amp, order):
    """Each backwards pair of occupied modes contributes a minus sign."""
    order = np.asarray(order)
    out = bits[:, order]
    inversions = np.triu(np.greater.outer(order, order), 1)
    parity = np.sum((out @ inversions)*out, axis=1) % 2
    return out, amp*(1-2*parity)


def cut(bits, amp, size, compact=False):
    """Coefficient matrix for a cut, optionally removing empty rows and columns."""
    def labels(X):
        code = X @ (1 << np.arange(X.shape[1]-1, -1, -1))
        if compact:
            used, indices = np.unique(code, return_inverse=True)
            return indices, len(used)
        return code, 1 << X.shape[1]

    i, rows = labels(bits[:, :size])
    j, cols = labels(bits[:, size:])
    M = np.zeros((rows, cols))
    M[i, j] = amp
    close(np.sum(M*M), 1.)
    return M


def dilation():
    # Input order X, reference, environment, purifier. Use the Jordan-Wigner
    # string through the reference for the nonadjacent optical rotation.
    z = np.diag([1., -1.])
    a = np.array([[0., 1.], [0., 0.]])
    modes = [tensor([z]*j+[a]+[np.eye(2)]*(3-j)) for j in range(4)]
    X, E = modes[0], modes[2]
    c, s = sqrt(ETA), sqrt(1-ETA)
    L = X.T @ E-E.T @ X
    close(L @ L @ L, -L)
    U = np.eye(16)+s*L+(1-c)*L @ L
    close(U.T @ U, np.eye(16))
    close(U.T @ X @ U, c*X+s*E)
    close(U.T @ E @ U, -s*X+c*E)
    pair = np.array([sqrt(1-P), 0., 0., sqrt(P)])
    psi = U @ np.kron(pair, pair)
    bits, amp = occupied(psi, 4)
    assert np.all(bits.sum(axis=1) % 2 == 0)
    # Output order A, B (reflected port and purifier), reference.
    order = [0, 2, 3, 1]
    # Calibrate the sign rule against all four Jordan-Wigner operators.
    basis, ones = occupied(np.ones(16), 4)
    dest, signs = reorder(basis, ones, order)
    U_perm = np.zeros((16, 16))
    U_perm[dest @ [8, 4, 2, 1], np.arange(16)] = signs
    for j, old in enumerate(order):
        close(U_perm @ modes[old] @ U_perm.T, modes[j])
    labels, values = reorder(bits, amp, order)
    M = cut(labels, values, 3)
    close(M.T @ M, np.diag([1-P, P]))
    A, B = [], []
    for k, prob in enumerate((1-P, P)):
        W = M[:, k].reshape(2, 4)/sqrt(prob)
        A.append(W @ W.T)
        B.append(W.T @ W)
    return psi, A, B


def modular(states, expected, slope):
    rho = (1-P)*states[0]+P*states[1]
    close(entropy(rho), expected)
    w, Q = np.linalg.eigh(rho)
    assert w.min() > 0.
    H = (Q*(-np.log(w))) @ Q.T
    costs = [np.trace(x @ H) for x in states]
    close(costs, expected+slope*(np.arange(2)-P))
    return costs[1]-costs[0]


def flagged(psi, A, B, a, b, n):
    # Assemble a tensor product of even vectors, then move all reference
    # modes to the end in the order A^n, B^n, reference^n.
    bits, amp = occupied(tensor([psi]*n), 4*n)
    j = 4*np.arange(n)
    order = np.r_[j, np.column_stack((j+2, j+3)).ravel(), j+1]
    bits, amp = reorder(bits, amp, order)
    original = cut(bits, amp, 3*n, compact=True)
    key = bits[:, 3*n:]
    high = (4*key.sum(axis=1) >= n).astype(int)
    RA, RB = key*high[:, None], key*(1-high[:, None])
    wired = np.column_stack((bits[:, :3*n], RA, high, RB, high))
    assert np.all(wired.sum(axis=1) % 2 == 0)
    # The two flags agree. The active side holds the whole reference word.
    left = np.r_[0:n, 3*n:4*n+1]
    right = np.r_[n:3*n, 4*n+1:5*n+2]
    group = np.r_[left, right]
    out, values = reorder(wired, amp, group)
    crossings = bits[:, n:3*n].sum(axis=1)*(RA.sum(axis=1)+high)
    close(values, amp*(1-2*(crossings % 2)))
    M = cut(out, values, 2*n+1, compact=True)
    actual = entropy(M @ M.T)

    # Recover AB in the original order. Decoding the ancillary basis must
    # recover every amplitude. For the smaller cuts compare densities too.
    restored, raw = reorder(out, values, np.argsort(group))
    decoded = restored[:, 3*n:4*n]+restored[:, 4*n+1:5*n+1]
    close(decoded, key)
    check = np.column_stack((restored[:, :3*n], decoded))
    close(cut(check, raw, 3*n, compact=True), original)
    if n <= 3:
        routed = cut(restored, raw, 3*n, compact=True)
        close(routed @ routed.T, original @ original.T)
    if n == 2:
        # Suppressing just the signs in the routing permutation changes AB.
        _, wrong = reorder(out, amp, np.argsort(group))
        bad = cut(restored, wrong, 3*n, compact=True)
        assert np.linalg.norm(bad @ bad.T-original @ original.T) > .01

    # Compute the two branch entropies independently, using conditional
    # one-copy densities on the side without the reference.
    low_A = np.zeros((2**n, 2**n))
    high_B = np.zeros((4**n, 4**n))
    q, excess = 0., 0.
    for word in product(range(2), repeat=n):
        k = sum(word)
        prob = P**k*(1-P)**(n-k)
        if 4*k >= n:
            q += prob
            excess += prob*(k-n*P)
            high_B += prob*tensor(B[i] for i in word)
        else:
            low_A += prob*tensor(A[i] for i in word)
    exact = h(q)+q*entropy(high_B/q)+(1-q)*entropy(low_A/(1-q))
    close(actual, exact)
    bound = h(q)+n*((1-q)*h(P)+q*2*h(R))+(b-a)*excess
    assert actual < bound-1e-5

    # The flag marginal has correlated occupations and no pair coherence.
    flags = [4*n, 5*n+1]
    rest = [i for i in range(wired.shape[1]) if i not in flags]
    labels, values = reorder(wired, amp, flags+rest)
    assert np.all(labels[:, 0] == labels[:, 1])
    F = cut(labels, values, 2, compact=True)
    close(F @ F.T, np.diag([1-q, q]))


if __name__ == "__main__":
    psi, A, B = dilation()
    a = modular(A, h(P), ETA*log(3))
    b = modular(B, 2*h(R), (1-ETA)*(1-2*P)/(1-2*R)*log((1-R)/R))
    for n in (1, 2, 3, 4, 5):
        flagged(psi, A, B, a, b, n)
    print("The optical dilation, reference weights and both modular slopes passed.")
    print("Even flagged purifications passed marginal and entropy checks for n=1 to 5.")
    print("Omitting the signs of the routing permutation changed AB as expected.")
