"""Finite checks of the split identity, equality conditions and memory ranks."""

from math import isqrt, log, sqrt

import numpy as np


TOL = 3e-11


def cells(r, s, d):
    """Disjoint partial matchings whose union meets every row and column."""
    if r > s:
        return [[(j, i) for i, j in group] for group in cells(s, r, d)]
    cover = [(j % r, j) for j in range(s)]
    if d < s:
        # Consecutive runs have size at most ceil(s/d) <= r.
        return [cover[i*s//d:(i+1)*s//d] for i in range(d)]
    rest = [(i, j) for i in range(r) for j in range(s) if i != j % r]
    return [[cell] for cell in cover + rest[:d-s]]


def valid(groups, r, s, d):
    # Disjoint nonzero groups give independent matrices. Each partial
    # matching has diagonal row and column Gram matrices.
    if len(groups) != d or not all(groups):
        return False
    occupied = set()
    for group in groups:
        if len({i for i, j in group}) != len(group):
            return False
        if len({j for i, j in group}) != len(group):
            return False
        if not occupied.isdisjoint(group):
            return False
        occupied.update(group)
    return ({i for i, j in occupied} == set(range(r)) and
            {j for i, j in occupied} == set(range(s)))


def ranks():
    triples = 0
    for r in range(1, 14):
        for s in range(1, 14):
            for d in range(1, r*s+1):
                if r <= d*s and s <= d*r:
                    assert valid(cells(r, s, d), r, s, d)
                    triples += 1

    # The largest product with sum m-1 must fall short of d.
    for d in range(1, 10001):
        m = isqrt(4*d-1)+1
        r, s = m//2, m-m//2
        assert (m-1)**2//4 < d <= r*s
        assert r <= d*s and s <= d*r

    # The three failed conditions are independent.
    for k, (r, s, d) in enumerate([(2, 2, 5), (5, 2, 2), (2, 5, 2)]):
        tests = [d <= r*s, r <= d*s, s <= d*r]
        assert tests.count(False) == 1 and not tests[k]
        assert not valid(cells(r, s, d), r, s, d)
    print(f"{triples} sparse rank triples and 10000 integer minimum dimensions")


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=TOL, equal_nan=False)


def g(v):
    return sum(t*log(t) for t in (1+v, 1-v) if t > 0)


def spectrum(psi, axes):
    # Reshape the pure state across a cut. No four-party density matrix.
    y = np.moveaxis(psi, axes, range(len(axes)))
    rows = int(np.prod(y.shape[:len(axes)]))
    return np.linalg.svd(y.reshape(rows, -1), compute_uv=False)**2


def entropy(values):
    x = values[values > 0]
    return -np.dot(x, np.log(x))


def evaluate(D, matrices, weights, p, lam, expected=None):
    """Use axes A, B, L, L' and form the AB marginal independently."""
    d = len(weights)
    psi = np.zeros((d+1, d+1, *D.shape), dtype=complex)
    psi[0, 0] = D
    target = np.zeros(((d+1)**2, (d+1)**2))
    target[0, 0] = 1-p
    for i, (v, w) in enumerate(zip(matrices, weights), 1):
        psi[i, 0] = sqrt(p*lam)*v
        psi[0, i] = sqrt(p*(1-lam))*v
        state = np.zeros((d+1, d+1))
        state[i, 0], state[0, i] = sqrt(lam), sqrt(1-lam)
        target += p*w*np.outer(state.ravel(), state.ravel())
    flat = psi.reshape((d+1)**2, -1)
    close(flat @ flat.conj().T, target)

    al, bl, left, right = [spectrum(psi, cut) for cut in [(0, 2), (1, 2), (2,), (3,)]]
    cmi = entropy(al) + entropy(bl) - entropy(left) - entropy(right)
    if expected is not None:
        alpha, beta = expected
        z = p/2
        x = (1-2*lam)*z
        for y, vals in zip([x, -x, z, -z], [al, bl, left, right]):
            prediction = np.r_[(.5+y)*alpha, (.5-y)*beta]
            prediction = np.pad(prediction, (0, len(vals)-len(prediction)))
            close(vals, np.sort(prediction)[::-1])
        if 0 < p < 1 and min(alpha) > 0 and min(beta) > 0:
            ranks = [np.count_nonzero(y > TOL) for y in (left, right)]
            assert ranks == [len(alpha)+len(beta)]*2
    return cmi


def witness(r, s, d, p, lam, weights):
    alpha, beta = np.zeros(r), np.zeros(s)
    n = r+s
    matrices = np.zeros((d, n, n), dtype=complex)
    for i, group in enumerate(cells(r, s, d)):
        mass = weights[i]/len(group)
        for j, k in group:
            matrices[i, j, k] = sqrt(mass)*(1j)**(i+j-k)
            alpha[j] += mass
            beta[k] += mass
    close(sum(v @ v.conj().T for v in matrices), np.diag(np.pad(alpha, (0, s))))
    close(sum(v.conj().T @ v for v in matrices), np.diag(np.pad(beta, (0, r))))
    D = np.zeros((n, n))
    D[:r, s:] = np.diag(np.sqrt((1-p)*alpha/2))
    D[r:, :s] = np.diag(np.sqrt((1-p)*beta/2))
    cmi = evaluate(D, matrices, weights, p, lam, (alpha, beta))
    close(cmi, g(p)-g((1-2*lam)*p))
    return cmi


def identities():
    count = 0
    for r in range(1, 6):
        for s in range(1, 6):
            for d in range(1, min(5, r*s)+1):
                if r <= d*s and s <= d*r:
                    weights = np.arange(1, d+1, dtype=float)**2
                    p = (1+(r+3*s+d) % 8)/9
                    lam = (1+(3*r+s+2*d) % 7)/8
                    witness(r, s, d, p, lam, weights/weights.sum())
                    count += 1
    print(f"{count} attaining purifications with four cut spectra and both memory ranks")
    edges = [(0, .3), (1, .5), (.7, 0), (.7, 1), (1, 0), (1, 1), (.5, .5)]
    for p, lam in edges:
        witness(2, 3, 4, p, lam, [.2, 0, .8, 0])
    print(f"{len(edges)} boundary and zero-weight cases")


def controls():
    # Dropping the second g term fails for an asymmetric split.
    value = witness(2, 3, 3, .74, .18, [.16, .24, .60])
    assert value < g(.74)-1e-4

    # All three retain exactly the required AB state, without coherence.
    # Violate the vacuum balance, kernel exclusion or support exclusion.
    p, lam = .6, .25
    v = np.diag([1., 0.])
    cases = [
        (np.array([[0., sqrt(.9)], [sqrt(.1), 0.]]), v),
        (np.diag([0., 1.]), v),
        (np.diag([1., -1.])/sqrt(2), np.eye(2)/sqrt(2)),
    ]
    optimum = g(p)-g((1-2*lam)*p)
    for vacuum, excitation in cases:
        cmi = evaluate(sqrt(1-p)*vacuum, [excitation], [1.], p, lam)
        assert cmi > optimum + 1e-4
    print("Negative controls rejected three missing rank conditions and an omitted split term")
    print("Three nonoptimal extensions retained the state and missed equality by more than 1e-4")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable the checks")
    ranks()
    identities()
    controls()
    print("PASS (integer checks and absolute tolerance 3e-11)")
