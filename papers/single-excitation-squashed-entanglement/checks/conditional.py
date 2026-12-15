"""Noncommuting graph trials and the weighted vacuum-coherence inequality."""

from math import atanh, log, sqrt

import numpy as np


TOL = 3e-10
THRESHOLDS = (.06, .25, .7, 1.2, 1.9, 1.999, 2.)


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=TOL, equal_nan=False)


def adj(x):
    return x.conj().T


def norm2(x):
    """Squared Hilbert-Schmidt norm."""
    return np.vdot(x, x).real


def random_matrix(rng, m, n):
    return rng.standard_normal((m, n)) + 1j*rng.standard_normal((m, n))


def frame(rng, m, n):
    return np.linalg.qr(random_matrix(rng, m, n))[0]


def resolution(matrix):
    close(matrix, adj(matrix))
    close(np.trace(matrix), 1)
    vals, basis = np.linalg.eigh(matrix)
    # Tests use exact padded kernels and clear spectral gaps.
    active = vals > 1e-12
    assert vals.min() > -1e-12 and vals[active].min() > 1e-8
    vals, basis = vals[active], basis[:, active]
    root = (basis*np.sqrt(vals)) @ adj(basis)
    close(root @ root, matrix)
    return vals, basis, root


def trial(A, B, D, a, b):
    """Negative trace, score of the actual graph projection and its estimate."""
    alpha, U, _ = A
    beta, V, root = B
    factor = np.vstack((D, sqrt(b)*root))
    H = factor @ adj(factor)
    m = D.shape[0]
    H[:m, :m] -= a*((U*alpha) @ adj(U))
    exact = np.maximum(-np.linalg.eigvalsh(H), 0).sum()

    # Top coordinates are restricted to ran A. The trial is zero on ker B.
    entries = adj(U) @ D @ V
    X = (entries*np.sqrt(b*beta)/(a*alpha[:, None]+b*beta)) @ adj(V)
    graph = np.linalg.qr(np.vstack((U, -adj(X))))[0]
    score = -np.trace(adj(graph) @ H @ graph).real
    loss = a*norm2(np.sqrt(alpha)[:, None]*X)
    loss += norm2(adj(U) @ D-sqrt(b)*X @ root)
    estimate = a-loss
    assert exact >= score-TOL and score >= estimate-TOL
    return exact, estimate


def graph_test(A, B, D, p, weight=0.):
    """Check both graph inequalities and the slack at each threshold."""
    close(norm2(D), 1-p)
    left = resolution(A)
    right = resolution(B)
    alpha, U, _ = left
    beta, V, _ = right
    alpha = alpha[:, None]
    mass = abs(adj(U) @ D @ V)**2
    kernel = (np.eye(len(A))-U @ adj(U)) @ D @ (np.eye(len(B))-V @ adj(V))
    lost = norm2(kernel)
    W = np.sum(mass*alpha*beta/(alpha+beta)**2)
    assert 2*p*W >= weight-TOL
    # Genuine noncommutation on both sides of each random example.
    for gram, state in [(D @ adj(D), A), (adj(D) @ D, B)]:
        assert np.linalg.norm(gram @ state-state @ gram) > 1e-10

    # Two more points in (2, 2/p) exercise the rest of the graph range.
    beyond = (1+1/p, 2+.97*(2/p-2))
    for t in THRESHOLDS+beyond:
        a, b = 1/t-p/2, 1/t+p/2
        plus, u = trial(left, right, D, a, b)
        minus, v = trial(right, left, adj(D), a, b)
        denominator = (a*alpha+b*beta)*(a*beta+b*alpha)
        slack = np.sum(mass*((b-a)*(b+a))*alpha*beta/denominator)
        close(u+v, 2/t-1+lost+slack)
        assert slack >= 2*p*t*W-TOL
        assert 2*p*t*W >= (1-(a/b)**2)*W-TOL
        assert plus+minus >= 2/t-1+lost+t*weight-TOL


def arbitrary_graphs(rng):
    # Choose ranks independently, including one-sided and two-sided kernels.
    states = 0
    for m, n in [(2, 3), (3, 5), (5, 3), (4, 4)]:
        for r, s in [(1, 1), (m-1, n-1), (m, 1), (1, n), (m, n)]:
            for p in [.02, .24, .61, .95, .999]:
                U, V = frame(rng, m, r), frame(rng, n, s)
                x, y = np.arange(1, r+1)**3, np.arange(1, s+1)**2
                A, B = (U*(x/x.sum())) @ adj(U), (V*(y/y.sum())) @ adj(V)
                D = random_matrix(rng, m, n)
                graph_test(A, B, D*sqrt((1-p)/norm2(D)), p)
                states += 1
    print(f"{states} rectangular or square graph tests with independent input spectra")


def g(v):
    return (1+v)*log(1+v)+(1-v)*log(1-v)


def F(v):
    return atanh(v)/v if v else 1.


def entropy(matrix):
    vals = np.linalg.svd(matrix, compute_uv=False)**2
    close(vals.sum(), 1)
    x = vals[vals > 0]
    return -np.dot(x, np.log(x))


def split_test(D, matrices, p, lam, coherent=True, test_graph=True):
    rows = np.stack([v.ravel() for v in matrices])
    weights = np.sum(abs(rows)**2, axis=1)
    close(weights.sum(), 1)
    close(rows @ adj(rows), np.diag(weights))
    close(norm2(D), 1-p)
    # The first row of the reduced state gives its actual vacuum coherences.
    amplitudes = np.vstack((D.ravel(), sqrt(p)*rows))
    rho = amplitudes @ adj(amplitudes)
    c2 = abs(rho[0, 1:])**2
    weight = np.sum(c2/(1+weights))
    if coherent:
        assert weight > 0
    else:
        close(rho[0, 1:], 0)

    U, V = np.hstack(matrices), np.vstack(matrices)
    if test_graph:
        graph_test(U @ adj(U), adj(V) @ V, D, p, weight)

    def split_entropy(fraction):
        blank = np.zeros((V.shape[0], U.shape[1]))
        return entropy(np.block([[D, sqrt(p*(1-fraction))*U],
                                 [sqrt(p*fraction)*V, blank]]))

    cmi = split_entropy(lam)+split_entropy(1-lam)-split_entropy(0)-split_entropy(1)
    y = p*(1-2*lam)
    gap = cmi-g(p)+g(y)
    factor = 4*(F(p)-F(y))
    # Independent moment check with a geometric bound for the omitted tail.
    partial = 4*sum((p**(2*j)-y**(2*j))/(2*j+1) for j in range(1, 129))
    remainder = 4*p**258/(259*(1-p*p))
    assert partial-TOL <= factor <= partial+remainder+TOL
    correction = factor*weight
    assert gap >= correction-TOL
    assert correction >= (8/3)*p*p*lam*(1-lam)*c2.sum()-TOL
    return gap, correction, factor*np.sum(c2/(1+weights[::-1]))


def coherent_states(rng):
    count = 0
    for r, s, d in [(1, 1, 1), (1, 2, 2), (2, 3, 2), (3, 2, 2),
                    (3, 3, 4), (2, 3, 6), (3, 4, 5), (4, 2, 3)]:
        # Independent isometries place both supports in larger spaces.
        m, n = r+1, s+2
        for p in [.015, .29, .54, .81, .95, .999]:
            for lam in [.08, .36, .5, .87]:
                U, V = frame(rng, m, r), frame(rng, n, s)
                basis = frame(rng, r*s, d).T
                w = np.exp(rng.uniform(-2, 2, size=d))
                matrices = [sqrt(t)*U @ vec.reshape(r, s) @ adj(V)
                            for vec, t in zip(basis, w/w.sum())]
                D = random_matrix(rng, m, n)
                D = D/sqrt(norm2(D)) + (1+.5j)*matrices[-1]
                split_test(D*sqrt((1-p)/norm2(D)), matrices, p, lam)
                # A second extension with the vacuum orthogonal to every label.
                for v in matrices:
                    D -= v*(np.vdot(v, D)/norm2(v))
                split_test(D*sqrt((1-p)/norm2(D)), matrices, p, lam, coherent=False)
                count += 1
    print(f"{count} coherent and {count} incoherent states with moment comparisons")


def pure_limits():
    # For one label a coherent pure state approaches the weighted bound.
    ratios = []
    for j in [12, 18, 24]:
        p = 1-2.0**(-j)
        D = np.array([[sqrt(1-p)]])
        gap, correction, _ = split_test(D, [np.ones((1, 1))], p, .5, test_graph=False)
        ratios.append(gap/correction)
    assert 1 < ratios[2] < 1.08 and ratios[2] < ratios[1] < ratios[0]
    print("Three pure states approached the weighted bound with a final ratio below 1.08")


def controls():
    # A stronger graph claim fails even for two scalar inputs.
    p, t = .97, 1.4
    a, b = 1/t-p/2, 1/t+p/2
    scalar = resolution(np.ones((1, 1)))
    half, _ = trial(scalar, scalar, np.array([[sqrt(1-p)]]), a, b)
    excess = 2*half-(2/t-1)
    close(excess, sqrt(4/t**2+1-p*p)-2/t)
    assert excess >= p*t*(1-p)/2-TOL
    assert excess < 1.05*p*t*(1-p)/2-1e-4

    # Two labels of different weights. Interchanging the denominators
    # while keeping the coherences fixed overstates the actual CMI.
    matrices = [np.diag([sqrt(.1), 0]), np.diag([0, sqrt(.9)])]
    gap, correction, swapped = split_test(np.diag([0, .1]), matrices, .99, .4,
                                          test_graph=False)
    assert correction+1e-4 < gap < swapped-1e-4
    print("Negative controls rejected a 5% graph increase and interchanged coherence weights")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable the checks")
    generator = np.random.default_rng(43617)
    arbitrary_graphs(generator)
    coherent_states(generator)
    pure_limits()
    controls()
    print("PASS (absolute tolerance 3e-10 and negative-control gaps above 1e-4)")
