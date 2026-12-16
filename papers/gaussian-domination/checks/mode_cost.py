"""Finite Gaussian mode-cost checks. Quadratures are in interleaved q,p order.

Run from the paper directory with python -B -W error checks/mode_cost.py
"""
import numpy as np

probes = np.array([-2.8, -1.3, -.62, -.17, 0., .46, .93, 1.7, 3.1])
# Integrate in s on six panels covering [-12,12], dv = sech(s)^2 ds.
z, w0 = np.polynomial.legendre.leggauss(32)
s = (np.arange(-10., 11., 4.)[:, None] + 2*z).ravel()
vquad, tquad = np.tanh(s), 1/np.cosh(s)
weight = np.tile(2*w0, 6) * tquad**2
# Integrate the benchmark by parts after y = sqrt((1-v)/(1+v)).
star = np.log(4/3) + 2 * (np.pi - np.log(2)) / 5


def close(a, b, tol=2e-9):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def require(condition):
    if not condition:
        raise AssertionError("failed sign, rank or separation check")


def J(n):
    return np.kron(np.eye(n), [[0., 1.], [-1., 0.]])


def covariance(Q, nu):
    """The two quadrature blocks Q and Q^{-T} form a symplectic map."""
    S = np.zeros((2 * len(nu),) * 2)
    S[::2, ::2], S[1::2, 1::2] = Q, np.linalg.inv(Q).T
    close(S @ J(len(nu)) @ S.T, J(len(nu)))
    return (S * np.repeat(nu, 2)) @ S.T


def entropy(W):
    n = len(W) // 2
    if n == 0:
        return 0.
    L = np.linalg.cholesky(W)
    nu = np.linalg.eigvalsh(1j * L.T @ J(n) @ L)[n:]
    require(nu.min() >= .5 - 1e-10)
    N = nu[nu > .5 + 1e-11] - .5
    return (np.log1p(N) + N * np.log1p(1 / N)).sum()


def schur(W, d, v):
    M = W - .5j * v[:, None, None] * J(len(W) // 2)
    if d == len(W):
        return M
    return M[:, :d, :d] - M[:, :d, d:] @ np.linalg.solve(M[:, d:, d:], M[:, d:, :d])


def polynomial(W, d):
    """Recover coefficients on a complex circle and test on real arguments."""
    n = len(W)
    Pi = np.diag(np.arange(n) < d)

    def det(t, v, projection=Pi):
        return np.linalg.det(W - .5j * v[:, None, None] * J(n // 2)
                             + .5 * t[:, None, None] * projection)

    z = np.exp(2j * np.pi * np.arange(4*n+1) / (4*n+1))
    v = np.sqrt(1 - z*z)
    p = det(z, v)
    close(p, det(z, -v))
    leading = 2.**(d//2 - n)
    a = np.fft.fft(p) / (len(z) * leading)
    close(a.imag, 0)
    close(a[n+1:], 0)
    coeff = a[:n+1].real[::-1]
    trace = np.trace(W[:d, :d])
    close(coeff[:2], [1., trace])
    roots = np.roots(coeff)
    close(-roots.sum(), trace)
    require(roots.real.max() <= 1e-7)

    v, t = np.tanh(probes), 1 / np.cosh(probes)
    for u in (t, -t):
        close(leading * np.polyval(coeff, u), det(u, v))
    D = schur(W, d, v)
    c = .5 * t[:, None, None] * np.eye(d)
    ratio = np.linalg.det(D - c) / np.linalg.det(D + c)
    close(ratio, det(-t, v) / det(t, v))
    if n > d:
        wrong = det(-t, v, np.eye(n)) / det(t, v, np.eye(n))
        require(np.max(abs(wrong - ratio)) > 1e-5)
    return coeff


def logdet(H):
    sign, value = np.linalg.slogdet(H)
    close(sign, 1.)
    return value


def check(W, r):
    """Integrate both the conditional profile and the loss/amplifier gap."""
    d = 2*r
    I = np.eye(d)
    s0 = entropy(W) - entropy(W[d:, d:])

    def output(g):
        scale = np.ones(len(W))
        scale[:d] = np.sqrt(g)
        Y = scale[:, None] * W * scale
        Y[:d, :d] += .5 * abs(1-g) * I
        return entropy(Y) - entropy(Y[d:, d:])

    gap = (output(1/3) + output(2) - s0) / r - star
    F = np.pi * np.sqrt(6 * len(W) / d)
    require(gap >= F / 12 * np.exp(-F))
    D = schur(W, d, vquad)
    close(r + weight @ logdet(D) / 4, s0, 5e-8)
    A = I - 1j * vquad[:, None, None] * J(r)
    C = A.conj() / 4
    c = .5 * tquad[:, None, None] * I
    G = logdet(D + A) + logdet(D + C) - logdet(D) - logdet(A + C + 2*c)
    R = np.linalg.solve(D + c, D - c)
    K = np.linalg.solve(A + c, A - c)
    H = logdet(I - (K @ R) @ (K @ R)) - logdet(I - R @ R)
    close(weight @ abs(G - H), 0, 5e-8)
    close(weight @ G / (4*r), gap, 5e-8)
    # Check the pointwise lower bound away from the two singular endpoints.
    # Geometric mean of the eigenvalues of I-K^2 is 2t/(1+5t/4).
    keep = abs(s) < 6
    scale = 2*tquad[keep] / (1 + 1.25*tquad[keep])
    minorant = 2*r * scale * abs(np.linalg.det(R[keep]))**(1/r)
    require(np.all(G[keep] + 1e-9 >= minorant))
    return polynomial(W, d)


def thermal(nodes):
    """Find m interior poles by phase bisection and add the endpoint pole."""
    m = len(nodes) // 2
    a = np.exp(nodes)
    target = np.pi * (np.arange(1, m+1) - .5*(m % 2))
    lo, hi = np.zeros(m), np.full(m, np.pi / 2)
    for _ in range(60):
        u = (lo + hi) / 2
        phase = np.arctan2(np.sin(u[:, None]), a * np.cos(u[:, None])).sum(axis=1)
        lo, hi = np.where(phase < target, u, lo), np.where(phase < target, hi, u)
    u = np.append((lo+hi)/2, (m % 2) * np.pi / 2)
    x = np.cos(2*u)
    deriv = (a / ((a * np.cos(u[:, None]))**2 + np.sin(u[:, None])**2)).sum(axis=1)
    w = 2 / (x*x * deriv)
    w[-1] /= 2
    require(np.all(w > 0) and np.all(np.diff(np.sort(abs(x))) > 1e-8))
    close(w @ x, 1)
    close(w.sum(), (1 / np.cosh(nodes)).sum())

    # Complete q,p with q.p = 1 to a symplectic basis on m+1 modes.
    q = np.sqrt(w * abs(x))
    p = q * np.sign(x)
    Q = np.vstack((q, np.linalg.qr(p[:, None], mode="complete")[0][:, 1:].T))
    W = covariance(Q, .5 / abs(x))
    close(W[:2, :2], .5 * w.sum() * np.eye(2))
    close((np.trace(W[:2, :2])-1)/2, ((1 / np.cosh(nodes)).sum()-1)/2)
    close(entropy(W) - entropy(W[2:, 2:]), 0)
    B = (-1)**m * np.tanh((probes[:, None] - nodes) / 2).prod(axis=1)
    v, t = np.tanh(probes), 1 / np.cosh(probes)
    plus, minus = .5*t*(1+B)/(1-B), .5*t*(1-B)/(1+B)
    close(plus * minus, t*t/4)
    close(1 / plus, (2*w*x*x / (1 + v[:, None]*x)).sum(axis=1))
    P = (np.eye(2) - 1j*J(1)) / 2
    # The atom at |x| has mass wP or w times its conjugate, each of rank one.
    close(P @ P, P)
    close(np.trace(P), 1.)
    close(schur(W, 2, v), plus[:, None, None]*P + minus[:, None, None]*P.conj())
    coeff = check(W, 1)
    close(coeff, np.poly(np.r_[0., -1/np.cosh(nodes)]))
    close(np.polyval(coeff, -t) / np.polyval(coeff, t), -B*B)


def main():
    logs = np.log(np.sqrt(1+vquad) + .5*np.sqrt(1-vquad))
    close(star, 1 + np.log(2/3) + weight @ logs)
    mixed = check(np.diag([1., 1., .8, .8]), 1)
    close(mixed, np.polymul([1., 2., 1.5], [1., 0., 1.56]))
    require(np.min(abs(np.roots(mixed).imag)) > .6)
    Q = np.array([[1.1, .1, -.2, .3], [.3, .9, .2, 0.],
                  [.2, .1, 1.1, -.3], [.1, 0., .25, 1.]])
    W = covariance(Q, [.71, .85, 1.13, 1.28])
    shear = np.eye(8)
    shear[1, 4] = shear[5, 0] = .25
    close(shear @ J(4) @ shear.T, J(4))
    W = shear @ W @ shear.T
    D = schur(W, 4, np.array([.3]))[0]
    require(np.linalg.norm(D @ J(2) - J(2) @ D) > .1)
    check(W, 2)
    print("Product and coupled covariances passed")
    for m in range(6):
        thermal(np.arcsinh(np.arange(-m, m+1)))
    print("Thermal node tests passed for m = 0 through 5")
    print("Wrong projection detected in all seven memory examples")


if __name__ == "__main__":
    main()
