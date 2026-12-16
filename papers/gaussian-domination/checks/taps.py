"""Dilation, two environmental taps, and the residual entropy bound."""
import numpy as np


def omega(r):
    return np.kron(np.eye(r), np.array([[0., 1.], [-1., 0.]]))


def passive(p, i, j, angle):
    out = np.eye(2*p)
    c, s = np.cos(angle), np.sin(angle)
    for t in (0, 1):
        indices = [2*i+t, 2*j+t]
        out[np.ix_(indices, indices)] = [[c, -s], [s, c]]
    return out


def dilation(p, h):
    s = np.eye(2*p)
    for i in range(p):
        x = 0.45*np.sin(1+i+h)
        s[2*i, 2*i], s[2*i+1, 2*i+1] = np.exp(x), np.exp(-x)
    for i in range(p):
        for j in range(i+1, p):
            u = 0.41+0.14*np.cos(2*i-j+h)
            v = 0.28+0.17*np.sin(j-i+h)
            s = passive(p, i, j, u) @ s @ passive(p, i, j, v)
    return s


def op(x):
    return np.linalg.norm(x, ord=2)


def g(x):
    z = np.maximum(x, 1e-30)
    return (1+z)*np.log1p(z)-z*np.log(z)


def entropy(w):
    r = len(w)//2
    l = np.linalg.cholesky(w)
    s = np.linalg.eigvalsh(1j*l.T @ omega(r) @ l)[r:]
    assert s.min() >= 0.5-1e-8
    return g(s-0.5).sum()


def check(s, r, b):
    p, q = len(s)//2, 2*b
    i, j = np.eye(2*p), omega(p)
    assert op(s @ j @ s.T-j) < 1e-11
    w = s @ s.T/2
    x, z = s[:, :2*r], s[:q, 2*r:]
    xe = x[q:, :]
    e = p-b
    full = np.linalg.matrix_rank(xe, tol=1e-10) == 2*r
    assert full == (np.linalg.matrix_rank(z, tol=1e-10) == q)
    if not full:
        v = np.linalg.svd(xe, full_matrices=True)[2][-1, :]
        assert np.linalg.norm(xe @ v) < 1e-10
        y = x[:q, :] @ v
        assert np.linalg.norm(y) > 0.1
        initial = w[:q, :q]
        assert np.linalg.det(initial+100*np.outer(y, y)) > 2*np.linalg.det(initial)
        return 0, 1

    left = np.linalg.pinv(xe)
    assert op(left @ xe-np.eye(2*r)) < 1e-11
    d = w-i/2
    inc = i[:, q:]
    pi = i-x @ left @ inc.T
    k = 1+(4+op(d))*op(left)**2
    c0 = 2*op(pi)**2*op(d)+op(left)**2*op(d)**2+4*op(xe @ left)**2
    beta = c0*k*np.trace(np.linalg.inv(w))/(4*p)
    for eta in (0.4, 0.05, 0.008):
        n = k/eta
        a, c = np.sqrt(1-eta), np.sqrt(eta/2)
        a0 = i-(1-a)*inc @ inc.T
        predicted = i/2+a0 @ pi @ d @ pi.T @ a0.T
        predicted += (2/eta)*a0 @ x @ left @ left.T @ x.T @ a0.T
        # Independently build the passive three-port dilation on E, vacuum, vacuum.
        mix = np.array([[a, -np.sqrt(eta), 0.], [c, a/np.sqrt(2), 1/np.sqrt(2)],
                        [c, a/np.sqrt(2), -1/np.sqrt(2)]])
        assert op(mix.T @ mix-np.eye(3)) < 1e-12
        u = np.eye(2*p+4*e)
        u[q:, q:] = np.kron(mix, np.eye(2*e))
        state = np.eye(len(u))/2
        state[:2*p, :2*p] = w
        displaced = u[:, :2*p] @ x
        joint = u @ state @ u.T
        joint[2*p:, 2*p:] += np.eye(4*e)/2  # independent heterodyne noise
        for side in (0, 1):
            start = 2*p+2*e*side
            corr = np.eye(len(u))[:2*p, :]
            corr[:, start:start+2*e] = -a0 @ x @ left/c
            assert op(corr @ displaced) < 1e-10
            assert op(corr @ joint @ corr.T-predicted) < 1e-8
            wrong = corr.copy()
            wrong[:, start:start+2*e] *= a
            assert op(wrong @ displaced) > 1e-4
        majorant = w+n*x @ x.T+c0*eta*i
        assert np.linalg.eigvalsh(majorant-predicted).min() > -1e-7
        assert np.linalg.eigvalsh(predicted+0.5j*j).min() > -1e-8
        assert entropy(w+c0*eta*i) <= p*g(beta/n)+1e-8
    return 1, 0


regular = singular = 0
for r, b, e in [(1, 1, 1), (1, 2, 1), (2, 1, 2), (2, 2, 2), (2, 2, 1)]:
    for symp in [np.eye(2*(b+e))] + [dilation(b+e, h) for h in (0, 2, 4)]:
        x0, y0 = check(symp, r, b)
        regular += x0
        singular += y0
print(f"Rank agreement on {regular} full-column and {singular} deficient environment gains.")
print(f"{6*regular} tap tests passed, including displacement cancellation and its negative control.")
print(f"{3*regular} residual covariance and entropy bounds passed.")
