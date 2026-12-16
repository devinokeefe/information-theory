"""Conditional entropy through attenuation, amplification and additive heat.

Run from the paper directory with python -B -W error checks/thermal_channels.py
"""

import numpy as np

J = np.array([[0., 1.], [-1., 0.]])
I = np.eye(2)
J2 = np.kron(I, J)


def close(a, b, tol=3e-10):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0.)


def entropy(V):
    # Symplectic eigenvalues in the convention [Q,P]=i.
    L = np.linalg.cholesky(V)
    J_all = np.kron(np.eye(len(V)//2), J)
    nu = np.linalg.eigvalsh(1j*L.T @ J_all @ L)[len(V)//2:]
    assert nu.min() > .5-1e-10
    n = nu[nu > .5+1e-12]-.5
    return np.sum(np.log1p(n) + n*np.log1p(1/n))


def schur(V, v):
    K = V-.5j*v[:, None, None]*J2
    return K[:, :2, :2] - K[:, :2, 2:] @ np.linalg.solve(K[:, 2:, 2:], K[:, 2:, :2])


def apply_channel(V, a, noise):
    # noise is environment photon number for a != 1 and heat variance for a == 1.
    H = noise if a == 1 else abs(1-a)*(noise+.5)
    S = np.diag([np.sqrt(a), np.sqrt(a), 1., 1.])
    out = S @ V @ S
    out[:2, :2] += H*I
    return out, H


def main():
    probes = np.array([-.98, -.65, -.11, 0., .24, .76, .97])
    z, weights = np.polynomial.legendre.leggauss(180)
    u = (1+np.tanh(11*z))/2
    weights *= 5.5/np.cosh(11*z)**2
    channels = [(.27, 0.), (.74, 1.1), (1., 0.), (1., .41), (1.3, 0.), (2., .64)]
    # Each row gives signal occupation, memory variance, correlation sign
    # and the fraction of the allowed squared correlation.
    cases = [(0., .5, 1, 0.), (1.4, 1.3, 1, 0.), (.6, 1.1, -1, 1.),
             (1.1, 1.5, 1, .62), (2.1, 1.1, -1, .9), (1.8, 1.2, 1, 1.)]
    wrong_sign_gap = 0.
    for N, b, sigma, fraction in cases:
        limit = min(N*(b-.5*sigma), (N+1)*(b+.5*sigma))
        c2 = fraction*limit
        C = np.sqrt(c2)*np.diag([1., sigma])
        V = np.block([[(N+.5)*I, C], [C.T, b*I]])
        assert np.linalg.eigvalsh(V+.5j*J2).min() >= -2e-11
        initial = schur(V, probes)
        D = N+u-c2/(b+sigma*(u-.5))
        assert D.min() > 0.
        for a, noise in channels:
            out, H = apply_channel(V, a, noise)
            matrix_prediction = a*initial+H*I-.5j*probes[:, None, None]*(1-a)*J
            close(schur(out, probes), matrix_prediction)
            if a < 1:
                scalar_noise = (1-a)*(noise+u)
            elif a > 1:
                scalar_noise = (a-1)*(noise+1-u)
            else:
                scalar_noise = noise
            conditional = entropy(out)-entropy(V[2:, 2:])
            scalar_prediction = 1+weights @ np.log(a*D+scalar_noise)
            close(conditional, scalar_prediction, 2e-7)

            if a > 1:
                wrong = 1+weights @ np.log(a*D+(a-1)*(noise+u))
                wrong_sign_gap = max(wrong_sign_gap, abs(wrong-conditional))
    assert wrong_sign_gap > .01
    print("36 thermal and heat cases passed both conditional entropy calculations.")
    print("A scalar amplifier with the attenuator sign failed as expected.")


if __name__ == "__main__":
    main()
