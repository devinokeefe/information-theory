"""A common Gaussian shift after mixing copies of a one-photon state.

The first check uses bounded Weyl tests without a photon cutoff. Next, a
Gaussian state calibrates the spectral calculation used on two finite
Fock truncations of the non-Gaussian output.
Run from the paper directory with python -B -W error checks/last_output.py
"""

from math import comb, sqrt

import numpy as np

J = np.array([[0., 1.], [-1., 0.]])
I = np.eye(2)


def close(A, B, tol=3e-10):
    np.testing.assert_allclose(A, B, atol=tol, rtol=0.)


def psd(A, tol=3e-10):
    close(A, A.conj().T, tol)
    assert np.linalg.eigvalsh(A).min() > -tol


def phi(k, h):
    """Characteristic function of |1> after heat h, in real quadratures."""
    r2 = np.sum(k*k, axis=-1)
    return (1-r2/2)*np.exp(-(.25+h/2)*r2)


def compress(C, gram):
    return C.conj().T @ gram @ C


def weyl_test(m, delta, t, v):
    tau = t/m
    s = delta+tau
    c = tau/s
    # O_a = sum_j C_ja exp(i k_j^t R). Two sine terms give unit
    # response, while centered cosines supply higher Hermite degrees.
    k = np.array([[0., 0.], [.62, 0.], [-.62, 0.], [0., .78], [0., -.78],
                  [.45, .88], [-.45, -.88], [.92, -.55], [-.92, .55]])
    mean = phi(k, s)
    C = np.zeros((len(k), 2), complex)
    C[1:3, 0] = np.array([-1j, 1j])/(2*.62*mean[1])
    C[3:5, 1] = np.array([-1j, 1j])/(2*.78*mean[3])
    C[5:7, :] = [.65j, .31]
    C[7:9, :] = [.17, -.47j]
    C[0] = -mean @ C
    close(mean @ C, np.zeros(2))
    close((1j*k.T*mean) @ C, I)

    # Direct products via the Weyl relation in the weighted test Gram.
    def gram(freq, state, coeff):
        form = np.kron(np.eye(freq.shape[1]//2), J)
        phase = freq @ form @ freq.T/2
        return compress(coeff, state*(np.cos(phase)-1j*v*np.sin(phase)))

    diff = k[None, :, :]-k[:, None, :]
    d2 = np.sum(diff*diff, axis=-1)
    G = gram(k, phi(diff, s), C)
    # h is the displaced expectation before preheating. f is its
    # conditional mean given the common shift. Compute both Grams directly.
    H = compress(C, np.outer(phi(k, 0.), phi(k, 0.))*np.exp(-s*d2/2))
    F = compress(C, np.outer(phi(k, delta), phi(k, delta))*np.exp(-tau*d2/2))
    psd(G-H)

    # Independently resolve the Hermite degrees of the same two functions.
    term = np.outer(mean, mean)
    degrees = []
    for n in range(23):
        degrees.append(compress(C, term))
        term = term*(s*(k @ k.T))/(n+1)
    close(degrees[0], np.zeros((2, 2)))
    close(degrees[1], s*I)
    close(sum(degrees), H)
    close(sum(c**n*A for n, A in enumerate(degrees)), F)
    psd(c*c*(H-s*I)-(F-tau*I))

    # Direct m-copy characteristic function in coordinates before rotation.
    lifted = np.kron(np.eye(m), k)
    coeff = np.tile(C, (m, 1))/sqrt(m)
    diff = lifted[None, :, :]-lifted[:, None, :]
    pairs = diff.reshape(len(lifted), len(lifted), m, 2)
    joint = np.prod(phi(pairs, delta), axis=2)
    joint *= np.exp(-tau*np.sum(pairs.sum(axis=2)**2, axis=-1)/2)
    last = gram(lifted, joint, coeff)
    close(last, G+(m-1)*F)
    psd((1+(m-1)*c*c)*G+(m-1)*tau*I-last)
    # Removing the higher degrees would incorrectly assert this upper bound.
    assert np.linalg.eigvalsh(last-G-(m-1)*tau*I).max() > 1e-5


def heat_entry(j, k, h, size):
    """Retained Fock block of H_h(|j><k|), computed by loss then gain."""
    eta = 1/(1+h)
    out = np.zeros((size, size))
    for loss in range(min(j, k)+1):
        a, b = j-loss, k-loss
        base = sqrt(comb(j, loss)*comb(k, loss))*eta**(a+b+1)*(1-eta)**loss
        for gain in range(size-max(a, b)):
            scale = sqrt(comb(a+gain, gain)*comb(b+gain, gain))
            out[a+gain, b+gain] += base*scale*(1-eta)**gain
    return out


def inverse_profile(rho, size, probes):
    # Include a zero-weight extra physical level to capture creation on
    # the last retained basis vector. The memory is the second factor.
    memory = len(rho)//size
    close(np.trace(rho), 1., 2e-9)
    rho = np.pad(rho, ((0, memory), (0, memory)))
    p, U = np.linalg.eigh(rho)
    assert p.min() > -1e-12
    p = np.maximum(p, 0.)
    a = np.kron(np.diag(np.sqrt(np.arange(1, size+1)), 1), np.eye(memory))
    a = U.T @ a @ U
    T = np.stack(((a-a.T)/1j, -(a+a.T)), axis=-1)/sqrt(2.)
    total = p[:, None]+p[None, :]
    keep = total > 0.
    x = (p[:, None]-p[None, :])[keep]/total[keep]
    T = T[keep]
    result = []
    for v in probes:
        w = total[keep]*(2*x*x/(1+v*x))
        result.append(np.linalg.inv((T.conj().T*w) @ T))
    return np.array(result)


def gaussian_reference():
    # Apply pure loss to one mode of a two-mode squeezed vacuum. The vectors
    # below are indexed by the number of photons lost to the environment.
    size, N, eta = 14, .15, .62
    joint = np.zeros((size**2, size**2))
    for lost in range(size):
        vec = np.zeros((size, size))
        for n in range(lost, size):
            weight = (N/(1+N))**n/(1+N)
            prob = comb(n, lost)*eta**(n-lost)*(1-eta)**lost
            vec[n-lost, n] = sqrt(weight*prob)
        joint += np.outer(vec, vec)

    probes = [-.92, -.55, 0., .31, .85]
    direct = inverse_profile(joint, size, probes)
    corr = sqrt(eta*N*(1+N))*np.diag([1., -1.])
    for v, D in zip(probes, direct):
        A = (.5+eta*N)*I-.5j*v*J
        B = (.5+N)*I-.5j*v*J
        close(D, A-corr @ np.linalg.solve(B, corr), 1e-8)


def two_copies(size):
    delta, t = .05, .045
    probes = [-.75, .11, .73]
    # A balanced rotation takes |1,1> to (|2,0>-|0,2>)/sqrt(2), up to phase.
    # The signal is stored first. Keep the other output as the memory.
    joint = np.zeros((size**2, size**2))
    for j in (0, 2):
        for k in (0, 2):
            block = np.kron(heat_entry(j, k, delta+t, size),
                            heat_entry(2-j, 2-k, delta, size))
            joint += (.5 if j == k else -.5)*block

    def parent(h):
        return inverse_profile(heat_entry(1, 1, h, size), size, probes)

    actual = inverse_profile(joint, size, probes)
    lower = parent(delta)+t*I
    upper = (1+(t/(2*delta+t))**2)*parent(delta+t/2)+(t/2)*I
    psd_stack = np.concatenate((actual-lower, upper-actual))
    assert np.linalg.eigvalsh(psd_stack).min() > 1e-5
    reduced = np.trace(joint.reshape(size, size, size, size), axis1=1, axis2=3)
    bad = inverse_profile(reduced, size, probes)
    assert np.linalg.eigvalsh(bad-upper).max() > .01
    return actual


def main():
    for m in (2, 3, 6):
        for v in (-.88, 0., .71):
            weyl_test(m, .34, .7, v)
    gaussian_reference()
    close(two_copies(14), two_copies(18), 2e-7)
    print("9 bounded Weyl tests passed the Hermite and lifted Gram comparisons.")
    print("The direct spectral profile matched a Gaussian Schur complement.")
    print("Two Fock cutoffs passed the inverse information bounds at 3 parameters.")
    print("Dropping higher degrees or discarding the other output failed as expected.")


if __name__ == "__main__":
    main()
