"""Rigidity and coherent compression checks using only NumPy and Python."""
from functools import cache
from math import comb, factorial, log, log1p, sqrt
import numpy as np


def close(x, y, tol=1e-10):
    np.testing.assert_allclose(x, y, rtol=0, atol=tol)


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def adj(X):
    return X.conj().T


def rigidity(u):
    """Split the first 16 number states and hide both local bases."""
    n = 16
    sigma = np.sqrt([.7, .3])

    def embed(rows):
        phase = 2j*np.pi/rows
        U = np.exp(phase*np.outer(np.arange(rows), np.arange(2*n))) / sqrt(rows)
        close(adj(U) @ U, np.eye(2*n))
        return U

    left, right = embed(2*n+1), embed(2*n+3)

    def A(alpha, derivative=False):
        # The two matrix indices are the local photon numbers.
        X = np.zeros((n, n), complex)
        for k in range(int(derivative), n):
            power = k*alpha**(k-1) if derivative else alpha**k
            for j in range(k+1):
                split = sqrt(comb(k, j) * u**j * (1-u)**(k-j))
                X[j, k-j] = split * power / sqrt(factorial(k))
        return left @ np.kron(X, np.diag(sigma)) @ right.T

    C = A(0)
    U, s, Vh = np.linalg.svd(C, full_matrices=False)
    close(s[:2], sigma)
    close(s[2:], 0)

    def frames(X):
        # Columns of V are conjugates of the right Schmidt vectors.
        return X @ adj(Vh[:2])/s[:2], (adj(X) @ U[:, :2]).conj()/s[:2]

    alpha, xi, zeta = .32-.19j, -.24+.21j, .36+.08j
    X, Y, Z = A(alpha), A(xi), A(zeta)
    triple = adj(Y) @ X @ adj(Z)
    vacuum = adj(Y) @ C @ adj(Z)
    slope = u*xi.conjugate() + (1-u)*zeta.conjugate()
    phase = alpha * slope
    close(adj(Y) @ A(alpha, derivative=True) @ adj(Z), slope*triple)
    close(triple, np.exp(phase)*vacuum)
    balanced = np.exp(alpha*(xi+zeta).conjugate()/2)*vacuum
    if u == .5:
        close(triple, balanced)
    else:
        require(np.linalg.norm(triple-balanced) > .01, "unbalanced triple")

    L, R = frames(X)
    Li, Ri = frames(Y)
    _, Rj = frames(Z)
    close(adj(Li) @ L, np.eye(2)*np.exp(u*alpha*xi.conjugate()))
    close(adj(Ri) @ R, np.eye(2)*np.exp((1-u)*alpha*xi.conjugate()))
    close(adj(Li) @ X @ Rj.conj(), np.diag(sigma)*np.exp(phase))
    close((L*sigma) @ R.T, X)


def g(x):
    return (1+x)*log1p(x) - x*log(x)


def fock(cutoff, m, N):
    """Write the pure state on B,E,L,R with total photon index B < cutoff."""
    rows, amplitudes = [], []
    for n in range(cutoff):
        for e in range(n+1):
            source = comb(n, e)*m**e*N**(n-e)/(1+m+N)**(n+1)
            for l in range(n-e+1):
                rows.append((n, e, l, n-e-l))
                amplitudes.append(sqrt(source*comb(n-e, l)/2**(n-e)))
    amp = np.array(amplitudes)
    close(amp @ amp, 1-((m+N)/(1+m+N))**cutoff)
    return np.array(rows).T, amp / np.linalg.norm(amp)


def entropies(state, d, dephase=False):
    """Schmidt spectra for the quotient J, residue L and optional copy C."""
    (b, e, original, r), amp = state
    j, l = np.divmod(original, d)
    c = l if dephase else np.zeros_like(l)
    labels = np.stack((b, e, l, r, j, c), axis=1)
    signs = np.array([1, -1, -1, -1, -d, 0])
    close(labels @ signs, 0)

    @cache
    def S(parts):
        # Every left charge is paired with exactly its opposite on the right.
        keep = np.array([a in parts for a in "BELRJC"])
        charge = labels[:, keep] @ signs[keep]
        spectrum = []
        for q in np.unique(charge):
            take = charge == q
            block = labels[take]

            def indices(mask):
                return np.unique(block[:, mask], axis=0, return_inverse=True)[1].ravel()

            i, k = indices(keep), indices(~keep)
            X = np.zeros((i.max()+1, k.max()+1))
            X[i, k] = amp[take]
            spectrum.extend(np.linalg.svd(X, compute_uv=False)**2)
        p = np.array(spectrum)
        close(p.sum(), 1)
        p = p[p > 0]
        return -p @ np.log(p)

    return S, np.bincount(j, weights=amp**2)


def cmi(S, memory, other="E"):
    return S("B"+memory) + S(other+memory) - S(memory) - S("B"+other+memory)


def compression(cutoff):
    m, N = .22, .38
    nu = N/2
    lam = nu/(1+nu)
    state = fock(cutoff, m, N)
    full, _ = entropies(state, cutoff)
    base = cmi(full, "L")
    close(base, 2*(g(m+nu)-g(nu)), 1e-8)
    gaps = []
    for d in range(1, 7):
        S, p = entropies(state, d)
        x = lam**d
        close(p, (1-x)*x**np.arange(len(p)), 1e-9)
        close(S("J"), g(x/(1-x)), 1e-8)
        close(cmi(S, "LJ"), base)
        gap = cmi(S, "L") - base
        first, second = cmi(S, "L", "J"), cmi(S, "EL", "J")
        close(gap, first-second)
        require(second >= -1e-11 and 0 < gap <= first+1e-11, "chain rule")
        require(first <= 2*S("J")+1e-11, "coherent compression bound")
        gaps.append(gap)
        if d == 1:
            close(gap+base, g(m+N)+g(m)-g(N), 1e-8)
        if d == 6:
            # Copying the residue to an environment dephases the register.
            measured, _ = entropies(state, d, dephase=True)
            require(cmi(measured, "L") - base > 2*S("J") + .01, "dephasing control")
    return gaps


if __name__ == "__main__":
    rigidity(.5)
    rigidity(.23)
    print("Schmidt reconstruction passed and the unbalanced split was detected")
    close(compression(24), compression(34), 1e-8)
    print("Coherent residues passed for d = 1 through 6 at both Fock cutoffs")
    print("Dephasing at d = 6 exceeded the coherent upper bound")
