"""Finite numerical checks of the coherent-source entropy argument.

Only NumPy and the standard library are used.  No files are read or written.
All kets are column vectors and vdot is conjugate-linear in its first input.
"""
from math import comb, exp, factorial, log, log1p, sqrt
import numpy as np


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def close(x, y, label, tol=1e-10):
    check(np.allclose(x, y, rtol=tol, atol=tol), label)


def adj(x):
    return x.conj().T


def noise(rng, n, m):
    return rng.standard_normal((n, m)) + 1j * rng.standard_normal((n, m))


def norm2(x):
    return np.vdot(x, x).real


def schmidt_checks(rng):
    """Test both local actions after complex changes of Schmidt basis."""
    pairs = 0
    wrong_transpose = wrong_ratio = wrong_measure = 0
    for d in (2, 3, 5, 8):
        for iteration in range(48):
            rank = 1 + iteration % d
            p = np.zeros(d)
            p[:rank] = rng.dirichlet(np.full(rank, 0.6))
            u, v = (np.linalg.qr(noise(rng, d, d))[0] for _ in range(2))
            psi = (u * np.sqrt(p)) @ v.T
            phi = noise(rng, d, d)
            phi -= np.vdot(psi, phi) * psi
            phi /= np.linalg.norm(phi)
            weights = abs(adj(u) @ phi @ v.conj()) ** 2
            left, right = (noise(rng, d, d) for _ in range(2))

            def centered(w):
                return w - np.vdot(psi, w) * psi

            # Local action on the second tensor factor uses a transpose.
            xl = centered(left @ psi)
            xr = centered(psi @ right.T)
            yl = centered(adj(left) @ psi)
            yr = centered(psi @ right.conj())
            b = np.vdot(yl + yr, phi)
            close(b, np.vdot(psi, left @ phi + phi @ right.T), "local action")

            # Clear the square-root ratios so zero Schmidt values are legal.
            row, col = p[:, None], p[None, :]
            for x, y, pj, pk in ((xl, yl, row, col), (xr, yr, col, row)):
                xs = adj(u) @ x @ v.conj()
                ys = adj(u) @ y @ v.conj()
                close(np.sqrt(pk)*xs.T, np.sqrt(pj)*ys.conj(), "Schmidt weights")
                bad = np.sqrt(pj)*xs.T - np.sqrt(pk)*ys.conj()
                wrong_ratio = max(wrong_ratio, np.linalg.norm(bad))
            bad = np.vdot(psi, left @ phi + phi @ adj(right))
            wrong_transpose = max(wrong_transpose, abs(b - bad))

            def kernel(t):
                # 1/(t+p_j/p_k) and its reciprocal-ratio partner.
                a = np.divide(col, row+t*col, out=np.zeros((d, d)),
                              where=(row+col > 0))
                a[row+col == 0] = 1/(1+t)
                k = a + a.T
                # Each joint-kernel share t*a equals u = t/(1+t).
                for mat, x, y in ((a, xl, yl), (a.T, xr, yr)):
                    q = np.sum(mat * weights)
                    short_cost = norm2(x) + t*norm2(y)
                    check(abs(np.vdot(y, phi))**2 <= q*short_cost + 1e-10,
                          "individual memory cost")
                return np.sum(k * weights)

            m, n = np.exp(rng.uniform(-6, 6, 2))
            h = m + n/2

            def tangent(t):
                q = kernel(t)
                cost = norm2(xl) + norm2(xr) + t*(norm2(yl) + norm2(yr))
                check(abs(b)**2 <= cost*q + 1e-10, "two-memory cost")
                upper = 2/(1+t+2/(2*m/t+n*q))
                base = 2/(1+t+t/h)
                excess = n*t*t/(h+(h+1)*t)**2 * (q-1/t)
                check(upper <= base + excess + 1e-10, "concave tangent")
                return excess

            for t in (1e-5, 0.016, 0.5, 0.999999, 1.0):
                delta = kernel(t) - 1/t
                check(t*delta <= 1e-10, "kernel sign")
                close(kernel(1/t)-t, -t*t*delta, "reciprocal kernel")
                lo, hi = tangent(t), tangent(1/t)
                paired = n*t*t*delta*((h+(h+1)*t)**-2 - (h+1+h*t)**-2)
                close(lo + hi, paired, "reciprocal coefficient")
                check(lo + hi <= 1e-10, "paired sign")
                # Using dt in place of dt/t introduces an extra t**(-2).
                wrong_measure = max(wrong_measure, lo + hi/t**2)
                pairs += 1
    check(min(wrong_transpose, wrong_ratio, wrong_measure) > 1e-3,
          "negative controls for transpose, ratio and measure")
    print(f"Schmidt weights and reciprocal tangents passed for {pairs} pairs")


def log_grid():
    """Composite Gauss-Legendre quadrature in x = log(t), -60 <= x <= 60."""
    nodes, weights = np.polynomial.legendre.leggauss(24)
    centers = np.arange(-58.5, 60, 3)
    t = np.exp((centers[:, None] + 1.5*nodes).ravel())
    return t, np.tile(1.5*weights, len(centers))


def entropy(rho):
    lam = np.linalg.eigvalsh(rho)
    check(lam.min() > 0, "faithful test input")
    return -np.dot(lam, np.log(lam))


def modular_checks(rng, grid):
    """Compare attenuation derivatives, logarithms and resolvent integrals."""
    t, weights = grid
    cases = 0
    reversed_log_error = 0
    for d, anc in ((2, 1), (4, 2), (6, 3)):
        a = np.kron(np.diag(np.sqrt(np.arange(1, d)), 1), np.eye(anc))
        for _ in range(5):
            x = noise(rng, d*anc, d*anc)
            rho = x @ adj(x) + np.eye(d*anc)
            rho /= np.trace(rho)
            energy = np.trace(adj(a) @ a @ rho).real

            def attenuate(s):
                out = np.zeros_like(rho)
                for lost in range(d):
                    amps = [sqrt(comb(k, lost)*(1-s)**lost*s**(k-lost))
                            for k in range(lost, d)]
                    op = np.kron(np.diag(amps, lost), np.eye(anc))
                    out += op @ rho @ adj(op)
                return out

            for s in (0.23, 0.63, 0.87):
                state = attenuate(s)
                m = s*energy
                close(np.trace(adj(a) @ a @ state), m, "attenuated mean")
                lam, u = np.linalg.eigh(state)
                check(lam.min() > 0, "positive spectrum")
                akj = adj(u) @ a @ u
                prob = lam[None, :]*abs(akj)**2/m
                ratio = lam[:, None]/lam[None, :]
                close(prob.sum(), 1, "modular weights")
                logs = np.sum(prob*np.log(ratio))
                resolvents = (prob.ravel() / (1+t[:, None]*ratio.ravel())).sum(axis=1)
                integral = np.dot(weights, 1/(1+t) - resolvents)
                close(integral, logs, "logarithmic integral")
                # The finite-dimensional attenuation family is exact on this support.
                step = 1e-4
                values = [entropy(attenuate(s+i*step)) for i in (-2, -1, 1, 2)]
                slope = np.dot((1, -8, 8, -1), values)/(12*step*energy)
                close(slope, integral, "entropy derivative in the mean", 2e-8)
                reversed_log_error = max(reversed_log_error, abs(slope+logs))
                cases += 1
    check(reversed_log_error > 0.1, "negative control for the logarithm sign")
    print(f"Entropy derivatives and modular integrals passed for {cases} states")


def splitter_checks(grid):
    """An isometric splitter sends fractions u and 1-u of the source to memory."""
    t, weights = grid
    nodes, w = np.polynomial.legendre.leggauss(64)
    y = (nodes+1)/2
    cases = 0

    def g(x):
        return (1+x)*log1p(x)-x*log(x) if x else 0

    for m, n in ((0.2, 0.0), (0.8, 0.6), (1.5, 2.5), (4.0, 9.0)):
        target = 2*(g(m+n/2) - g(n/2))
        for u in (0, 0.17, 0.5, 0.76, 1):
            total = 0.0
            for b in (n*u, n*(1-u)):
                # The occupied mode is thermal with mean m+b.
                h = m+b
                val = np.dot(weights, 1/(1+t)-1/(1+t+t/h))
                close(val, log1p(1/h), "thermal modular integral")
                # Integrate in the mean with x = m*y**4 for the vacuum endpoint.
                diff = np.dot(w, 2*m*y**3*np.log1p(1/(m*y**4+b)))
                close(diff, g(h)-g(b), "integrated thermal derivative")
                total += diff
            if n == 0 or u == 0.5:
                close(total, target, "balanced value")
            else:
                check(total > target + 1e-5, "unbalanced splitter")
            cases += 1
    print(f"Balanced and unbalanced splitter checks passed for {cases} examples")


def finite_witness(m, n, isometry, side, rng):
    """Compress the variational witness, leaving the coherent source infinite.

    The first p input levels map to a finite rectangle in L tensor R. All
    higher levels can be sent to orthonormal product vectors orthogonal to
    the rectangle on both sides. Their matrix elements against our local
    witnesses then vanish. The E support of each witness is levels 0 to 7.
    """
    dl, dr, p = isometry.shape
    cutoff = 8
    # Gaussian integration pairs equal total degrees r. Keep one extra
    # E level in S because a*rho lowers its first index.
    S = np.zeros((cutoff+1, dl, dr, cutoff+p), complex)
    H = np.zeros_like(S)
    for j in range(cutoff+1):
        for k in range(p):
            r = j+k
            factor = sqrt(comb(r, j)*m**j*n**k/(1+m+n)**(r+1))
            S[j, :, :, r] += factor*isometry[:, :, k]
            if k+1 < p:
                H[j, :, :, r] += factor*sqrt(k+1)*isometry[:, :, k+1]
    Z = S[1:] * np.sqrt(np.arange(1, cutoff+1)/m)[:, None, None, None]
    J = np.zeros_like(S[:-1])
    J[1:] = S[:cutoff-1] * np.sqrt(np.arange(1, cutoff))[:, None, None, None]

    def flatten(tensor):
        arr = tensor if side == "L" else tensor.swapaxes(1, 2)
        return arr.reshape(arr.shape[0]*arr.shape[1], -1)

    x, z, f, g = (flatten(arr) for arr in (S[:-1], Z, J, H[:-1]))
    rho, sigma = x @ adj(x), z @ adj(x)

    def objective(t, op):
        c = np.vdot(z, op @ x)
        # D(alpha)|1> = (a^dagger - conjugate(alpha))|alpha>.
        a = sqrt(m)*np.vdot(x, op @ f) - m*c
        b = np.vdot(x, op @ g) - sqrt(n)*c
        close(c, a + sqrt(n)*b, "complex Gaussian integration by parts")
        close(c, np.vdot(sigma, op), "linear witness coefficient")
        cost = norm2(op @ x) + t*norm2(adj(op) @ x)
        check((1+t)*abs(c)**2 + t*abs(a)**2/m <= cost + 1e-10,
              "projected witness cost")
        return 2*c.real-cost

    objective(1.4, noise(rng, len(rho), len(rho)))
    lam, u = np.linalg.eigh((rho+adj(rho))/2)
    check(lam.min() >= -1e-12, "compressed state")
    lam = np.maximum(lam, 0)
    linear = adj(u) @ sigma @ u

    def value(t):
        den = lam[None, :] + t*lam[:, None]
        # Only test entries above the threshold, avoiding numerical null spaces.
        y = np.divide(linear, den, out=np.zeros_like(linear), where=den > 1e-13)
        result = objective(t, u @ y @ adj(u))
        close(result, np.vdot(linear, y).real, "square completion", 2e-8)
        return result

    return value


def witness_checks(rng):
    pairs = 0
    for dl, dr, p in ((2, 3, 6), (4, 2, 6), (3, 3, 9), (1, 4, 4)):
        for _ in range(3):
            w = np.linalg.qr(noise(rng, dl*dr, p))[0].reshape(dl, dr, p)
            for m, n in ((0.4, 0), (0.5, 0.12), (0.81, 2.2), (2, 0.63), (5, 8)):
                left, right = (finite_witness(m, n, w, side, rng) for side in "LR")

                def excess(t):
                    return left(t) + right(t) - 2/(1+t+t/(m+n/2))

                for t in (0.001, 0.03, 0.3, 0.85, 1.0):
                    lo, hi = excess(t), excess(1/t)
                    check(lo <= 1e-10, "small-parameter witness bound")
                    check(lo + hi <= 1e-10, "paired witness bound")
                    pairs += 1
    print(f"Finite coherent-source witnesses passed for {pairs} pairs")


def coherent(n, alpha):
    return exp(-abs(alpha)**2/2)*alpha**n/sqrt(factorial(n))


def heterodyne_checks(rng):
    """Compare projected Fock coefficients to the two coherent amplitudes."""
    wrong_phase = 0
    cases = 0
    for n in (0, 0.5, 2, 10):
        for gain in (1, 1.001, 1.4, 3, 10):
            scale = gain*(n+1)
            m = (gain-1)*(n+1)
            for w in 2*noise(rng, 4, 1).ravel():
                z = w.conjugate()/sqrt(scale)
                prefactor = exp(-abs(z)**2/2)/sqrt(scale)
                for j in range(9):
                    for k in range(8):
                        amp = sqrt(n**j/(n+1)**(j+1))
                        amp *= sqrt(comb(j+k, j)*(gain-1)**k/gain**(1+j+k))
                        amp *= coherent(j+k, w).conjugate()
                        pair = prefactor*coherent(j, sqrt(n)*z)*coherent(k, sqrt(m)*z)
                        close(amp, pair, "amplifier projection")
                        wrong_phase = max(wrong_phase, abs(amp-pair.conjugate()))
                        cases += 1
        for eta in (0, 0.15, 0.5, 0.999, 1):
            for w in 2*noise(rng, 4, 1).ravel():
                z = w.conjugate()/sqrt(n+1)
                prefactor = exp(-abs(z)**2/2)/sqrt(n+1)
                for j in range(9):
                    for k in range(8):
                        r = j+k
                        amp = sqrt(n**r/(n+1)**(r+1))
                        amp *= sqrt(comb(r, j)*eta**j*(1-eta)**k)
                        amp *= coherent(r, w).conjugate()
                        pair = prefactor*coherent(j, sqrt(eta*n)*z)
                        pair *= coherent(k, sqrt((1-eta)*n)*z)
                        close(amp, pair, "loss projection")
                        cases += 1
    check(wrong_phase > 0.01, "negative control for heterodyne phase")
    print(f"Amplifier and loss projections passed for {cases} coefficients")


if __name__ == "__main__":
    generator = np.random.default_rng(447972)
    quadrature = log_grid()
    schmidt_checks(generator)
    modular_checks(generator, quadrature)
    splitter_checks(quadrature)
    witness_checks(generator)
    heterodyne_checks(generator)
    print("All five negative controls detected an error")

