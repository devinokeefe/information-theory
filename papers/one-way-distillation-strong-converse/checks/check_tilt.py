"""Independent finite diagnostics for the weighted channel estimates.

NumPy diagnostics derived from a separate AI reconstruction of the bounds.
Each assertion concerns a finite sample. Running with optimization is disabled
so that the numerical checks cannot be silently skipped.
"""

import numpy as np


if not __debug__:
    raise RuntimeError("This program needs Python assertions enabled.")

rng = np.random.default_rng(20261215)


def dag(a):
    return a.conj().T


def state(a):
    return a @ dag(a)


def herm(a):
    return (a + dag(a)) / 2


def normalize(a):
    return a / np.trace(a).real


hs = np.linalg.norm


def op(a):
    return np.linalg.norm(a, 2)


def gaussian(n, m):
    return rng.normal(size=(n, m)) + 1j * rng.normal(size=(n, m))


def iso(n, m):
    return np.linalg.qr(gaussian(n, m))[0]


def spectral(a, fn):
    w, v = np.linalg.eigh(herm(a))
    return (v * fn(w)) @ dag(v)


def power(a, t):
    def f(w):
        assert w.min() > 0
        return w**t

    return spectral(a, f)


def root(a):
    return spectral(a, lambda w: np.sqrt(w.clip(min=0)))


def fidelity(a, b):
    return min(1, np.linalg.svd(root(a) @ root(b), compute_uv=False).sum())


def entropy(a):
    vals = np.linalg.eigvalsh(herm(a))
    vals = vals[vals > 1e-15]
    return -(vals * np.log(vals)).sum()


def partial(a, dims, keep):
    return np.trace(a.reshape(dims + dims), axis1=1 - keep, axis2=3 - keep)


def corr_expect(a, b):
    return np.trace(a @ b).real


class Trial:
    """Two different isometries on a correlated input with a reference.

    x and phi are matrices with the purifying index on columns.
    Group the rows as B1 B2 E1 E2 after applying the local isometries.
    """

    def __init__(self, num):
        self.b, self.e, self.a = (2, 3), (2, 2), (2, 3)
        self.B, self.E, self.A = map(np.prod, (self.b, self.e, self.a))
        self.local = tuple(u * v for u, v in zip(self.b, self.e))
        self.L = [1 + np.log(d) for d in self.local]
        self.s = [0.003, 0.075, min(1 / (2 * ell) for ell in self.L)][num % 3]
        self.vs = [iso(d, w) for d, w in zip(self.local, self.a)]
        self.g = [herm(gaussian(d, d)) for d in self.a]
        V = np.kron(*self.vs)
        order = np.arange(self.B * self.E).reshape(2, 2, 3, 2).transpose(0, 2, 1, 3)
        self.order = order.flatten()
        self.V = V[self.order, :]
        self.G = np.kron(self.g[0], np.eye(3)) + np.kron(np.eye(2), self.g[1])
        self.gp, self.P, self.repair = [], [], []
        for i, (v, g) in enumerate(zip(self.vs, self.g)):
            self.gp.append(self.embed(i, v @ g @ dag(v)))
            P = state(v)
            self.P.append(self.embed(i, P))
            # Replacement by the first image vector on failure.
            self.repair.append(
                [self.P[-1]]
                + [self.embed(i, np.outer(v[:, 0], row)) for row in np.eye(len(v)) - P]
            )
        # Very unequal, full Schmidt coefficients in independent bases.
        d = self.A
        x = iso(d, d) @ np.diag(np.geomspace(1, 10 ** (-(num % 5) - 2), d)) @ iso(d, d)
        self.x = x / hs(x)

    def embed(self, i, m):
        parts = [np.eye(k) for k in self.local]
        parts[i] = m
        return np.kron(*parts)[np.ix_(self.order, self.order)]

    def solve(self, s):
        """Iterate the two optimal responses and check a stopping tolerance."""
        b, e = self.B, self.E
        x = self.V @ spectral(self.G, lambda w: np.exp(-s * w / 2)) @ self.x
        beta = np.eye(b) / b
        for _ in range(200):
            C = partial(state(np.kron(power(beta, -s / 2), np.eye(e)) @ x), (b, e), 1)
            gamma = normalize(power(C, 1 / (1 - s)))
            D = partial(state(np.kron(np.eye(b), power(gamma, s / 2)) @ x), (b, e), 0)
            updated = normalize(power(D, 1 / (1 + s)))
            if hs(updated - beta) < 1e-13:
                break
            beta = updated
        else:
            raise AssertionError("saddle iteration failed")
        T = np.kron(power(beta, -s / 2), power(gamma, s / 2))
        Tx = T @ x
        return np.log(hs(Tx) ** 2), beta, gamma, T, Tx / hs(Tx)

    def run(self):
        b, e, s = self.B, self.E, self.s
        _, beta, gamma, T, phi = self.solve(s)
        r = state(phi)
        err_marg = max(
            hs(beta - partial(r, (b, e), 0)), hs(gamma - partial(r, (b, e), 1))
        )
        assert err_marg < 1e-10
        delta = 1e-5
        slope = (self.solve(s + delta)[0] - self.solve(s - delta)[0]) / (2 * delta)
        formal = entropy(beta) - entropy(gamma)
        bound = 0
        xi = r.copy()
        err_conj, peak_strip, noncomm = 0, 0, 0
        undisplaced = formal
        for i in range(2):
            Slist = [np.eye(j) for j in self.b]
            Tlist = [np.eye(j) for j in self.e]
            Slist[1 - i] = partial(beta, self.b, 1 - i)
            Tlist[1 - i] = partial(gamma, self.e, 1 - i)
            S, Ti = np.kron(*Slist), np.kron(*Tlist)

            def U(z):
                return np.kron(
                    power(S, -z / 2) @ power(beta, z / 2),
                    power(Ti, z / 2) @ power(gamma, -z / 2),
                )

            for z in [s, -s, 1 + 2j, -1 + 3j, 0.6 + 5j, -0.6 + 2j, 9j]:
                ratio = hs(U(z) @ phi) / self.local[i] ** (abs(z.real) / 2)
                assert ratio <= 1 + 1e-9
                if abs(z.real) > 1e-12:
                    peak_strip = max(peak_strip, ratio)
            L, g, P = self.L[i], op(self.g[i]), self.P[i]
            assert max(hs(U(t) @ phi - phi) for t in (s, -s)) <= 4 * L * s + 1e-10
            p = hs(phi - P @ phi) ** 2
            assert p <= (4 * L * s) ** 2 + 1e-10
            C = T @ self.gp[i] @ np.linalg.inv(T)
            noncomm = max(noncomm, hs(T @ self.gp[i] - self.gp[i] @ T))
            err_conj = max(err_conj, hs(C - dag(U(-s)) @ self.gp[i] @ U(s)))
            assert abs(np.trace(r @ (C - self.gp[i]))) <= 12 * g * L * s + 1e-10
            formal -= corr_expect(r, C)
            undisplaced -= corr_expect(r, self.gp[i])
            bound += 144 * L**2 * s + (12 + 8 * np.sqrt(2)) * g * L * s
            assert abs(1 - corr_expect(xi, P) - p) < 1e-10
            new = sum(K @ xi @ dag(K) for K in self.repair[i])
            assert abs(np.trace(new) - 1) < 1e-10
            assert fidelity(xi, new) >= 1 - p - 2e-7
            for j, d in enumerate([self.b[i], self.e[i]]):
                change = abs(
                    entropy(partial(xi, (b, e), j)) - entropy(partial(new, (b, e), j))
                )
                assert change <= 2 * (np.log(2 * d) + 2) * np.arccos(1 - p) + 1e-7
            assert (
                abs(corr_expect(new - xi, sum(self.gp)))
                <= 2 * g * np.sqrt(2 * p) + 1e-9
            )
            xi = new
        assert err_conj < 1e-9 and abs(formal - slope) < 1e-7
        assert hs(xi - state(self.V) @ xi @ state(self.V)) < 1e-9
        repaired = (
            entropy(partial(xi, (b, e), 0))
            - entropy(partial(xi, (b, e), 1))
            - corr_expect(xi, sum(self.gp))
        )
        assert formal <= repaired + bound + 1e-9
        return [
            err_marg,
            abs(formal - slope),
            err_conj,
            peak_strip,
            noncomm,
            abs(formal - undisplaced),
        ]


def decoder(j):
    """Compare the pulled-back Bell test with M^(-s)."""
    b, r, m, y = 6, 5, 2 + j % 2, 3
    V = iso(y * 4, b).reshape(y, 4, b)
    v = np.eye(r, y) @ np.diag([1 / np.sqrt(m)] * m + [0] * (y - m))
    vv = v.flatten()[:, None]
    A = sum(state(dag(np.kron(np.eye(r), V[:, k, :])) @ vv) for k in range(4))
    marginal = partial(A, (r, b), 1)
    assert np.linalg.eigvalsh(marginal).max() <= 1 / m + 1e-10
    if m == y:
        assert hs(marginal - np.eye(b) / m) < 1e-10
    beta = normalize(state(gaussian(b, b)))
    s = [0.001, 0.04, 0.37, 0.91][j % 4]
    W = np.kron(np.eye(r), power(beta, s / 2))
    vals = np.linalg.eigvalsh(herm(W @ A @ W)).clip(min=0)
    qnorm = vals.max() * np.sum((vals / vals.max()) ** (1 / s)) ** s
    assert qnorm <= m ** (-s) + 1e-10
    return qnorm * m**s


def angle(j):
    """Check two exponential moments and the conditional entropy bound."""
    a, d = 3, 4
    r = normalize(state(gaussian(a * d, 1 + j % (a * d))))
    y = normalize(state(gaussian(a * d, 1 + (7 * j) % (a * d))))
    mix = 10 ** (-(j % 5))
    z = (r + y * mix) / (1 + mix)
    rd, zd = partial(r, (a, d), 1), partial(z, (a, d), 1)
    lam, L = np.linalg.eigh(r)
    mu, U = np.linalg.eigh(np.kron(np.eye(a), rd))
    L, U = L[:, lam > 1e-12], U[:, mu > 1e-12]
    lam, mu = lam[lam > 1e-12], mu[mu > 1e-12]
    prob = lam[:, None] * np.abs(dag(L) @ U) ** 2
    W = np.log(lam[:, None] / mu)
    assert abs(prob.sum() - 1) < 1e-9
    assert max((prob * np.exp(t * W)).sum() for t in (-1, 1)) < a + 1e-8
    assert (prob * W**2).sum() <= (np.log(2 * a) + 2) ** 2
    change = abs(entropy(r) - entropy(rd) - entropy(z) + entropy(zd))
    assert change <= 2 * (np.log(2 * a) + 2) * np.arccos(fidelity(r, z)) + 2e-6


if __name__ == "__main__":
    trials = np.array([Trial(j).run() for j in range(36)])
    m, d, c, peak, noncomm, correction = trials.max(axis=0)
    assert m < 1e-10 and d < 1e-7 and c < 1e-9
    assert 0.99 < peak < 1 and noncomm > 1 and correction > 1e-4
    print("36 two-site trials: marginal error < 1e-10, slope error < 1e-7")
    print("Conjugation error < 1e-9, peak strip ratio %.4f" % peak)
    print(
        "Peak commutator norm %.4f, peak real derivative correction %.4f"
        % (noncomm, correction)
    )
    peak_decoder = max(decoder(j) for j in range(48))
    print("48 decoder tests: peak norm ratio %.4f" % peak_decoder)
    for j in range(96):
        angle(j)
    print("96 conditional moment and angle tests passed")
