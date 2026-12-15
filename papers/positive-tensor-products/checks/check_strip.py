"""Finite precision checks of two boundary identities, including singular inputs."""

from functools import reduce
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np

rng = np.random.default_rng(5783672)
max_err = {}


def check(name, observed, expected, inequality=False):
    err = (
        float(np.real(observed) - expected)
        if inequality
        else np.linalg.norm(observed - expected)
    )
    if not np.isfinite(err) or not np.isfinite(expected).all():
        raise ArithmeticError(name)
    err = max(float(err), 0) / max(1, float(np.linalg.norm(expected)))
    max_err[name] = max(err, max_err.get(name, 0))
    if err >= 2.0e-9:
        raise ArithmeticError((name, observed, expected, err))


def gauss(m, n):
    return rng.normal(size=(m, n)) + 1j * rng.normal(size=(m, n))


def psd(m, rank=None):
    b = gauss(m, rank or m)
    a = b @ b.conj().T
    return a / np.trace(a).real


def kron(*args):
    return reduce(np.kron, args)


def norm(a, p):
    return np.linalg.norm(np.linalg.svd(a, compute_uv=False), p)


def fun(a, f):
    w, v = np.linalg.eigh(a)
    use = w > 1e-12
    return (v[:, use] * f(w[use])) @ v[:, use].conj().T


def power(a, z):
    return fun(a, lambda x: x**z)


def swap12(t):
    return t.reshape((2,) * 6).transpose(0, 2, 1, 3, 5, 4).reshape((8, 8))


def group(tests, n):
    # input axes (K1,R11,...; K2,R21,...; K3,R31,...), and same for columns
    order = [i * n + j for j in range(n) for i in range(3)]
    return (
        kron(*tests)
        .reshape((2,) * (6 * n))
        .transpose(order + [x + 3 * n for x in order])
        .reshape((2 ** (3 * n),) * 2)
    )


def tr_R(a):
    return np.trace(a.reshape(2, 2, 2, 2), axis1=1, axis2=3)


def y_contract(y, b):
    return np.einsum("sr,arbs->ab", y, b.reshape(8, 8, 8, 8))


def trprod(x, y):
    return np.einsum("ij,ji->", x, y)


def stress():
    noncommuting = []
    singular = 0
    wrong_order = []
    for run in range(60):
        p = [2.0, rng.uniform(2.01, 5.0), rng.uniform(2.01, 6.0)]
        t = rng.uniform(-10.0, 10.0)
        z = 1 + 1j * t
        X, Y = psd(8, 3), psd(8, 5)
        C, A, M, Az, L, P = [], [], [], [], [], []
        for i, pi in enumerate(p):
            a = psd(4, 1 + (run + i) % 4)
            if i == 0 and run % 2 == 0:
                a = kron(psd(2, 1), psd(2))
            a = a / norm(a, pi)
            rho = tr_R(power(a, pi))
            c = psd(2) + np.eye(2) / 2
            noncommuting.append(np.linalg.norm(c @ rho - rho @ c))
            if i == 0 and np.linalg.eigvalsh(rho).min() <= 1.0e-12:
                singular += 1
            C.append(c)
            A.append(a)
            mm = power(rho, -1 / pi)
            M.append(mm)

            def family(zz):
                return (
                    kron(power(c, zz / 2) @ power(rho, -zz / (2 * pi)), np.eye(2)) @ a
                )

            check("F(0) support", family(0), a)
            check("left test norm", norm(family(1j * t), pi), 1.0)
            step = 1e-5
            deriv = (family(step) - family(-step)) / (2 * step)
            check(
                "local derivative",
                trprod(deriv, power(a, pi - 1)),
                trprod(rho, fun(c, np.log) - fun(rho, np.log) / pi) / 2,
            )
            Az.append(family(z))
            a1 = kron(a, np.eye(2))
            a2 = swap12(a1)

            def glue(zz):
                b = kron(power(a, pi * zz / 2), np.eye(2))
                return b @ kron(power(rho, -zz / 2), np.eye(4)) @ swap12(b)

            local = a1 @ kron(mm, np.eye(4)) @ a2
            check("G(it) op norm", norm(glue(1j * t), np.inf), 1.0, True)
            check("G(1+it) HS norm", norm(glue(z), 2), 1.0)
            check("G(2/p) gluing", glue(2 / pi), local)
            check("L p norm", norm(local, pi), 1.0, True)
            L.append(local)
            P.append(power(c, z / 2) @ power(rho, -z / (2 * pi)))
        T = y_contract(Y, group(A, 2))
        Z = y_contract(Y, group(Az, 2))
        cc = kron(*C)
        check("T hermitian", T, T.conj().T)
        check("Z factorization", Z, kron(*P) @ T)
        Q = Z.conj().T @ np.linalg.solve(cc, Z)
        check("cancellation", Q, T @ kron(*M) @ T)
        wrong = (
            kron(
                *[
                    power(tr_R(power(a, pi)), -z / (2 * pi)) @ power(c, z / 2)
                    for a, c, pi in zip(A, C, p)
                ]
            )
            @ T
        )
        wrong_order.append(
            np.linalg.norm(wrong.conj().T @ np.linalg.solve(cc, wrong) - Q)
        )
        scalar = trprod(X, Q)
        check("two recombined traces", trprod(kron(X, Y, Y), group(L, 3)), scalar)
        check(
            "weighted CS", abs(trprod(X, Z)) ** 2, (trprod(X, cc) * scalar).real, True
        )
    if max(noncommuting) < 0.01 or max(wrong_order) < 1.0e-5 or singular != 30:
        raise ArithmeticError("singular or noncommuting cases missing")
    print("Strip identities: 60 three-laboratory examples")
    print("First laboratory has a singular selected marginal in 30 examples.")
    print("Reversing the noncommuting factors breaks the cancellation as expected.")


def thresholds():
    """Use a rank-one maximally entangled test and the known overlap of its two copies."""
    d = 3
    v = np.eye(d).ravel() / np.sqrt(d)
    a1 = np.kron(np.outer(v, v), np.eye(d))
    order = (0, 2, 1, 3, 5, 4)
    a2 = a1.reshape((d,) * 6).transpose(order).reshape(a1.shape)
    for p in (1.0, 1.5, 1.9999, 2.0, 2.0001, 3.0, 16.0):
        observed = norm((a1 @ a2) * d ** (1 / p), p)
        check("Bell overlap", observed, d ** (2 / p - 1))
        if (p < 2 and observed <= 1) or (p > 2 and observed >= 1):
            raise ArithmeticError("threshold control")
    print("Local overlap at dimension 3: 7 exponents, including 3 below 2")


def logarithm_and_gradient():
    """Three-laboratory product inputs for which the positive optimizer is explicit."""
    for _ in range(20):
        exponents = (2.0, 2.5, 4.0)
        tests, letters = [], []
        for p in exponents:
            # A^p is the ensemble average. The logarithmic comparison states
            # are products, and they need not commute with that average.
            states = [psd(4, r) for r in (1, 2, 3)]
            weights = [0.2, 0.3, 0.5]
            rho = sum(w * s for w, s in zip(weights, states))
            sigma = [kron(psd(2) + np.eye(2), psd(2) + np.eye(2)) / 9 for _ in states]
            test = power(rho, 1 / p)
            density = power(rho, 1 - 1 / p)
            tests.append(test)
            letters.append(density)
            check("dual equality", power(test, p - 1), density)
            c = power(np.eye(4) / 4, 1 / p) + sum(power(s, 1 / p) for s in sigma)

            def entropy(s):
                return -trprod(s, fun(s, np.log)).real

            mean_d = sum(
                w * trprod(s, fun(s, np.log) - fun(t, np.log)).real
                for w, s, t in zip(weights, states, sigma)
            )
            gap = entropy(rho) - sum(w * entropy(s) for w, s in zip(weights, states))
            lhs = p * trprod(rho, fun(c, np.log) - fun(rho, np.log) / p).real
            check("entropy concavity", 0.0, gap, True)
            check("logarithmic inequality", gap - mean_d, lhs, True)
        x = kron(*letters)
        check("product optimum", trprod(x, kron(*tests)), 1.0)
        for i, p in enumerate(exponents):
            free = gauss(4, 4)
            local = tests.copy()
            local[i] = free
            check(
                "linear functional",
                trprod(x, kron(*local)),
                trprod(power(tests[i], p - 1), free),
            )
    print("Logarithm and coordinate-functional checks: 20 product examples")


def petz():
    """Fixed comparisons, including singular inputs. No optimization over reference states."""
    count = 0
    for alpha in (0.5, 0.6, 0.75, 0.875):
        p = 1 / (1 - alpha)
        for rank in (1, 3, 8):
            x, y = psd(8, rank), psd(8, 9 - rank)
            sigma = [psd(2) for _ in range(3)]
            tau = [psd(2) for _ in range(3)]
            tests = [power(kron(s, t), 1 - alpha) for s, t in zip(sigma, tau)]
            for a in tests:
                check("Petz test norm", norm(a, p), 1.0)
            separate = trprod(power(x, alpha), power(kron(*sigma), 1 - alpha)).real
            separate *= trprod(power(y, alpha), power(kron(*tau), 1 - alpha)).real
            grouped = trprod(power(kron(x, y), alpha), group(tests, 2)).real
            check(
                "fixed-reference Petz identity",
                np.log(grouped) / (alpha - 1),
                np.log(separate) / (alpha - 1),
            )
            count += 1
    print(f"Fixed-reference Petz comparisons: {count}")
    print("All strip and substitution checks passed.")


if __name__ == "__main__":
    stress()
    thresholds()
    logarithm_and_gradient()
    petz()
