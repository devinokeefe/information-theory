"""Finite tests for the endpoint, selector and derivative calculations.

Run python -B -W error checks/differential_check.py with NumPy installed.
Small examples test the calculations of Sections 12, 13 and 15.
They imply no bound on the dimension needed for calibration.
"""

from decimal import Decimal, localcontext
from itertools import product
from math import prod

import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O. The checks require assertions.")

bits = (0, 1)


def modes():
    # On each prime-field Weyl pair take U_c|x>=|cx>. The B slot
    # uses the opposite form. Check both slots on every basis label.
    p = 7
    J = np.eye(p, dtype=complex)
    zeta = np.exp(2j * np.pi / p)

    def W(k, a, b):
        return np.roll(J, a, axis=0) * np.array(
            [zeta ** (k * b * (x + 4 * a) % 7) for x in range(7)]
        )

    checks = 0
    bell = 0
    shared = 0
    for k in range(1, 7):
        for c in range(1, 7):
            eps = k * pow(c, -2, 7) % 7
            if eps not in (1, 6):
                continue
            U = J[:, [(c * x) % 7 for x in range(7)]]
            for s in (1, -1):
                for a, b in product(range(7), repeat=2):
                    lhs = U @ W(k * s, a, b) @ U.conj().T
                    rhs = W(eps * s, c * a % 7, c * b % 7)
                    assert np.linalg.norm(lhs - rhs) < 1e-12
                    checks += 1
            for edge in (-1, 1):
                for shift, phase in product(range(7), repeat=2):
                    v = np.zeros((7, 7), complex)
                    for x in range(7):
                        v[(edge * x + shift) % 7, x] = zeta ** (
                            (k * phase * x) % 7
                        ) / np.sqrt(7)
                    image = U @ v @ U.T
                    target = np.zeros_like(v)
                    for x in range(7):
                        target[(edge * x + c * shift) % 7, x] = zeta ** (
                            (eps * c * phase * x) % 7
                        ) / np.sqrt(7)
                    assert np.linalg.norm(image - target) < 1e-12
                    bell += 1
            # Check shared parameters preserved on a multi-entry label.
            # The same c acts on all entries of a shared direction.
            for v in [(2, 3, 4, 5), (0, 6, 6, 6), (3, 2, 2, 0)]:
                pts = {tuple(a * x % p for x in v) for a in range(p)}
                assert {tuple(c * x % p for x in t) for t in pts} == pts
                shared += 1
    assert checks == bell == 6 * 2 * 2 * 49 and shared == 36
    print(
        "prime Weyl mode checks",
        checks,
        "Bell transports",
        bell,
        "common lines",
        shared,
        flush=True,
    )


def charge():
    # Four qutrits A1,B1,A2,B2. At each slot choose replacement by
    # tracial, dephasing, or identity according to two activation bits.
    # This is a toy check of the endpoint and retained-register argument.
    # It instantiates neither the calibration theorem nor k=a^4.
    gen = np.random.default_rng(381720)

    def orth(d):
        return np.linalg.qr(gen.normal(size=(d, 2)) + 1j * gen.normal(size=(d, 2)))[0]

    def outer(x):
        return x[:, None] @ x[None, :].conj()

    def entropy(rho):
        s = np.linalg.eigvalsh(rho)
        assert s.min() > -1e-11 and abs(s.sum() - 1) < 1e-10
        z = s[s > 1e-13]
        return float(-sum(z * np.log(z)))

    def act(rho, levels):
        d = len(rho) // 81
        dims = (d, 3, 3, 3, 3)
        out = rho.reshape(dims + dims)
        for i, v in enumerate(levels, 1):
            if v == 2:
                continue
            m = np.moveaxis(out, (i, 5 + i), (0, 1))
            diag = np.eye(3).reshape((3, 3) + (1,) * (m.ndim - 2))
            if v == 0:
                m = diag * np.trace(m, axis1=0, axis2=1)[None, None, ...] / 3
            else:
                m = diag * m
            out = np.moveaxis(m, (0, 1), (i, 5 + i))
        return out.reshape(rho.shape)

    u0 = 0.5
    u = 0.2
    f = 0.17
    schedules = list(product(bits, repeat=8))

    def status(c):
        # Parameters are shared across both sites. Activations are independent.
        return tuple(2 if c[4 + i] else c[i] for i in range(4))

    def mean_weight(c, params):
        return prod(
            z if j else 1 - z
            for j, z in zip(c, (params[0], params[1]) * 2 + (params[2], params[3]) * 2)
        )

    def endpoint(c):
        w = 0.0
        for a, b in product(bits, repeat=2):
            if a + b:
                w += (
                    (u / u0) ** (a + b)
                    * (1 - u / u0) ** (2 - a - b)
                    * mean_weight(c, (u0 * a, u0 * b, f, f))
                )
            else:
                for g, h in product(bits, repeat=2):
                    w += (
                        (1 - u / u0) ** 2
                        * f ** (g + h)
                        * (1 - f) ** (2 - g - h)
                        * mean_weight(c, (0, 0, g, h))
                    )
        return w

    final = {c: mean_weight(c, (u, u, f, f)) for c in schedules}
    endpoints = {c: endpoint(c) for c in schedules}
    assert abs(sum(endpoints.values()) - 1) < 1e-12
    assert abs(sum(final.values()) - 1) < 1e-12
    alpha = (1 - u / u0) ** 2 * f * f
    assert endpoints[(0,) * 4 + (1,) * 4] >= alpha - 1e-14

    def mean(tab, w):
        return sum(tab[status(c)] * v for c, v in w.items())

    def eval_state(rho, is_bell=False):
        tab = {
            levels: entropy(act(rho, levels)) for levels in product(range(3), repeat=4)
        }
        for k in (0, 1, 4, 5):
            for c in schedules:
                if c[k] + c[k + 2]:
                    continue
                z = list(c)
                s = tab[status(z)]
                z[k] = 1
                s -= tab[status(z)]
                z[k] = 0
                z[k + 2] = 1
                s -= tab[status(z)]
                z[k] = 1
                s += tab[status(z)]
                assert s < 2e-10
        assert mean(tab, final) + 2e-10 >= mean(tab, endpoints)
        if is_bell:
            assert abs(mean(tab, final) - mean(tab, endpoints)) < 2e-10
        return tab

    bells = 0
    for crossed in bits:
        for sign in product((-1, 1), repeat=2):
            phi = np.zeros((3, 3, 3, 3), complex)
            for x, y in product(range(3), repeat=2):
                b, c = (y, x) if crossed else (x, y)
                phi[x, (1 + sign[0] * b) % 3, y, (2 + sign[1] * c) % 3] = (
                    np.exp(2j * np.pi * (x + 2 * y) / 3) / 3
                )
            eval_state(outer(phi.reshape(-1)), True)
            bells += 1
    # One shared decomposition over every endpoint and flag, first RD
    # then on D for each term. R is retained completely in all masks.
    mixed = np.zeros((162, 162), complex)
    weighted = 0.0
    sides = []
    for p0, r in [(0.25, 0.37), (0.75, 0.65)]:
        R = orth(2)
        D = orth(81)
        basis = [np.kron(R[:, i], D[:, i]) for i in range(2)]
        psi = r**0.5 * basis[0] + (1 - r) ** 0.5 * basis[1]
        pure = outer(psi)
        mixed += p0 * pure
        refp = eval_state(pure)
        a, b = [eval_state(outer(D[:, i])) for i in range(2)]
        data = {k: r * a[k] + (1 - r) * b[k] for k in a}
        assert min(refp[k] - data[k] for k in a) > -2e-10
        weighted += p0 * mean(data, endpoints)
        sides.append((p0, refp))
    tm = eval_state(mixed)
    for z in tm:
        assert tm[z] + 2e-10 >= sum(p * tab[z] for p, tab in sides)
    assert abs(tm[(2, 2, 2, 2)] - entropy(mixed)) < 1e-12
    charge = alpha * entropy(mixed)
    assert mean(tm, final) + 2e-10 >= mean(tm, endpoints)
    assert mean(tm, endpoints) + 2e-10 >= weighted + charge
    assert charge > 0.0
    assert bells == 8
    print(
        "toy endpoint tests",
        bells,
        "Bell cases,",
        7,
        "mixed and decomposed states,",
        81 * 2,
        "retained comparisons, charge %.5g" % charge,
        flush=True,
    )


def differential():
    gen = np.random.default_rng(12803)

    def cm(*shape):
        return gen.normal(size=shape) + 1j * gen.normal(size=shape)

    def unit(d):
        x = cm(d)
        return x / np.linalg.norm(x)

    def local(arms):
        # Y dimension 6, E dimension 4, Bell reference of rank 2.
        # Rotate E unitarily to distinguish Q from transpose(Q).
        N = 6 * 4
        v = []
        sectors = []
        for j in range(arms):
            E = np.linalg.qr(cm(4, 4))[0][:, :2]
            ref = np.zeros((6, 4), complex)
            ref[:2, :] = E.T / np.sqrt(2)
            ref = ref.reshape(-1, 1)
            other = cm(N, 4)
            other = np.linalg.qr(other - ref @ (ref.conj().T @ other))[0]
            v.append(np.concatenate([ref, other], axis=1).reshape(6, 4, 5))
            sectors.append(E @ E.conj().T)
        return v, sectors

    # B counts equiprobable flags. The two local isometry families
    # have distinct settings. Their tensor product has nine flags.
    z1, Q1 = local(3)
    z2, Q2 = local(3)
    z12 = [
        np.einsum("ijk,abl->iajbkl", z, w).reshape(36, 16, 25) for z in z1 for w in z2
    ]
    Q12 = [np.kron(q, r) for q in Q1 for r in Q2]
    diff = 0
    err = 0
    ineq = 0
    critical = 0
    for Vs, Qs, R in [(z1, Q1, 2), (z2, Q2, 2), (z12, Q12, 4)]:
        dY, dE, d = Vs[0].shape
        B = len(Vs)
        for z in Vs:
            M = z.reshape(dY * dE, d)
            assert np.linalg.norm(M.conj().T @ M - np.eye(d)) < 2e-12

        def Ys(x):
            return [z @ x for z in Vs]

        ref = np.eye(d, dtype=complex)[:, 0]
        for z, Q in zip(Ys(ref), Qs):
            assert np.linalg.norm(z @ Q.T - z) < 2e-12
            assert np.linalg.matrix_rank(z) == R
        for theta in (0.0625, 0.25, 0.5):
            p = 2 + 2 * theta

            def fp(out):
                return (
                    R**theta
                    * sum(sum(np.linalg.svd(y, compute_uv=False) ** p) for y in out)
                    / B
                )

            def val(x):
                return fp(Ys(x))

            # Return the positive multiplier T_x, so the real gradient
            # of the objective is p times T_x x in the real Hilbert metric.
            def grad(x):
                H = np.zeros((d, d), complex)
                for z, M in zip(Vs, Ys(x)):
                    U, s, _ = np.linalg.svd(M, full_matrices=False)
                    # Zero singular values get their analytic zero
                    # multiplier even when the SVD rounds slightly up.
                    w = np.where(s > 1e-13, (R * s * s) ** theta, 0.0)
                    C = (U * w) @ U.conj().T
                    Z = z.reshape(-1, d)
                    H += Z.conj().T @ np.kron(C, np.eye(dE)) @ Z / B
                return H

            assert abs(val(ref) - 1) < 2e-12
            assert np.linalg.norm(grad(ref) @ ref - ref) < 2e-12
            critical += 1
            for xi in [ref] + [unit(d) for _ in range(3)]:
                f = val(xi)
                H = grad(xi)
                assert abs(np.vdot(xi, H @ xi) - f) < 2e-12
                copied = sum(
                    sum((np.linalg.svd(y, compute_uv=False) / np.sqrt(B)) ** p)
                    for y in Ys(xi)
                )
                assert abs(copied * (R * B) ** theta - f) < 2e-12
                for _ in range(8):
                    x, y = unit(d), unit(d)
                    for direction in (x, 1j * x):
                        h = 2**-16
                        num = (val(xi + h * direction) - val(xi - h * direction)) / (
                            2 * h
                        )
                        predicted = p * np.vdot(direction, H @ xi).real
                        err = max(err, float(abs(predicted - num)))
                        assert abs(predicted - num) < 2e-7, (h, predicted, num)
                        diff += 1
                    assert (
                        abs(np.vdot(x, H @ y)) ** p
                        <= f ** (p - 2) * val(x) * val(y) + 1e-12
                    )
                    # In coefficients for Y x E the projector on E acts
                    # by right multiplication by its transpose.
                    restricted = [Y @ Q.T for Q, Y in zip(Qs, Ys(y))]
                    assert (
                        abs(np.vdot(ref, H @ y)) ** p
                        <= f ** (p - 2) * val(ref) * fp(restricted) + 1e-12
                    )
                    ineq += 2
    assert err < 2e-7 and diff == ineq == 576 and critical == 9
    print(
        "finite differences",
        diff,
        "within 2e-7,",
        "Holder checks",
        ineq,
        "reference stationarity checks",
        critical,
        flush=True,
    )


def small_exponent():
    """One rank-changing diagonal example at k=4**4, theta=k**(-40)."""
    # Y is the diagonal embedding. Its Y marginal at xi has a kernel.
    # The direction x is tangent, so the order-one radial derivative
    # vanishes and the actual order-theta effect must be resolved.
    with localcontext() as context:
        context.prec = 260
        k = 256
        theta = Decimal(k) ** (-40)
        p = 2 + 2 * theta
        R = 2
        h = Decimal("1e-65")
        xi = (Decimal(3) / 5, Decimal(4) / 5, Decimal(0))
        x = (Decimal(4) / 5, -Decimal(3) / 5, Decimal(1))
        assert sum(a * b for a, b in zip(xi, x)) == 0
        assert sum(a * a for a in xi) == 1

        def fp(t):
            return R**theta * sum(abs(a + t * b) ** p for a, b in zip(xi, x))

        diff = (fp(h) - fp(-h)) / (2 * h)
        calc = p * sum(a * b * (R * a * a) ** theta for a, b in zip(xi, x))
        assert theta / 10 < abs(calc) < 2 * theta
        assert abs(diff - calc) < theta * Decimal("1e-30")
    print("decimal tangent at k=256 within 1e-30 times theta")


if __name__ == "__main__":
    modes()
    charge()
    differential()
    small_exponent()
