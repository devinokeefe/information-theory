"""Finite Gaussian split diagnostics. Run with python -B -W error compression.py."""

import math
import os
from fractions import Fraction

# These matrices are small. Keep the linear algebra local to one thread.
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


SEED = 20261216
GRID = (0.0, 0.1, 0.4, 0.7, 0.9, 0.99)
BOSON = "boson"
FERMION = "fermion"
ETA = {BOSON: Fraction(7, 8), FERMION: Fraction(3040, 5041)}
V = {BOSON: 5.0, FERMION: 0.5}
TOL = 2e-9
J = np.array([[0.0, 1.0], [-1.0, 0.0]])
Z = np.diag([1.0, -1.0])
X = np.array([[0.0, -1.0], [-1.0, 0.0]])


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def match(left, right, message):
    err = np.max(np.abs(left - right), initial=0.0)
    require(err <= TOL, f"{message}, max error {err:.3g}")


def modes(n, block):
    return np.kron(np.eye(n), block)


def join(*blocks):
    size = sum(len(b) for b in blocks)
    out = np.zeros((size, size))
    start = 0
    for b in blocks:
        out[start:start + len(b), start:start + len(b)] = b
        start += len(b)
    return out


def xlogx(x):
    return x * math.log(x) if x > 0 else 0.0


def g(x):
    return xlogx(x + 1) - xlogx(x)


def h(x):
    return -xlogx(x) - xlogx(1 - x)


FLOOR = {BOSON: g(2), FERMION: h(0.25)}
SLACK = {BOSON: 0.0, FERMION: 2 * h(23 / 284) - h(0.25)}


def exact_checks():
    # exp(2g(1/2)) and exp(g(2)) in rational arithmetic.
    require(Fraction(3, 2)**3 * 2 == Fraction(3**3, 2**2), "boson tie")
    require(25 - 24 * ETA[BOSON] == 4, "boson spectrum")
    # Compare the exponentials after multiplying the entropies by 284.
    nu = Fraction(119, 142)
    require(nu**2 == (1 + 3 * ETA[FERMION]) / 4, "fermion spectrum")
    require((1 - nu) / 2 == Fraction(23, 284), "fermion occupation")
    require(284**568 * 3**213 > 23**46 * 261**522 * 4**284, "fermion slack")


def covariance(kind, n, vac, eta):
    """Order A, R, vacua, output beam's second port, environment purifier."""
    bos = kind == BOSON
    v = V[kind]
    m = 2 * n
    eye = np.eye(m)
    unit = eye if bos else modes(n, J)
    thermal = v * unit
    cross = math.sqrt(abs(v*v - 1)) * modes(n, Z if bos else X)
    pair = np.block([[thermal, cross],
                     [cross.T if bos else -cross.T, thermal]])
    vac_block = np.eye(2 * vac) if bos else modes(vac, J)
    raw = join(pair, vac_block, pair)
    a, b = math.sqrt(eta), math.sqrt(1 - eta)
    mix = np.eye(len(raw))
    second = slice(2*m + 2*vac, 3*m + 2*vac)
    mix[:m, :m] = mix[second, second] = a * eye
    mix[:m, second], mix[second, :m] = b * eye, -b * eye
    full = mix @ raw @ mix.T
    if bos:
        omega = modes(4*n + vac, J)
        match(full @ omega @ full, omega, "global boson purity")
    else:
        match(full @ full, -np.eye(len(full)), "global fermion purity")
    match(full[:m, :m], thermal, "thermal output")
    match(full[:m, m:2*m], a * cross, "attenuated correlations")
    return full


def entropy(kind, mat):
    """Half the sum over paired eigenvalues, retaining exact zero modes."""
    if kind == BOSON:
        lmat = np.linalg.cholesky(mat)
        gen = lmat.T @ modes(len(mat) // 2, J) @ lmat
    else:
        gen = mat
    nu = np.abs(np.linalg.eigvalsh(1j * gen))
    if kind == BOSON:
        require(nu.min() >= 1 - TOL, "boson uncertainty")
        return sum(g(max(0.0, (x - 1) / 2)) for x in nu) / 2
    require(nu.max() <= 1 + TOL, "fermion uncertainty")
    return sum(h(max(0.0, (1 - x) / 2)) for x in nu) / 2


def rotation(rng, size, complex_entries, local):
    """Random QR frames or small rotations near the identity."""
    raw = rng.normal(size=(size, size))
    if complex_entries:
        raw = raw + 1j * rng.normal(size=(size, size))
    if local:
        raw = np.eye(size) + 0.03 * raw
    q, r = np.linalg.qr(raw)
    diagonal = np.diag(r)
    return q * (diagonal / np.abs(diagonal))


def passive(u):
    return np.kron(u.real, np.eye(2)) - np.kron(u.imag, J)


def frames(kind, n, vac, rng):
    d = n + vac
    yield "identity", np.eye(2*d)
    # Whole empty modes first, including a split with exactly these on A's side.
    if vac:
        yield "vacua first", np.roll(np.eye(2*d), 2*vac, axis=0)
    for j in range(24):
        local = j % 3 == 0
        if kind == FERMION:
            o = rotation(rng, 2*d, False, local)
            if np.linalg.det(o) * (-1)**j < 0:
                o[-1] *= -1
            yield "rotation" if j % 2 == 0 else "reflection", o
        else:
            s = passive(rotation(rng, d, True, local))
            if j % 4 == 0:
                yield "passive", s
            else:
                u = passive(rotation(rng, d, True, local))
                r = rng.uniform(-1, 1, size=d) * (0.05 if local else 1.0)
                squeezes = np.exp(np.outer(r, [1, -1]).ravel())
                yield "active", (s * squeezes) @ u


def logdet(hmat):
    sign, value = np.linalg.slogdet(hmat)
    match(sign, 1.0, "determinant sign")
    return value


def compression(kind, left, frame, n):
    """Compare the direct conditional log determinant to the Jensen bound."""
    k = len(frame) // 2
    gram = frame @ frame.T
    lg = logdet(gram)
    require(lg >= -TOL, "frame volume below one")
    # The Cholesky whitening is real, with the same row space as the frame.
    whitened = np.linalg.solve(np.linalg.cholesky(gram), frame)
    w = np.sum(whitened[:, :2*n]**2) / 2
    require(-TOL <= w <= min(n, k) + TOL and k - w <= frame.shape[1]/2 - n + TOL,
            "signal weight out of range")
    v = V[kind]
    c2 = float(ETA[kind]) * abs(v*v - 1)
    if kind == BOSON:
        base, coeff = left, 1j * modes(n + k, J)
    else:
        base, coeff = np.eye(len(left)), 1j * left
    for t in GRID:
        if kind == BOSON:
            a = v*v - t*t
            b = a - c2
        else:
            a = 1 - t*t*v*v
            b = a - t*t*c2
        log_signal = 2 * math.log(b) - math.log(a)
        log_vac = math.log1p(-t*t)
        direct = logdet(base + t * coeff) - n * math.log(a)
        jensen = lg + w * log_signal + (k - w) * log_vac
        require(direct >= jensen - TOL, f"compression failure at t={t}")
    return w, lg


def experiment(kind, rng):
    count = tests = 0
    for n in (1, 2, 3):
        for vac in (0, 1, 2):
            full = covariance(kind, n, vac, float(ETA[kind]))
            d = n + vac
            for tag, s in frames(kind, n, vac, rng):
                form = modes(d, J) if kind == BOSON else np.eye(2*d)
                match(s @ form @ s.T, form, "frame condition")
                transform = join(np.eye(2*n), s, np.eye(4*n))
                output = transform @ full @ transform.T
                for k in range(d + 1):
                    cut = 2 * (n + k)
                    left, right = output[:cut, :cut], output[cut:, cut:]
                    total = entropy(kind, left)
                    match(total, entropy(kind, right), "complement entropy")
                    excess = total - n * FLOOR[kind]
                    if k == 0 or k == d:
                        match(excess, SLACK[kind] * (n if k else 0), "endpoint")
                    if tag in ("identity", "vacua first"):
                        r = min(k, n) if tag == "identity" else max(0, k - vac)
                        match(excess, r * SLACK[kind], "unmixed split")
                    if k:
                        w, lg = compression(kind, left, s[:2*k], n)
                        tests += len(GRID)
                    else:
                        w, lg = 0.0, 0.0
                    bound = w * SLACK[kind] + lg / 2
                    require(excess >= -TOL and excess >= bound - TOL,
                            f"{kind} entropy failure, n={n}, vac={vac}, k={k}, {tag}")
                    count += 1
    print(f"{kind}  floor {FLOOR[kind]:.10f}  all-R slack {SLACK[kind]:.10f}")
    print(f"  {count} splits, {tests} logdet tests, weighted deficit <= {TOL:.0e}")


def controls(kind):
    # Jensen is pointwise. The sign of the vacuum-subtracted integrand is not.
    if kind == BOSON:
        ar = covariance(BOSON, 1, 0, float(ETA[BOSON]))[:4, :4]
        for t, expected in [(0.0, -1), (0.99, 1)]:
            value = (logdet(ar + 1j * t * modes(2, J))
                     - math.log(25 - t*t) - math.log1p(-t*t))
            require(expected * value > 0.1, "missing integrand sign change")
        print("  vacuum-subtracted logdet changes sign")
    # On the far side of the chosen transmissivity the all-R split breaks the floor.
    for eta in (float(ETA[kind]) + 0.0001, 1.0):
        full = covariance(kind, 1, 0, eta)
        total = entropy(kind, full[:4, :4])
        require(total < FLOOR[kind] - 1e-5, "missed control below the floor")
        if eta == 1.0:
            match(total, 0.0, "pure input and reference")
        print(f"  control eta={eta:.10f}  excess {total - FLOOR[kind]:.10f}")


def main():
    exact_checks()
    rng = np.random.default_rng(SEED)
    for kind in (BOSON, FERMION):
        experiment(kind, rng)
        controls(kind)
    print("PASS")


if __name__ == "__main__":
    main()
