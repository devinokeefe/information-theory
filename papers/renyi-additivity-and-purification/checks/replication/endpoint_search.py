"""Unrestricted one-copy flag blocks, plus dense complex endpoint checks."""

from math import pi
import numpy as np
from scipy.optimize import minimize

from endpoint_exact import BIG, Z, QMINUS, A, B, BLOCKS, label

L, z, q = map(float, (BIG, Z, QMINUS))
ROOT_L = np.sqrt(L)
LABELS = np.array([[label(i, j) for j in range(9)] for i in range(9)])
PLUS, MINUS, Z01 = [np.where(LABELS == k) for k in [0, 1, 3]]
EDGES = []
for i, j in zip(*np.where(np.isin(LABELS, [2, 4, 5, 6]))):
    u, v, _ = BLOCKS[LABELS[i, j]][0][1][0]
    EDGES.append((2*i + u, 2*j + v))
EA, EB = np.array(EDGES).T
TRACIAL_SMALL = 1 + q/2 + 2*z


def parts(w):
    """w[...,0:36] gives diagonal amplitudes, the rest gives coherences."""
    x0, y0, u, v = np.split(w, 4, axis=-1)
    x = 1 + x0/ROOT_L
    y = 1 + y0/ROOT_L
    x = x / np.sqrt((x*x).sum(axis=-1, keepdims=True))
    y = y / np.sqrt((y*y).sum(axis=-1, keepdims=True))
    # Parameterize the entire closed complex unit disk (r,s).
    r = np.sin(u)
    s = np.cos(u) * np.sin(v)
    residual = (np.cos(u) * np.cos(v))**2
    return x, y, r, s, residual


def loss(w):
    """Tracial minus trial unnormalized root fidelity, avoiding O(1e9) cancellation."""
    x, y, r, s, residual = parts(w)
    # Degree two at every vertex: 2L - L*sum_e x_e y_e = L/2 sum_e (x_e-y_e)^2.
    cost = (L/2) * ((x[..., EA] - y[..., EB])**2).sum(axis=-1)
    i, j = Z01
    small = z * (x[..., 2*i]*y[..., 2*j+1]).sum(axis=-1)
    for sign, (i, j) in [(1, PLUS), (-1, MINUS)]:
        t0 = x[..., 2*i] * y[..., 2*j]
        t1 = x[..., 2*i+1] * y[..., 2*j+1]
        dot = r[..., i]*r[..., j+9] - s[..., i]*s[..., j+9]
        aa = (t0*t0 + t1*t1 + 2*sign*t0*t1*dot)/2
        if sign == 1:
            dd = (z * x[..., 2*i+1] * y[..., 2*j])**2
            det = dd * (t0*t0*residual[..., i] + t1*t1*residual[..., j+9])/2
            small = small + np.sqrt(aa + dd + 2*np.sqrt(det)).sum(axis=-1)
        else:
            small = small + q * np.sqrt(aa).sum(axis=-1)
    return cost + (TRACIAL_SMALL - small)


STEPPED = 1j * 1e-22 * np.eye(72)


def value_grad(w):
    # loss() uses analytic continuations of real formulas, no absolute values.
    values = loss(w[None, :] + STEPPED)
    return float(values[0].real), values.imag/1e-22


def dense_columns():
    # Z has one column per nonzero eigenvalue. Preserve local flag ordering.
    cols = []
    for i, j in np.ndindex(9, 9):
        for eig, ket in BLOCKS[LABELS[i, j]]:
            col = np.zeros((18, 18))
            for a, b, sign in ket:
                col[2*i+a, 2*j+b] = float(eig) * sign / np.sqrt(len(ket))
            cols.append(col.ravel())
    return np.array(cols)


def dense_value(cols, x, y):
    # x and y are local factors such that tr(xx*) = tr(yy*) = 1.
    matrix = cols @ np.kron(x, y)
    return np.linalg.svd(matrix, compute_uv=False).sum() / np.sqrt(18*float(B))


def local_factor(w):
    x, y, r, s, h = parts(w)
    result = []
    for side, amp in enumerate([x, y]):
        m = np.zeros((18, 18), complex)
        for i in range(9):
            a = 9*side + i
            m[2*i, 2*i] = amp[2*i]
            m[2*i+1, 2*i] = amp[2*i+1] * (r[a] - 1j*s[a])
            m[2*i+1, 2*i+1] = amp[2*i+1] * np.sqrt(h[a])
        result.append(m)
    return result


def pinched_factor(x):
    # Purification with independent auxiliary coordinates in distinct flags.
    rows = np.zeros((18, 18), complex)
    for i in range(9):
        ix = slice(2*i, 2*i+2)
        u, s, _ = np.linalg.svd(x[ix], full_matrices=False)
        rows[ix, 2*i:2*i+len(s)] = u*s
    return rows


def direct_checks(rng):
    cols = dense_columns()
    ref = float(A) / np.sqrt(18*float(B))
    diag = np.eye(18)/np.sqrt(18)
    assert abs(dense_value(cols, diag, diag)-ref) < 3e-15
    for scale in [0, 2, 5000, 10000]:
        w = np.r_[rng.uniform(-1, 1, 36)*scale, rng.uniform(-1.5, 1.5, 36)]
        root = dense_value(cols, *local_factor(w))
        assert abs(root - (ref - loss(w)/np.sqrt(18*float(B)))) < 3e-15
    gaps = []
    for rank in [1, 2, 5, 9, 18, 36]:
        for _ in range(4):
            shape = (2, 18, rank)
            x, y = rng.normal(size=shape) + 1j*rng.normal(size=shape)
            x, y = x/np.linalg.norm(x), y/np.linalg.norm(y)
            original = dense_value(cols, x, y)
            pinched = dense_value(cols, pinched_factor(x), pinched_factor(y))
            assert original <= pinched + 5e-15 and pinched <= ref + 5e-15
            gaps.append(ref**2-original**2)
    print(f"Dense complex pairs={len(gaps)}, min tracial minus sampled squared fidelity={min(gaps):.8g}")


def local_check():
    # Two null directions are from independent normalization of x and y.
    small = []
    for step in (1e-3, 1e-4):
        hess = np.stack([(value_grad(row)[1]-value_grad(-row)[1])/(2*step)
                         for row in step*np.eye(72)])
        assert np.max(abs(hess-hess.T)) < 1e-8
        spectrum = np.linalg.eigvalsh(hess)
        assert max(abs(spectrum[:2])) < 1e-8 and spectrum[2] > 1e-4
        small.append(spectrum[2])
    assert abs(small[0]-small[1]) < 2e-8
    print(f"Min nonzero tracial loss curvature in scaled coordinates: {small[-1]:.8g}")


def stress(rng, starts=96):
    bounds = [(1-ROOT_L, None)]*36 + [(-pi/2+1e-6, pi/2-1e-6)]*36
    values = []
    failed = 0
    for i in range(starts):
        scale = [0.01, 1., 30., 3000.][i % 4]
        start = np.r_[rng.uniform(-1, 1, 36)*scale, rng.uniform(-1.56, 1.56, 36)]
        if i < 3:
            direction = rng.normal(size=72)
            f, df = value_grad(start)
            h = 5e-5
            diff = (loss(start+h*direction)-loss(start-h*direction))/(2*h)
            assert abs(diff - df@direction) < 1e-6*(1+abs(diff))
            assert abs(f-loss(start)) < 1e-9
        opt = minimize(value_grad, start, jac=True, method="L-BFGS-B", bounds=bounds,
                       options={"gtol": 2e-10, "ftol": 1e-15, "maxiter": 800, "maxls": 50})
        failed += int(not opt.success)
        values.append(loss(opt.x))
    values = np.array(values)
    print(f"Block starts={starts}, optimizer status failures={failed}, "
          f"within 1e-9 unnormalized={sum(abs(values)<1e-9)}")
    print(f"Min/median/max unnormalized tracial minus fitted root: "
          f"{min(values):.5e}, {np.median(values):.5e}, {max(values):.5e}")
    assert abs(loss(np.zeros(72))) < 2e-15
    assert min(values) > -1e-10


def main():
    rng = np.random.default_rng(338784)
    direct_checks(rng)
    local_check()
    stress(rng)
    print("PASS. Multistart search cannot prove a one-copy maximum.")


if __name__ == "__main__":
    main()
