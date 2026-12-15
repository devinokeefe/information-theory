"""Reproduce spectrum, rank and product-operator checks with Python and NumPy."""

import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

from dataclasses import dataclass
from fractions import Fraction as F
from functools import reduce
from math import prod

import numpy as np


SEED = 6279541
TOL = 2e-11  # Absolute error on unit Frobenius norm inputs.


@dataclass(frozen=True)
class Case:
    dims: tuple
    rank: int
    weights: tuple = ()  # Empty selects the unnormalized homogeneous statement.

    def __post_init__(self):
        if not 1 <= self.rank <= prod(self.dims) or min(self.dims) < 2:
            raise ValueError(self)
        if self.weights:
            if self.rank < 2 or len(self.dims) != len(self.weights):
                raise ValueError(self)
            if min(self.weights) < 0 or max(self.weights) > 1 / self.rank:
                raise ValueError(self)
            if sum(t > 1/d for t, d in zip(self.weights, self.dims)) > 2:
                raise ValueError(self)
        elif len(set(self.dims)) != 1 or self.rank > self.dims[0]:
            raise ValueError(self)

    @property
    def t(self):
        return self.weights or tuple(1 / d for d in self.dims)

    def apply(self, x):
        """Apply each local factor by subtracting a partial trace on the diagonal."""
        y = x.copy().reshape(self.dims * 2)
        n = len(self.dims)
        for i, (d, t) in enumerate(zip(self.dims, self.t)):
            block = np.moveaxis(y, (i, n + i), (0, 1))
            idx = np.arange(d)
            block[idx, idx] -= t * block.trace(axis1=0, axis2=1)
        if self.weights:
            y /= prod(1 - t for t in self.t)
        return y.reshape(x.shape)

    def dense(self, x):
        """Independent small-system check, with interleaved A_i B_i indices."""
        op = np.ones((1, 1))
        for d, t in zip(self.dims, self.t):
            omega = np.eye(d).ravel()
            factor = np.eye(d*d) - t * np.outer(omega, omega)
            op = np.kron(op, factor / (1-t) if self.weights else factor)
        n = len(self.dims)
        axes = np.arange(2*n).reshape(2, n).T.ravel()
        v = x.reshape(self.dims * 2).transpose(axes).ravel()
        return np.vdot(v, op @ v)


def check(ok, *context):
    if not ok:
        raise ArithmeticError(*context)


def exact_margin(dims, t, a):
    """Integer Gram matrix X = A A*, so the singular-value sum is tr(X)."""
    x = a @ a.T
    norm2 = (x*x).sum()
    value = F(0)
    for mask in range(1 << len(dims)):
        z = x.reshape(dims * 2)
        coefficient = F(1)
        for i in reversed(range(len(dims))):
            if mask >> i & 1:
                z = np.trace(z, axis1=i, axis2=i + z.ndim//2)
                coefficient *= -t[i]
        value += coefficient * int(np.sum(z*z))
    if t == tuple(F(1, d) for d in dims) and len(set(dims)) == 1:
        rhs = (1-t[0]) ** (len(dims)-1) * (norm2 - t[0] * x.trace()**2)
    else:
        value /= prod(1-u for u in t)
        rhs = norm2 - max(u/(1-u) for u in t) * (x.trace()**2 - norm2)
    return (value - rhs) / norm2


def exact_tests():
    cases = [
        ((2, 2, 2), 1, (F(1, 2),)*3),
        ((2, 2, 2), 2, (F(1, 2),)*3),
        ((3, 3), 2, (F(1, 3),)*2),
        ((4, 4, 4), 3, (F(1, 4),)*3),
        ((5, 5), 2, (F(1, 5),)*2),
        ((3, 4, 2), 2, (F(1, 2),)*3),
        ((2, 4, 5), 3, (F(1, 3),)*3),
    ]
    gaps, zeros = [], 0
    for dims, r, t in cases:
        for host, d in enumerate(dims):
            if d < r or t[host] != max(t):
                continue
            factors = [np.arange(1, m+1, dtype=object)[:, None] for m in dims]
            for shift in (0, 1):
                factors[host] = np.eye(d, r, dtype=object) + shift
                a = reduce(np.kron, factors)
                if shift == 0:
                    # Equal nonzero singular values attain the rank bound.
                    gram = a.T @ a
                    check(gram.trace()**2 == r * (gram*gram).sum(), dims, host)
                gap = exact_margin(dims, t, a)
                check(gap == 0, dims, host, shift, gap)
                zeros += 1
            for scale in (1, 10**12):
                b = a * scale
                b[0, 0] += 1
                gap = exact_margin(dims, t, b)
                check(gap > 0, dims, host, scale, gap)
                gaps.append(gap)
    print(f"exact: {zeros} zero, {len(gaps)} strict, least positive {min(gaps)}")


def frames(rng, m, r):
    z = rng.standard_normal((m, r)) + 1j*rng.standard_normal((m, r))
    q, upper = np.linalg.qr(z)
    return q * np.sign(upper.diagonal().real)


def polar(a):
    u, _, vh = np.linalg.svd(a, full_matrices=False)
    return u @ vh


def descend(case, u, s, v):
    """Reduce the expectation at fixed singular values using tangent gradients."""
    def tangent(q, g):
        a = q.conj().T @ g
        return g - q @ ((a + a.conj().T)/2)

    step = 1.
    x = (u*s) @ v.conj().T
    y = case.apply(x)
    start = value = np.vdot(x, y).real
    for _ in range(80):
        a = tangent(u, (y @ v)*s)
        b = tangent(v, (y.conj().T @ u)*s)
        for _ in range(16):
            left, right = polar(u - step*a), polar(v - step*b)
            z = (left*s) @ right.conj().T
            w = case.apply(z)
            candidate = np.vdot(z, w).real
            if candidate < value:
                u, v, y, value = left, right, w, candidate
                step *= 1.2
                break
            step /= 2
        else:
            break
    check(value <= start, case, start, value)
    return u, v


def defects(x, dims, total):
    """Measure failure of phase positivity and purity outside one slot."""
    phase = 1 - abs(np.trace(x))/total
    impurity = []
    for i, d in enumerate(dims):
        a = np.moveaxis(x.reshape(dims * 2), i, 0).reshape(d, -1)
        impurity.append(1 - np.linalg.eigvalsh(a @ a.conj().T)[-1])
    return float(phase), float(sum(impurity) - max(impurity))


class Trial:
    def __init__(self):
        self.results = {}
        self.cross = []
        self.rank_gaps = []
        self.rank_two = []
        self.witness = []
        self.near = []

    def test(self, case, label, u, s, v, *, tight=False, strict=False, flat=False):
        x = (u*s) @ v.conj().T
        n2 = np.vdot(x, x).real
        singular = np.linalg.svd(x, compute_uv=False)
        r = case.rank
        check(abs(n2 - 1) < TOL and singular[r-1] > TOL, case, label, n2)
        check(np.linalg.norm(singular[r:]) < TOL, case, label, singular[r:])
        check(np.max(abs(singular[:r] - np.sort(s)[::-1])) < TOL, case, label)
        total = singular[:r].sum()
        y = case.apply(x)
        expectation = np.vdot(x, y)
        check(abs(expectation.imag) < TOL, case, label, expectation)
        if len(x) <= 12:
            err = abs(expectation - case.dense(x))
            check(err < TOL, case, label, err)
            self.cross.append(err)
        if case.weights:
            h = max(t/(1-t) for t in case.t)
            bound = n2 - h * (total**2 - n2)
            mode = "product"
        else:
            d, n = case.dims[0], len(case.dims)
            p = (1 - 1/d)**(n-1)
            bound = p * (n2 - total**2/d)
            mode = "uniform"
            check(abs(np.vdot(y, y) - expectation) < TOL, case, label)
            for cutoff in range(r, d+1):
                g = expectation.real/n2 - (1 - cutoff/d)*p
                check(g >= -TOL, case, label, cutoff, g)
                self.rank_gaps.append(g)
                if cutoff == 2:
                    self.rank_two.append(g)
                if flat and cutoff == r:
                    check(abs(g) < TOL, case, label, cutoff, g)
        gap = float(expectation.real - bound)
        check(gap >= -TOL, case, label, gap)
        if tight:
            check(abs(gap) < TOL, case, label, gap)
            self.witness.append(abs(gap))
        if strict:
            check(gap > TOL, case, label, gap)
        if not case.weights and r < case.dims[0]:
            a, b = defects(x/np.sqrt(n2), case.dims, total/np.sqrt(n2))
            if tight:
                check(max(abs(a), abs(b)) < TOL, case, label, a, b)
            if strict:
                check(max(a, b) > TOL, case, label, a, b)
            if label == "search" and gap <= TOL:
                self.near.append((a, b))
        self.results.setdefault((mode, label), []).append(gap)
        return gap

    def summarize(self):
        print(f"seed {SEED}, tolerance {TOL:g}")
        print("problem   sample        count    minimum   within tol    min > tol")
        for (mode, label), gaps in sorted(self.results.items()):
            pos = [g for g in gaps if g > TOL]
            best = f"{min(pos):.4e}" if pos else "         -"
            print(f"{mode:9} {label:12} {len(gaps):5} {min(gaps):12.4e}"
                  f" {len(gaps)-len(pos):9}   {best:>11}")
        print(f"rank bounds: {len(self.rank_gaps)}, minimum {min(self.rank_gaps):.4e}")
        print(f"rank at most two: {len(self.rank_two)}, minimum {min(self.rank_two):.4e}")
        print(f"tight cases: {len(self.witness)}, max error {max(self.witness):.4e}")
        print(f"dense checks: {len(self.cross)}, max error {max(self.cross):.4e}")
        phase, spectators = np.abs(self.near).max(axis=0)
        print(f"near minima with r < d: {len(self.near)}, max phase defect {phase:.4e},"
              f" max spectator defect {spectators:.4e}")


def families():
    for d, nmax in ((2, 5), (3, 4), (4, 3), (5, 3), (8, 2)):
        for n in range(1, nmax+1):
            for r in range(1, d+1):
                yield Case((d,)*n, r)
    for r in (2, 5, 10, 11):
        yield Case((11, 11), r)
    for dims, r, t in [
        ((2, 3), 2, (1/2, 1/2)),
        ((3, 4), 2, (1/2, 1/2)),
        ((4, 3, 2), 2, (1/2, .49, .4)),
        ((3, 4, 2), 2, (1/3, 1/2, 0)),
        ((2, 3, 4), 2, (1/2, 1/2, 1/4)),
        ((2, 4, 5), 3, (1/3,)*3),
        ((3, 5, 7), 3, (1/3, .31, .32)),
        ((2, 2), 3, (1/3, .29)),
        ((2, 2, 3), 4, (.25, .25, .23)),
        ((2, 3), 3, (1/3, .2)),
        ((2, 2), 4, (.25, .25)),
        ((3, 4), 2, (0, 0)),
        ((2, 2, 3, 4), 2, (.5,)*4),
        ((2, 2, 2, 3, 4), 2, (.5,)*5),
        ((2, 3, 4, 5), 3, (1/3, 1/3, .332, 1/3)),
        ((2, 4, 6), 4, (0, .25, .25)),
        ((3, 5, 6), 4, (.25,)*3),
        ((5, 8), 3, (.26, 1/3)),
        ((3, 5), 2, (1/3 + 1e-12, .2 + 1e-12)),
        ((2, 3, 3, 3), 2, (.2, 1/3, .33, .32)),
        ((2, 2, 2), 2, (.5-1e-12, 1e-14, .0001)),
        ((2, 2), 2, (.1, .2)),
        ((11, 13), 2, (.5, .5)),
        ((9, 10), 3, (1/3, 1/3)),
        ((2, 7, 8), 2, (.5,)*3),
        ((5, 6), 2, (.5, .5-1e-7)),
    ]:
        yield Case(dims, r, t)


def run():
    exact_tests()
    rng = np.random.default_rng(SEED)
    trial = Trial()
    for case in families():
        dims, r = case.dims, case.rank
        m = prod(dims)
        flat = np.full(r, 1/np.sqrt(r))
        skew = np.geomspace(1., .17, r)
        skew /= np.linalg.norm(skew)
        steep = np.geomspace(1., 1e-8, r)
        steep /= np.linalg.norm(steep)
        for host, d in enumerate(dims):
            if d < r:
                continue
            if case.t[host] < max(case.t):
                local = [np.eye(a, r if i == host else 1) for i, a in enumerate(dims)]
                u = reduce(np.kron, local).astype(complex)
                g = trial.test(case, "off-max", u, flat, u, strict=True)
                h = [t/(1-t) for t in case.t]
                check(abs(g - (r-1)*(max(h) - h[host])) < TOL, case, g)
                continue
            local = [frames(rng, a, r if i == host else 1) for i, a in enumerate(dims)]
            u = reduce(np.kron, local)
            for s in ((flat,) if r == 1 else (flat, skew, steep)):
                trial.test(case, "witness", u, s, np.exp(.7j)*u,
                           tight=True, flat=s is flat)
            if not case.weights and r < d:
                # Rotate one right singular vector out of the left support.
                q = frames(rng, m, 1).ravel()
                q -= u @ (u.conj().T @ q)
                q /= np.linalg.norm(q)
                for angle in (1e-3, .7):
                    v = u.copy()
                    v[:, 0] = np.cos(angle)*v[:, 0] + np.sin(angle)*q
                    trial.test(case, "rotation", u, skew, v, strict=True)
                if r >= 2:
                    v = u.copy()
                    v[:, 0] *= np.exp(.15j)
                    trial.test(case, "phase", u, skew, v, strict=True)
        if not case.weights and len(dims) >= 2:
            d = dims[0]
            u = np.eye(m, dtype=complex)[:, np.arange(r)*(m//d)]
            if r < d:
                # A positive matrix with support entangled across all slots.
                u[[0, -1], 0] = np.array([1, 1j])/np.sqrt(2)
                trial.test(case, "entangled", u, skew, u, strict=True)
            else:
                # I on the first slot kills the projection at r=d.
                # Orthogonal spectator states give a traceless minimizer.
                trial.test(case, "boundary", u, flat, np.roll(u, 1, axis=0),
                           tight=True, flat=True)
        for i in range(6):
            u, v = frames(rng, m, r), frames(rng, m, r)
            s = np.exp(rng.uniform(-4, 0, r))
            s /= np.linalg.norm(s)
            trial.test(case, "complex", u, s, v)
            trial.test(case, "positive", u, s, u)
            if i < 2:
                s = (flat, skew)[i]
                a, b = descend(case, u, s, v)
                trial.test(case, "search", a, s, b)
    trial.summarize()
    print("PASS")


if __name__ == "__main__":
    run()
