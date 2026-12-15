"""Finite checks of the fixed 2 by 6 input channel. Run with Python 3 and NumPy."""

import math
import os
from collections import defaultdict
from functools import lru_cache
from itertools import product

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def h(x):
    if x in (0, 1):
        return 0.
    assert 0 < x < 1
    return -x * math.log2(x) - (1-x) * math.log2(1-x)


A = 49/50
T = 1/2
THETA = math.atan(1/8)
H = h(1/65)
C = T + (1-T) * h(A)
LOSS = T + (1-T) * (1-A) * math.log2(A/(1-A))
KAPPA = 2*T*(1-T)*(1-A)**2 / math.log(2)
TOL = 3e-12


def kraus():
    """Label -> (Gaussian-integer numerator, squared denominator).

    Indices of the input basis are (A, Y, D), in that order. Each label has
    its own 2-dimensional sector at the receiver and one environment basis state.
    """
    mats = {}
    for x, y in product(range(2), repeat=2):
        for branch, u, e in ([("gate", r, 0) for r in range(2)] +
                             [("cal", j, s) for j in range(2) for s in (-1, 1)]):
            q = np.zeros((2, 12), dtype=complex)
            for a, v, d in product(range(2), range(2), range(3)):
                j = 6*a + 3*v + d
                sign = (-1)**(x*a + y*v)
                if branch == "gate":
                    if u == 0 and d < 2:
                        q[d, j] = sign
                    if u == 1 and d == 2:
                        q[0, j] = sign * (8 + 1j * (-1)**(a+v))
                elif d < 2:
                    q[d, j] = sign * (7 if d == u else 1)
                else:
                    q[u, j] = sign * e * 5
            den = (8, 520)[u] if branch == "gate" else 800
            mats[(branch, x, y, u, e)] = (q, den)
    return mats


def check_instrument(mats):
    """Exact completeness by integer products. Verify the five twirl actions."""
    assert len(mats) == 24
    scale = math.lcm(*(den for _, den in mats.values()))
    real = np.zeros((12, 12), dtype=np.int64)
    imag = np.zeros_like(real)
    for q, den in mats.values():
        x, y = q.real.astype(np.int64), q.imag.astype(np.int64)
        assert np.array_equal(q, x + 1j*y) and np.max(np.abs(q)) < 9
        real += (scale // den) * (x.T @ x + y.T @ y)
        imag += (scale // den) * (x.T @ y - y.T @ x)
    assert scale == 10400 and np.array_equal(real, scale*np.eye(12))
    assert not imag.any()
    # Signed permutations only. All intermediates below are exact integers.
    i, z, x = np.eye(2), np.diag([1, -1]), np.eye(2)[::-1]
    ix = np.eye(3)[[1, 0, 2]]
    inputs = [np.kron(z, np.eye(6)), np.kron(i, np.kron(z, np.eye(3)))]
    inputs += [np.kron(np.eye(4), d)
               for d in (np.diag([1, 1, -1]), ix, np.diag([1, -1, 1]))]
    for label, (q, den) in mats.items():
        br, j, l, u, e = label
        flip = br == "cal"
        actions = [
            ((br, 1-j, l, u, e), i),
            ((br, j, 1-l, u, e), i),
            ((br, j, l, u, -e), -i if br == "gate" and u else i),
            ((br, j, l, 1-u if flip else u, e), x if flip or u == 0 else i),
            ((br, j, l, u, e*(-1)**u), z if flip or u == 0 else i),
        ]
        for op, (target, out) in zip(inputs, actions):
            mat, target_den = mats[target]
            assert target_den == den and np.array_equal(q @ op, out @ mat)
    print(f"Exact normalization: {len(mats)} labels, Choi denominator divides {scale}")
    print(f"Exact covariance: {len(inputs)*len(mats)} matrix identities")


def full_blocks(mats, k):
    """All one- or two-use operators, indexed by (event, payload, A, C)."""
    q = np.array([num/math.sqrt(d) for num, d in mats.values()])
    if k == 1:
        return q.reshape(24, 2, 2, 6)
    assert k == 2
    block = np.array([np.kron(q0, q1) for q0 in q for q1 in q])
    return block.reshape(-1, 4, 2, 6, 2, 6).transpose(0, 1, 2, 4, 3, 5).reshape(-1, 4, 4, 36)


def entropies(ops, first, second):
    """Direct contraction with independent sender purification matrices."""
    psi = np.einsum("ebac,ra,sc->ebrs", ops, first, second, optimize=True)
    assert abs(np.vdot(psi, psi) - 1) < TOL
    values = []
    for side in (2, 3, 1):
        mat = np.swapaxes(psi, 1, side).reshape(len(psi), psi.shape[side], -1)
        p = np.linalg.svd(mat, compute_uv=False)**2
        total = p.sum(axis=1, keepdims=True)
        log = np.log2(p, where=p > 0, out=np.zeros_like(p))
        logtot = np.log2(total, where=total > 0, out=np.zeros_like(total))
        values.append(float(np.sum(p * (logtot-log))))
    f, g, s = values
    assert min(values) >= -TOL and f + g >= s-TOL
    return np.array(values)


def words(k):
    return product(range(2), repeat=k)


def y_tags(word):
    return tuple(i//3 for i in word), tuple(int(i % 3 == 2) for i in word)


def reduce_input(first, second, k):
    """Compute the diagonal marginal laws and their copy purifications."""
    p = dict(zip(words(k), (abs(first)**2).sum(axis=0)))
    keys = [y_tags(w) for w in product(range(6), repeat=k)]
    q = defaultdict(float)
    for key, prob in zip(keys, (abs(second)**2).sum(axis=0)):
        q[key] += prob
    first_diag = np.diag(np.sqrt(list(p.values())))
    second_diag = np.diag([math.sqrt(q[y, r] / 2**r.count(0)) for y, r in keys])
    return p, q, first_diag, second_diag


@lru_cache(maxsize=None)
def z_law(tags):
    """Distribution on the calibration bits for a given calibration tag word."""
    v = np.array([1.])
    for r in tags:
        v = np.kron(v, [0, 1] if r else [1-A, A])
    return v


def formulas(p, q):
    """Enumerate public data and conditional classical laws, independent of ops."""
    k = len(next(iter(p)))
    assert abs(sum(p.values()) - 1) < TOL and abs(sum(q.values()) - 1) < TOL
    x_sign = 1 - 2*np.array(list(p))
    p_root = np.sqrt(list(p.values()))
    pairs = np.zeros((k, k))
    for (_, r), prob in q.items():
        pairs += prob * np.outer(r, r)
    P = float(np.trace(pairs))
    f = delta = 0.
    for flag in words(k):
        gate = [i for i in range(k) if flag[i]]
        cal = [i for i in range(k) if not flag[i]]
        reference = z_law((0,)*len(cal))
        groups = defaultdict(list)
        for (y, r), prob in q.items():
            if prob:
                groups[tuple(i for i in gate if r[i])].append((y, r, prob))
        for active, items in groups.items():
            mass = sum(prob for _, _, prob in items)
            weight = mass / (2**k)
            y_law = defaultdict(float)
            z = np.zeros_like(reference)
            for y, r, prob in items:
                y_law[y] += prob/mass
                z += (prob/mass)*z_law(tuple(r[i] for i in cal))
            use = z > 0
            delta += weight * (z[use] @ np.log2(z[use] / reference[use]))
            if active:
                y_sign = 1 - 2*np.array(list(y_law))
                phase = x_sign[:, active] @ y_sign[:, active].T
                mat = np.outer(p_root, np.sqrt(list(y_law.values()))) * np.exp(1j*THETA*phase)
                eigen = np.linalg.svd(mat, compute_uv=False)**2
                eigen = eigen[eigen > 0]
                f -= weight * (eigen @ np.log2(eigen))
    assert delta >= -TOL
    assert f <= T*P + TOL
    assert f <= T*H*P + 2*T*T*np.triu(pairs, 1).sum() + TOL
    for i in range(k):
        if pairs[i, i] > 0:
            for j in range(k):
                if i != j:
                    assert delta >= KAPPA * pairs[i, j]**2 / pairs[i, i] - TOL
    return f, k*C - LOSS*P - delta, P, delta


def check_direct(mats):
    rng = np.random.default_rng(4141)

    def root(rows, cols):
        mat = rng.normal(size=(rows, cols)) + 1j*rng.normal(size=(rows, cols))
        return mat / np.linalg.norm(mat)

    count = 0
    for k in (1, 2):
        ops = full_blocks(mats, k)
        for r, s in ((1, 1), (1, 2), (2, 1), (2, 3), (2**k, 6**k)):
            first, second = root(r, 2**k), root(s, 6**k)
            p, q, reduced_a, reduced_c = reduce_input(first, second, k)
            old = entropies(ops, first, second)
            new = entropies(ops, reduced_a, reduced_c)
            assert np.all(new >= old - TOL)
            f, total, _, _ = formulas(p, q)
            assert max(abs(f-new[0]), abs(total-new[2])) < TOL
            count += 1
        # Two extreme inputs, for which one of the bounds vanishes.
        for tag in (0, 1):
            a = np.eye(2**k)[[0, -1]] / math.sqrt(2)
            idx = [j for j, w in enumerate(product(range(6), repeat=k))
                   if y_tags(w)[1] == (tag,)*k and len(set(y_tags(w)[0])) == 1]
            c = np.eye(6**k)[idx] / math.sqrt(len(idx))
            f, g, total = entropies(ops, a, c)
            if tag == 0:
                assert abs(f) < TOL and abs(g-k*C) < TOL and abs(total-k*C) < TOL
            else:
                assert abs(f-g) < TOL and abs(f-witness(k)) < TOL and abs(total) < TOL
    print(f"Direct contractions: {count} twirls, {count} formula comparisons, 4 tag extremes")
    print(f"Absolute tolerance: {TOL:g} bits")


def witness(k):
    return math.fsum(math.comb(k, m)*h(math.sin(m*THETA)**2)
                     for m in range(k+1)) / (2**k)


def check_witness():
    # Exact rational sign and lower bound for the trigonometric moment.
    x, y = 1, 0
    for _ in range(16):
        x, y = 8*x-y, x+8*y
    assert x < 0 and x*x + y*y == 65**16
    lower = (1 - (63**8*x) / 65**16) / 2
    f = witness(8)
    assert f >= lower > .5 > 32/65 > 4*H
    print(f"Eight uses: f={f:.10f}, moment bound={lower:.10f}, 4h={4*H:.10f}")
    print(f"Endpoint: c={C:.10f}, lambda={LOSS:.10f}")
    print(f"One-use slope upper bound {T*H/LOSS:.10f}, full slope lower bound {f/(8*LOSS):.10f}")


def dilute(p, q, d):
    def repeat(word):
        return tuple(x for x in word for _ in range(d))

    new_p = {repeat(x): prob for x, prob in p.items()}
    new_q = defaultdict(float)
    for (y, r), prob in q.items():
        for choice in product(range(d), repeat=len(r)):
            tags = tuple(int(bit and choice[j] == m)
                         for j, bit in enumerate(r) for m in range(d))
            new_q[repeat(y), tags] += prob / (d**len(r))
    return new_p, new_q


def check_dilution():
    p = dict(zip(words(2), [.4, .1, .05, .45]))
    # Y and r are dependent, and the tags are correlated between slots.
    weights = np.array([[9, 1, 2, 10], [1, 2, 3, 1], [3, 1, 7, 1], [6, 2, 1, 14]])
    q = dict(zip(product(words(2), words(2)), weights.ravel()/weights.sum()))
    f0, _, p0, delta0 = formulas(p, q)
    print("Two original slots, all gate patterns and calibration outputs")
    print(" d         P             f         Delta      upper bound")
    for d in range(1, 6):
        f, _, P, delta = formulas(*dilute(p, q, d))
        reciprocal = sum(math.comb(d, m)/m for m in range(1, d+1)) / (2**d)
        upper = 2*(1-A)/(A*math.log(2))*reciprocal
        assert abs(P-p0) < TOL and f >= f0-TOL and delta <= upper + TOL
        print(f"{d:2d}  {P:.10f}  {f:.10f}  {delta:.10f}  {upper:.10f}")
    assert delta < delta0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so checks are enabled.")
    instrument = kraus()
    check_instrument(instrument)
    check_direct(instrument)
    check_witness()
    check_dilution()
