"""Finite evaluations of the tensor and tracial positive squares."""

from itertools import product

import numpy as np


TOL = 3e-11
rng = np.random.default_rng(72519)


def adj(x):
    return x.conj().swapaxes(-1, -2)


def close(x, y):
    assert np.max(np.abs(x-y)) < TOL


def leq(x, y):
    close(y-x, adj(y-x))
    assert np.linalg.eigvalsh(y-x)[0] >= -TOL


def square(x):
    return adj(x) @ x


def unitary(d):
    z = rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d))
    return np.linalg.qr(z)[0]


def effects(d, length, sharp):
    eye = np.eye(d)
    basis = unitary(d)
    pvm = [basis[:, j::length] @ adj(basis[:, j::length]) for j in range(length)]
    out, k = [], eye
    for j in range(length-1):
        u = 2*pvm[j]-eye if sharp else unitary(d)
        out.append(square((eye+u) @ k/2))
        k = (eye-u) @ k/2
    out.append(square(k))
    close(sum(out), eye)
    for j, e in enumerate(out):
        leq(0, e)
        if sharp:
            close(e, pvm[j])
    return out


def polar(x):
    # Reduced SVD extends the polar factor even if x has a kernel.
    left, s, right = np.linalg.svd(x, full_matrices=False)
    return left @ right, (adj(right)*s) @ right


def combine(x, y):
    eye = np.eye(len(x))
    column, modulus = polar(np.vstack([x, y]))
    close(square(column), eye)
    a, b = np.vsplit(column, 2)
    u, c = polar(a)
    v, s = polar(b)
    close(c @ s, s @ c)
    w = c + 1j*s
    close(square(w), eye)
    z = w @ w
    first = (eye+z) @ adj(u)/2
    second = (eye-z) @ adj(-1j*v)/2
    close(first @ adj(first) + second @ adj(second), eye)
    out = first @ x + second @ y
    close(out, w @ modulus)
    close(square(out), square(x) + square(y))
    wrong = square(first @ x - second @ y)
    return out, np.linalg.norm(wrong-square(out))


def games():
    gap = phase_gap = 0
    entries = cases = 0
    for d, length, sharp in product([2, 3, 5], range(1, 6), [False, True]):
        m = 3
        measurements = [effects(d, length, sharp) for _ in range(m)]
        tensor = np.zeros((d*d, d*d), complex)
        score, column = 0, []
        for x, y in product(range(m), repeat=2):
            all_squares = np.zeros((d, d), complex)
            for j, k in product(range(length), repeat=2):
                e, f = measurements[x][j], measurements[y][k]
                b = f @ e
                all_squares += square(b)
                low = np.trace(square(b)).real/d
                middle = np.trace(e @ f @ e).real/d
                high = np.trace(b).real/d
                assert -TOL <= low <= middle+TOL <= high+2*TOL
                if sharp:
                    close(low, high)
                gap = max(gap, high-low)
                entries += 1
                if (x == y and j == k) or (x != y and (j+k+x+y) % 3 == 1):
                    column.append(b/m)
                    tensor += np.kron(e, f.T)/m**2
                    score += high/m**2
            leq(all_squares, np.eye(d))
        leq(0, tensor)
        leq(tensor, np.eye(d*d))
        trace_vector = np.eye(d).ravel()/np.sqrt(d)
        close(trace_vector @ tensor @ trace_vector, score)
        h = sum(map(square, column))
        leq(h, np.eye(d))
        assert np.trace(h).real/d <= score + TOL
        if sharp:
            close(np.trace(h)/d, score)
        total = column[0]
        for entry in column[1:]:
            total, err = combine(total, entry)
            phase_gap = max(phase_gap, err)
        close(square(total), h)
        cases += 1
    assert gap > 1e-4 and phase_gap > 1e-4
    zero = np.zeros((3, 3))
    close(combine(zero, zero)[0], zero)
    close(square(combine(np.diag([1, 0, 0]), zero)[0]), np.diag([1, 0, 0]))
    print(f"{entries} trace comparisons and {cases} tensor and single-square evaluations")


def simultaneous(s, k):
    # Conjugating a diagonal block matrix by the forward shift rolls its blocks.
    m, d = len(s), len(s[0])
    n = 2**(2*m+1)
    slots = [2**j for j in range(2*m)]
    assert len({(a-b) % n for a, b in product(slots, repeat=2) if a != b}) == 2*m*(2*m-1)
    eye = np.eye(k*d)
    block = np.tile(eye.astype(complex), (n, 1, 1))
    out = []
    for j, unit in enumerate(s):
        a, b = slots[2*j:2*j+2]
        for l in range(k):
            window = slice(l*d, (l+1)*d)
            block[a, window, window] = np.linalg.matrix_power(unit, l)
        block[b] = np.kron(np.roll(np.eye(k), 1, axis=0), np.eye(d))
    for j, unit in enumerate(s):
        a, b = slots[2*j:2*j+2]
        rolled = np.roll(block, a-b, axis=0)
        commutator = block @ rolled @ adj(block) @ adj(rolled)
        close(np.delete(commutator, a, axis=0), eye)
        value = np.tile(eye.astype(complex), (n, 1, 1))
        for l in range(n):
            value = value @ np.roll(commutator, l, axis=0)
        expected = np.kron(np.eye(k), unit)
        expected[:d, :d] = np.linalg.matrix_power(unit, 1-k)
        close(value, expected)
        out.append(value[0])
    return out


def words():
    d = 2
    reflections = []
    for _ in range(3):
        u = unitary(d)
        reflections.append(u @ np.diag([1, -1]) @ adj(u))
    for unit, value in zip(reflections, simultaneous(reflections, 2)):
        close(value, np.kron(np.eye(2), unit))
    s = [unitary(d) for _ in range(3)]
    count = 0
    for k in [3, 5]:
        transformed = simultaneous(s, k)
        letters = s + list(map(adj, s))
        larger = transformed + list(map(adj, transformed))
        for length in range(1, 5):
            for word in product(range(6), repeat=length):
                x, y = np.eye(d), np.eye(d*k)
                for j in word:
                    x, y = x @ letters[j], y @ larger[j]
                assert abs(np.trace(x)/d-np.trace(y)/(k*d)) <= 2/k+TOL
                count += 1

    # With separate exceptional blocks, even a word of length two can lose 4/k.
    k = 5
    scalar = np.exp(1j*np.pi/k)
    diagonal = np.full(k, scalar)
    diagonal[0] = scalar**(1-k)
    assert abs(1-np.vdot(diagonal, np.roll(diagonal, 1))/k) > 2/k+1e-4

    # Row-major vectorization sends right multiplication by U* to I tensor conjugate(U).
    x = unitary(d)
    target = (x @ adj(s[0] @ s[1])).ravel()
    good = np.kron(np.eye(d), s[0].conj()) @ np.kron(np.eye(d), s[1].conj())
    bad = np.kron(np.eye(d), s[0].T) @ np.kron(np.eye(d), s[1].T)
    close(good @ x.ravel(), target)
    assert np.linalg.norm(bad @ x.ravel()-target) > 1e-4
    print(f"3 simultaneous reflections and {count} mixed word moments checked")


if __name__ == "__main__":
    games()
    words()
    print("Negative controls detected strict trace loss for effects and a wrong row phase")
    print("Separate exceptional blocks and omitted right adjoints changed the word tests")
    print("PASS (absolute tolerance 3e-11, negative-control gap above 1e-4)")
