"""Integer single-factor certificates and a floating-point grouped search.

The eight inputs are three-qubit Gram matrices.  See CHECKS.md for the cube
argument and the distinction between a certificate and a search.
"""

import os
from functools import reduce
from itertools import product

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np

# Fixed numerators and trace denominators. The actual upper bound is
# numerator / (10**8 * trace * sqrt(8)).
CUTS = (
    (182, 37742839139),
    (77, 15297222565),
    (270, 42139223564),
    (450, 55112290651),
    (687, 70876904505),
    (1193, 124135070872),
    (7340, 1166647528979),
    (3261, 477899833772),
)
DENOM = 10**8
PAULI = (
    np.eye(2),
    np.array([[0, 1], [1, 0]]),
    np.array([[0, -1j], [1j, 0]]),
    np.diag([1, -1]),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def kron(matrices):
    return reduce(np.kron, matrices)


def adjoint(matrix):
    return matrix.conj().T


def inputs():
    """Generate Gaussian integer matrices. All entries are small exact integers."""
    rng = np.random.default_rng(70307)

    def gram_factor(rank):
        shape = 8, rank
        return rng.integers(-5, 6, shape) + 1j * rng.integers(-5, 6, shape)

    for rank in (1, 1, 2, 3, 5, 9):
        yield gram_factor(rank)
    near_ghz = gram_factor(1)
    near_ghz[[0, 7], 0] += [60, 60j]
    yield near_ghz
    near_w = gram_factor(2)
    near_w[[1, 2, 4], 0] += [30, 30j, -30]
    yield near_w


def coefficients(g):
    """Return Tr[G G* (P_i x P_j x P_k)] using Python integers."""
    rows = [[(int(z.real), int(z.imag)) for z in row] for row in g]

    def entry(u, v):
        pairs = list(zip(u, v))
        return (
            sum(a * c + b * d for (a, b), (c, d) in pairs),
            sum(b * c - a * d for (a, b), (c, d) in pairs),
        )

    gram = [[entry(u, v) for v in rows] for u in rows]
    coeff = []
    for triple in product(PAULI, repeat=3):
        observable = kron(triple)  # entries 0 or fourth roots of unity
        re = im = 0
        for i, j in zip(*np.nonzero(observable)):
            a, b = int(observable[i, j].real), int(observable[i, j].imag)
            x, y = gram[j][i]
            re += a * x - b * y
            im += a * y + b * x
        require(im == 0, "non-real Pauli coordinate")
        coeff.append(re)
    return np.array(coeff, dtype=object).reshape(4, 4, 4).tolist()


def positive4(matrix):
    """Positive definiteness from the upper triangle by scaled Schur complements."""
    a, b, c, d = matrix[0]
    if a <= 0:
        return False
    e = a * matrix[1][1] - b * b
    if e <= 0:
        return False
    f = a * matrix[1][2] - b * c
    g = a * matrix[1][3] - b * d
    h = a * matrix[2][2] - c * c
    i = a * matrix[2][3] - c * d
    j = a * matrix[3][3] - d * d
    x = e * h - f * f
    if x <= 0:
        return False
    y = e * i - f * g
    z = e * j - g * g
    return x * z > y * y


def certify(tensor, numerator):
    """Cover the Bloch ball by dyadic cubes with strict vertex certificates."""
    signs = tuple(product((-1, 1), repeat=3))
    stack = [(1, 0, 0, 0)]
    cubes = vertices = 0
    while stack:
        n, a, b, c = stack.pop()
        cubes += 1
        require(cubes <= 300000 and n <= 2**27, "incomplete subdivision")
        if sum(max(0, abs(u) - 1) ** 2 for u in (a, b, c)) > n * n:
            continue  # the closed cube does not meet the ball
        scale = (n * n + a * a + b * b + c * c) * DENOM**2
        for da, db, dc in signs:
            x, y, z = a + da, b + db, c + dc
            vertices += 1
            rhs = (numerator * (n * n + x * a + y * b + z * c)) ** 2
            w = [
                [
                    sum(v * tensor[k][i][j] for k, v in enumerate((n, x, y, z)))
                    for j in range(4)
                ]
                for i in range(4)
            ]
            matrix = [
                [
                    (rhs if i == j else 0) - scale * sum(row[i] * row[j] for row in w)
                    for j in range(4)
                ]
                for i in range(4)
            ]
            if not positive4(matrix):
                stack.extend(
                    (2 * n, 2 * a + u, 2 * b + v, 2 * c + t) for u, v, t in signs
                )
                break
    return cubes, vertices


def realign(matrix, d):
    return (
        matrix.reshape((d,) * 6)
        .transpose(0, 3, 1, 4, 2, 5)
        .copy()
        .reshape((d * d,) * 3)
    )


def grouped_realignment(left, right):
    # Per laboratory the row indices precede the column indices.
    order = [2 * j + i for j in range(3) for i in (0, 6, 1, 7)]
    outer = np.multiply.outer(left, right).reshape((2,) * 12)
    return outer.transpose(order).copy().reshape((16,) * 3)


def grouped_matrix(left, right):
    # Independent construction in the computational basis.
    order = (0, 3, 1, 4, 2, 5, 6, 9, 7, 10, 8, 11)
    return np.kron(left, right).reshape((2,) * 12).transpose(order).reshape(64, 64)


def starts(rng, d, count):
    yield [np.eye(d) / np.sqrt(d) for _ in range(3)]
    for i in range(count - 1):
        tests = []
        for _ in range(3):
            shape = d, (1, d, 2)[i % 3]
            g = rng.normal(size=shape) + 1j * rng.normal(size=shape)
            state = g @ adjoint(g)
            tests.append(state / np.linalg.norm(state))
        yield tests


def contraction(tensor, tests, index):
    result = tensor
    for j in range(2, -1, -1):
        if j != index:
            result = np.tensordot(result, tests[j].T.ravel(), axes=(j, 0))
    return result.reshape(tests[index].shape)


def local_search(tensor, initial, limit, tolerance):
    """Cyclic maximization at exponent 2. No global optimality assumption."""
    best = -1.0
    for seed in initial:
        tests = seed.copy()
        previous = -1.0
        for _ in range(limit):
            for i in range(3):
                h = contraction(tensor, tests, i)
                h = (h + adjoint(h)) / 2
                if np.linalg.norm(h) > 1.0e-275:
                    tests[i] = h / np.linalg.norm(h)
            current = np.sum(contraction(tensor, tests, 0) * tests[0].T).real
            if abs(current - previous) < tolerance * abs(current):
                break
            previous = current
        if current > best:
            best, best_tests = current, tests
    require(np.isfinite(best) and best > 0, "empty search")
    # Return feasible tests after clipping tiny negative roundoff.
    final = []
    for test in best_tests:
        w, u = np.linalg.eigh((test + adjoint(test)) / 2)
        repaired = (u * np.maximum(w, 0)) @ adjoint(u)
        final.append(repaired / np.linalg.norm(repaired))
    return best, final


def main():
    rng = np.random.default_rng(881)
    factors = []
    cubes = vertices = 0
    for g, (trace, numerator) in zip(inputs(), CUTS, strict=True):
        t = coefficients(g)
        require(trace == t[0][0][0], "Gram trace mismatch")
        c, v = certify(t, numerator)
        cubes += c
        vertices += v
        upper = numerator / (DENOM * trace * np.sqrt(8))
        x = g @ adjoint(g) / trace
        score, tests = local_search(realign(x, 2), starts(rng, 2, 25), 350, 1.0e-15)
        lower = np.trace(x @ kron(tests)).real
        require(
            abs(score - lower) < 2.0e-11 and lower <= upper + 1.0e-11, "single factor"
        )
        factors.append((x, tests, upper))
    print(f"Exact single-factor bounds verified: {len(factors)}")
    print(f"Cubes visited: {cubes}, vertices tested: {vertices}")
    count = 0
    vec = np.eye(2).ravel()
    bell = np.outer(vec, vec) / 2
    maximum = 0.0
    for j, (x, a, upper) in enumerate(factors):
        for y, b, other_upper in factors[: j + 1]:
            for conjugate in (False, True):
                z = y.conj() if conjugate else y
                t = grouped_realignment(realign(x, 2), realign(z, 2))
                w = grouped_matrix(x, z)
                require(
                    np.allclose(t, realign(w, 4), atol=1.0e-15, rtol=0), "regrouping"
                )
                pair = [np.kron(u, v.conj() if conjugate else v) for u, v in zip(a, b)]
                seeds = [pair, [bell] * 3] + list(starts(rng, 4, 17))
                best, tests = local_search(t, seeds, 300, 1.0e-14)
                witness = np.trace(w @ kron(tests)).real
                require(abs(best - witness) < 2.0e-11, "joint contraction")
                ratio = witness / (upper * other_upper)
                require(
                    np.isfinite(ratio) and ratio <= 1 + 1.0e-10, "inspect joint witness"
                )
                maximum = max(maximum, ratio)
                count += 1
    print(f"Grouped searches: {count}, 19 starts per search")
    print(f"Largest witness / product of individual bounds: {maximum:.8f}")


if __name__ == "__main__":
    main()
