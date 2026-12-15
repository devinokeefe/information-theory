"""Check the three-qutrit expansion and witnesses using only integer arithmetic."""

from fractions import Fraction
from itertools import permutations, product


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def sign(triple):
    inversions = sum(a > b for i, a in enumerate(triple) for b in triple[i + 1 :])
    return (-1) ** inversions


def main():
    sites = range(3)
    units = list(product(sites, repeat=2))
    # Integer amplitudes of sqrt(6) times the normalized determinant.
    d = {index: sign(index) for index in permutations(sites)}
    size = sum(v * v for v in d.values())
    require(size == 6, "determinant normalization")

    # Coefficient of B_ij C_uv for A = |k><k|, tested on all matrix units.
    count = 0
    for k, (i, j), (u, v) in product(sites, units, units):
        observed = d.get((k, i, u), 0) * d.get((k, j, v), 0)
        diagonal = i == j and u == v and len({i, u, k}) == 3
        exchanged = i == v and j == u and len({i, j, k}) == 3
        require(observed == int(diagonal) - int(exchanged), "matrix unit")
        count += 1

    # Three orthogonal projections, then three normalized identities (squared).
    pure = Fraction(d[0, 1, 2] ** 2, size)
    trace = Fraction(sum(d.get(index, 0) ** 2 for index in product(sites, repeat=3)), size)
    uniform_squared = trace**2 / (3**3)
    require(pure == Fraction(1, 6), "orthogonal projections")
    require(uniform_squared == Fraction(1, 27), "normalized identities")

    # Group the six indices in laboratory order before pairing with three
    # unnormalized Bell vectors, whose entries are Kronecker deltas.
    amplitude = 0
    for left, right in product(d, repeat=2):
        grouped = tuple(zip(left, right, strict=True))
        if all(i == j for i, j in grouped):
            amplitude += d[left] * d[right]
    overlap = Fraction(amplitude**2, size**2 * 3**3)
    require(overlap == Fraction(1, 27), "Bell projection witness")
    require(overlap / pure**2 == Fraction(4, 3), "endpoint ratio")
    print(f"Determinant expansion: {count} matrix-unit coefficients")
    print(f"Orthogonal projections: {pure}")
    print(f"Squared normalized-identity value: {uniform_squared}")
    print(f"Grouped Bell projection value: {overlap}")


if __name__ == "__main__":
    main()
