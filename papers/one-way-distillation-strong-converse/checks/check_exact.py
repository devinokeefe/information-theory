"""Small exact instances of the ensemble, projection and decoder estimates."""

from fractions import Fraction as Q
from itertools import permutations, product


def require(ok):
    if not ok:
        raise ArithmeticError("exact check failed")


def matrix(n, fn):
    return tuple(tuple(Q(fn(i, j)) for j in range(n)) for i in range(n))


def eye(n):
    return matrix(n, lambda i, j: int(i == j))


def diag(entries):
    return matrix(len(entries), lambda i, j: entries[i] if i == j else 0)


def plus(a, b, t=1):
    return matrix(len(a), lambda i, j: a[i][j] + t * b[i][j])


def times(t, a):
    return matrix(len(a), lambda i, j: t * a[i][j])


def mul(a, b):
    n = len(a)
    return matrix(n, lambda i, j: sum(a[i][k] * b[k][j] for k in range(n)))


def power(a, n):
    z = eye(len(a))
    for _ in range(n):
        z = mul(z, a)
    return z


def kron(a, b):
    m = len(b)
    return matrix(len(a) * m, lambda i, j: a[i // m][j // m] * b[i % m][j % m])


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def steering():
    # D is the square root of sigma tensor sigma. The two Kraus
    # operators are (4 I +/- 3 X tensor Z)/(5 sqrt(2)).
    x = matrix(2, lambda i, j: i != j)
    z = diag([1, -1])
    d = diag([Q(3, 5), Q(4, 5)])
    root = kron(d, d)
    sigma = power(d, 2)
    pair = kron(sigma, sigma)
    require(mul(sigma, x) != mul(x, sigma))
    branches = []
    for sign in (1, -1):
        k = plus(times(4, eye(4)), kron(x, z), sign * 3)
        # All matrices are real. k is symmetric.
        b = times(Q(1, 50), mul(root, mul(power(k, 2), root)))
        require(tr(b) == Q(1, 2))
        branches.append(b)
    require(plus(*branches) == pair)
    # exp(s X) at s = log(9/8) has rational entries.
    e = plus(times(Q(145, 144), eye(2)), x, Q(17, 144))
    want = tr(mul(sigma, e)) ** 2
    actual = [tr(mul(b, kron(e, e))) / tr(b) for b in branches]
    require(actual[0] < want < actual[1] and sum(actual) == 2 * want)
    print("Branches: mean moment", want, "absolute shift", actual[1] - want)


def domination():
    # A small intertwining contraction. The antisymmetric projector
    # commutes with every g tensor g tensor g. Its location is random.
    strings = list(product(range(2), repeat=3))
    i8 = eye(8)

    def reorder(pi):
        return matrix(8, lambda i, j: strings[i] == tuple(strings[j][k] for k in pi))

    p = times(Q(1, 2), plus(i8, reorder((1, 0, 2)), -1))
    sigma = diag([Q(9, 25), Q(16, 25)])
    prod = kron(kron(sigma, sigma), sigma)
    tau = mul(p, mul(prod, p))
    require(power(p, 2) == p and tau == mul(prod, p))
    pbar, tbar = times(0, i8), times(0, i8)
    for pi in permutations(range(3)):
        u = reorder(pi)
        adj = matrix(8, lambda i, j: u[j][i])
        pbar = plus(pbar, mul(u, mul(p, adj)), Q(1, 6))
        tbar = plus(tbar, mul(u, mul(tau, adj)), Q(1, 6))
    require(tbar != tau and tr(tbar) == tr(tau))
    require(tbar == mul(prod, pbar) == mul(pbar, prod))
    require(matrix(8, lambda i, j: pbar[j][i]) == pbar)
    require(power(pbar, 2) == times(Q(1, 2), pbar))
    # Therefore pbar has spectrum in {0,1/2}, and the commuting
    # residual dominates prod/2, hence at least (9/25)^3 I/2.
    lower = Q(9, 25) ** 3 / 2
    print(
        "Three sites: retained",
        tr(tau),
        "residual",
        1 - tr(tau),
        "residual eigenvalue floor",
        lower,
    )


def decoder():
    # Decoder isometry |0> -> |0>, |1> -> 3|1>/5 + 4|2>/5.
    # Bell target on levels 0,1. W is I tensor beta^(1/6) up to scale.
    a = [1, 0, 0, Q(3, 5)]
    test = matrix(4, lambda i, j: Q(a[i] * a[j], 2))
    partial = matrix(2, lambda i, j: test[i][j] + test[i + 2][j + 2])
    require(partial == diag([Q(1, 2), Q(9, 50)]) and tr(test) < 1)
    w = diag([1, 2, 1, 2])
    require(mul(w, test) != mul(test, w))
    # Evaluate the trace power cyclically to cancel square roots.
    got = tr(power(mul(test, w), 6)) / 65
    upper = tr(mul(test, power(w, 6))) / 65
    require(0 < got < upper < Q(1, 2))
    print(
        "Decoder: Jensen slack", upper - got, "target-subspace slack", Q(1, 2) - upper
    )


def constants():
    # Use sqrt(2) < 3/2 for the repair of the weight.
    require(Q(3, 2) ** 2 > 2)
    entropy = 2 * 2 * 3 * 3 * 4
    weight = 4 * (2 + 1) + 8 * Q(3, 2)
    require(max(entropy, weight) < 200)
    cases = 0
    for d, m, k, j in product(range(2, 9), range(1, 18), range(1, 24), range(1, 6)):
        # lambda_d = -k and cap radius min(a,1/d)/2.
        a = Q(j, 6)
        cost = min(a, Q(1, d)) * (m + d * k) / 2
        require(2 * cost <= a * m + k)
        cases += 1
    print(
        "Derivative: coefficient slack at least",
        200 - entropy,
        "on L^2 and",
        200 - weight,
        "on gL",
    )
    print("Highest-weight cap: checked", cases, "rational parameter choices")


if __name__ == "__main__":
    steering()
    domination()
    decoder()
    constants()
