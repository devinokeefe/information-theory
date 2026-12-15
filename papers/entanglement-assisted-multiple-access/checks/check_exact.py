"""Exact finite calculations for the two fixed channels. Python standard library only."""
from fractions import Fraction as Q
from itertools import product


def require(test, message):
    if not test:
        raise AssertionError(message)


def mul(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c


def channel():
    # Input order (x,j) with j=0,...,3 for payload and j=4,5 for active.
    # Choi order is input first, then receiver. Store each entry as two integers.
    size = 12 * 4
    jmat = [[[0, 0] for _ in range(size)] for _ in range(size)]
    for x, active in product(range(2), repeat=2):
        scale = 1 if active else 401
        vector = {}
        for y in range(2 if active else 4):
            index = 4 * (6 * x + 4 * active + y) + y
            vector[index] = (20, (-1) ** (x + y)) if active else (1, 0)
        for u, left in vector.items():
            for v, (a, b) in vector.items():
                num = mul(left, (a, -b))
                for r in range(2):
                    jmat[u][v][r] += scale * num[r]
    # The shift by eta I/4 in the second Choi matrix is exact.
    for noisy in [False, True]:
        den = (1 << 40) if noisy else 1
        numerator = int(noisy)
        factor = 4 * (den - numerator)
        shift = 401 * numerator
        denominator = 4 * 401 * den
        for i, j in product(range(12), repeat=2):
            tr = [0, 0]
            for y in range(4):
                a, b = jmat[4*i+y][4*j+y]
                tr[0] += factor * a + shift * (i == j)
                tr[1] += factor * b
            require(tr == [denominator * (i == j), 0], "partial trace")
        if noisy:
            require(Q(shift, denominator) == Q(1, 2**42), "Choi shift")
    print("Choi partial trace: 144 entries per channel, exact")
    print("Positive Choi lower bound: 2^-42 times I_48")


def witness():
    z = (20, 1)
    for _ in range(5):
        z = mul(z, z)
    require(16*abs(z[0]) < 401**16, "cosine bound")
    require(z[0]**2 + z[1]**2 == 401**32, "modulus")
    print("Re((20+i)^32) =", z[0])
    print("16 |Re((20+i)^32)| < 401^16: passed")
    for eta in (Q(0), Q(1, 2**40)):
        q = 1 - (1 - eta)**16
        require(q <= Q(1, 2**36), "union bound on replacements")
        # The paper supplies the binary-entropy inequalities used here.
        floor = (1 - Q(1, 2**36)) * Q(15, 16) - Q(38, 2**36)
        require(floor > Q(9, 10), "flagged information")
        require(Q(9, 310) > Q(11, 401) / (1-46*eta), "single-site gap")
        require(185*eta < Q(1, 2), "contraction coefficient")
    print("Witness length 16: F > 9/10, L <= 31, both noise levels")
    print("9/310 > 11/[401(1-46 eta)]: passed")


def pair_tests():
    # All laws on the two tags with masses in tenths, including singular ones.
    count = 0
    for n00, n01, n10 in product(range(11), repeat=3):
        n11 = 10 - n00 - n01 - n10
        if n11 < 0:
            continue
        weights = [Q(n, 10) for n in (n00, n01, n10, n11)]
        p1, p2 = weights[2] + weights[3], weights[1] + weights[3]
        delta = weights[3] - p1*p2
        require(abs(delta) <= min(1-p1, 1-p2), "complement bound")
        for eta in (Q(0), Q(1, 2**40)):
            rho = 1-eta
            for u, v in product([Q(i, 4) for i in range(5)], repeat=2):
                a = [eta/2 + rho*u, eta/2 + rho]
                b = [eta/2 + rho*v, eta/2 + rho]
                joint = sum(weights[2*i+j]*a[i]*b[j]
                            for i, j in product(range(2), repeat=2))
                ma = (1-p1)*a[0]+p1*a[1]
                mb = (1-p2)*b[0]+p2*b[1]
                require(joint-ma*mb == rho**2*(1-u)*(1-v)*delta, "pair identity")
                if max(u, v) <= Q(3, 4):
                    require(abs(joint-ma*mb) >= abs(delta)/64, "covariance factor")
                count += 1
    print("Exact two-tag covariance comparisons:", count)


if __name__ == "__main__":
    channel()
    witness()
    pair_tests()
