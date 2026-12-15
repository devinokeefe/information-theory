"""Trial division of the sample quintic over small prime fields.

The input coefficients are in increasing degree order. The factor routine
assumes a nonzero polynomial of degree at most five over the field.
"""

from itertools import product


def reduce_poly(F, p):
    F = [z % p for z in F]
    while F and F[-1] == 0:
        F.pop()
    return F


def divmod_poly(F, G, p):
    G = reduce_poly(G, p)
    R = reduce_poly(F, p)
    Q = [0] * max(0, len(R) - len(G) + 1)
    while len(R) >= len(G):
        pos = len(R) - len(G)
        c = R[-1] * pow(G[-1], -1, p) % p
        Q[pos] = c
        for i, b in enumerate(G):
            R[i + pos] = (R[i + pos] - c * b) % p
        R = reduce_poly(R, p)
    return Q, R


def factor(F, p):
    F = reduce_poly(F, p)
    F = [z * pow(F[-1], -1, p) % p for z in F]
    out = []
    for d in (1, 2):
        if len(F) <= d:
            break
        for a in product(range(p), repeat=d):
            g = list(a) + [1]
            while True:
                Q, R = divmod_poly(F, g, p)
                if R:
                    break
                out.append(g)
                F = Q
            if len(F) <= d:
                break
    if len(F) > 1:
        out.append(F)
    return out


if __name__ == "__main__":
    F = [-31424, 0, 1, 0, 0, 4]
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67):
        factors = factor(F, p)
        print(p, [len(g) - 1 for g in factors], factors)
