"""Damping, population constraint and balanced extension. Natural logarithms."""
import math
import numpy as np


def check(statement):
    if not statement:
        raise ArithmeticError("Damping check failed")


def entropy(rho):
    lam = np.linalg.eigvalsh(rho)
    check(lam.min() > -2e-13 and abs(lam.sum() - 1) < 2e-13)
    return -sum(v * math.log(v) for v in lam if v > 1e-15)


def h(x):
    return -sum(t * math.log(t) for t in (x, 1-x) if t > 0)


def cut(psi, sites):
    others = [j for j in range(4) if j not in sites]
    mat = psi.transpose(list(sites) + others).reshape(2**len(sites), -1)
    return entropy(mat @ mat.conj().T)


def dilation(gamma, b=0.5):
    # B, L, F, input
    op = np.zeros((2, 2, 2, 2))
    op[0, 0, 0, 0] = 1
    op[1, 0, 0, 1] = math.sqrt(1-gamma)
    op[0, 1, 0, 1] = math.sqrt(gamma*b)
    op[0, 0, 1, 1] = math.sqrt(gamma*(1-b))
    return op


def cmi(q, gamma, b=0.5):
    # R, B, L, F
    psi = np.einsum("ra,blfa->rblf", np.diag(np.sqrt([1-q, q])), dilation(gamma, b))
    return (cut(psi, (0, 2))+cut(psi, (1, 2))-cut(psi, (2,))-cut(psi, (3,)))/2


def test():
    count = 0
    off = 0
    for gamma in (0, 1e-7, 0.1, 0.25, 0.5, 0.75, 0.95, 1-1e-7, 1):
        v = dilation(gamma).reshape(8, 2)
        check(np.max(np.abs(v.T @ v - np.eye(2))) < 1e-14)
        for j in range(41):
            q = j / 40
            target = h((1-gamma/2)*q) - h(gamma*q/2)
            check(abs(cmi(q, gamma) - target) < 2e-12)
            for b in (0, 0.125, 0.3, 0.75, 1):
                check(cmi(q, gamma, b) >= target - 2e-12)
            count += 1
            for z in (0.1, 0.8j, 0.6+0.8j):
                a = z*math.sqrt(q*(1-q))
                rho = v @ np.array([[1-q, a], [a.conjugate(), q]]) @ v.T
                bl = np.trace(rho.reshape(4, 2, 4, 2), axis1=1, axis2=3)
                l = np.trace(bl.reshape(2, 2, 2, 2), axis1=0, axis2=2)
                check(entropy(bl) - entropy(l) <= target + 2e-12)
                off += 1
    # At gamma = 1/2, q = 4/9 is optimal by direct differentiation.
    check(abs(cmi(4/9, 0.5) - math.log(4/3)) < 2e-12)
    check(cmi(0.5, 0.5) < math.log(4/3) - 0.002)
    check(cmi(4/9, 0.5, 0.0) > math.log(4/3) + 0.01)
    print(f"{count} balanced identities and {5*count} other environment splits")
    print(f"{off} complex input comparisons with population held fixed")
    print("Damping 1/2 reached ln(4/3) at population 4/9 and excluded population 1/2")


if __name__ == "__main__":
    test()
