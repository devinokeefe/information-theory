"""Finite checks for the two applications. No capacity oracle is used."""
from decimal import Decimal as D, localcontext

import numpy as np


def demand(ok):
    if not ok:
        raise ArithmeticError("an identity or inequality failed")


def log2(x):
    return x.ln() / D(2).ln()


def rate(z, t):
    """Success-weighted entropy at diagonal probabilities t and 1-t."""
    w = z * (1-t)
    s = t+w
    return s*log2(s) - (t*log2(t) if t else D(0)) - (w*log2(w) if w else D(0))


def erasure():
    # z=1/m gives x+x^m=1 with x=2^{-c}. Use bisection. The large m
    # examples would underflow in floating point near the left endpoint,
    # so start with the explicit bracket 1-(log_2 m)/m < x < 1.
    with localcontext() as ctx:
        ctx.prec = 88
        cases = sampled = 0
        for j in (1, 2, 3, 4, 6, 8, 10, 20, 40, 80, 140):
            m = 1 << j
            z = D(1)/m
            lo, hi = 1-j*z, D(1)
            if j == 1:
                lo = D("0.5")
            demand(lo + lo**m < 1)
            for _ in range(190):
                y = (lo+hi)/2
                if y + y**m < 1:
                    lo = y
                else:
                    hi = y
            x = (lo+hi)/2
            c = -log2(x)
            w = x**m
            t = x/(x+m*w)
            demand(abs(x+w-1) < D("1e-50"))
            demand(abs(rate(z, t)/c-1) < D("1e-38"))
            for i in range(129):
                demand(rate(z, D(i)/128) <= c + D("1e-60"))
                sampled += 1
            for a in (2, 3, 7, 64):
                choi = ((1+z)*log2(1+z)-z*log2(z))/a
                demand(choi <= c < a*choi)
                if j == 140:
                    demand(c > D("0.93")*a*choi)
                cases += 1
        print("Generalized erasure:", cases, "Choi comparisons,", sampled, "diagonal inputs")


def psd(rng, n):
    h = rng.standard_normal((n, n)) + 1j*rng.standard_normal((n, n))
    m = h @ h.conj().T + np.eye(n)/4
    return m/m.trace().real


def fun(x, f):
    w, v = np.linalg.eigh((x+x.conj().T)/2)
    return (v*f(w)) @ v.conj().T


def logm(x):
    demand(np.linalg.eigvalsh(x)[0] > 0)
    return fun(x, np.log2)


def pair(x, y):
    z = np.trace(x @ y)
    demand(abs(z.imag) < 2e-11)
    return z.real


def private_zero():
    # sigma is a mixture of full-rank product states. The positive part
    # may be entangled. Construct chi by Schmidt dephasing each eigenket.
    rng = np.random.Generator(np.random.PCG64(83161))
    count = noncommuting = 0
    for a, b in ((2, 2), (2, 3), (3, 2), (3, 4), (5, 3)):
        d = min(a, b)
        for i in range(24):
            sigma = sum(np.kron(psd(rng, a), psd(rng, b)) for _ in range(3))/3
            rho = ((23-i)*sigma + (i+1)*psd(rng, a*b))/24
            pos = fun(rho-sigma, lambda w: np.maximum(w, 0))
            t = pos.trace().real
            chi = np.zeros_like(rho)
            vals, vecs = np.linalg.eigh(pos)
            for j in range(len(vals)):
                u, s, vh = np.linalg.svd(vecs[:, j].reshape(a, b), full_matrices=False)
                for k in range(d):
                    v = np.kron(u[:, k], vh[k, :])
                    chi += max(vals[j], 0)/t*(s[k]**2)*np.outer(v, v.conj())
            demand(abs(chi.trace()-1) < 1e-11)
            A, B = sigma+pos, sigma+pos/d
            noncommuting += int(np.linalg.norm(A@B-B@A) > 1e-10)
            for h in (d*chi-pos/t, A-rho, sigma+t*chi-B, logm(A)-logm(B)):
                demand(np.linalg.eigvalsh(h)[0] > -2e-11)
            for s0 in (t, d*t):
                z = (sigma+s0*chi)/(1+s0)
                bound = np.log2(1+s0) + (t*np.log2(d) if s0 == t else 0)
                demand(pair(rho, logm(rho)-logm(z)) <= bound + 2e-11)
            demand(pair(A, logm(A)-logm(B)) <= t*np.log2(d) + 2e-11)
            count += 1
    demand(noncommuting == count)
    print("Relative entropy:", count, "noncommuting pairs, both comparison states")


if __name__ == "__main__":
    erasure()
    private_zero()
    print("PASS")
