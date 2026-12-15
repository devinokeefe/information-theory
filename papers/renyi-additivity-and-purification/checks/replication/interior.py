"""Interior orders. A transition candidate, diagonal scans, and explicit witnesses."""

from decimal import Decimal as D, localcontext
from itertools import product

import numpy as np
from scipy.optimize import minimize_scalar

if not __debug__:
    raise SystemExit("Run without -O. These checks use Python assertions.")

ORDERS = (
    ".500001", ".5001", ".501", ".505", ".51", ".525", ".55", ".575",
    ".59", ".60", ".625", ".64", ".65", ".66", ".666", ".6665", ".666665",
)
WITNESS_T = D(".95")


def transition(a):
    """Root at which the t^2 term in the equal-diagonal-bias test vanishes.

    A numerical candidate for the first global transition. Tested separately.
    """
    beta = (1-a)/a
    lo, hi = D(".5"), D(1)
    for _ in range(220):
        u = (lo+hi)/2
        r, s = u**a, (1-u)**a
        if 2*beta*(r-s) < (2*u-1)*(r+s):
            lo = u
        else:
            hi = u
    return (lo+hi)/2


def pair_sum(a, hi, lo, bias):
    """Tr of the alpha power in one coupled 2x2 Bell-basis block.

    hi and lo are two eigenvalues of the original state. bias = t.
    The common local dimension power is applied outside this function.
    """
    beta = (1-a)/a
    d = ((1+bias)**(2*beta)+(1-bias)**(2*beta))/2
    tr = (hi+lo)*d
    det = hi*lo*(1-bias*bias)**(2*beta)
    large = (tr+(tr*tr-4*det).sqrt())/2
    return large**a + (det/large)**a


def decimal_values(order, digits=78):
    with localcontext() as ctx:
        ctx.prec = digits
        a = D(order)
        u = transition(a)
        v = 1-u
        g = (u**a+v**a) / D(2)**(2*(1-a))
        # A parity bias couples Bell labels 00 to 11, and 01 to 10.
        witness = (pair_sum(a, u*u, v*v, WITNESS_T) +
                   pair_sum(a, u*v, u*v, WITNESS_T)) / D(4)**(2*(1-a))
        step = min(u-D(".5"), v)/100
        # Direct diagonal tests with small t on either side of this root.
        def gap(b, t):
            return pair_sum(a, b, 1-b, t) - (b**a+(1-b)**a)
        t = D("0.0001")
        assert gap(u-step, t) < 0 and gap(u, t) < 0 and gap(u+step, t) > 0
        assert witness > g*g
        return u, g, witness, witness-g*g


def diagonal_grid(a, u):
    """Averaging diagonal P,Q weakly increases each coordinate product."""
    beta = (1-a)/a
    t = np.unique(np.r_[np.linspace(0, 1, 4097), 2.**(-np.arange(4, 42)),
                        1-2.**(-np.arange(4, 42))])[None, :]
    b = np.linspace(.5, u, 65)[:, None]
    # Work directly on the normalized 2x2 computational support.
    x = ((1+t)/2)**(2*beta)
    y = ((1-t)/2)**(2*beta)
    tr = (x+y)/2
    large = (tr+np.sqrt(((x-y)/2)**2+(2*b-1)**2*x*y))/2
    small = b*(1-b)*x*y/large
    tests = large**a + small**a
    residual = (tests - tests[:, :1]).max()
    assert residual < 2e-13
    return residual, tests.size


def support_root(u, sign):
    # Bell mixtures on the two-dimensional |00>, |11> support.
    h = np.array([[1, 1], [1, -1]])/np.sqrt(2)
    eig = np.sqrt([u, 1-u])
    return (h * eig[::sign]) @ h.T


def direct_two(a, u, t, signs=(1, 1)):
    """Independent SVD of sqrt(rho) times the two-copy local weights."""
    r = np.kron(*[support_root(u, s) for s in signs])
    d = (1+t*np.array([1, -1, -1, 1]))/4
    vals = np.linalg.svd(r*d**((1-a)/a), compute_uv=False)
    return (vals**(2*a)).sum()


def row(order):
    u, g, w, excess = decimal_values(order)
    low = decimal_values(order, 50)
    assert max(abs(x-y) for x, y in zip(low, (u, g, w, excess))) < D("1e-44")
    a, u, g, w = map(float, (order, u, g, w))
    residual, count = diagonal_grid(a, u)
    for signs in product([1, -1], repeat=2):
        assert abs(direct_two(a, u, 0, signs)-g*g) < 5e-14
        assert abs(direct_two(a, u, float(WITNESS_T), signs)-w) < 5e-14
    opt = minimize_scalar(lambda t: -direct_two(a, u, t), bounds=(0, 1),
                          method="bounded", options={"xatol": 1e-11})
    assert opt.success
    best_t, best_w = max([(float(WITNESS_T), w), (1., direct_two(a, u, 1.)),
                          (opt.x, -opt.fun)], key=lambda x: x[1])
    return u, g, float(excess), best_t, best_w-g*g, residual, count


def main():
    print("alpha  transition-u  G  W(.95)-G^2  fitted-t  fitted-W-G^2")
    residuals, tested, gaps = [], 0, []
    for order in ORDERS:
        u, g, excess, t, fitted, residual, count = row(order)
        print(f"{order:>7s} {u:.11f} {g:.11f} {excess:.10e} {t:.7f} {fitted:.10e}")
        residuals.append(residual)
        tested += count
        gaps.append(excess)
    print(f"Diagonal grid tests={tested}, max sampled improvement={max(residuals):.3g}")
    print(f"Smallest fixed-witness gain over G^2={min(gaps):.12g}")
    print("PASS. The first global transition and finite-N maxima are not certified.")


if __name__ == "__main__":
    main()
