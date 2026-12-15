"""Finite-binomial diagnostic for the biased-qubit rate and logarithmic term."""

from itertools import combinations
from math import comb

import numpy as np
from scipy.special import logsumexp

from biased import ORDERS, rate, state
from search import signs


def shell_data(n, p):
    # Recurrence for log binomial sizes, avoiding very large integers.
    i = np.arange(1, n+1, dtype=float)
    m = np.r_[0., np.cumsum(np.log((n+1-i)/i))]
    m = (m+m[::-1])/2
    m -= m[0]
    k = np.arange(n+1)
    lw = (n-k)*np.log(p)+k*np.log1p(-p)
    # Normalized expected fourth moment of a square random Walsh submatrix.
    mu = 1 + (-np.expm1(-m))*(-np.expm1(m-n*np.log(2)))/(-np.expm1(-n*np.log(2)))
    return m, lw, np.log(mu)


def estimate(data, a):
    m, lw, lmu = data
    n = len(m)-1
    # Absolute log lower estimate. No proposed rate or slope enters the sum.
    log_coeff = a*lw + (3*a-1)*m - (1-a)*lmu
    score = log_coeff/(2*a-1)
    logz = logsumexp(score)
    return (2*a-1)*logz - a*n*np.log(2), np.exp(score-logz)


def exhaustive_moments():
    # Independent check of each expected fourth moment, including singletons.
    count = 0
    err = 0.
    for n in range(1, 5):
        d = 2**n
        labels = np.array([j.bit_count() for j in range(d)])
        h = signs(d)
        mu = np.exp(shell_data(n, .75)[2])
        for k in range(n+1):
            size = comb(n, k)
            rows = h[labels == k]
            moment = 0
            for ix in combinations(range(d), size):
                block = rows[:, ix]
                moment += int(np.sum((block @ block.T)**2))
                count += 1
            avg = moment/(comb(d, size)*size**3)
            err = max(err, abs(avg-mu[k]))
    assert err < 2e-14
    print(f"Exhaustive block fourth moments: {count} subsets, error <= {err:.3g}")


def finite_demo(n, p, a, rng):
    d = 2**n
    data = shell_data(n, p)
    logf, eta = estimate(data, a)
    root, probs = state(n, p)
    h = signs(d)
    weights = np.array([j.bit_count() for j in range(d)])
    # Relabel each computational column by its random partition cell.
    col = rng.permutation(weights)
    mass = eta[col]/np.exp(data[0][col])
    assert abs(mass.sum()-1) < 1e-12
    beta = (1-a)/a
    mat = np.sqrt(probs[:, None]/d)*h*mass[None, :]**beta
    f = (np.linalg.svd(mat, compute_uv=False)**(2*a)).sum()
    if n <= 5:
        # Independent density-matrix calculation on the correlated support.
        alt = (np.linalg.svd(root*mass**beta, compute_uv=False)**(2*a)).sum()
        assert abs(alt-f) < 2e-13
    pinched = moment = 0.
    for k in range(n+1):
        block = mat[weights == k][:, col == k]
        vals = np.linalg.svd(block, compute_uv=False)**2
        if vals.sum():
            pinched += np.sum(vals**a)
            vals_norm = vals/vals.sum()
            moment += vals.sum()**a / (vals_norm@vals_norm)**(1-a)
    assert f+1e-12 >= pinched and pinched+1e-12 >= moment
    # The mean-based estimate is for some partition, not necessarily this one.
    b = np.exp(logf)
    return f, pinched, moment, b


def series():
    p = .75
    prev = {}
    print("alpha n log(F_lower/F_reference) normalized_gap slope target")
    terminal = []
    for n in [60*2**k for k in range(14)]:
        data = shell_data(n, p)
        for a in ORDERS:
            logf, _ = estimate(data, a)
            lr = logf+n*(1-a)*rate(a, p)
            gap = -lr/((1-a)*n)
            target = a/(2*(1-a))
            slope = (prev.get(a, np.nan)-lr)/((1-a)*np.log(2))
            prev[a] = lr
            if n in [120, 960, 15360, 491520]:
                print(f"{a:.3f} {n:6d} {lr: .9f} {gap:.9e} {slope:.7f} {target:.7f}")
            if n == 491520:
                terminal.append((gap, abs(slope-target)))
    print(f"Largest final normalized gap={max(x for x, _ in terminal):.9e}")
    print(f"Largest final slope discrepancy={max(x for _, x in terminal):.9e}")


def main():
    exhaustive_moments()
    rng = np.random.default_rng(54226)
    print("n alpha explicitF pinchedF momentF mean_bound")
    for n in [3, 5, 8, 10]:
        for a in [.51, .55, .60, .66]:
            f, pinched, moment, b = finite_demo(n, .75, a, rng)
            print(f"{n:2d} {a:.2f} {f:.10f} {pinched:.10f} {moment:.10f} {b:.10f}")
    series()
    print("PASS. The log correction is checked on a one-sided estimate, not on exact optima.")


if __name__ == "__main__":
    main()
