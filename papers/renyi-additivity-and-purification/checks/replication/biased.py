"""Full complex local optimization for biased, maximally correlated qubits."""

from itertools import chain

import numpy as np

from search import factor_objective, signs, hadamard_model, objective, pack, run_factors, starts

ORDERS = (.501, .51, .525, .55, .575, .60, .625, .65, .66, .666)
COPIES = (1, 2, 3, 4, 5)


def rate(a, p):
    gamma = a/(3*a-1)
    log_t = np.log(p**gamma + (1-p)**gamma)
    return (a*np.log(2) - (3*a-1)*log_t)/(1-a)


def state(n, p):
    d = 2**n
    weights = np.array([i.bit_count() for i in range(d)])
    probs = p**(n-weights)*(1-p)**weights
    h = signs(d)/np.sqrt(d)
    root = (h*np.sqrt(probs)) @ h.T
    assert abs(np.trace(root@root)-1) < 1e-13
    return root, probs


def extra_starts(d, rng):
    # Coherent factors with independent phases, and a near-subspace start.
    h = signs(d)/np.sqrt(d)
    for k in [1, max(2, d//2)]:
        w = np.full(d, .02)
        w[rng.choice(d, k, replace=False)] = 1
        x = h*w
        phase = np.exp(1j*rng.uniform(-np.pi, np.pi, d))
        yield np.stack([x*phase[:, None], x*phase[:, None].conj()])
    idx = np.array([i.bit_count()%2 for i in range(d)])
    x = np.diag(np.where(idx, .03, 1.))
    yield np.stack([x, x])


def instance(n, a, p, rng, count):
    root, probs = state(n, p)
    d = len(root)
    shape = (d, d)
    power = objective(hadamard_model(root, a), a, shape)
    svd = factor_objective(root, a)
    pair = next(starts(shape, 1, rng))
    w = pack(pair)
    f, df = power(w)
    g, dg = svd(w)
    assert abs(f-g) < 1e-12 and np.max(abs(df-dg)) < 1e-10
    candidates = chain(starts(shape, count, rng), extra_starts(d, rng))
    result = run_factors(svd, candidates, maxiter=1600)
    tracial = d**(-2*(1-a)) * (probs**a).sum()
    best = max(tracial, result.best)
    limit = rate(a, p)
    gap = -np.log(best)/(n*(1-a)) - limit
    assert gap > 0
    return best, gap, best-tracial, result


def main():
    rng = np.random.default_rng(819414)
    print("p0 alpha n bestF I_trial/n-limit bestF-tracial failures")
    smallest = np.inf
    failures = total = 0
    err = 0.
    cases = [(a, .75, COPIES) for a in ORDERS]
    cases += [(a, p, (1, 2, 3)) for p in (.55, .9, .99) for a in (.525, .60, .66)]
    for a, p, copies in cases:
        for n in copies:
            best, gap, over, result = instance(n, a, p, rng, 16 if n < 4 else 8)
            smallest = min(smallest, gap)
            failures += result.status_failures
            total += len(result.values)
            err = max(err, result.check_error)
            print(f"{p:.2f} {a:5.3f} {n} {best:.10f} {gap:.10e} {over:.4e} {result.status_failures}")
    print(f"Starts={total}, optimizer status failures={failures}, derivative mismatch <= {err:.3g}")
    print(f"Smallest sampled normalized information gap={smallest:.10e}")
    print("Fitted F is a lower bound on the maximum. Finite strictness is not certified.")


if __name__ == "__main__":
    main()
