"""Finite tests of the classical transcript bounds, with logarithms in bits."""
from collections import Counter
from itertools import product
from math import log, log2
import numpy as np

TOL = 3e-11


def same(x, y):
    np.testing.assert_allclose(x, y, atol=TOL, rtol=0)


def le(x, y):
    assert np.all(np.asarray(x) <= np.asarray(y) + TOL)


def pos(x):
    return np.maximum(x, 0)


def rectangles():
    # a, b, c, d correspond to keeping both, Alice, Bob or neither.
    # Use integer square roots so the pointwise tests are exact.
    roots = np.array(list(product((0, 1, 2, 3, 4, 7, 8, 16), repeat=4)),
                     dtype=np.int64).T
    a, b, c, d = roots**2
    defect = np.abs(roots[0]*roots[3] - roots[1]*roots[2])
    losses = pos(d-b) + pos(d-c)
    assert np.all(pos(d-a) <= losses + 2*defect)
    assert np.any(pos(d-a) > losses + defect)
    exact = defect == 0
    assert np.all(pos(d-a)[exact] <= losses[exact])
    for r in (1, 2, 3, 4, 8):
        cap = r*r
        decrease = np.minimum(b, cap*d) - np.minimum(a, cap*d)
        assert np.all(decrease <= cap*pos(d-c) + 2*r*defect)
        if r == 2:
            assert np.any(decrease > pos(d-c) + 2*r*defect)
            assert np.any(decrease > cap*pos(d-c) + 2*defect)
    return roots.shape[1], int(exact.sum())


def posterior(a, b, c, d, alpha):
    beta = 1-alpha
    raw = np.stack([beta**2*a, alpha*beta*b, alpha*beta*c, alpha**2*d], axis=-1)
    p = raw.sum(axis=-1)
    # A zero-weight event contributes zero to every weighted sum.
    r = raw / np.where(p > 0, p, 1)[..., None]
    r = r.reshape(p.shape + (2, 2))
    s = r.sum(axis=-1, keepdims=True) * r.sum(axis=-2, keepdims=True)
    root = np.sqrt(r)
    det = np.abs(root[..., 0, 0]*root[..., 1, 1] - root[..., 1, 0]*root[..., 0, 1])
    defect = np.abs(np.sqrt(a*d) - np.sqrt(b*c))
    same(p*det, alpha*beta*defect)
    distance = np.sum((root - np.sqrt(s))**2, axis=(-1, -2))
    ratio = np.ones_like(r)
    np.divide(r, s, out=ratio, where=r > 0)
    divergence = np.sum(r * np.log2(ratio), axis=(-1, -2))
    le(det**2, distance)
    le(distance, log(2)*divergence)
    le(0, divergence)
    return p, defect, np.maximum(divergence, 0)


def grid():
    vectors = np.array(list(product((0., 1e-35, 0.05, 0.25, 0.75, 1.), repeat=4))).T
    weights = (1/32, 1/5, 1/2, 4/5)
    for alpha in weights:
        posterior(*vectors, alpha)
    return len(weights)*vectors.shape[1]


def laws(size, signal_a, signal_b, shared):
    """Each side observes one symbol and adds the same hidden shift modulo the alphabet size."""
    identity, noise = np.eye(size), np.full((size, size), 1/size)
    alice = signal_a*identity + (1-signal_a)*noise
    bob = signal_b*identity + (1-signal_b)*noise
    shifts = (0, 1) if shared else (0,)

    def law(u, v):
        x = np.zeros((size, size, size))
        for shift in shifts:
            x += np.roll(u, shift, axis=1)[:, :, None] * np.roll(v, shift, axis=1)[:, None, :]
        # Include one impossible transcript to exercise zero weights.
        return np.pad(x.reshape(size, -1)/len(shifts), ((0, 0), (0, 1)))

    return law(alice, bob), law(alice, noise), law(noise, bob), law(noise, noise)


def entropy(x):
    y = x[x > 0]
    return -np.sum(y*np.log2(y))


def clipped(p, d, cap):
    """p and d are conditional transcript laws given the uniform label."""
    size = len(p)
    m = log2(size)
    z = p.mean(axis=0)
    conditional = entropy(p/size) - entropy(z)
    common = np.minimum(p, cap*d)
    mass = common.mean(axis=0)
    retained = mass.sum()
    used = mass > 0
    first = np.sum(mass[used] * np.log2(size*mass[used]/(cap*d[0, used])))
    second = retained * log2(size*retained/cap) if retained else 0
    le(second, first)
    le(first, conditional)
    le(0, retained)
    le(retained, 1)
    le(m-conditional, log2(cap)+(m+1/log(2))*(1-retained))
    if cap == 1:
        delta = np.abs(p-d).sum()/(2*size)
        same(1-retained, delta)
        le(m-conditional, (m+1/log(2))*delta)
    return retained


def experiments():
    count = defect_count = 0
    for size, scales, shared, alpha in product(
            (4, 8, 16), ((0.5, 0.0), (0.5, 1/128), (1., 1.)), (False, True),
            (1/4, 1/16)):
        strength_a, strength_b = scales
        beta = 1-alpha
        a, b, c, d = laws(size, strength_a, strength_b, shared)
        for table in (a, b, c, d):
            same(table.sum(axis=1), 1)
        same(b.mean(axis=0), d[0])
        same(c.mean(axis=0), d[0])
        epsilon = strength_b * (1-1/size)
        le(pos(d-c).mean(axis=0), epsilon*d[0])
        p, defect, divergence = posterior(a, b, c, d, alpha)
        same(p.sum(axis=1), 1)
        # The two reported symbols are private outputs and T is constant.
        pair = p.mean(axis=0)[:-1].reshape(size, size)
        pair_info = entropy(pair.sum(axis=1)) + entropy(pair.sum(axis=0)) - entropy(pair)
        label_info = log2(size) + entropy(pair) - entropy(p/size)
        le(pair_info, label_info + int(shared))
        info = (p*divergence).sum()/size
        le(info, int(shared))
        total_defect = defect.sum()/size
        le(alpha*beta*total_defect, np.sqrt(log(2)*info))
        if not shared:
            same(total_defect, 0)
        elif strength_b > 0:
            assert total_defect > 1e-5
            defect_count += 1
        for cap in (1, 2, 4, 8):
            list_mass = strength_a + (1-strength_a)/cap
            limit = strength_a*(1-1/size) if cap == 1 else list_mass
            exceptional = b > cap*d
            le(exceptional.sum(axis=0), size/cap)
            le((b*exceptional).mean(axis=0), list_mass*d[0])
            le(pos(b-cap*d).mean(axis=0), limit*d[0])
            le(1-limit, np.minimum(b, cap*d).sum()/size)
            loss = np.minimum(b, cap*d) - np.minimum(a, cap*d)
            le(loss, cap*pos(d-c) + 2*np.sqrt(cap)*defect)
            retained = clipped(p, d, cap)
            lower = (1 - beta*limit - (beta**2*cap + alpha*beta)*epsilon
                     - 2*beta*np.sqrt(cap*log(2)*info)/alpha)
            le(lower, retained)
            count += 1
    # Test only the entropy inequality for laws with disjoint supports.
    assert clipped(np.eye(2, 3), np.array([[0., 0., 1.]]*2), 2) == 0
    return count, defect_count


def chain():
    # Four independent fair bits. Test every deterministic binary transcript.
    bits = tuple(product(range(2), repeat=4))
    terms = 0
    parity = tuple(sum(row) % 2 for row in bits)
    for z in product((0, 1), repeat=len(bits)):
        # Simultaneous complement of the transcript leaves all entropies intact.
        if z[0]:
            continue
        rows = tuple(x+(y,) for x, y in zip(bits, z))
        cache = {}

        def h(cols):
            key = tuple(sorted(cols))
            if key not in cache:
                freq = Counter(tuple(row[i] for i in key) for row in rows)
                cache[key] = 4-sum(n*log2(n) for n in freq.values())/16
            return cache[key]

        def info(u, v, given):
            return h(u+given)+h(v+given)-h(given)-h(u+v+given)

        full = info((0, 1), (2, 3), (4,))
        opposite = np.array([[info((i,), (2+j,), tuple(range(i))+tuple(range(3+j, 4))+(4,))
                              for j in range(2)] for i in range(2)])
        le(0, opposite)
        same(full, opposite.sum())
        le(opposite.trace(), full)
        if z == parity:
            naive = info((0,), (2,), (1, 3, 4)) + info((1,), (3,), (0, 2, 4))
            same([full, opposite.trace(), naive], [1, 0, 2])
        terms += 1
    return terms


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    total, exact = rectangles()
    print(f"{total} integer rectangle tests including {exact} with zero defect")
    print(f"{grid()} switch posteriors checked including zero-weight events")
    count, coupled = experiments()
    print(f"{count} clipped mass and entropy tests with {coupled} coupled laws of positive defect")
    print(f"{chain()} binary transcript partitions checked up to complement")
    print("Negative controls detected three coefficient changes and excess conditioning")
    print("PASS (exact grid inequalities and absolute tolerance 3e-11 elsewhere)")


if __name__ == "__main__":
    main()
