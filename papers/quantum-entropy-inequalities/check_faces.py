"""Integer checks of the exposed faces and retractions in Section 6.

Run with Python 3.10 or later. Each bit indexes a register in color-major order.
We test RJ on a basis of arbitrary tables and compute the equivalence classes
of cuts forced by the exposing equalities. The tests cover small arities,
leaving the general cone inclusions to the proofs.
"""

from itertools import combinations


def cost(h, a, b, c, u, f, whole):
    """Evaluate the pure-state cost r, with f contained in v."""
    abc = a | b | c
    v = whole ^ (abc | u)
    assert not (abc & u or f & ~v)

    def cond(x, y):
        assert not x & y
        return h(x | y) - h(y)

    eta = cond(u, f) + cond(a, b) - cond(u | a, f | b)
    eta += cond(u, a) - cond(u, abc)
    return cond(a, u) + cond(b, v) + h(v) - h(u) + 2 * eta


def check(k, direct):
    """Use three copies and a flag, or four copies and group color four.

    In the four-copy case group only for retraction. To expose the image,
    use each copy in turn with the three others and the purifier as anchors.
    """
    labels = range(1 << k)
    full = (1 << k) - 1
    single = [1 << i for i in range(k)]
    triples = [(i, i << k, i << (2 * k)) for i in single]
    fourth = [i << (3 * k) for i in single]
    flag = sum(fourth) if direct else fourth[0]
    purifier = 1 << (4 * k if direct else 3 * k + 1)
    whole = 2 * purifier - 1
    cuts = range(purifier)

    # Each cut of the purified lift reads one coordinate of the input table.
    image = [0]
    for entry in single * 3 + (single if direct else [full]):
        image += [s | entry for s in image]
    image += image[::-1]
    assert len(image) == whole + 1
    assert all(image[t | flag] == full for t in cuts)

    def retract(h, on_lift=False):
        slack = 0
        for a, b, c in triples:
            w = h(a | b | c) + cost(h, a, b, c, flag, purifier, whole)
            if on_lift:
                assert w == h(a | b | c) == h(a) == h(b) == h(c)
            slack += 3 * w - h(a) - h(b) - h(c)
        scale = (1 << k) * (2 * k + 2) * slack
        return [h(t) + scale * sum(bool(t & d) for d in labels) for t in labels]

    for j in range(1, full + 1):
        result = retract(lambda t: int(image[t] == j), on_lift=True)
        assert result == [int(t == j) for t in labels]

    # An independent bit in the first register tests the correction off the
    # lift. Its purification gives r = 6, hence three slacks 6, 7, 7.
    noisy = retract(lambda t: int((t & (1 | purifier)).bit_count() == 1))
    for t in labels:
        count = (1 << k) - (1 << (k - t.bit_count()))
        assert noisy[t] == (t & 1) + 40 * (k + 1) * len(labels) * count

    parent = list(cuts)

    def root(t):
        while parent[t] != t:
            parent[t] = parent[parent[t]]
            t = parent[t]
        return t

    def identify(s, t):
        assert image[s] == image[t]
        parent[root(s)] = root(t)

    for i, triple in enumerate(triples):
        group = (*triple, fourth[i] if direct else flag)
        for a in group if direct else triple:
            peers = sum(group) ^ a
            anchors = [v for v in group if v != a] + [purifier]
            assert len(set(anchors)) == 4
            for v, w in combinations(anchors, 2):
                # The exposing weak-monotonicity sum vanishes identically.
                lhs = sorted((image[a | v], image[a | w]))
                assert lhs == sorted((image[v], image[w]))
            # All pair sums zero force each conditional to vanish. For t
            # containing a peer, SSA bounds S(a|t) above by zero and weak
            # monotonicity against the purifier bounds it below by zero.
            for t in cuts:
                if t & peers and not (t & a):
                    identify(t | a, t)

    if not direct:
        # The remaining flag equality now reads 2(S(flag) - S(color 1)) = 0.
        first, second = full, full << k
        assert root(first) == root(second)
        assert root(first | flag) == root(second | flag) == root(flag)
        identify(flag, first)

    # No residual freedom beyond one value per label subset, including empty.
    assert all(root(t) == root(image[t]) for t in cuts)
    assert len({root(t) for t in cuts}) == len(labels)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions")
    for k in range(1, 5):
        check(k, direct=False)
        check(k, direct=True)
        print(f"k={k}: both retractions and exposed faces OK")
