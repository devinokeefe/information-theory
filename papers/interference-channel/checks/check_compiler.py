"""Finite checks of the two changes of alphabet in Section 2.1."""
from itertools import permutations, product

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")


def cycles(r):
    left = set(range(len(r)))
    while left:
        t = min(left)
        cycle = []
        while t in left:
            cycle.append(t)
            left.remove(t)
            t = r[t]
        assert t == cycle[0]
        yield cycle


def marked_cycles():
    total = good = 0
    for n in range(1, 5):
        for k in range(1, 4):
            for r in permutations(range(n)):
                orbits = list(cycles(r))
                for marker in range(1 << n):
                    for scores in product(range(k+1), repeat=n):
                        total += 1
                        accepted = 0
                        for orbit in orbits:
                            fixed = [i for i, p in enumerate(orbit) if marker >> p & 1]
                            if len(orbit) != k or len(fixed) != 1:
                                continue
                            if len({scores[p] for p in orbit}) > 1:
                                continue
                            good += 1
                            count = sum((i-fixed[0]) % k < scores[p]
                                        for i, p in enumerate(orbit))
                            assert k*count == sum(scores[p] for p in orbit)
                            accepted += count
                        assert k*accepted <= sum(scores)
    print("Marked-cycle configurations", total, "valid cycles", good)


def inverse(p):
    return [p.index(t) for t in range(len(p))]


def check_action(a, b, c, k):
    n = len(a)
    r = range(n)
    powers = [list(r)]
    for i in range(1, k):
        powers.append([a[p] for p in powers[-1]])
    eligible = {p for p in r if c[p] == p and
                all(c[arc[p]] != arc[p] for arc in powers[1:])}
    all_slots = [arc[p] for p in eligible for arc in powers]
    assert len(set(all_slots)) == len(all_slots) == k*len(eligible) <= n
    valid = lost = exterior = 0
    for arc in powers:
        back = inverse(arc)
        sim = [back[b[arc[p]]] for p in r]
        reverse = inverse(sim)
        partial = {p: sim[p] for p in eligible if sim[p] in eligible}
        # Complete in lexicographic order, keeping only edges internal to
        # the eligible set. Validate each signed step, including inverses.
        missing_in = sorted(eligible.difference(partial))
        missing_out = sorted(eligible.difference(partial.values()))
        full = dict(partial)
        full.update(zip(missing_in, missing_out, strict=True))
        rev_full = {t: p for p, t in full.items()}
        assert full.keys() == rev_full.keys() == eligible
        for p in eligible:
            for g, target in ((sim, full), (reverse, rev_full)):
                if g[p] in eligible:
                    valid += 1
                    exterior += int(arc[p] not in eligible)
                    assert g[p] == target[p]
                else:
                    lost += 1
                    assert target[p] != g[p]
    return valid, lost, exterior


def three_names():
    cases = valid = lost = exterior = 0
    for n in range(1, 5):
        for a, b, c in product(permutations(range(n)), repeat=3):
            for k in range(1, 6):
                u, v, w = check_action(a, b, c, k)
                valid += u
                lost += v
                exterior += w
                cases += 1
    assert cases == 70245 and lost > 0 and exterior > 0
    print("Three-name configurations", cases, "retained signed steps", valid)
    print("Steps leaving the eligible set", lost,
          "retained steps with exterior intermediate points", exterior)


if __name__ == "__main__":
    marked_cycles()
    three_names()
