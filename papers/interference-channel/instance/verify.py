"""Deterministic finite checks for the symbolic channel and its intended code.

Run python -I verify.py. These checks do not prove the converse or test
noncomputability. There are no third-party dependencies or network calls.
"""
import random
import sys
from pathlib import Path

HERE = str(Path(__file__).resolve().parent)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import observable as obs
import channel as ch
import witness as wt

if not __debug__:
    raise RuntimeError("Run without the -O option so assertions are enabled.")

rng = random.Random(34520087)


def bitstring(n):
    return rng.randbytes(n).translate(bytes(i & 1 for i in range(256)))


def permutation(n):
    z = list(range(n))
    rng.shuffle(z)
    return tuple(z)


def skip(message, function, *args):
    """Ensure the intended invalid symbol is rejected."""
    try:
        function(*args)
    except ValueError as error:
        assert message in str(error)
        return
    raise AssertionError("an invalid symbol was accepted")


def check_generator():
    generators = wt.both({obs.A: (1, 2, 0), obs.BGEN: (2, 1, 0),
                          obs.C: (1, 0, 2)})
    index = 0
    first = []
    # On this action 973 varies by vertex and 981 accepts every vertex.
    # The direct check of 983 below is separate from this comparison.
    for counter, state, term, answer, register in wt.schedule(generators):
        if state != obs.DONE:
            continue
        index += 1
        assert counter[2:] == (index, 0, 0, 0)
        assert answer == wt.interpret(index, generators)
        if index < 10:
            first.append(counter[0])
        if index >= 982:
            break
    assert first == [10, 24, 41, 61, 84, 110, 139, 171, 206]
    assert wt.interpret(973, generators) == (0, 1, 0)
    assert wt.interpret(981, generators) == (1, 1, 1)
    assert wt.interpret(983, generators) == (1, 0, 1)
    print("Counter outputs match direct programs 1 through", index)


def check_model():
    graph = wt.truncation()
    perms = graph.complete()
    n = len(graph.colours)
    for i in range(n):
        assert wt.score_at(i, perms, graph.colours) == (0, 0), i
    print("All local checks pass at each of", n, "truncation vertices")
    # Introduce an illegal terminal signal and a broken list.
    r = graph.levels[0][0][0]
    graph.field(r, obs.SIGNAL, 1)
    assert wt.score_at(r, perms, graph.colours) == (1, 1)
    graph.field(r, obs.SIGNAL, 0)
    a = graph.levels[2][0][1]
    b = graph.lists[a, obs.U][0]
    graph.field(b, obs.FIRST, 0)
    assert wt.score_at(a, perms, graph.colours) == (0, 1)
    graph.field(b, obs.FIRST, 1)
    # Inactivate the second matched bead on a continuation.
    c = graph.levels[2][1][0]
    left, right = graph.lists[c, obs.S]
    graph.field(right, obs.ACTIVE[obs.D, obs.S], 0)
    assert wt.score_at(left, perms, graph.colours) == (0, 1)
    # A single longer history. Its root has no duration packing, and its
    # absent branching signal above the accepting leaf is deliberate.
    solo = wt.Model()
    end = solo.histories(206, {g: (0,) for g in obs.GENERATORS})
    assert len(end) == 1
    solo.field(end[0], obs.SIGNAL, 1)
    q = solo.complete()
    for state, group in enumerate(solo.levels[206]):
        assert wt.score_at(group[0], q, solo.colours) == (0, int(state == 0))
    print("Three corruptions detected and an isolated accepting history checked")


def check_tags():
    m = ch.M
    assert (obs.H, obs.G, obs.R, ch.K, ch.READS, ch.J - 1, ch.CELLS, m,
            ch.W, ch.L) == (6, 63, 38, 84, 352, 1515, 1700, 354762, 10200,
                             125856431776)
    edges = 0
    for x in range(m):
        assert ch.edges_before(x) == edges
        neighbours = ch.neighbours(x)
        assert 1 <= len(neighbours) <= 3
        for y in neighbours:
            assert x != y and x in ch.neighbours(y)
            edges += y > x
    assert edges == ch.EDGES == ch.edges_before(m)
    print("Forest and prefix counts checked at all", m, "slots")
    ranks = [0, 1, ch.NONEDGES - 2, ch.NONEDGES - 1]
    for i in list(ch.OFFSETS) + [rng.randrange(m) for _ in range(2000)]:
        ranks += [ch.nonedges_before(i) + d for d in range(-2, 3)]
    for rank in ranks:
        if 0 <= rank < ch.NONEDGES:
            x, y = ch.nonedge(rank)
            assert 0 <= x < y < m and y not in ch.neighbours(x)
            actual = ch.nonedges_before(x) + y - x - 1
            actual -= sum(x < z < y for z in ch.neighbours(x))
            assert actual == rank
    print("Nonedge ranks checked at component boundaries and random rows")
    # Two constant payloads cover all possible choices in each cell,
    # since no filling decisions depend on bits in any other cell.
    examples = [0, 1, 2, 4, 99, 199, 200, ch.OFFSETS[62],
                ch.OFFSETS[obs.G] + 99, ch.OFFSETS[-2], m - 1]
    cases = [4*i for i in examples]
    for x, y in [(0, 3), (0, 99), (1, 2), (198, 200), (202, 400),
                 (0, m - 1), (m-3, m-1)]:
        row = ch.nonedges_before(x)
        rank = row + y - x - 1 - sum(x < j < y for j in ch.neighbours(x))
        assert ch.nonedge(rank) == (x, y)
        cases.append(4*m + 2*rank)
    for tag in cases:
        forced, index = ch.tag_group(tag)
        assert index == 0
        pools = []
        for d, force in enumerate(forced):
            union = set()
            for bit in (0, 1):
                data = (bit,) * ch.CELLS
                mask = ch.input_mask(tag+d, data)
                assert ch.decode_mask(mask) == data
                assert set(force) <= set(mask)
                union.update(mask)
            for j, pool in enumerate(pools):
                assert pool & union == set(forced[j]) & set(force)
            pools.append(union)
        if len(pools) == 4:
            assert pools[0] & pools[1] == {tag // 4}
            assert not ((pools[0] & pools[2]) | (pools[1] & pools[3]))
    skip("tag", ch.tag_group, ch.L)
    skip("adjacent", ch.decode_mask, tuple(range(ch.W)))
    print("Payload-independent tag intersections checked on", len(cases), "groups")


def proper(p):
    """Three-colour the nontrivial cycles of one permutation."""
    result = [-1]*len(p)
    for i in range(len(p)):
        if result[i] != -1:
            continue
        x, cycle = i, []
        while not cycle or x != i:
            cycle.append(x)
            x = p[x]
        for j, y in enumerate(cycle):
            result[y] = j % 2
        if len(cycle) % 2 and len(cycle) > 1:
            result[cycle[-1]] = 2
    assert all(i == j or result[i] != result[j] for i, j in enumerate(p))
    return tuple(result)


def simulate(g, colours, mode):
    n = len(colours)
    # All permutations are fixed across messages. Probe strings and tags vary.
    tags = [rng.randrange(ch.L) for _ in range(n)]
    tags[0] = 4*ch.OFFSETS[obs.G] + 1
    probes = [tuple(bitstring(ch.K)) for _ in range(n)]
    path_maps = [[wt.endpoint(i, path, g) for i in range(n)] for path in obs.WORDS]
    tri = [proper(pi) for pi in path_maps]
    moved = [tuple(int(perm[i] != i) for perm in path_maps) for i in range(n)]
    chains = [[] for _ in range(n)]
    for j, path in enumerate(ch.CHAIN_PATHS):
        if j < ch.READS:
            low = obs.COLOURS[j][1]
            values = [(c >> low) & 1 for c in colours]
        elif j < ch.READS + ch.K:
            values = [p[j - ch.READS] for p in probes]
        else:
            values = tri[j - ch.READS - ch.K]
        seq = [values]
        for step in reversed(path):
            seq.append(tuple(seq[-1][g[step][i]] for i in range(n)))
        for i, row in enumerate(zip(*seq)):
            assert row[-1] == values[wt.endpoint(i, path, g)]
            chains[i].append(row)
    # Compute each target component from a given source component or path.
    declarations = [tuple((c >> j) & 1 for j in range(obs.R)) + mm
                    for c, mm in zip(colours, moved)]
    c_masks, dsts, rewards = [], [], []
    for i in range(n):
        src, dst, raw = ch.cell_data(colours[i], probes[i], moved[i], chains[i])
        z, err = wt.score_at(i, g, colours)
        assert raw == z - obs.PENALTY * err
        c_masks.append(ch.input_mask(tags[i], src))
        dsts.append(dst)
        rewards.append(raw)
    v = [bitstring(ch.M) for _ in range(n)]
    u = [bytearray(ch.M) for _ in range(n)]
    # src_pos records P^{-1} on Z. It is code knowledge given the tags
    # and probes. The same P moves sender 1's V without that knowledge.
    masks, src_pos = [], []
    csets = [set(cc) for cc in c_masks]
    for i in range(n):
        zz, source = [], []
        for j, (lo, hi) in enumerate(zip(ch.OFFSETS, ch.OFFSETS[1:])):
            key = g[j+1][i] if j < obs.G else i
            flip = j >= obs.G and declarations[i][j-obs.G]
            block = v[key][lo:hi]
            u[i][lo:hi] = block[::-1] if flip else block
            for pos in range(lo, hi):
                origin = lo + hi - 1 - pos if flip else pos
                if origin in csets[key]:
                    zz.append(pos)
                    source.append((key, origin))
        assert ch.decode_mask(zz) == dsts[i]
        masks.append(tuple(zz))
        src_pos.append(source)
    observed, extra, desired = [], [], []
    v_first = [bytearray(ch.M) for _ in range(n)]
    v_second = {}
    for i in range(n):
        size = ch.Q + rewards[i]
        first = ch.User1(v[i], bytes(u[i]), rng.randrange(ch.M1), size-1, i % 2)
        payload = bitstring(ch.W)
        desired.append(payload)
        second = ch.User2(tags[i], probes[i], colours[i], moved[i],
                          tuple(chains[i]), masks[i], payload,
                          rng.randrange(ch.M2), (i + 1) % 2)
        x, y = ch.transmit(first, second)
        c, z, select, q, comp, uz, priv, bonus, bit = x
        assert (c, z, select, q) == (c_masks[i], masks[i], second.selector, size)
        assert (priv, bonus, bit) == (first.private, size-1,
                                       first.extra if select else None)
        assert y[:4] == (tags[i], probes[i], select, second.private)
        assert y[4] == uz
        observed.append(y[5])
        # Decoder 1 has C,Z. Decoder 2 recomputes both from its clean fields.
        rem = iter(comp)
        for j in range(ch.M):
            if j not in csets[i]:
                v_first[i][j] = next(rem)
        assert next(rem, None) is None
        for (t, pos), raw in zip(src_pos[i], uz):
            v_first[t][pos] = raw
            assert (t, pos) not in v_second
            v_second[t, pos] = raw
    assert v_first == v
    for i in range(n):
        recovered = bytes(b ^ v_second[i, j] for b, j in zip(observed[i], c_masks[i]))
        assert recovered == desired[i]
    print("Both raw data decoders and ports checked for", mode, "at block size", n)


def check_channel():
    # Padding is a perfect finite model with zero reward. Random colourings
    # may be invalid but forecasts of the received bonus must still match.
    for n, mode in [(1, "identity"), (3, "odd cycles"), (6, "random actions")]:
        g = wt.both({k: (permutation(n) if n != 3 else (1, 2, 0))
                     for k in range(1, obs.G + 1)})
        colours = [rng.getrandbits(obs.R) if n == 6 else 0 for _ in range(n)]
        simulate(g, colours, mode)


def main():
    check_tags()
    check_model()
    check_channel()
    check_generator()
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
