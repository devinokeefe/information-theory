"""Exact checks of the affine encoder of Section 7 at j = 1.

The tag group is Z/9 x Z/19. Both field rows and the parity check use
GF(256). For each of the 513 edges, verify the zero word and a basis
of the parity hyperplane. The encoding and fixed-tag decoder are affine
in the input. A dense word on each edge checks the same conventions.
Only the Python standard library is needed.
"""

from functools import reduce
from itertools import combinations, product
from operator import xor

p = 3
L = 2 * p**2 + 1
group = list(product(range(3 * p), range(L)))
S = [(i, i**2) for i in range(p)]
m, r = len(group), len(S)
q, beta = 256, 23
label = {c: i + 1 for i, c in enumerate(group)}
tag = {value: c for c, value in label.items()}


def multiply(a, b):
    """Polynomial multiplication modulo x^8+x^4+x^3+x+1."""
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a >= q:
            a ^= 0x11B
    return result


mul = [[multiply(a, b) for b in range(q)] for a in range(q)]
# Every nonzero residue must have an inverse.
inverse = [0] + [row.index(1) for row in mul[1:]]


def add(a, b):
    return ((a[0] + b[0]) % (3 * p), (a[1] + b[1]) % L)


def sub(a, b):
    return ((a[0] - b[0]) % (3 * p), (a[1] - b[1]) % L)


def pi(c):
    return c[0] % p


def dot(row, word):
    return reduce(xor, (mul[row[v]][a] for v, a in word.items()), 0)


def construct():
    assert m == 171 and r == p == 3 and m < q <= 2 * m and 1 < beta < q
    assert len(tag) == m and 0 not in tag
    assert {pi(s) for s in S} == set(range(p))
    for a, b, c in product(S, repeat=3):
        assert add(a, b) != add(c, c) or a == b == c

    left = {c: {add(c, s) for s in S} for c in group}
    right = {d: {sub(d, s) for s in S} for d in group}
    z = [{} for _ in range(p)]
    for c in group:
        u = pi(c)
        for v in left[c]:
            assert v not in z[u]
            z[u][v] = label[c]
    assert all(set(row) == set(group) for row in z)

    rows = {}
    minors = 0
    for c in group:
        h = {v: z[pi(c)][v] ^ label[c] for v in group}
        k = {v: mul[h[v]][label[v]] for v in group}
        rows[c] = h, k
        assert {v for v in group if h[v] == k[v] == 0} == left[c]
        for a, b in combinations(set(group) - left[c], 2):
            det = mul[h[a]][k[b]] ^ mul[h[b]][k[a]]
            assert det and det == mul[mul[h[a]][h[b]]][label[a] ^ label[b]]
            minors += 1
    print(f"All {minors:,} outside minors passed in GF(256).")
    return left, right, z, rows


def round_trip(A, t, c, d, z, right, rows, lift):
    """Missing dictionary entries are zero. B differs at the hidden site."""
    B = A.copy()
    B[t] = A.get(t, 0) ^ 1
    u = pi(c)
    h, k = rows[c]
    first = dot(h, A) ^ mul[beta][label[c]]
    second = dot(k, A)
    outside = {v: x for v, x in A.items() if v not in right[d]}

    for total, word in enumerate((A, B)):
        assert reduce(xor, word.values(), 0) == total
        assert (dot(h, word) ^ mul[beta][label[c]]) == first
        assert dot(k, word) == second
        assert {v: x for v, x in word.items() if v not in right[d]} == outside
        decoded = mul[first ^ dot(z[u], word)][inverse[beta ^ total]]
        assert tag[decoded] == c

    # The joint decoder uses only (u, first, second) and (d, outside).
    recovered_s = lift[(pi(d) - u) * pow(2, -1, p) % p]
    recovered_t = sub(d, recovered_s)
    recovered_c = sub(recovered_t, recovered_s)
    h, k = rows[recovered_c]
    a, b = sorted(right[d] - {recovered_t})
    v0 = first ^ mul[beta][label[recovered_c]] ^ dot(h, outside)
    v1 = second ^ dot(k, outside)
    det = mul[h[a]][k[b]] ^ mul[h[b]][k[a]]
    assert det != 0
    word = outside.copy()
    word[a] = mul[mul[k[b]][v0] ^ mul[h[b]][v1]][inverse[det]]
    word[b] = mul[mul[h[a]][v1] ^ mul[k[a]][v0]][inverse[det]]
    word[recovered_t] = reduce(xor, word.values(), 0)
    assert recovered_t == t and recovered_c == c
    assert recovered_s == sub(t, c)
    assert all(word.get(v, 0) == A.get(v, 0) for v in right[d])


def verify_edges(left, right, z, rows):
    lift = {pi(s): s for s in S}
    tag_pairs = set()
    # In characteristic two the basis is e_0 + e_i, i != 0.
    words = [{}] + [{group[0]: 1, v: 1} for v in group[1:]]
    for t, s in product(group, S):
        c, d = sub(t, s), add(t, s)
        u = pi(c)
        assert (u, d) not in tag_pairs
        tag_pairs.add((u, d))
        assert left[c] & right[d] == {t}
        assert rows[c][0][t] == rows[c][1][t] == 0
        for A in words:
            round_trip(A, t, c, d, z, right, rows, lift)
        dense = {v: (i * i + label[t] * i + label[s]) % q for i, v in enumerate(group)}
        dense[group[0]] ^= reduce(xor, dense.values(), 0)
        round_trip(dense, t, c, d, z, right, rows, lift)
    assert tag_pairs == set(product(range(p), group))
    print(
        f"All {len(tag_pairs)} edges passed {len(words) * len(tag_pairs):,} "
        "affine basis tests and one dense test per edge."
    )


def support_sizes():
    # The full input is uniform. A and B individually range uniformly
    # over q^(m-1) words for each t,s. Each tag c or d, and t, is uniform
    # with r preimages. The affine inversions give the five pair counts.
    single = q ** (m - 1)
    pair = m * single
    full = r * pair
    cap_C = r * q ** (r - 1)
    cap_D = m * q ** (m - r)
    # CD recovers the full input, so equality with the output alphabet
    # size proves independence and uniformity on both alphabets.
    assert cap_C * cap_D == full
    counts = [
        1,
        single,
        single,
        pair,
        cap_C,
        pair,
        pair,
        full,
        cap_D,
        pair,
        pair,
        full,
        full,
        full,
        full,
        full,
    ]
    assert all(full % n == 0 for n in counts)

    # Symmetrize by taking an independent copy with C,D interchanged.
    # Bitmasks use the order A,B,C,D. No logarithms or rounding needed.
    def swap(i):
        return (i & 3) | ((i & 4) << 1) | ((i & 8) >> 1)

    sym = [n * counts[swap(i)] for i, n in enumerate(counts)]
    for i, n in enumerate(sym):
        if i == 0:
            expected = 1
        elif i in (1, 2):
            expected = single**2
        elif i in (4, 8):
            expected = full
        elif i == 12 or i.bit_count() >= 3:
            expected = full**2
        else:
            expected = pair**2
        assert n == expected
    # x = 2b-a-2c and y = 2c-b, in the doubled table.
    assert sym[3] ** 2 * r**2 == sym[1] * sym[12] * m**2
    assert sym[12] == sym[3] * r**2
    print("Support-size identities and symmetrized coordinates passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions by running without -O.")
    verify_edges(*construct())
    support_sizes()
