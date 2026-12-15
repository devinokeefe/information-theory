"""A compressed exact round trip in GF(2^118), including a zero leading moment."""

from model import Model, adjust, check, total, word_b


def quadratic(field, linear, constant):
    """Solve X^2 + linear*X = constant as a binary linear system."""
    basis = {}
    for i in range(field.n):
        source = 1 << i
        image = field.mul(source, source) ^ field.mul(source, linear)
        while image:
            pivot = image.bit_length()-1
            if pivot not in basis:
                basis[pivot] = (image, source)
                break
            v, w = basis[pivot]
            image ^= v
            source ^= w
    check(len(basis) == field.n-1, "quadratic kernel dimension")
    x = 0
    while constant:
        pivot = constant.bit_length()-1
        check(pivot in basis, "no quadratic root")
        v, w = basis[pivot]
        constant ^= v
        x ^= w
    return x, x ^ linear


def recover_two(field, values):
    """For a promised sum of at most two distinct exponentials only."""
    a, b, c, d = values
    mul = field.mul
    det = mul(a, c) ^ mul(b, b)
    if det == 0:
        if a == 0:
            check(b == c == d == 0, "inconsistent zero sequence")
            return {}
        return {mul(b, field.inv(a)): a}
    inverse = field.inv(det)
    linear = mul(mul(a, d) ^ mul(b, c), inverse)
    constant = mul(mul(b, d) ^ mul(c, c), inverse)
    x, y = quadratic(field, linear, constant)
    check(x and y and x != y, "two distinct nonzero nodes")
    w = mul(b ^ mul(a, y), field.inv(x ^ y))
    return {x: w, y: a ^ w}


def decode_sparse(g, prefix_c, encoded_d, beta):
    u, moments = prefix_c
    d, visible = encoded_d
    t, s, c = g.from_ud(u, d)
    known = g.moments(visible, u, c, beta, 4)
    residual = [x ^ y for x, y in zip(moments, known)]
    recovered = recover_two(g.field, residual)
    a = visible.copy()
    for node, w in recovered.items():
        v = g.point(node)
        check(v != t and g.in_s(g.sub(d, v)), "inferred hidden point")
        scale = g.label(g.center(v, u)) ^ g.label(c)
        adjust(a, v, g.field.mul(w, g.field.inv(scale)))
    adjust(a, t, total(a))
    return (a, t, s), residual


def compressed(g, a, t, s, beta):
    u, c, d = g.seed(t, s)
    offset = g.field.mul(beta, g.label(c))
    return (u, offset, g.terms(a, u, c)), (d, g.outside(a, d))


def value_at(field, shorthand, i):
    _, offset, terms = shorthand
    result = offset if i == 0 else 0
    for node, weight in terms.items():
        result ^= field.mul(weight, field.power(node, i))
    return result


def test():
    g = Model(9)
    check(g.r**3 > g.m**2, "negative G")
    t = tuple(n-1 for n in g.mod)
    s = g.lift([g.p-1]*g.j)
    u, c, d = g.seed(t, s)
    v1 = d
    v2 = g.sub(d, g.lift([1] + [0]*(g.j-1)))
    check(len({v1, v2, t}) == 3, "distinct hidden coordinates")
    indices = [0, 1, 2, 3, 2**31+1, g.r//2, g.r-3, g.r-2]
    fixtures = [(), (1,), (5, 5), (g.q-2, 7)]
    cancellations = 0
    for n, coeffs in enumerate(fixtures):
        beta = [2, g.q-1, 0x15, 0x31][n]
        a = {}
        for k in (1, g.m//7, g.m-1):
            v = g.point(k)
            if not g.in_s(g.sub(d, v)):
                a[v] = (k % (g.q-1)) + 1
        check(a, "visible payload")
        for v, coeff in zip((v1, v2), coeffs):
            scale = g.label(g.center(v, u)) ^ g.label(c)
            a[v] = g.field.mul(coeff, g.field.inv(scale))
        adjust(a, t, total(a))
        b = word_b(a, t)
        check(total(a) == 0 and total(b) == 1, "word sums")

        # Only a literal prefix of four C rows and the visible D payload are decoded.
        prefix, payload = g.encode(a, t, s, beta, count=4)
        check(g.encode(b, t, s, beta, 4) == (prefix, payload), "B replacement")
        result, residual = decode_sparse(g, prefix, payload, beta)
        check(result == (a, t, s), "sparse inverse")
        check(g.from_word_c(a, prefix, beta) == g.from_word_c(b, prefix, beta) == c,
              "AC and BC")
        if len(coeffs) == 2 and residual[0] == 0:
            cancellations += 1

        # Match coefficients of the full formula without allocating the huge vector.
        symbolic = compressed(g, a, t, s, beta)
        check(symbolic == compressed(g, *result, beta), "re-encoded coefficients")
        check(symbolic == compressed(g, b, t, s, beta), "B coefficient identity")
        check(payload == symbolic[1], "D sparse representation")
        for i in indices:
            val = value_at(g.field, symbolic[0], i)
            if i < 4:
                check(val == prefix[1][i], "prefix evaluation")
            # Independent direct evaluation at row i, with B and a literal power.
            literal = g.field.mul(beta, g.label(c)) if i == 0 else 0
            for v, x in b.items():
                factor = g.label(g.center(v, u)) ^ g.label(c)
                literal ^= g.field.mul(g.field.mul(x, g.field.power(g.label(v), i)), factor)
            check(literal == val, "selected moment")
    check(cancellations == 1, "nontrivial zero zeroth moment")
    print(f"j=9 m={g.m} r0={g.r} field_bits={g.field.n} G<0")
    print(f"sparse_roundtrips={len(fixtures)} hidden_terms=0,1,2,2 "
          f"zero_leading_pair={cancellations} selected_rows={len(indices)} last_row={indices[-1]}")
    print("sparse PASS")


if __name__ == "__main__":
    test()
