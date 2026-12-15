"""Small codes and mask families, followed by finite scalar estimates."""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isqrt, sqrt
import numpy as np


def nonpositive(x, y):
    """Decide x + y sqrt(2) <= 0 for integers x,y."""
    if y > 0:
        return x <= 0 and x*x >= 2*y*y
    return x <= 0 or x*x <= 2*y*y


def at_most(a, b):
    return nonpositive(a[0]-b[0], a[1]-b[1])


def scale(pair, factor):
    return pair[0]*factor, pair[1]*factor


def cost(distances, n):
    # For a word pair at distance h, return 2^n times 2^(-h/2).
    # Sum the two coefficients in Z[sqrt(2)] separately.
    x = y = 0
    for h in distances:
        if h % 2:
            y += 1 << (n - (h+1)//2)
        else:
            x += 1 << (n - h//2)
    return x, y


def average(n):
    # 4^n times the mean contribution of an ordered pair of independent words.
    x, y = 1, 0
    for _ in range(n):
        x, y = 2*x+2*y, x+2*y
    hist = [scale(cost([h], n), comb(n, h)) for h in range(n+1)]
    assert (x, y) == tuple(sum(z) for z in zip(*hist))
    return x, y


def select(m):
    n = 5*m
    size = 2**m
    assert size * 2**n == 2**(6*m)
    target = average(n)
    words = []
    for index in range(size):
        # Bits above the prefix are still independent fair bits. Their
        # expected cost factor is common to both proposed next bits.
        chosen = 0
        distances = [0]*index
        for i in range(n):
            zero = [h + ((w >> i) & 1) for h, w in zip(distances, words)]
            one = [2*h+1-t for h, t in zip(distances, zero)]
            if at_most(cost(zero, n), cost(one, n)):
                distances = zero
            else:
                chosen |= 1 << i
                distances = one
        assert distances == [(chosen ^ w).bit_count() for w in words]
        assert at_most(scale(cost(distances, n), 2**n), scale(target, index))
        words.append(chosen)

    # Count all ordered label pairs directly, including any repeated words.
    total = cost(((x ^ y).bit_count() for k, x in enumerate(words)
                  for l, y in enumerate(words) if k != l), n)
    upper = scale(target, size*(size-1))
    assert at_most(scale(total, 2**n), upper)
    # A list of identical codewords exceeds the mean.
    assert not at_most((4**n * size*(size-1), 0), upper)
    return size*(size-1)


def codes():
    # Direct averaging when m=1, before any code selection.
    n = 5
    all_pairs = product(range(2**n), repeat=2)
    raw = cost(((x ^ y).bit_count() for x, y in all_pairs), n)
    assert raw == scale(average(n), 2**n)
    return sum(select(m) for m in (1, 2, 4, 8))


def power(x, k):
    result = np.array([[1]])
    for _ in range(k):
        result = np.kron(result, x)
    return result


def masks():
    # Three small mutually unbiased product bases give toy subfamilies.
    h = np.array([[1, 1], [1, -1]])/sqrt(2)
    phase_h = np.diag([1, 1j]) @ h
    count = 0
    for m in (2, 3, 4):
        d = 2**m
        bases = (np.eye(d), power(h, m), power(phase_h, m))
        for size in (2, 3):
            for family in combinations(bases, size):
                for length in range(1, min(2, d//4)+1):
                    for labels in combinations(range(d), length):
                        isometries = [x[:, labels] for x in family]
                        overlap = max(np.linalg.norm(x.conj().T @ y, 2)
                                      for x, y in combinations(isometries, 2))
                        average_projector = sum(x @ x.conj().T for x in isometries)/size
                        mass = np.linalg.eigvalsh(average_projector)[-1]
                        upper = (1 + (size-1)*overlap)/size
                        assert mass <= upper + 2e-11
                        if size == 2:
                            assert abs(mass-upper) < 2e-11
                            assert mass > 1/size + 1e-6
                        count += 1
        # With every cyclic shift as a mask, every label gives exactly I/d.
        shifts = [np.roll(np.eye(d, dtype=np.int64), i, axis=0) for i in range(d)]
        for k in range(d):
            mixed = sum(np.outer(x[:, k], x[:, k]) for x in shifts)
            np.testing.assert_array_equal(mixed, np.eye(d, dtype=np.int64))
    return count


def ceiling_root(n):
    return isqrt(n-1)+1


def bounds():
    # Work with exponents and rational upper bounds. No large state is built.
    assert Q(1, 2) < Q(17, 24)**2
    assert 2*Q(41, 48)**5 < Q(15, 16)
    assert 2*15**16 < 16**16
    for s in (16, 24, 32):
        m = 2**s
        n = 5*m
        alpha = Q(1, m**2)
        eps = Q(1, m**4)
        masks_per_side = m**12
        cap = m**2
        assert (n+m, masks_per_side) == (6*m, 2**(12*s))
        assert m//16 >= 32*s
        bad = Q(1, m**32)
        failure = Q(3, m**2)
        assert 1-(1-bad)*(1-alpha)**2 <= bad+2*alpha < failure < Q(1, 2)
        # Bound ln m by s. Use h_2(bad) <= bad(32s+2).
        penalty = (32*s + 2 + 12*m)*bad
        root = Q(4, m**15)
        assert root**2 >= 12*m*bad
        # Each union bound is smaller than exp(-2), using s/2 < ln m < s.
        assert masks_per_side*eps**2/32 > 8
        assert m >= 5*s
        assert Q(24*s+2, m**5) + Q(1+2*s+12, m**2) < Q(16*s, m**2)
        overlap = Q(ceiling_root(256*s), m)
        assert overlap < 1
        # Round the one-bit lower bounds down and the post-loss upper bound up.
        overhead = 2*failure*m + 2*(2*s+2)*failure + 2*(1+12*s)
        lower_before = int(m-overhead)
        lower_after = int(m//2-overhead)
        upper = 2*s + penalty + (m+2)*(Q(1, 2)+overlap + cap*eps + 2*m*root/alpha)
        upper_after = -(-upper//1)
        assert 0 < lower_after < upper_after < lower_before < m
        all_masks = penalty + (m+2)*(2*eps + 2*root/alpha)
        assert all_masks < Q(3, m**3)
        print(f"2^{s:<2} {6*m:>13} {12*s:>10} {lower_before:>12} {lower_after:>12}"
              f" {upper_after:>12} {lower_before-upper_after:>12}")


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    count = codes()
    print("All 1024 ordered five-bit word pairs gave the predicted mean")
    print(f"Four selected codes checked exactly over {count} ordered label pairs")
    print(f"{masks()} list bounds checked for small mask subfamilies")
    print("Negative controls detected identical words and an omitted overlap term")
    print("m     local qubits  mask bits    before LB     after LB     after UB      loss LB")
    bounds()
    print("Padding below m^-32 and full-mask upper bound below 3 m^-3 in all three rows")
    print("PASS (integer and rational tests, matrix tolerance 2e-11)")


if __name__ == "__main__":
    main()
