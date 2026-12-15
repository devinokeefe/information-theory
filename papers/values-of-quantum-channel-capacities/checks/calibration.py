"""Exact examples of geometric payments and self-delimiting calibration."""

from fractions import Fraction as F
from itertools import permutations, product
from math import ceil, floor


B = 19  # Illustrative normalizer for the arithmetic only.


def address(word, shift=1):
    return sum(F(shift+int(bit), 4**i) for i, bit in enumerate(word, 1))


def amount(roots, j, k, value):
    # Each claim or debt layer has half the multiplicity of its predecessor.
    n = value.denominator.bit_length()-1
    assert 0 <= value < 1 and value.denominator == 2**n
    bits = "0"*(j+k) + (format(value.numerator, f"0{n}b") if n else "")
    total, count = 0, roots
    for digit in bits:
        assert count % 2 == 0
        count //= 2
        total += count*int(digit)
    assert total == roots*value/2**(j+k)
    return total


def payments():
    codes = {"".join(x): address(x) for j in range(1, 7) for x in product("01", repeat=j)}
    for word, other in permutations(codes, 2):
        j = len(word)
        v, t = codes[word], codes[other]
        assert (v-t)**2 >= F(1, 16**(j+1)) > F(1, 2**(4*j+5))
        roots = 2**(5*j)
        paid = 2*t*amount(roots, j, 0, v) - amount(roots, j, 0, v*v)
        paid -= 2*t*t*amount(roots, j, 0, F(1, 2))
        assert paid == -roots*(v-t)**2/2**j
    cases = 0
    for j, depth, beta in product(range(1, 5), range(5), [F(0), F(1, 16), F(1, 3), F(1)]):
        n = 2**(6*j+2*depth+5)
        best = F(0)
        for digits in product(range(4), repeat=depth):
            value = sum((F(d, 4**k) for k, d in enumerate(digits, 1)), F(0))
            if value and value >= beta:
                continue
            total = 0
            parent = n//2**j
            for k, d in enumerate(digits, 1):
                roots = n//2**(j+k)
                assert 2*roots == parent
                total += amount(roots, j, k, F(d, 2**(4*j+5)))
                parent = roots
            assert F(total, B*n) == value/(B*2**(6*j+5))
            best = max(best, value)
            cases += 1
        assert 0 <= beta-best <= F(1, 4**depth)
    print(f"{len(codes)*(len(codes)-1)} ordered address pairs and {cases} admitted suffix paths")


def field(bits):
    return "1"*len(bits)+"0"+bits


def read_field(word):
    n = word.index("0")
    assert len(word) >= 2*n+1
    return word[n+1:2*n+1], word[2*n+1:]


def decode(word):
    j = word.index("0")
    assert j > 0 and len(word) >= 64*j
    code, tail = read_field(word[j+1:64*j])
    index, pad = read_field(tail)
    assert index and "1" not in pad
    return j, code, int(index, 2), word[64*j:]


def calibrate():
    cases = dyadic = 0
    for j, sign, target in product([24, 32, 41], [1, -1], [F(1, 3), F(7, 8), F(1), F(11, 7), F(1, 2**31)]):
        step = F(1, 2**(8*j))
        a = (floor if sign == 1 else ceil)(target/step)
        code = "0001101" if sign == 1 else "0010001"
        header = "1"*j+"0"+field(code)+field(format(a, "b"))
        assert len(header) < 64*j
        u = header.ljust(64*j, "0")
        suffix = "00010100"
        assert decode(u+suffix) == (j, code, a, suffix)
        # Synthetic parameters depend on the actual padded prefix.
        v = [address(u[i::64]) for i in range(64)]
        offset = 3+sum(v)/256
        slope = 1+sum(x*x for x in v)/128
        r = a*step
        q = (r-sign*step/2)/(5*offset)
        assert 0 < q < 1 and 0 < sign*(r-5*q*offset) < step
        scale = F(1, B*2**(6*j+5))
        beta = sign*(target-5*q*offset)/(5*q*slope*scale)
        assert 0 < beta < 1
        assert 5*q*(offset+sign*slope*scale*beta) == target
        dyadic += int(target == r)
        cases += 1
    assert dyadic > 0
    # Rounding in the opposite direction can put the required cut below zero.
    step = F(1, 2**192)
    assert F(1, 3) - ceil(F(1, 3)/step)*step + step/2 < 0
    assert address("1", 0) == address("10", 0) and address("1") != address("10")
    print(f"{cases} calibrated prefixes including {dyadic} exact grid points")


if __name__ == "__main__":
    payments()
    calibrate()
    print("Negative controls detected a reversed grid direction and a zero-extension collision")
    print("PASS (integer and rational arithmetic)")
