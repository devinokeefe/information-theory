"""Exact rational checks for the two-qubit example. No third-party packages."""

from fractions import Fraction as Q


def check(statement):
    # Keep verification active even when Python is run with -O.
    if not statement:
        raise ArithmeticError("A rational inequality failed.")


def multiply(a, b):
    c = [Q(0)] * (len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            c[i+j] += u*v
    return c


def check_normalization():
    """(1+3x/4+3x^2/16)^2 >= (1+3x/10)^5 on [0,1]."""
    left = [1, Q(3, 4), Q(3, 16)]
    right = [1]
    for _ in range(5):
        right = multiply(right, [1, Q(3, 10)])
    diff = [a-b for a, b in zip(multiply(left, left)+[0], right)]
    check(diff[:2] == [0, 0])
    # Factor out x^2 and replace all higher-degree negative terms by
    # their values at x=1, discarding higher-degree positive terms.
    check(diff[2] + sum(min(x, 0) for x in diff[3:]) > 0)
    print("Normalization polynomial passed.")


def tangent(p, q):
    """Exact coefficients of the affine upper bound at roots p^5,q^5."""
    x, y = p**5, q**5
    b = Q(3, 5)*(p**3-q**3)/(x-y)
    c = Q(3, 5)*(q**(-2)-p**(-2))/(x-y)
    a = p**3+q**3-b*(x+y)-c*x*y
    return a, b, c


def check_tangents():
    split = Q(3, 5)
    target = Q(1197, 1000)
    for p, q, rounded, polynomials, start, end in [
        (Q(1), Q(3, 5), (5764, 5101, 11567),
         ((6397, -48980, 104103), (6397, 57206, -104103)), Q(0), split),
        (Q(11, 10), Q(2, 5), (5916, 4751, 20335),
         ((-52715, -20980, 183015), (-52715, 250030, -183015)), split, Q(1)),
    ]:
        upper = [Q(v, 10000) for v in rounded]
        check(all(0 < x <= y for x, y in zip(tangent(p, q), upper)))
        a, b, c = upper
        for j in [0, 1]:  # z=0 or z=s
            # Coefficients of 10^6 times target*(1+.3s) - a - b*T - c*D.
            k = Q(9, 100)*c
            l = target-a-b-k
            m = Q(3, 10)*target-Q(4+j, 5)*b+2*j*k
            n = (1-2*j)*k
            check(tuple(x*10**6 for x in [l, m, n]) == polynomials[j])
            points = [start, end]
            if n > 0 and start < -m/(2*n) < end:
                points.append(-m/(2*n))
            check(min(l+t*(m+t*n) for t in points) > 0)
        print(f"Both quadratics passed on [{start},{end}].")
    # F1^2 < (1.197)^2 / 2^(8/5) < 0.47266.
    upper_square = Q(47266, 100000)
    check(target**10 < 2**8 * upper_square**5)
    return upper_square


def check_trial():
    u, v = Q(9, 10), Q(1, 10)
    weights = [27, 1, 1, 27]
    check(sum(weights) == 56)
    # The two-copy support weight is (P_i)^(4/3); remove 56^(-4/3).
    check([x**4 for x in weights] == [x**3 for x in (81, 1, 1, 81)])
    # In the Bell basis this is 41 I + 40 (bit flip on both labels).
    diag, off = Q(81+1, 2), Q(81-1, 2)
    tr = diag*(u*u+v*v)
    det = (diag*diag-off*off)*(u*v)**2
    check((tr, det) == (Q("33.62"), Q(".6561")))
    # The first block has one eigenvalue above 33.6. Its smaller
    # eigenvalue is at least determinant / trace.
    high, low = Q("33.6"), Q(".0195")
    check(high*high-tr*high+det < 0 and low*tr < det)
    bounds = [high, low, (diag+off)*u*v, (diag-off)*u*v]
    check(bounds[2:] == [Q("7.29"), Q(".09")])
    powers = [Q(i, 1000) for i in (8237, 94, 3293, 235)]
    check(all(x**3 > y**5 for x, y in zip(bounds, powers)))
    denom = Q("25.036")
    check(denom**5 > 56**4)
    check(sum(powers)/denom == Q(11859, 25036))
    lower = Q(47367, 100000)
    check(sum(powers) > lower*denom)
    return lower


def main():
    check_normalization()
    upper = check_tangents()
    lower = check_trial()
    check(lower-upper > Q(1, 1000))
    print("F1^2 < 0.47266 < 0.47367 < F2.")
    print(f"Certified gap F2 - F1^2 > {lower-upper} > 1/1000.")


if __name__ == "__main__":
    main()
