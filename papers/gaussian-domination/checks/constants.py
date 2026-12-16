"""Exact arithmetic checks for the numerical estimates in compression.tex."""
from fractions import Fraction as Q


def exp_upper(x):
    """Bound the exponential series from degree two by a geometric series."""
    assert 0 <= x <= 1
    return 1 + x + x*x/(2*(1-x/3))


def check_small_errors():
    log_two_lower = 2 * (Q(1,3) + Q(1,81) + Q(1,1215))
    assert log_two_lower > Q(693,1000)
    reciprocal_sum = 1 + Q(1,4) + Q(1,9) + Q(1,3)
    assert reciprocal_sum == Q(61,36)
    for n, x in enumerate([Q(5,12), Q(3,4), Q(1)], 1):
        assert (1+x)**2 >= n+1
        integral = 2-2*log_two_lower if n == 1 else reciprocal_sum/(2*n)
        upper = exp_upper(x) * integral
        assert upper < Q(15,16)
        print(f"n={n}   relative cost bounded by {upper} < 15/16")


def check_large_errors():
    # e^2 > 7 by the partial sum through degree four, and e < 3.
    assert 1+2+Q(4,2)+Q(8,6)+Q(16,24) == 7
    assert exp_upper(Q(1)) < 3
    # sinh(h)/h is bounded by the geometric series for 0 < h <= 1/2.
    sinh_factor = 1 + Q(1,6)*(Q(1,4)/(1-Q(1,4)))
    assert sinh_factor == Q(19,18)
    slope = 2*(1-Q(1,7))/sinh_factor
    assert slope > Q(3,2)
    interior = Q(1,7)/(1-Q(1,8))
    assert interior < Q(1,6)
    tail = 1/(1+Q(1,3))
    assert tail == Q(3,4)
    assert Q(1,6)+tail < Q(15,16)
    assert Q(15,16)+Q(1,32)+Q(1,32) == 1
    print(f"n>=4   slope at least {slope} > 3/2")
    print("Interior and tail cost bounds and final error budget passed.")


if __name__ == "__main__":
    check_small_errors()
    check_large_errors()
