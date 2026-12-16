"""Certify two thermal threshold gaps with exact rational arithmetic."""

from fractions import Fraction as Q
from math import comb, prod

N = 4096
TERMS = 160
PLACES = 12


def log_sum(*terms):
    """Enclose a sum of coefficient * ln(x) for positive rational x."""
    center = error = Q(0)
    for coefficient, x in terms:
        x = Q(x)
        assert x > 0
        z = (x - 1) / (x + 1)
        power = z
        for j in range(TERMS):
            center += 2 * coefficient * power / (2*j + 1)
            power *= z*z
        # The first omitted power is z**(2*TERMS+1). Keep the first
        # omitted denominator and sum a geometric series for the tail.
        error += 2 * abs(coefficient * power) / ((2*TERMS + 1) * (1 - z*z))
    return center - error, center + error


def display(label, low, high):
    """Round nonnegative bounds outwards using integers."""
    assert 0 <= low <= high
    if low == high == 0:
        print(f"  {label} = 0 (exact)")
        return
    scale = 10**PLACES

    def decimal(k):
        whole, part = divmod(k, scale)
        return f"{whole}.{part:0{PLACES}d}"

    left = (scale * low) // 1
    right = -((-scale * high) // 1)
    print(f"  {label} in [{decimal(left)}, {decimal(right)}]")


def check(name, s, p, t, eta):
    assert s in (1, -1) and 0 < eta < 1 and 0 < t < p
    assert 1 + s*p > 0 and 1 + 2*s*t > 0
    assert t * (1 + s*t) == (1 - eta) * p * (1 + s*p)
    assert (N*p).denominator == 1
    m = int(N*p)

    if s == 1:
        # Each geometric variable counts failures before the first success.
        mass = comb(N+m-1, m) * p**m / (1+p)**(N+m)
    else:
        mass = comb(N, m) * p**m * (1-p)**(N-m)
    # Summing the one-step probability recurrence telescopes at m.
    excess = m * (1 + s*p) * mass
    assert excess > 0

    # g(u) = s(1+s*u) ln(1+s*u) - u ln(u).
    entropy_terms = [(2*s*(1+s*t), 1+s*t), (-2*t, t),
                     (-s*(1+s*p), 1+s*p), (p, p)]
    if s == 1:
        # Every exponent is integral. Check exp(2g(t)-g(p)) = 1.
        assert all(c.denominator == 1 for c, x in entropy_terms)
        assert prod(x**int(c) for c, x in entropy_terms) == 1
        delta_lo = delta_hi = Q(0)
    else:
        delta_lo, delta_hi = log_sum(*entropy_terms)
        assert delta_lo > 0

    # g'(u) = ln((1+s*u)/u).
    factor = (1-eta) * (1+2*s*p) / (1+2*s*t)
    d_lo, d_hi = log_sum((eta, (1+s*p)/p), (-factor, (1+s*t)/t))
    ln2_lo, ln2_hi = log_sum((1, 2))
    gap_lo = d_lo*excess - ln2_hi - N*delta_hi
    gap_hi = d_hi*excess - ln2_lo - N*delta_lo
    assert d_lo > 0 and delta_lo >= 0 and gap_lo > 0

    print(f"{name}  n = {N}, m = {m}, t(1+s*t) = {t*(1+s*t)}")
    display("E[(T-m)_+]", excess, excess)
    display("d", d_lo, d_hi)
    display("2g(t)-g(p)", delta_lo, delta_hi)
    display("gap", gap_lo, gap_hi)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions are enabled.")
    check("Bosons", 1, Q(2), Q(1, 2), Q(7, 8))
    check("Fermions", -1, Q(1, 4), Q(23, 284), Q(3040, 5041))
