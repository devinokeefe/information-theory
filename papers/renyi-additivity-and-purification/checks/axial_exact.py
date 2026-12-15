"""Rational certificates for the scalar corollaries of the axial reduction."""
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Run without -O. These checks use Python assertions.")

def tracial(p, a):
    # Check ((1-p)/p)^a >= (2-3a)/a after raising to a.denominator.
    return ((1-p)/p)**a.numerator >= ((2-3*a)/a)**a.denominator

assert not tracial(Q(3,4), Q("0.565"))
assert tracial(Q(3,4), Q("0.566"))
assert tracial(Q(3,4), Q(3,5))
assert not tracial(Q(9,10), Q(3,5))
print("Tracial threshold at p=3/4 is in (0.565,0.566). Nontracial at p=9/10 and a=3/5.")

def polynomial(t):
    return (t*t-2)**2*(1+t)**5-2916

def fifth(t):
    return t**5*(t-1)*(t+2)**3/32000

lo = Q("2.21611290")
hi = Q("2.21611291")
assert polynomial(lo) < 0 < polynomial(hi)
flo, fhi = Q("0.68628420"), Q("0.68628422")
assert flo**5 < fifth(lo) < fifth(hi) < fhi**5
assert fhi**2 < Q("0.47098604")
print("2.21611290 < t < 2.21611291. 0.68628420 < F < 0.68628422. F^2 < 0.47098604.")
