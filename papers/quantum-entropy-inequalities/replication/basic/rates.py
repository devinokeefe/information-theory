"""Exact rate arithmetic in Sections 7.4 to 7.7, after the analytic estimates.

Test each linear identity on a coordinate basis for each way of choosing
the smaller of the two deficits on every letter. No physical state is needed.
"""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

# Use the block entropies as independent symbols. Deficits and the exponents
# of the singular-value weights also get their own basis directions.
pairs = ((0, 4), (2, 5), (1, 6), (3, 7))  # AC, BC, AD, BD
names = ("a b r e u v sAC sBC sAD sBD "
         "A1 A2 B1 B2 C1 C2 D1 D2 p WAC WBC WAD WBD dt de").split()
for choice in product((0, 1), repeat=4):
    for name in names:
        row = [F(k == name) for k in names]
        a, b, r, e, u, v = row[:6]
        s, d = row[6:10], row[10:18]
        p, w, dt, de = row[18], row[19:23], row[23], row[24]
        m = sum(d[2*i+t] for i,t in enumerate(choice))
        A, B, C, D = (d[2*i+1-t] for i,t in enumerate(choice))
        delta, lam = A+B+C+D, sum(d)
        theta, eta = delta/2+dt, m+de
        assert delta + m == lam
        # Squared norm exponents of the two errors for the complete stack.
        assert (C-2*theta)+(A+B+D) == -2*dt
        assert (D-4*theta)+(A+B+C+2*theta) == -2*dt
        assert m-eta == -de
        pair = [s[k]+d[left]+d[right]-w[k]
                for k,(left,right) in enumerate(pairs)]
        assert sum(pair) == sum(s)+lam-sum(w)
        gA, gB, gCD, gAB = a-eta, b-eta, e-eta, r+p
        gABC = u+p-w[0]-w[1]-4*theta-eta
        gABD = v+p-w[2]-w[3]-8*theta-eta
        # Upper bounds, in the same units as the input entropies.
        neg_I = gAB+sum(pair)-gA-gB-gCD-gABC-gABD
        bound_L = 2*neg_I+2*gAB-gA-gB
        G = r+sum(s)-a-b-e-u-v+13*lam
        Z = 2*G+2*r-a-b+2*lam
        assert neg_I == G-6*lam-m-p+12*dt+5*de
        assert bound_L == Z-14*lam+24*dt+12*de
print("PASS revised rate identities, 16 orientations and 25 basis directions")
