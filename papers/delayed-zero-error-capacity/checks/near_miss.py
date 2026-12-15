"""A rational upper bound on the least overlap for the D=6 complement.

For x0=v/||v||, the projector x0 x0^T is rational. Project it onto the full
graph T by solving its rational Gram equations, then check the residual in
all 36 entries. No optimizer or floating-point decision is used.
"""
from fractions import Fraction as Q
from decimal import Decimal, localcontext
from pathlib import Path
from math import lcm
import json

if not __debug__:
    raise RuntimeError("Use normal assertions")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def solve(g, b):
    """Fraction-free elimination, positive definite leading minors."""
    n = len(b)
    a = [row + [z] for row, z in zip(g, b, strict=True)]
    previous = 1
    for i in range(n):
        pivot = a[i][i]
        assert pivot > 0
        for j in range(i+1, n):
            for k in range(i+1, n+1):
                a[j][k], rem = divmod(pivot*a[j][k]-a[j][i]*a[i][k], previous)
                assert rem == 0
        previous = pivot
    x = [Q(0)]*n
    for i in reversed(range(n)):
        x[i] = Q(a[i][-1] - dot(a[i][i+1:n], x[i+1:]), a[i][i])
    assert [dot(row, x) for row in g] == b
    return x


def main():
    w = json.loads(Path(__file__).with_name("helper.json").read_text(encoding="utf-8"))["W"]
    rows = [[Q(t) for t in row] for row in w]
    scale = lcm(*(x.denominator for row in rows for x in row))
    rows = [[int(x*scale) for x in row] for row in rows]
    basis = []
    for k in range(0, 15, 3):
        a,b,c = rows[k:k+3]
        for u,v in ((a,b),(b,c)):
            for r,s in ((a,b),(b,c)):
                basis.append([u[i]*r[j]+v[i]*s[j] for i in range(6) for j in range(6)])
    v = [4869811440,6600216759,2790508655,-4825107595,910620362,-907878834]
    z = [x*y for x in v for y in v]
    norm = dot(v, v)
    gram = [[dot(a,b) for b in basis] for a in basis]
    coeffs = solve(gram,[dot(a,z) for a in basis])
    residual = [(x-dot(column,coeffs))/norm for x,column in zip(z,zip(*basis),strict=True)]
    assert all(dot(a,residual)==0 for a in basis)
    dist2 = dot(residual,residual)
    assert Q("8.43252900e-8") < dist2 < Q("8.43252902e-8")
    with localcontext() as ctx:
        ctx.prec=35
        value = Decimal(dist2.numerator)/Decimal(dist2.denominator)
        print("PASS  residual orthogonal to all 20 graph generators over Q")
        print("PASS  8.43252900e-8 < dist(x0 x0^T,T)^2 < 8.43252902e-8")
        for n in (1,2,3):
            print(f"n={n}  squared product residual {(value**n):.9E}")


if __name__=="__main__":
    main()
