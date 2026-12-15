"""Exact rational tests of the AGKL protocol in the original Eq. (6) basis."""
from fractions import Fraction as Q
from itertools import product


if not __debug__:
    raise RuntimeError("Please run Python with assertions enabled.")


def state(a, t):
    rows = [[a, 1, 1/a, 1], [1, 1/a, 1, a]]
    M = [[Q(0) for _ in range(8)] for _ in range(8)]
    for i, j in product(range(2), range(4)):
        M[4*i+j][4*i+j] = rows[i][j]
    for j in range(3):
        M[j][5+j] = M[5+j][j] = -1
    M[3][4] = M[4][3] = t
    return M


def table(a, t, damage=False):
    M = state(a, t)
    u = a*a/(2-a*a)
    x, y = [u, -u], [u, -1, 1, -u]
    if damage:
        y[1] = 0
    f, g = [1, a], [a**3, a**6, a**5, Q(1)]
    weights = {}
    P = [[Q(0)]*2 for i in range(2)]
    for h, k in product(range(2), repeat=2):
        weights[h, k] = [f[i]*g[j]*(1+(-1)**h*x[i])*(1+(-1)**k*y[j])/4
                         for i, j in product(range(2),range(4))]
        P[h][k] = sum(M[i][i]*weights[h,k][i] for i in range(8))
    # For M = G*G the Eve matrix is G diag(weights) G*.
    # Compression by G* and G is an exact zero test.
    w = [x-y for x,y in zip(weights[0,0],weights[1,1])]
    overlap = [[sum(M[i][k]*w[k]*M[k][j] for k in range(8))
                      for j in range(8)] for i in range(8)]
    assert any(any(row) for row in overlap) == damage
    return P


def check(a, t):
    P = table(a, t)
    assert P[0][0] == P[1][1] and min(sum(P,[])) > 0
    A = P[0][0]*P[1][1]
    B = P[0][1]*P[1][0]
    assert A-B == a**12*(1-a*a)**2/(2-a*a)**2 > 0
    assert sum(sum(P,[])) == (1+a*a)*(1+3*a**4)
    assert P[0][0]+P[1][1]-P[0][1]-P[1][0] == -(a*a/(2-a*a))**2*(1-a*a)**3 < 0
    # Normalized balancing gives error-to-agreement ratio sqrt(B/A).
    assert B < A and B > 0
    table(a, t, damage=True)


if __name__ == "__main__":
    params = sorted({Q(i,q) for q in range(2,31) for i in range(1,q)} |
                    {Q(1,10**6), Q(10**6-1,10**6)})
    for a in params:
        for t in (-a, -a/3, Q(0), a/2, a):
            check(a,t)
    # Exact source comparison for the trace-140 example.
    R = state(Q(2,3), Q(-2,3))
    rotate = [2,3,0,1,6,7,4,5]
    scales = [2,6,6,2,-2,-6,-6,-2]
    S = [[R[i][j]*x*y for j,y in zip(rotate,scales)]
         for i,x in zip(rotate,scales)]
    T = [[0]*8 for _ in range(8)]
    for i,value in enumerate([6,36,24,4,4,24,36,6]):
        T[i][i] = value
    for i,value in enumerate([12,24,12,4]):
        j = 4+(i+1)%4
        T[i][j] = T[j][i] = value
    assert S == T
    P = table(Q(1),Q(0))
    assert P[0][0]*P[1][1] == P[0][1]*P[1][0]
    print(len(params), 'values of a and', 5*len(params), 'exact tables checked')
    print('Corner endpoints, interior t, a=1 determinant and trace-140 filter checked')
    print('All damaged tables broke Eve equality. All raw agreements were below one half.')


