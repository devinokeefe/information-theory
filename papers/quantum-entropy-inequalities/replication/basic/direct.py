"""Exact verification of three eight-register basic-cone inequalities.

Each certificate row "nI X Y Z" contributes n*I(X:Y|Z) and each row
"nW X Y Z" contributes n*(S(X|Y)+S(X|Z)). All rows sum to twice
the stated slack. Use "-" for the empty set, upper case for site 1,
lower case for site 2. No LP solver or external files are required.
"""

from itertools import combinations


REGISTERS = "ABCDabcd"
SETS = tuple(frozenset(s) for n in range(1, 9)
             for s in combinations(REGISTERS, n))


def require(ok, why):
    if not ok:
        raise ValueError(why)


def S(s):
    j = frozenset(s)
    require(j <= set(REGISTERS) and len(j) == len(s), s)
    return tuple(int(i == j) for i in SETS)


def lin(*terms):
    return tuple(sum(k*v[j] for k, v in terms) for j in range(len(SETS)))


def check_groups(*groups):
    use = ''.join(groups)
    require(len(set(use)) == len(use), groups)


def I(x, y, z=''):
    check_groups(x, y, z)
    return lin((1, S(x+z)), (1, S(y+z)), (-1, S(z)), (-1, S(x+y+z)))


def W(x, y, z):
    check_groups(x, y, z)
    return lin((1, S(x+y)), (1, S(x+z)), (-1, S(y)), (-1, S(z)))


def gamma(x, y, f, g):
    check_groups(x, y, f, g)
    return lin((1, I(x+f, y+g)), (-1, I(f, g)))


# Statement sheet, Section 7.
X1, X2 = 'AB', 'ab'
X, P, Q = X1+X2, 'CD', 'cd'
U, V = X1+'Cc', X2+'Dd'
eps = lin((1, gamma('C', 'c', X1+'D', X2+'d')),
          (1, gamma('D', 'd', X1+'C', X2+'c')),
          (1, I('Cc', 'Dd')), (1, gamma(X1, X2, P, Q)),
          (1, I('c', X2+'d', X1+'C')),
          (1, I('D', X1+'Cc', X2+'d')))
w = {j: lin((1, S(j+j.lower())), (1, eps)) for j in 'ABCD'}
L = lin(*[(1, lin((1, w[j.upper()]), (-1, S(j)))) for j in REGISTERS])
a, b, e, r = map(S, ('Aa', 'Bb', 'CcDd', X))
u, v = (lin((1, S(t)), (-1, eps)) for t in (U, V))
G = lin((1, r), (1, S('AC')), (1, S('Bc')), (1, S('aD')), (1, S('bd')),
        (-1, a), (-1, b), (-1, e), (-1, u), (-1, v), (13, L))
Z = lin((2, G), (2, r), (-1, a), (-1, b), (2, L))
D1 = lin((1, L), (-7, eps))
D2 = lin((1, Z), (-26, L), (-18, eps))
D3 = lin((2, G), (1, w['A']), (-24, L), (-19, eps))
extra = lin((7, G), (5, Z), (1, w['A']), (-112, L))
final = lin((15, G), (5, Z), (5, w['A']), (-208, L), (-76, eps))


def certify(label, slack, rows):
    terms = []
    for row in rows.strip().splitlines():
        code, *groups = row.split()
        n, kind = int(code[:-1]), code[-1]
        require(n > 0 and kind in 'IW' and len(groups) == 3, row)
        fn = I if kind == 'I' else W
        terms.append((n, fn(*('' if x == '-' else x for x in groups))))
    error = lin(*terms, (-2, slack))
    require(not any(error), (label, [(s, v) for s, v in zip(SETS, error) if v]))
    print(f'{label} verified in {len(SETS)} coordinates with {len(terms)} rows')


certify('Lambda - 7 eps', D1, """
1I A bCcDd a
1W A a BCD
1I a BCcDd A
1W a A bcd
1I B AaCcDd b
1W B b CD
1I AB cd CD
1I b AaCcDd B
1W b B cd
1I ab CD cd
1I C abd ABD
1I C abd c
1W C c ABD
1I ABC Dd abc
1I ABC d D
1I ABC D abd
2I c abDd ABC
1I c AaBbd C
1W c C abd
1I abc Dd ABC
1I abc D d
2I Cc Dd -
1I Cc ABD abd
1I ABCc D abd
1W D ABC d
1W d abc D
""")

certify('Z - 26 Lambda - 18 eps', D2, """
2I a C A
1I Aa Bbcd CD
2I B d b
1W AB CD abd
1I AB Cc abd
2W AB abc CD
2I AaB d b
1I ab Dd ABC
2W ab ABD cd
1W ab ABC cd
2I Aab c B
1I Bb AaCD cd
2I ABb D a
2I aBb C A
1I C Bbd c
2I C abd ABD
3I C abd c
2I AC D a
3I ABC d D
2I ABC d abc
1I AaBbC D d
3I c AaBbd C
2I c bd B
4I c ABCD abd
1I c AaD C
2I abc Dd ABC
4I Cc Dd -
2I Cc ABD abd
1I AaCc d D
1I BbCc D d
2I AaBbCc D d
4I D abcd ABC
""")

certify('2 G + w_A - 24 Lambda - 19 eps', D3, """
2I A c C
2W A a CD
2I a bd D
1W a ACD bcd
2I a C A
2W a A cd
1I Aa cd CD
1I B AaCcDd b
2I B AC c
1W B b ACD
1I AB Dd abc
2I AB CcD abd
1W AB abc CD
2I AaB d b
1I b ACD acd
2I b D d
1W b B acd
1W b B cd
1I ab CD cd
2I Aab c B
1I C abDd c
2I C abcd ABD
1I C abd c
2I AC D a
2I ABC d D
2I ABC D abd
2I ABC c abd
2I c abDd ABC
1I c ABD abd
2I c ABD C
2I abc Dd ABC
2I abc D d
2I abc D ABC
6I Cc Dd -
2I Cc abd ABD
1I Cc ABD abd
2I D abcd ABC
2I ABCD d abc
""")

require(lin((1, extra), (4, D3)) == final, 'combination')
print('Final slack equals extra s=3 slack + 4 times the last certified slack')


# Opening table, (x,y,z) = (0,1,2). A monotone submodular table.
def witness(s):
    distinct = frozenset(t.upper() for t in s)
    if len(distinct) <= 1:
        return 2*len(distinct)
    return 3 if len(distinct) == 2 and distinct != set('CD') else 4


for t in (frozenset(),) + SETS:
    available = set(REGISTERS) - t
    for i in available:
        require(witness(t | {i}) >= witness(t), ('monotonicity', t, i))
    for i, j in combinations(available, 2):
        require(witness(t | {i}) + witness(t | {j}) >=
                witness(t) + witness(t | {i, j}), ('submodularity', t, i, j))


def at_witness(form):
    return sum(k*witness(t) for t, k in zip(SETS, form))


require(tuple(map(at_witness, (eps, L, G, Z, w['A'], extra, final))) ==
        (0, 0, -1, 0, 2, -5, -5), 'witness evaluation')
print('Basic witness verified. Both extra and final slacks are -5.')


