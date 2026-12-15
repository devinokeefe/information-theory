"""Exact enumeration of the array inequality and query construction at n=2."""
from collections import Counter
from fractions import Fraction as Q
from itertools import count, product
from math import prod

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

subsets = ((0,), (1,), (0, 1))
lists = [x for k in range(3) for x in product(subsets, repeat=k)]
points = list(product(range(2), repeat=2))


def project(x, s):
    return tuple(x[i] for i in s)


def margins(W):
    out = {s: Counter() for s in subsets}
    for x, v in W.items():
        for s in subsets:
            out[s][project(x, s)] += v
    return out


def weights(W, M, A):
    return {x: v*prod(M[s][project(x, s)] for s in A) for x, v in W.items()}


def sides(W, A, B):
    M = margins(W)
    k = len(B)+1
    first = sum(weights(W, M, A).values())**k
    second = sum(weights(W, M, B).values()) * prod(
        sum(v**k for v in M[s].values()) for s in A)
    return first, second


def exhaustive():
    # For p=N/C, 2^(C H(p_s)) = C^C / product_z N_s(z)^N_s(z).
    # Check the log version after raising to C, with no floating point.
    tests = equal = 0
    for values in product(range(3), repeat=4):
        W = dict(zip(points, values))
        if not any(values):
            continue
        M = margins(W)
        qu = (max(values) == 1 and all(
            len(set(v for v in m.values() if v)) == 1 for m in M.values()))
        for A in lists:
            N = weights(W, M, A)
            C = sum(N.values())
            M1 = margins(N)
            exp = {s: Q(C**C, prod(v**v for v in M1[s].values() if v)) for s in subsets}
            for B in lists:
                first, second = sides(W, A, B)
                rhs = Q(prod(exp[s] for s in A), prod(exp[s] for s in B))
                assert Q(second, first)**C >= rhs
                tests += 1
                if qu:
                    size = {s: sum(v > 0 for v in M[s].values()) for s in subsets}
                    assert Q(second, first) == Q(prod(size[s] for s in A),
                                                 prod(size[s] for s in B))
                    equal += 1
    print("integer log-sum inequalities checked", tests)
    print("quasi-uniform indicator ratios checked", equal)


def compile_side(A, B, left):
    atoms, parent = [], {}
    k = len(B)+1
    # Each factor is a centre with its list of sharing patterns.
    factors = [A]*k if left else [B]+[[s]*(k-1) for s in A]
    fresh = count(1)
    for leaves in factors:
        root = len(atoms)
        data = tuple(next(fresh) for _ in range(2))
        atoms.append((0, next(fresh), *data))
        if root:
            parent[root] = 0
        for pattern in leaves:
            args = tuple(data[i] if i in pattern else next(fresh) for i in range(2))
            parent[len(atoms)] = root
            atoms.append((0, next(fresh), *args))
    assert len(set(atoms)) == len(atoms) == (len(B)+1)*(1+len(A))
    assert all(len(atom) == len(set(atom)) == 4 and atom[0] == 0 for atom in atoms)
    assert all(p == 0 or parent[p] == 0 for p in parent.values())
    variables = set().union(*map(set, atoms))
    # Each variable must occur in a connected subtree.
    for var in variables:
        occ = {i for i, atom in enumerate(atoms) if var in atom}
        assert sum(v in parent and parent[v] in occ for v in occ) == len(occ)-1
    return atoms


def by_assignment(R, query):
    total = 0
    num = 1+max(max(atom) for atom in query)
    for vals in product(range(2), repeat=num):
        term = 1
        for atom in query:
            term *= R[tuple(vals[i] for i in atom)]
            if term == 0:
                break
        total += term
    return total


def query_test():
    for A, B in product(lists, repeat=2):
        for left in (True, False):
            compile_side(A, B, left)
    print("join trees verified", 2*len(lists)**2)
    R0 = {a: int(a[0] == a[1] == 0) for a in product(range(2), repeat=4)}
    R1 = {a: (sum((j+1)*v for j, v in enumerate(a))**2+2) % 5
          for a in product(range(2), repeat=4)}
    special = [
        ((), ()), (((0,),), ()), ((), ((0, 1),)),
        (((0,), (0, 1)), ((1,),)),
        (((0, 1), (0, 1)), ((0, 1),)),
        (((1,),), ((0,), (1,))),
    ]
    tested = 0
    for A, B in special:
        for R in (R0, R1):
            actual = [by_assignment(R, compile_side(A, B, s)) for s in (True, False)]
            expect = [0, 0]
            for a in range(2):
                W = {x: sum(R[(a, y)+x] for y in range(2)) for x in points}
                for s, z in enumerate(sides(W, A, B)):
                    expect[s] += z
            assert actual == expect
            tested += 1
            if R == R0 and not A and B:
                assert actual == [16, 4]
    print("direct assignment comparisons", tested)
    print("one-slice zero-one violation counts", 16, 4)


if __name__ == "__main__":
    exhaustive()
    query_test()
