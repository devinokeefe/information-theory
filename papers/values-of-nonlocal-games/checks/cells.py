"""Integer and rational checks for the graded cells, tape and tracial slices."""

from fractions import Fraction
from itertools import product
from math import prod


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def reflected(shape):
    if not shape:
        return [()]
    inner = reflected(shape[:-1])
    return [point + (j,) for j in range(shape[-1])
            for point in (reversed(inner) if j % 2 else inner)]


def move(point, shape, sign):
    for i, x in enumerate(point):
        direction = -1 if sum(point[i+1:]) % 2 else 1
        y = x + sign*direction
        if 0 <= y < shape[i]:
            return point[:i] + (y,) + point[i+1:]
    return None


def traversal():
    boxes = sites = 0
    for k, m, pages in product(range(6), range(1, 6), range(1, 7)):
        shape = (k+1,)*m + (pages,)
        order = reflected(shape)
        require(len(set(order)) == len(order) == prod(shape), "coverage")
        require(order[:k+1] == [(j,) + (0,)*m for j in range(k+1)], "digit strip")
        for i, point in enumerate(order):
            prev = order[i-1] if i else None
            nxt = order[i+1] if i+1 < len(order) else None
            require(move(point, shape, -1) == prev, "predecessor")
            require(move(point, shape, 1) == nxt, "successor")
        sites += len(order)
        boxes += 1
    print(f"Reflected traversal: {boxes} boxes, {sites} sites, both directions")


def markers():
    dyadic = [Fraction(1, 1 << j) for j in range(31)]
    for x, y in product(dyadic, repeat=2):
        start, equal = int(x == 1), int(x == y)
        w = Fraction(0) if start else 1/(2*(x-1))
        r = Fraction(0) if equal else x*y/(x-y)
        require(abs(w) <= 1 and 2*w*(x-1) == 1-start, "start coefficient")
        require(abs(r) <= 1 and r*(x-y) == (1-equal)*x*y, "equality coefficient")
        if x >= y:
            end = Fraction(0) if equal else x/(2*(x-y))
            require(abs(end) <= 1 and 2*end*(x-y) == (1-equal)*x, "end coefficient")
    print(f"Marker coefficients: {len(dyadic)**2} ordered dyadic pairs")


def step(v, sign):
    if v is None:
        return None
    k, j, w = v
    return (k, j+sign, w) if 0 <= j+sign <= k else None


def rows():
    # Store columns of the two strip maps as basis labels. A missing
    # entry represents a zero column. Origin maps are their restrictions.
    vertices = reverse_errors = 0
    for cutoff in range(8):
        sizes = [1 << (cutoff+1-k) for k in range(cutoff+1)]
        space = {(k, j, w) for k, size in enumerate(sizes)
                 for j in range(k+1) for w in range(size)}
        maps = []
        for block in (0, 1):
            mapping = {(k, j, w): (k-1, j, w+block*sizes[k])
                       for k, j, w in space if k and j < k}
            maps.append(mapping)
            for v in space:
                target = mapping.get(v)
                require(mapping.get(step(v, 1)) == step(target, 1), "forward shift")
                reverse_errors += mapping.get(step(v, -1)) != step(target, -1)
                if target is not None:
                    k, j, _ = v
                    l, i, _ = target
                    require(1 << k == 2*(1 << l) and i == j, "marker transport")
                    # A digit at position j is common to all grades k >= j.
                    require((3*j+j*j+3) % 8 == (3*i+i*i+3) % 8, "digit transport")
        for origin in (False, True):
            live = {v for v in space if not origin or v[1] == 0}
            domain = {v for v in live if v[0] > 0 and (origin or v[1] < v[0])}
            terminal = {v for v in live if v[0] == cutoff}
            seen = set()
            for mapping in maps:
                cols = {v: w for v, w in mapping.items() if v in live and w in live}
                require(cols.keys() == domain, "initial support")
                image = set(cols.values())
                require(len(image) == len(cols) and image.isdisjoint(seen), "column Gram")
                seen |= image
            require(seen == live-terminal, "range Gram")
            require(len(terminal) == sizes[-1]*(1 if origin else cutoff+1), "terminal rank")
        vertices += len(space)
    require(reverse_errors > 0, "missed extra child position")
    print(f"Origin and strip rows: 8 cutoffs, {vertices} strip basis vectors")
    print("Negative control: the strip map need not commute with the reverse shift")


def slices():
    # Test matrices X have Gaussian integer numerators and denominator 2d.
    # The residual F = X*X - X below has denominator (2d)^2. The weight
    # entries can share any positive scale since all comparisons are homogeneous.
    tests = cuts = asymmetric = 0
    for d, case in product(range(1, 11), range(6)):
        a = range(d)
        lam = [(i*i+case*i+case) % 5 for i in a]
        size = [t*t for t in lam]
        real = [[(i+2*j+case*i*j+case) % 3 - 1 for j in a] for i in a]
        imag = [[(i*j+case*j+1) % 3 - 1 for j in a] for i in a]
        for adjoint in (False, True):
            if adjoint:
                real = [[real[j][i] for j in a] for i in a]
                imag = [[-imag[j][i] for j in a] for i in a]
            xx, ff = {}, {}
            for i, j in product(a, repeat=2):
                xx[i, j] = real[i][j]**2 + imag[i][j]**2
                u = sum(real[k][i]*real[k][j]+imag[k][i]*imag[k][j] for k in a)
                v = sum(real[k][i]*imag[k][j]-imag[k][i]*real[k][j] for k in a)
                ff[i, j] = (u-2*d*real[i][j])**2 + (v-2*d*imag[i][j])**2
            require(sum(xx.values()) <= (2*d)**2, "contraction certificate")
            mass = residual = leak = previous = 0
            for threshold in sorted(set(size)-{0}):
                width = threshold-previous
                inside = {j for j in a if size[j] >= threshold}
                mass += width*len(inside)
                residual += width*sum(ff[i, j] for i in a for j in inside)
                leak += width*sum(xx[i, j] for i in a if i not in inside for j in inside)
                previous = threshold
                cuts += 1
            require(mass == sum(size), "slice mass")
            require(residual == sum(ff[i, j]*size[j] for i, j in ff), "weighted residual")
            direct = sum(xx[i, j]*max(0, size[j]-size[i]) for i, j in xx)
            opposite = sum(xx[i, j]*max(0, size[i]-size[j]) for i, j in xx)
            asymmetric += direct != opposite
            comm = sum(xx[i, j]*(lam[j]-lam[i])**2 for i, j in xx)
            require(leak == direct, "slice leakage")
            require(leak**2 <= 4*mass*comm*(2*d)**2, "commutator bound")
            tests += 1
    require(asymmetric > 0, "undetected reversal")
    print(f"Spectral slices: {tests} matrix cases, {cuts} nonempty intervals")
    print("Negative control: reversing the leakage direction can change its integral")


if __name__ == "__main__":
    traversal()
    markers()
    rows()
    slices()
