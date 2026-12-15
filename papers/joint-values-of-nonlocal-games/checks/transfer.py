"""Finite matrix tests of corner repair, cuts, common dilations and abstention."""

from itertools import product

import numpy as np


TOL = 4e-11
rng = np.random.default_rng(3701)


def adj(x):
    return x.conj().T


def close(x, y):
    assert np.max(np.abs(x-y)) < TOL


def leq(x, y):
    close(y-x, adj(y-x))
    assert np.linalg.eigvalsh(y-x)[0] >= -TOL


def root(x):
    values, basis = np.linalg.eigh(x)
    assert min(values) >= -TOL
    return (basis*np.sqrt(np.maximum(values, 0))) @ adj(basis)


def norm2(x):
    return np.vdot(x, x).real


def isometry(rows, cols):
    raw = rng.normal(size=(rows, cols)) + 1j*rng.normal(size=(rows, cols))
    return np.linalg.qr(raw)[0]


def repair(angle, n):
    x, z = np.eye(n), np.eye(n)
    x[:2, :2] = [[0, 1], [1, 0]]
    z[:2, :2] = np.cos(angle)*np.diag([1, -1]) + np.sin(angle)*x[:2, :2]
    group = list(product(range(2), repeat=3))

    def mul(g, h):
        a, b, c = g
        d, e, f = h
        return a ^ d ^ (c & e), b ^ e, c ^ f

    u = {(a, b, c): (-1)**a * np.linalg.matrix_power(x, b) @ np.linalg.matrix_power(z, c)
         for a, b, c in group}
    xi = max(np.linalg.norm(u[g] @ u[h]-u[mul(g, h)])/np.sqrt(n)
             for g, h in product(group, repeat=2))
    column = np.vstack([adj(u[g]) for g in group])/np.sqrt(8)
    close(adj(column) @ column, np.eye(n))
    proj = column @ adj(column)
    reg = {g: np.kron(np.eye(8)[:, [group.index(mul(g, h)) for h in group]], np.eye(n))
           for g in group}
    mean = sum(a @ proj @ adj(a) for a in reg.values())/8
    vals, basis = np.linalg.eigh(mean)
    # Include the tie at 1/2. The odd example has two eigenvalues there.
    cut = vals >= 0.5-TOL
    q = (basis*cut) @ adj(basis)
    rank = int(cut.sum())
    assert rank == (2 if n == 2 else 4)
    assert np.linalg.norm(q-proj)/np.sqrt(n) <= 4*xi+TOL
    assert abs(rank/n-1) <= 16*xi**2+TOL
    for g, a in reg.items():
        assert np.linalg.norm(a @ column-column @ u[g])/np.sqrt(n) <= xi+TOL
        close(a @ q, q @ a)
    close(reg[1, 0, 0] @ q, -q)
    xc, zc = reg[0, 1, 0] @ q, reg[0, 0, 1] @ q
    close(xc @ zc, -zc @ xc)
    p = (q+zc)/2
    v = [p, xc @ p]
    close(sum(a @ adj(a) for a in v), q)
    for i, j in product(range(2), repeat=2):
        close(adj(v[i]) @ v[j], (i == j)*p)
    if n == 2:
        assert xi < 1/8
    else:
        assert np.linalg.norm(q-proj) > 0.5


def cuts():
    values = np.array([0, 1, 1, 2, 4])/4
    s = np.diag(values)
    rho = np.linalg.norm(s)
    edges = np.unique(values**2)
    gap = 0
    for _ in range(8):
        x, y = isometry(5, 5), isometry(5, 5)
        z = 0.997*x @ y
        f = x @ y-z
        mass = weight = leakage = compressed = 0
        for a, b in zip(edges, edges[1:]):
            j = np.diag((values**2 >= b).astype(float))
            outside = np.eye(5)-j
            mass += (b-a)*np.trace(j)
            weight += (b-a)*norm2(f @ j)
            leakage += (b-a)*norm2(outside @ x @ j)
            err = j @ x @ j @ y @ j-j @ z @ j
            close(err, j @ f @ j-j @ x @ outside @ y @ j)
            compressed += (b-a)*norm2(err)
            gap = max(gap, np.linalg.norm(err-j @ f @ j))
        close(mass, rho**2)
        close(weight, norm2(f @ s))
        close(leakage, np.sum(abs(x)**2*np.maximum(0, values**2-values[:, None]**2)))
        comm = np.linalg.norm(s @ x-x @ s)
        middle = comm*np.linalg.norm(s @ x+x @ s)
        assert leakage <= middle+TOL <= 2*rho*comm+2*TOL
        delta = max(comm, np.linalg.norm(s @ y-y @ s), np.linalg.norm(s @ z-z @ s),
                    np.linalg.norm(f @ s))
        assert compressed <= 2*delta**2+4*2**2*2**2*rho*delta
    assert gap > 1e-4


def povm(n, m):
    return [adj(a) @ a for a in np.vsplit(isometry(n*m, n), m)]


def dilation(effects):
    n, m = len(effects[0]), len(effects)
    column = np.vstack(list(map(root, effects)))
    complement = np.linalg.qr(column, mode="complete")[0][:, n:]
    u = np.column_stack([column, complement])
    close(adj(u) @ u, np.eye(n*m))
    pvm = [adj(a) @ a for a in np.vsplit(u, m)]
    for i, j in product(range(m), repeat=2):
        close(pvm[i] @ pvm[j], (i == j)*pvm[i])
        close(pvm[i][:n, :n], effects[i])
    return pvm


def density(n, m):
    e, f = povm(n, m), povm(n, m)
    p, q = dilation(e), dilation(f)
    t = root(e[0])
    t *= np.sqrt(n/norm2(t))
    enlarged = np.zeros((m*n, m*n), complex)
    enlarged[:n, :n] = np.sqrt(m)*t
    mismatch = wrong = 0
    for i, j in product(range(m), repeat=2):
        base = np.trace(e[i] @ t @ f[j] @ t)/n
        actual = norm2(p[i] @ enlarged @ q[j])/(n*m)
        close(base, actual)
        wrong += actual/m
        if i != j:
            mismatch += actual
    residual = 0
    for a, b in zip(p, q):
        local = norm2(a @ enlarged-enlarged @ b)
        assert norm2(enlarged @ a-a @ enlarged) <= 2*local+TOL
        residual += local
    close(residual/(m*n), 2*mismatch)
    close(wrong, 1/m)
    assert abs(wrong-1) > 0.4


def abstention(n):
    # One alternating coordinate. Outcomes 0,1 are answers and 2 denotes abstention.
    lists = [[povm(n, 3) for _ in range(4)] for _ in range(2)]
    for family in lists:
        family[0] = [np.zeros((n, n)), np.zeros((n, n)), np.eye(n)]
    a, b = [sum(e[0]+e[1] for e in family)/4 for family in lists]
    win = np.zeros((n*n, n*n), complex)
    psi = isometry(n*n, 1)[:, 0]
    limit = finite = lower = 0
    for x, y in product(range(4), repeat=2):
        h = ((x >> 1) & y) ^ ((y >> 1) & x)
        probs = np.empty((3, 3))
        for i, j in product(range(3), repeat=2):
            cell = np.kron(lists[0][x][i], lists[1][y][j])
            probs[i, j] = np.vdot(psi, cell @ psi).real
            if i < 2 and j < 2 and i ^ j == h:
                win += cell/16
        close(probs.sum(), 1)
        s = probs[0, h]+probs[1, 1-h]
        d = 1-probs[2, 2]
        if d > TOL:
            limit += s/d/16
        else:
            close(s, 0)
        # Explicit distribution of both first ordinary answers on three copies.
        state = np.zeros((3, 3))
        state[2, 2] = 1
        for _ in range(3):
            nxt = np.zeros_like(state)
            for i, j, u, v in product(range(3), repeat=4):
                nxt[u if i == 2 else i, v if j == 2 else j] += state[i, j]*probs[u, v]
            state = nxt
        score = sum(state[i, j] for i, j in product(range(3), repeat=2)
                    if int(i == 1) ^ int(j == 1) == h)
        contribution = s*(1+(1-d)+(1-d)**2)
        assert score+TOL >= contribution
        lower += contribution/16
        finite += score/16
    assert lower <= limit+TOL <= 0.75+2*TOL
    assert lower+1e-4 < finite <= 0.75+TOL
    leq(win, np.kron(a, b))
    leq(win, 0.75*np.eye(n*n))
    leq(win, np.sqrt(0.75)*np.kron(root(a), root(b)))
    p = np.vdot(psi, np.kron(a, np.eye(n)) @ psi).real
    t = np.vdot(psi, np.kron(np.eye(n), b) @ psi).real
    w = np.vdot(psi, win @ psi).real
    assert w**2 <= 0.75*p*t+TOL
    assert np.linalg.norm(win @ np.kron(a, b)-np.kron(a, b) @ win) > 1e-5


if __name__ == "__main__":
    for angle in [0, 0.015, 0.05]:
        repair(angle, 2)
    repair(0, 3)
    cuts()
    for n in [2, 3, 5]:
        for m in [2, 3, 4]:
            density(n, m)
        abstention(n)
    print("4 Pauli repairs including a change from rank 3 to rank 4")
    print("8 spectral cut calculations and 9 common-weight dilations checked")
    print("48 question pairs with aborts, including joint abstention of probability one")
    print("Omitting an intermediate cut or the density scale changed the result")
    print("PASS (absolute tolerance 4e-11)")
