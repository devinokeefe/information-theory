"""Finite controls for the port instrument, its drift, recycling and steering.

Run with python -B -W error ports.py. Requires Python 3.8+ and NumPy.
These small instances check the formulas and tensor conventions. They do
not certify a capacity, a uniform limit, or a distillation protocol.
"""

from fractions import Fraction
from itertools import product
from math import prod

import numpy as np


TOL = 2e-10
GAP = 1e-6
NEGATIVE = set()


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def equal(x, y, label):
    check(np.max(np.abs(x - y)) <= TOL, label)


def upper(x, bound, label):
    check(x <= bound + TOL, label)


def reject(x, label):
    check(x > GAP, label)
    NEGATIVE.add(label)


def adj(m):
    return m.conj().T


def real(x):
    equal(np.imag(x), 0, "real expectation")
    return float(np.real(x))


def n2(v):
    return real(np.vdot(v, v))


def trace_norm(h):
    equal(h, adj(h), "Hermitian trace-norm argument")
    return float(np.sum(np.abs(np.linalg.eigvalsh(h))))


def psd(h, name):
    equal(h, adj(h), name)
    upper(0, np.linalg.eigvalsh(h)[0], name)


def density(h):
    psd(h, "density")
    equal(np.trace(h), 1, "trace one")


def gaussian(rng, shape):
    v = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
    return v / np.linalg.norm(v)


def reduce_to(rho, dims, keep):
    """Partial trace with retained factors in the specified order."""
    order = list(keep) + [i for i in range(len(dims)) if i not in keep]
    d = prod(dims[i] for i in keep)
    e = prod(dims) // d
    axes = order + [i + len(dims) for i in order]
    block = rho.reshape(tuple(dims) * 2).transpose(axes).reshape(d, e, d, e)
    return np.trace(block, axis1=1, axis2=3)


def move_front(op, s, count, axes):
    """Act on the specified sites and return the outputs first."""
    order = list(axes) + [i for i in range(count) if i not in axes]
    perm = np.arange(s**count).reshape((s,) * count).transpose(order).ravel()
    raw = np.kron(op, np.eye(s ** (count - len(axes)), dtype=int))
    return raw[:, np.argsort(perm)], perm


def local(op, s, count, axes):
    raw, perm = move_front(op, s, count, axes)
    return raw[np.argsort(perm)]


def act_front(k, rho):
    """Apply k on the leading factor, keeping arbitrary spectator systems."""
    out, n = k.shape
    z = len(rho) // n
    a = k @ rho.reshape(n, z * n * z)
    a = a.reshape(out * z, n, z).transpose(0, 2, 1) @ adj(k)
    return a.transpose(0, 2, 1).reshape(out * z, out * z)


def qubit_channel(rho, i):
    """Complex rotation followed by amplitude damping, on qubit i."""
    count = len(rho).bit_length() - 1
    order = [i] + [j for j in range(count) if i != j]
    u = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
    ks = [np.diag([1, np.sqrt(0.7)]) @ u,
          np.array([[0, np.sqrt(0.3)], [0, 0]]) @ u]
    front = reduce_to(rho, [2] * count, order)
    return reduce_to(sum(act_front(k, front) for k in ks),
                     [2] * count, np.argsort(order))


def ideal_ports(t, r):
    p = np.ones(1)
    for _ in range(r):
        p = np.kron(p, t)
    # A_1,...,A_r,C_1,...,C_r
    return np.diag(np.sqrt(p)).reshape(-1, 1)


class Instrument:
    """Kraus operators on L,A and their extensions by all the C sites."""

    def __init__(self, t, r):
        t, s = np.asarray(t), len(t)
        self.t, self.s, self.r = t, s, r
        self.M = float(sum(1 / t))
        psi = np.diag(np.sqrt(t)).reshape(-1, 1)
        x = np.diag(1 / np.sqrt(t)).reshape(1, -1)
        equal(np.kron(x, np.eye(s)) @ np.kron(np.eye(s), psi),
              np.eye(s), "transfer by bra")
        equal(reduce_to(np.kron(np.diag(t), np.eye(s)) @ (adj(x) @ x),
                        [s, s], [1]), np.eye(s), "source contraction")
        if np.ptp(t) > 0:
            bad = np.diag(np.full(s, np.sqrt(s))).reshape(1, -1)
            reject(np.linalg.norm(np.kron(bad, np.eye(s)) @ np.kron(np.eye(s), psi)
                                  - np.eye(s)), "tracial bra for skew law")

        # The physical maps use only L,A_1,...,A_r. The C sites are untouched.
        bare = [move_front(x, s, r + 1, [0, i + 1])[0] / np.sqrt(r)
                for i in range(r)]
        self.S = sum(adj(h) @ h for h in bare)
        eye = np.eye(len(self.S))
        self.a = 2 * np.linalg.solve(eye + self.S, eye)
        self.b = self.a - eye
        self.success = [h @ self.a for h in bare]
        equal(sum(adj(k) @ k for k in self.success) + adj(self.b) @ self.b,
              eye, "physical instrument completeness")
        if s > 1:
            reject(np.linalg.norm(self.S - eye), "missing correction and failure")

        # The following full-space maps and projectors are for analysis only.
        size = s ** (2 * r + 1)
        self.eye = np.eye(size)
        self.A, self.B, self.mean = [np.kron(h, np.eye(s**r))
                                      for h in (self.a, self.b, self.S)]
        self.X, self.Q, self.K, self.H = [], [], [], []
        for i in range(r):
            p = local(psi @ adj(psi), s, 2*r+1, [1+i, 1+r+i])
            xx = local(adj(x) @ x, s, 2*r+1, [0, 1+i])
            self.X.append(xx)
            self.Q.append(self.eye - p)
            equal(p @ xx @ p, p, "PXP")
            # Route C_i to the front, keeping the other A and C in order.
            order = [r-1+i] + [j for j in range(2*r-1) if j != r-1+i]
            perm = np.arange(s**(2*r-1)).reshape((s,)*(2*r-1)).transpose(order)
            k = np.kron(self.success[i], np.eye(s**r))[perm.ravel()]
            h = np.kron(bare[i], np.eye(s**r))[perm.ravel()] @ p
            self.K.append(k)
            self.H.append(h)

        self.D = sum(self.Q)
        self.J = sum(q @ xx for q, xx in zip(self.Q, self.X))
        self.Y = sum(q @ xx @ (self.eye-q) for q, xx in zip(self.Q, self.X))
        # On a routed branch the output comes first, then all surviving ports.
        self.post = [local(np.eye(s*s)-psi @ adj(psi), s, 2*r-1,
                           [1+j, r+j]) for j in range(r-1)]
        self.survivor_count = sum(self.post, np.zeros((s**(2*r-1),)*2))

    def identities(self):
        a, b, eye, r = self.A, self.B, self.eye, self.r
        equal(sum(self.X)/r, self.mean, "mean from local effects")
        equal(self.D @ self.Y - self.Y @ self.D, self.Y, "raising operator")
        equal(r*(self.mean-eye), self.Y + sum((x-eye) @ q for x, q in
                                              zip(self.X, self.Q)), "mean split")
        psd(self.M**2*r*(self.D+eye) - adj(self.Y) @ self.Y, "raising bound")
        if r > 1 and self.s > 1:
            reject(np.linalg.norm(self.X[0] @ self.X[1] - self.X[1] @ self.X[0]),
                   "commuting distinct effects")
        for j, (x, q) in enumerate(zip(self.X, self.Q)):
            # Include j on failure here, whether or not it is the discarded site.
            direct = b @ q @ b
            for i, k in enumerate(self.K):
                if i != j:
                    direct += adj(k) @ self.post[j-int(i < j)] @ k
            equal(direct, a @ (self.mean-x/r) @ q @ a + b @ q @ b,
                  "pullback on an individual port")
            equal(direct, q + q @ a - a @ q - a @ x @ q @ a/r,
                  "commutator form of drift")
            equal(direct, q - a @ (x@q + q@x) @ a/(2*r), "Hermitian drift")
            if self.s > 1:
                reject(np.linalg.norm(direct - (q-a@x@q@a/r)),
                       "delete commutator without symmetrizing")
        actual = sum(adj(k) @ self.survivor_count @ k for k in self.K)
        actual += b @ (self.D-self.Q[0]) @ b
        drift = self.D - a @ (self.J + adj(self.J)) @ a/(2*r)
        equal(actual, drift - b @ self.Q[0] @ b, "exact discard correction")
        if self.s > 1:
            reject(np.linalg.norm(actual-drift), "keep discarded port on failure")


    def bounds(self, v, z, env, independent):
        """Each column of v is a purification component. Rows are L,A,C."""
        s, r, M = self.s, self.r, self.M
        equal(n2(v), 1, "purification norm")
        before = v.reshape(s, s**(2*r), z, env).transpose(0, 2, 1, 3)
        before = before.reshape(s*z, -1)
        ideal = before @ adj(before)
        theta = reduce_to(ideal, [s,z], [0])
        eps = trace_norm(theta - np.diag(self.t))
        x = np.diag(1 / np.sqrt(self.t)).reshape(1, -1)
        w = reduce_to(np.kron(theta, np.eye(s)) @ (adj(x) @ x), [s,s], [1])
        scale_inv = np.diag(1 / np.sqrt(self.t))
        equal(w, scale_inv @ theta.T @ scale_inv, "input contraction in Schmidt basis")
        upper(np.linalg.norm(w-np.eye(s), ord=2), M*eps, "input-law perturbation")
        D = real(np.vdot(v, self.D @ v))
        upper(-D, 0, "nonnegative defects")
        upper(D, r, "bounded defects")
        D = max(0., D)
        scale = np.sqrt(r*(D+1))
        Jv, Jstar = self.J @ v, adj(self.J) @ v
        bv, av = self.B @ v, self.A @ v
        fail = n2(bv)
        upper(n2(self.Y @ v), M*M*r*(D+1), "sector estimate")
        upper(np.linalg.norm(Jv) + np.linalg.norm(Jstar)
              + r*np.linalg.norm(self.mean @ v - v),
              5*M*scale, "perturbation estimate")
        upper(fail, 4*M*M*(D+1)/r, "failure estimate")
        ja = np.vdot(av, self.J @ av)
        j = np.vdot(v, Jv)
        cost = np.sqrt(fail)*(np.linalg.norm(Jv) + np.linalg.norm(Jstar))
        cost += r*M*fail
        upper(abs(ja-j), cost, "replacement cost")
        c6 = 6*M**2 + 4*M**3
        upper(cost, c6*(D+1), "defect-dependent cost")

        def routed(w):
            y = w.reshape(s, -1, z, env).transpose(0, 2, 1, 3).reshape(s*z, -1)
            return y @ adj(y)

        # On failure forget L and the ports and substitute |0> on the output.
        f = bv.reshape(-1, z, env).transpose(1, 0, 2).reshape(z, -1)
        out = np.zeros_like(ideal)
        out[:z, :z] = f @ adj(f)
        comparison = np.zeros_like(ideal)
        Dnext = real(np.vdot(bv, (self.D-self.Q[0]) @ bv))
        dev2 = 0.
        for k, h, q in zip(self.K, self.H, self.Q):
            a, b = k @ v, h @ v
            out += routed(a)
            comparison += routed(b)
            if independent:
                equal(routed(b), ideal*(1-real(np.vdot(v, q @ v)))/r,
                      "individual reference transfer")
            Dnext += real(np.vdot(a, self.survivor_count @ a))
            dev2 += n2(a-b)
        density(out)
        equal(Dnext, D - ja.real/r - real(np.vdot(bv, self.Q[0] @ bv)),
              "state drift including failure")
        upper(Dnext, D - ja.real/r, "drift upper bound")
        direct_bound = 2*real(np.vdot(bv, self.mean @ bv)) + 2*M*D/r
        upper(dev2, direct_bound, "direct sum distance")
        c8 = 8*M**3 + 2*M
        upper(direct_bound, c8*(D+1)/r, "distance from defects")
        upper(trace_norm(out-comparison), 2*np.sqrt(dev2)+fail,
              "comparison before product assumption")
        if independent:
            equal(comparison, (1-D/r)*ideal, "summed reference transfer")
            upper(abs(j-D), M*eps*np.sqrt(r*D), "product input law")
            upper(Dnext, D-D/r+c6*(D+1)/r+M*eps*np.sqrt(D/r), "drift with bias")
            c7 = c6 + M*M
            upper(Dnext, (1+c7/r)*D+c7/r+c7*eps**2, "iterable drift")
            distance = trace_norm(out-ideal)
            upper(distance, 2*np.sqrt(dev2)+fail+D/r, "marginal distance")
            upper(distance, (2*np.sqrt(c8)+2*M+1)*np.sqrt((D+1)/r),
                  "reference-independent estimate")
        return abs(j-D), trace_norm(comparison-(1-D/r)*ideal)


def one_step(inst, rng):
    s, r = inst.s, inst.r
    good = ideal_ports(inst.t, r)
    noisy = gaussian(rng, (len(good), 3))
    if s > 1 and r > 1:
        rho = noisy @ adj(noisy)
        dims = [s]*(2*r)
        a = reduce_to(rho, dims, [0,r])
        b = reduce_to(rho, dims, [1,r+1])
        both = reduce_to(rho, dims, [0,r,1,r+1])
        check(trace_norm(both-np.kron(a,b)) > GAP, "nonproduct ports")
    mix = np.column_stack((np.sqrt(0.81)*good, np.sqrt(0.19)*noisy))
    for i, ports in enumerate((good, noisy, mix)):
        z = [s+1, 2*s+1, 2][i]
        if i == 1:
            x = gaussian(rng, (s, z, 2))
        else:
            # Purify the prescribed marginal into a reference and environment.
            aux = 1 if i == 0 else s
            u, _ = np.linalg.qr(gaussian(rng, (z*aux, s)))
            x = (np.sqrt(inst.t)[:,None]*u.T).reshape(s, z, aux)
        v = np.einsum("izk,ph->ipzkh", x, ports).reshape(s*len(good), -1)
        inst.bounds(v, z, x.shape[2]*ports.shape[1], True)
    inst.bounds(gaussian(rng, (s*len(good), 6)), 3, 2, False)


def independence_controls(inst):
    # A correlated L,A with the correct source marginal need not give <J>=D.
    t = inst.t
    v = np.zeros((2,2,2,2), dtype=complex)
    for i in range(2):
        v[i,i,0,i] = np.sqrt(t[i])
    offset, _ = inst.bounds(v.reshape(8,2), 2, 1, False)
    reject(offset, "drop L versus ports independence")

    # L is independent of the port, but the reference flags a perfect or
    # orthogonal port. The scalar drift works and reference factorization fails.
    w = np.zeros((2,4,2,2), dtype=complex)
    for i in range(2):
        w[i,:,0,i] = np.sqrt(t[i]/2)*ideal_ports(t,1)[:,0]
        w[i,1,1,i] = np.sqrt(t[i]/2)
    offset, difference = inst.bounds(w.reshape(8,4), 2, 2, False)
    equal(offset, 0, "drift uses only the L versus ports marginal")
    reject(difference, "drop reference versus ports independence")


def consume(inst, full, fresh, replacement):
    """Retain survivors and every destination/reference, averaging all labels."""
    r = inst.r
    count = len(full).bit_length()-1
    # Before consumption the order is L, all A, all C, Z, old history.
    together = reduce_to(np.kron(fresh, full), [2]*(count+2),
                         [0]+list(range(2,2+2*r))+[1]+list(range(2+2*r,count+2)))
    discarded = act_front(inst.b, together)
    keep = [i for i in range(count+2) if i not in (0,1,1+r)]
    failure = reduce_to(discarded, [2]*(count+2), keep)
    # The new order is surviving A, surviving C, newest output, Z, old history.
    result = reduce_to(np.kron(replacement, failure), [2]*count,
                       list(range(1,2*r-1))+[0]+list(range(2*r-1,count)))
    probabilities = [real(np.trace(failure))]
    for i, k in enumerate(inst.success):
        branch = act_front(k, together)
        probabilities.append(real(np.trace(branch)))
        chosen = r-1+i
        order = [j for j in range(2*r-1) if j != chosen]
        order += [chosen]+list(range(2*r-1,count))
        result += reduce_to(branch, [2]*count, order)
    equal(sum(probabilities), 1, "all outcomes")
    check(min(probabilities) > GAP, "nontrivial failure and all successes")
    density(result)
    return result


def recycling(bank, rng, biased):
    start = max(bank)
    t = bank[start].t
    dims = [2]*(2*start)
    replacement = np.diag(t)
    noisy_replacement = qubit_channel(replacement, 0)
    pure = ideal_ports(t, start)
    deferred = pure @ adj(pure)
    processed = deferred.copy()
    for j in range(start, 2*start):
        processed = qubit_channel(processed, j)
    for r in range(start, 0, -1):
        inst = bank[r]
        # Independent purifications with the prescribed law or a rotated law.
        ref_u, _ = np.linalg.qr(gaussian(rng, (2,2)))
        vector = np.diag(np.sqrt(t)) @ ref_u.T
        if biased:
            u, _ = np.linalg.qr(gaussian(rng, (2,2)))
            vector = u @ vector
        fresh = np.outer(vector.ravel(), vector.ravel().conj())
        theta = reduce_to(fresh, [2,2], [0])
        eps = trace_norm(theta-np.diag(t))
        check(eps > GAP if biased else eps <= TOL, "input perturbation setting")
        old = reduce_to(deferred, dims, list(range(2*r)))
        history = reduce_to(deferred, dims, list(range(2*r,2*start)))
        if r < start:
            reject(trace_norm(deferred - np.kron(old, history)),
                   "assume independence of history and survivors")
            check(trace_norm(old-ideal_ports(t,r)@adj(ideal_ports(t,r))) > GAP,
                  "actual survivors depart from fresh ports")
            if r == 2:
                pair = reduce_to(old, [2]*4, [0,2,1,3])
                separate = np.kron(reduce_to(old, [2]*4, [0,2]),
                                   reduce_to(old, [2]*4, [1,3]))
                check(trace_norm(pair-separate) > GAP, "surviving ports are correlated")
        # Predict the drift from the state before we apply any Kraus maps.
        before = np.kron(theta, old)
        D = real(np.trace(before @ inst.D))
        correction = real(np.trace(before @ inst.B @ inst.Q[0] @ inst.B))
        J = np.trace(inst.A @ before @ inst.A @ inst.J)
        expected = D - correction - J.real/r
        if not biased:
            equal(np.trace(before @ inst.J), D, "matched-law drift after recycling")

        deferred = consume(inst, deferred, fresh, replacement)
        processed = consume(inst, processed, fresh, noisy_replacement)
        predicted = deferred
        # Apply N to each surviving C and all routed outputs to date.
        for j in list(range(r-1, 2*r-2))+list(range(2*r-2, 2*start, 2)):
            predicted = qubit_channel(predicted, j)
        equal(processed, predicted, "physical resources versus deferred channel")
        equal(reduce_to(deferred, dims, list(range(2*r,2*start))),
              history, "all previous destinations and references unchanged")
        now = reduce_to(deferred, dims, [2*r-2,2*r-1])
        noisy_now = reduce_to(processed, dims, [2*r-2,2*r-1])
        ideal_noisy = qubit_channel(fresh, 0)
        upper(trace_norm(noisy_now-ideal_noisy), trace_norm(now-fresh),
              "output processing contracts trace norm")
        gap = sum(adj(k-h) @ (k-h) for k,h in zip(inst.K,inst.H))
        dev = real(np.trace(before @ gap))
        fail = real(np.trace(inst.B @ before @ inst.B))
        bound = 2*np.sqrt(max(0,dev))+D/r+fail
        if r == start:
            check(bound < 2, "nonvacuous first-round estimate")
        upper(trace_norm(now-fresh), bound, "recycled reference bound")
        after = reduce_to(deferred, dims, list(range(2*r-2)))
        actual = 0. if r == 1 else real(np.trace(np.kron(replacement,after)
                                                 @ bank[r-1].D))
        equal(actual, expected, "drift of retained state")
        if r > 1:
            check(actual > GAP, "nonzero defect after recycling")
        M = inst.M
        c = 7*M**2 + 4*M**3
        upper(actual, (1+c/r)*D+c/r+c*eps**2, "drift recurrence after recycling")


def reset_and_steer(rng):
    # Reset a complex, rank-deficient input using the physical support.
    u, _ = np.linalg.qr(gaussian(rng, (3,3)))
    t = np.array([0.77, 0.23])
    sub = u[:,:2]
    pi = sub @ adj(sub)
    tau = sub @ np.diag(t) @ adj(sub)
    ks = [pi] + [np.sqrt(t[i])*np.outer(u[:,i], u[:,2].conj()) for i in range(2)]
    equal(sum(adj(k)@k for k in ks), np.eye(3), "support reset completeness")
    ref, _ = np.linalg.qr(gaussian(rng,(5,2)))
    raw = (sub @ np.diag(np.sqrt(t)) @ ref.T).ravel()
    target = np.outer(raw,raw.conj())
    equal(sum(act_front(k,target) for k in ks), target, "ideal extension fixed")
    raw = gaussian(rng,(15,4))
    other = raw @ adj(raw)
    reset = sum(act_front(k,other) for k in ks)
    outside = reduce_to(act_front(np.eye(3)-pi,other), [3,5],[1])
    equal(reset, act_front(pi,other)+np.kron(tau,outside), "reset with reference")
    upper(trace_norm(reset-target),trace_norm(other-target),"reset contraction")

    # In the A,C coefficient convention, a purification matrix is sqrt(tau)^T.
    for d, rank, count in ((2,2,3),(3,2,4),(4,3,3)):
        sub, _ = np.linalg.qr(gaussian(rng, (d,rank)))
        states = []
        for j in range(count):
            v = sub @ gaussian(rng, (rank, 1+j%rank))
            states.append(v @ adj(v))
        mean = sum(states)/count

        def root(h, power):
            w, v = np.linalg.eigh(h)
            keep = w > 1e-12
            return (v[:,keep]*w[keep]**power) @ adj(v[:,keep])

        amp = root(mean,0.5).T
        inv = root(mean,-0.5)
        equal(amp.T @ amp.conj(), mean, "physical marginal")
        total = np.zeros((d,d),complex)
        wrong = 0.
        for state in states:
            goal = root(state,0.5).T / np.sqrt(count)
            k = goal @ inv.T
            total += adj(k) @ k
            equal(k @ amp, goal, "steered purification amplitude")
            equal((k @ amp).T @ (k @ amp).conj(), state/count, "branch marginal")
            wrong += n2(goal @ inv @ amp - goal)
            if d == 2:
                shared = qubit_channel(np.outer(amp.ravel(),amp.ravel().conj()), 1)
                want = qubit_channel(np.outer(goal.ravel(),goal.ravel().conj()), 1)
                equal(act_front(k,shared), want, "steering after channel")
        equal(total, (sub @ adj(sub)).T, "steering completeness on support")
        reject(wrong, "ignore transpose for complex steering")


def exact_pair(u, v):
    # t=(u^2,v^2)/(u^2+v^2). Clear the two outer a factors by multiplying
    # by E=(I+S)/2=a^{-1}. All entries below are exact rational numbers.
    norm = u*u+v*v
    p = np.outer([u,0,0,v],[u,0,0,v])*Fraction(1,norm)
    x = np.outer([v,0,0,u],[v,0,0,u])*Fraction(norm,u*u*v*v)
    eye = np.eye(32, dtype=object)
    effects = [local(x,2,5,[0,i+1]) for i in range(2)]
    mean = sum(effects)*Fraction(1,2)
    E = (eye+mean)*Fraction(1,2)
    c = (eye-mean)*Fraction(1,2)
    check(isinstance(E[0,0], Fraction), "exact arithmetic")
    check(np.array_equal(mean+c@c, E@E), "exact completeness")
    for i, xx in enumerate(effects):
        pp = local(p,2,5,[i+1,i+3])
        q = eye-pp
        check(np.array_equal(pp@xx@pp, pp), "exact contraction")
        lhs = effects[1-i]@q*Fraction(1,2) + c@q@c
        rhs = E@q@E - (xx@q+q@xx)*Fraction(1,4)
        check(np.array_equal(lhs, rhs), "exact individual drift")


def main():
    rng = np.random.Generator(np.random.PCG64(20261215))
    rational = [(1,2),(3,4)]
    for u,v in rational:
        exact_pair(u,v)
    laws = [([1.], [1]), ([0.5,0.5], [1,2,3]),
            ([0.76,0.24], [1,2,3]), ([0.52,0.31,0.17], [1,2])]
    bank = {}
    cases = 0
    for t, sizes in laws:
        for r in sizes:
            inst = Instrument(t,r)
            inst.identities()
            one_step(inst,rng)
            cases += 1
            if t[0] == 0.76:
                bank[r] = inst
    independence_controls(bank[1])
    for biased in (False, True):
        recycling(bank, rng, biased)
    reset_and_steer(rng)
    print(f"Exact rational tests: {len(rational)} laws, {2*len(rational)} port identities")
    print(f"Instrument and drift: {cases} settings, {4*cases+2} purified inputs")
    print(f"Reference transfer: {3*cases} product inputs with perfect or correlated ports")
    print(f"Recycling: 2 runs of {len(bank)} rounds, all outputs and references retained")
    print("Support reset: 1 singular law. Steering: 3 ensembles, 10 branches")
    print(f"Negative controls: {len(NEGATIVE)} detected (gap > {GAP:.0e})")
    print(f"PASS (absolute tolerance {TOL:.0e} for floating-point checks)")


if __name__ == "__main__":
    main()
