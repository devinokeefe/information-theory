"""Two-letter preparation, product measurement, clipping and likelihood checks."""

from itertools import product

import numpy as np


TOL = 2e-11
rng = np.random.default_rng(605)
M, d, e, D, F = 2, 2, 2, 4, 4
H = F*d
theta = 1/16


def close(a, b):
    assert np.max(np.abs(a-b)) < TOL


def unitary(n):
    matrix = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
    return np.linalg.qr(matrix)[0]


def preparation():
    w = [np.eye(M)] + [unitary(M) for _ in range(3)]
    v = [np.eye(D), unitary(D)]
    flags, payloads, active, pure = {}, {}, {}, {}
    for k in range(M):
        flags_k = np.stack([np.kron(np.eye(2)[c//2], basis[:, k]) for c, basis in enumerate(w)])
        flags[k] = flags_k.T @ flags_k.conj()/len(w)
        bell = np.stack([v[k][:, j::e].T.ravel()/np.sqrt(d) for j in range(e)])
        payloads[k] = bell.T @ bell.conj()/e
        active[k] = np.kron(flags[k], payloads[k])
        pure[k] = np.stack([np.kron(f, b) for f, b in product(flags_k, bell)])
        close(pure[k].T @ pure[k].conj()/len(pure[k]), active[k])
    close(sum(flags.values())/M, np.eye(F)/F)
    # Guess only the lost bits, measure the flag, then undo Bob's estimated unitary.
    scores = np.array([[np.trace(e*payloads[l] @ payloads[k]).real for k in range(M)]
                       for l in range(M)])
    close(np.diag(scores), 1)
    for lost in range(4):
        fidelity = 0
        for c, guess in product(range(4), repeat=2):
            if (c ^ guess) & ~lost == 0:
                transition = np.abs(w[guess].conj().T @ w[c])**2
                fidelity += np.sum(scores*transition)/(4*M*2**lost.bit_count())
        assert (1-theta)*fidelity + theta/d**2 >= (1-theta)/2**lost.bit_count()-TOL
        if lost == 0:
            close(fidelity, 1)
    # The marker -1 represents a tracial slot.
    flags[-1], pure[-1] = np.eye(F)/F, np.eye(H*D)
    null = {k: np.kron(flag, np.eye(d*D)/(d*D)) for k, flag in flags.items()}
    active[-1] = null[-1]
    return v, flags, active, null, pure


def bell_basis(n):
    # Each ket is stored as an n by n array on the two local input letters.
    return np.stack([np.diag(np.exp(2j*np.pi*k*np.arange(n)/n)) @ np.roll(np.eye(n), j, 1)
                     for j, k in product(range(n), repeat=2)])/np.sqrt(n)


def measurement():
    # Alice announces one bit. Bob selects one of two bases using this bit.
    alice = bell_basis(H)
    bob = np.stack([bell_basis(D), unitary(D*D).T.reshape(D*D, D, D)])
    close(alice.reshape(H*H, -1) @ alice.reshape(H*H, -1).conj().T, np.eye(H*H))
    for basis in bob:
        close(basis.reshape(D*D, -1) @ basis.reshape(D*D, -1).conj().T, np.eye(D*D))
    effects = np.einsum("taij,tbkl->tabikjl", alice.reshape(2, -1, H, H), bob)
    return alice.reshape(2, -1, H, H), bob, effects.reshape(-1, H*D, H*D)


def evaluate(effects, x, y):
    # Direct Born rule for two independent letters and a joint measurement ket.
    law = np.sum(effects.conj() * (x @ effects @ y.T), axis=(1, 2)).real
    assert law.min() >= -TOL
    close(law.sum(), 1)
    return np.maximum(law, 0)


def likelihood(labels, alice, bob, v, flags, actual, null):
    keep = [k >= 0 for k in labels]
    transforms = [v[k].conj().T if k >= 0 else np.eye(D) for k in labels]
    flag = np.kron(*[flags[k] for k in labels])
    a = alice.reshape(2, -1, F, d, F, d).transpose(0, 1, 2, 4, 3, 5).reshape(2, -1, F*F, d*d)
    bound = np.empty((2, D*D))
    direct = np.empty((2, a.shape[1], D*D))
    wrong = np.empty_like(direct)
    for t, j in product(range(2), range(D*D)):
        out = transforms[0] @ bob[t, j] @ transforms[1].T
        if all(keep):
            x = out.reshape(d, e, d, e).transpose(0, 2, 1, 3).reshape(d*d, -1)
            eta = x @ x.conj().T
        elif any(keep):
            x = (out if keep[0] else out.T).reshape(d, -1)
            eta = x @ x.conj().T
        else:
            eta = np.ones((1, 1))
        close(np.trace(eta), 1)
        bound[t, j] = d**sum(keep)*np.linalg.eigvalsh(eta)[-1]
        if sum(keep) == 1:
            eta = np.kron(eta, np.eye(d)/d) if keep[0] else np.kron(np.eye(d)/d, eta)
        if not any(keep):
            eta = np.eye(d*d)/(d*d)
        for matrix, dest in [(eta.T, direct), (eta, wrong)]:
            dest[t, :, j] = np.sum(a[t].conj()*(flag @ a[t] @ matrix.T), axis=(1, 2)).real/D**2
    close(direct.ravel(), actual)
    assert np.all(direct <= bound[:, None, :]*null.reshape(direct.shape) + TOL)
    return np.max(np.abs(wrong-direct))


def switches(effects, active, pure, laws, cap):
    left = right = gap = wrong = 0
    for i, k in product(range(2), [-1, 0, 1]):
        # Contract the other slot against each pure refinement.
        vectors = (effects if i == 0 else effects.transpose(0, 2, 1)) @ pure[k].conj().T
        ranks = np.linalg.matrix_rank(vectors.transpose(0, 2, 1).reshape(-1, H, D), tol=TOL)
        assert max(ranks) <= (1 if k == -1 else d)
        base = np.sum(abs(vectors)**2, axis=1)/(H*D)
        label = [-1, k] if i == 0 else [k, -1]
        source = laws[tuple(label)]
        close(base.mean(axis=1), source)
        for l in range(M):
            label[i] = l
            target = laws[tuple(label)]
            hit = np.sum(vectors.conj()*(active[l] @ vectors), axis=1).real
            close(hit.mean(axis=1), target)
            # Bell purification conjugates the ket and transposes the full operator.
            dual = np.sum(vectors*(active[l].T @ vectors.conj()), axis=1).real
            close(dual, hit)
            omitted = np.sum(vectors*(active[l] @ vectors.conj()), axis=1).real
            wrong = max(wrong, np.max(abs(omitted-hit)))
            loss = np.maximum(target-cap*source, 0).sum()
            refined = 1-np.minimum(hit, cap*base).mean(axis=1).sum()
            assert loss <= refined + TOL
            close(loss, 1-np.minimum(target, cap*source).sum())
            gap = max(gap, refined-loss)
            weight = theta if k == -1 else (1-theta)/M
            left += (1-theta)*weight*loss/M
            right += theta*weight*loss/M
    close(left, right*(1-theta)/theta)
    assert wrong > 1e-6 and gap > 1e-6
    return left


def divergence(p, q):
    mask = p > 1e-15
    assert np.all(q[mask] > 0)
    return np.sum(p[mask]*np.log2(p[mask]/q[mask]))


if __name__ == "__main__":
    v, flags, active, null, pure = preparation()
    alice, bob, effects = measurement()
    laws, previous = {}, {}
    conditional = error = 0
    marginal = np.zeros(len(effects))
    for labels in product([-1, 0, 1], repeat=2):
        x, y = labels
        actual = laws[labels] = evaluate(effects, active[x], active[y])
        reference = evaluate(effects, null[x], null[y])
        error = max(error, likelihood(labels, alice, bob, v, flags, actual, reference))
        g = 2-labels.count(-1)
        weight = ((1-theta)/M)**g*theta**(2-g)
        marginal += weight*actual
        conditional += weight*divergence(actual, reference)
        pattern = tuple(k == -1 for k in labels)
        previous[pattern] = previous.get(pattern, 0) + reference/M**g
    assert error > 1e-6
    for table in previous.values():
        close(table, 1/len(table))
    p = marginal.reshape(2, -1, D*D)
    q = p.sum(axis=1, keepdims=True)*p.sum(axis=2, keepdims=True)/p.sum(axis=(1, 2), keepdims=True)
    public = divergence(p, q)
    coarsened = divergence(marginal, np.full_like(marginal, 1/len(marginal)))
    assert 1e-6 < public <= coarsened + TOL <= conditional + 2*TOL
    print("4 decoding patterns and 1024 conditional product outcomes checked")
    print("9216 likelihood cells and the public transcript inequality checked")
    losses = [switches(effects, active, pure, laws, cap) for cap in (1, 2)]
    assert losses[0] > losses[1] > 1e-6
    print("Two caps checked for all oriented switch comparisons and pure refinements")
    print("Negative controls detected omitted transposes and changing the order of clipping")
    print("PASS (absolute tolerance 2e-11, negative-control gap above 1e-6)")

