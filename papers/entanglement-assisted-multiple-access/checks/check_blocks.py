"""Finite direct contractions and classical placement sums. Requires NumPy."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

from itertools import product
import numpy as np

ATOL = 3e-11
ETA = (0., 2.**-40)
THETA = np.arctan(1/20)
RNG = np.random.default_rng(90521)


def check(flag, message):
    if not flag:
        raise AssertionError(message)


def close(a, b, label, tol=ATOL):
    check(np.max(np.abs(np.asarray(a)-np.asarray(b))) <= tol, label)


def entropy(p):
    p = np.ravel(p)
    check(np.min(p) >= -1e-12, "negative probability")
    p = p[p > 0]
    return -np.dot(p, np.log2(p))


def S(a):
    close(a, a.conj().T, "Hermitian")
    close(a.trace(), 1, "state trace")
    return entropy(np.linalg.eigvalsh(a))


def tensor(mats):
    ret = np.array(1.)
    for mat in mats:
        ret = np.kron(ret, mat)
    return ret


def pure(ket):
    return np.outer(ket, ket.conj())


def words(d, k):
    return list(product(range(d), repeat=k))


def gate(x, t):
    if t == 0:
        return np.eye(4)
    return np.eye(4, 2)*np.array([20 + 1j*(-1)**x, 20 - 1j*(-1)**x])/np.sqrt(401)


def noise(state, k, eta):
    """Depolarize the first k four-dimensional factors by trace and replace."""
    if eta == 0:
        return state
    dim = len(state)
    for i in range(k):
        a, c = 4**i, dim//(4**(i+1))
        rest = state.reshape(a, 4, c, a, 4, c).trace(axis1=1, axis2=4)
        replaced = np.einsum("abcd,ij->aibcjd", rest, np.eye(4)/4)
        state = (1-eta)*state+eta*replaced.reshape(dim, dim)
    return state


def tag_indices(t):
    return [i for i,w in enumerate(words(6, len(t)))
            if all((v >= 4) == bool(active) for v,active in zip(w,t))]


def joint(X, Y, k, eta):
    """Use purification matrices with physical rows. Output order B, R_C, R_A."""
    a, c, d = X.shape[1], Y.shape[1], 4**k
    rho = np.zeros((a*c*d, a*c*d), dtype=complex)
    for t in words(2, k):
        filtered = Y[tag_indices(t)]
        for x, rx in zip(words(2, k), X):
            amp = tensor(gate(*z) for z in zip(x,t)) @ filtered
            rho += pure(np.kron(amp.ravel(), rx))
    rho = noise(rho, k, eta)
    h_joint = S(rho)
    h_a = S(rho.reshape(d*c,a,d*c,a).trace(axis1=0, axis2=2))
    h_bc = S(rho.reshape(d*c,a,d*c,a).trace(axis1=1, axis2=3))
    h_b = S(rho.reshape(d,c*a,d,c*a).trace(axis1=1, axis2=3))
    h_ac = S(rho.reshape(d,c*a,d,c*a).trace(axis1=0, axis2=2))
    return np.array([h_a+h_bc-h_joint, h_b+h_ac-h_joint])


def diagonal_ensemble(t, px, py, eta):
    # Direct contraction of every (x,t) block, keeping the payload reference.
    k = len(t)
    n = len(py)
    avg = np.zeros((4**k*n, 4**k*n), dtype=complex)
    cond = []
    for x in words(2,k):
        amp = tensor(gate(*z) for z in zip(x,t))*np.sqrt(py)
        letter = noise(pure(amp.ravel()), k, eta)
        cond.append(S(letter))
        avg += px[len(cond)-1]*letter
    mean = np.dot(px, cond)
    return S(avg)-mean, mean


def environment(eta):
    out = []
    prob = np.full((4,4), eta/16)
    prob[0,0] += 1-eta
    for j in range(4):
        ket = np.zeros((4, 16), dtype=complex)
        for a,b in words(4, 2):
            ket[(j+a)%4, 4*a+b] = np.sqrt(prob[a,b])*1j**(b*j)
        out.append(ket.T @ ket.conj())
    close(sum(out)/4, np.diag(prob.ravel()), "complement at uniform")
    return out, entropy(prob)


def env_entropy(law, labels, env):
    if not labels[0]:
        return 0.
    return S(sum(p*tensor(env[z] for z in w) for p,w in zip(law,labels)))


def restrict(law, labels, t):
    vals = np.zeros(2**sum(t))
    for p, w in zip(law, labels):
        idx = sum(bit*2**(sum(t[i+1:])) for i,bit in enumerate(w) if t[i])
        vals[idx] += p
    return vals


def active_gain(px, py, m, eta):
    # Active system alone, constructing the diagonal phases instead of the gates.
    if m == 0:
        return 0.
    bits = np.array(words(2,m))
    phases = np.exp(1j*THETA*((1-2*bits)@(1-2*bits).T))
    positions = bits @ (4**np.arange(m-1,-1,-1))
    total, cond = 0., 0.
    for p, row in zip(px, phases):
        amp = np.zeros((4**m, 2**m), dtype=complex)
        amp[positions,np.arange(2**m)] = np.sqrt(py)*row
        letter = noise(pure(amp.ravel()), m, eta)
        total += p*letter
        cond += p*S(letter)
    return S(total)-cond


def diagonal_test(px, py, k, eta, env, e, independent=False):
    f, conditional, conditional_h, upper, L = 0.,0.,0.,0.,0.
    out = np.zeros(4**k)
    pi = {}
    for t in words(2,k):
        sub = py[tag_indices(t)]
        wt = sub.sum()
        if wt == 0:
            continue
        pi[t] = wt
        law = sub/wt
        labels = list(product(*(range(2) if v else range(4) for v in t)))
        m = sum(t)
        x = restrict(px, words(2,k), t)
        y = restrict(law, labels, t)
        gain, h = diagonal_ensemble(t, px, law, eta)
        f += wt*gain
        conditional += wt*h
        conditional_h += wt*entropy(law)
        close(h, env_entropy(law, labels, env), "complementary entropy")
        value = active_gain(x,y,m,eta)
        upper += wt*value
        if independent:
            close(gain, value, "product payload equality")
        check(gain <= value+ATOL, "active information upper bound")
        y_sym = (y+y[::-1])/2
        check(active_gain(x, y_sym, m, eta)+ATOL >= value, "flip for F")
        def cost(y):
            return m*(2-e)-entropy(y)+env_entropy(y,words(2,m),env)
        check(cost(y_sym) <= cost(y)+ATOL, "flip for L")
        L += wt*cost(y)
        for p,w in zip(sub,labels):
            out[sum(v*4**(k-i-1) for i,v in enumerate(w))] += p
    noisy_out = tensor([(1-eta)*np.eye(4)+eta/4]*k)@out
    s = entropy(noisy_out)+conditional_h-conditional
    delta = k*(4-e)-s
    ps = np.array([sum(w*t[i] for t,w in pi.items()) for i in range(k)])
    cov = (pi.get((1,1),0.)-np.prod(ps)) if k == 2 else 0.
    check(delta-L+ATOL >= ps@ps/12+cov**2/8192, "quadratic budget")
    if k == 1:
        close(joint(np.diag(np.sqrt(px)),np.diag(np.sqrt(py)),1,eta),
              [f,s], "one-use direct diagonal contraction")
    return np.array([f,s])


def random_matrix(n, r):
    a = RNG.normal(size=(n,r))+1j*RNG.normal(size=(n,r))
    return a/np.linalg.norm(a)


def rows(a):
    return np.sum(abs(a)**2,axis=1)


def contractions():
    count, product_count = 0, 0
    for eta in ETA:
        env, e = environment(eta)
        for k in [1,2]:
            for _ in range(4):
                x = random_matrix(2**k,2)
                y = random_matrix(6**k,3)
                original = joint(x,y,k,eta)
                diag = diagonal_test(rows(x),rows(y),k,eta,env,e)
                check(np.all(original <= diag+ATOL), "diagonal reduction")
                count += 1
            for py in [np.ones(6)/6, np.array([.25]*4+[0.]*2),
                       np.array([0.]*4+[.2,.8])]:
                result = diagonal_test(rows(random_matrix(2**k,2)),tensor([py]*k),
                                       k,eta,env,e,independent=True)
                if py[4] == 0:
                    close(result,[0,k*(4-e)],"sum endpoint")
                product_count += 1
    print("Direct off-diagonal comparisons:",count)
    print("Conditional product inputs:",product_count)
    print("Uniform all-payload endpoints: 4")


def placement_checks():
    # m=2 and correlated uniform active marginals. An arbitrary u in [1/4,3/4]
    # suffices for the output-divergence estimate, without minimizing A(p,u).
    for eta in ETA:
        for h in (1,2,3,4):
            k = 2*h
            p = 1/(32*k*k)
            u = (1-p)/(2-p)
            inactive = (1-eta)*np.array([u,u,1-u,1-u])/2+eta/4
            active = (1-eta)*np.array([.5,.5,0,0])+eta/4
            mu = tensor([inactive]*k)
            target = tensor([(1-p)*inactive+p*active]*k)
            idx = np.indices((4,)*k).reshape(k,-1)
            a = (active/inactive-1)[idx]
            noise_matrix = (1-eta)*np.eye(4)+eta/4
            joint_pair = noise_matrix@np.diag([.5,.5,0,0])@noise_matrix.T
            factor = joint_pair/np.outer(inactive,inactive)
            remainders = []
            actual = (1-h*p)*mu
            for i,j in product(range(h),range(h,k)):
                z = factor[idx[i],idx[j]]
                actual += (p/h)*mu*z
                remainders.append(z-1-a[i]-a[j])
            r = np.stack(remainders)
            gram = (r*mu)@r.T
            close(gram-np.diag(np.diag(gram)),0.,"one-overlap orthogonality")
            close(actual/mu,1+p*a.sum(axis=0)+h*p*r.mean(axis=0),"linear terms")
            close(actual.sum(),1.,"placement mass")
            d = np.dot(actual,np.log2(actual/target))
            chi = np.sum((actual-target)**2/target)
            check(-ATOL <= d <= chi/np.log(2)+ATOL,"chi-squared bound")
            check(chi/np.log(2) <= 4*(1+2*(8**2+1+6))**2*p*p,"spreading bound")
    print("Two-bit placement laws: 8, group sizes 1 to 4")


if __name__ == "__main__":
    contractions()
    placement_checks()
    print("All finite matrix checks passed.")
