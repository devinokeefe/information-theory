"""Seeded rank tests for the switching lemma, singular pencil, and repair.
Finite regression tests only. No asymptotic statement follows from this file.
"""

from collections import Counter
from itertools import product

import numpy as np
from field7 import P, eye, inv, kernel as ker, rank, basis as image, equal as eq, full
from form_check import invertible, pencil

rng = np.random.default_rng(20261215)


def rand(*shape):
    return rng.integers(P, size=shape, dtype=np.int64)


def skew(n):
    a = rand(n, n)
    return (a - a.T) % P


def span_complement(z):
    n, k = z.shape
    assert rank(z) == k
    return image(np.hstack((z, eye(n))))[:, k:]


def ndpart(u, j):
    return (u @ span_complement(ker(u.T @ j @ u))) % P


def support(x, h):
    return image(x.reshape(h, -1))


def switching(h):
    m = 6
    n = m * h
    stats = Counter()
    for case in range(24):
        a = full(n, rand)
        t = skew(n)
        if h == 2:
            split = 5 + case % 3
            width = 2 if split == 6 else 1
            left, right = a[:, :split], a[:, split:]
            t[:split, split:] = rand(split, width) @ rand(width, n - split) % P
            t[split:, :split] = -t[:split, split:].T % P
        else:
            left = right = a[:, :12]
            x = rand(4, 12)
            t[:12, :12] = x.T @ skew(4) @ x % P
        s = inv(a)
        j = s.T @ t @ s % P
        b = left.T @ j @ right % P
        kl, kr = left @ ker(b.T) % P, right @ ker(b) % P
        targ = [
            support(kl, h),
            support(j @ kl % P, h),
            support(kr, h),
            support(j @ kr % P, h),
        ]
        ul, vl, ur, vr = targ
        if sum(z.shape[1] for z in targ) < 2 * h:
            continue
        if not (np.any(vl.T @ ur % P) or np.any(vr.T @ ul % P)):
            continue
        for _ in range(6):
            v, f = rand(m, 1), rand(1, m)
            V = np.kron(eye(h), v)
            F = np.kron(eye(h), f)
            D = np.vstack((F, V.T @ j)) % P
            if (
                rank(D @ kl) < ul.shape[1] + vl.shape[1]
                or rank(D @ kr) < ur.shape[1] + vr.shape[1]
            ):
                continue
            gains = 0
            for u in range(P):
                T = eye(n) + u * V @ F
                if not invertible(T):
                    continue
                k = u * eye(h)
                mid = np.block([[u * u * (V.T @ j @ V % P), k], [-k, 0 * k]]) % P
                delta = D.T @ mid @ D % P
                eq(T.T @ j @ T - j, delta)
                inc = rank(left.T @ T.T @ j @ T @ right) - rank(b)
                assert 0 <= inc <= 2 * h
                if inc:
                    gains += 1
                stats["individual perturbations"] += 1
            assert gains >= 2
            stats["one-parameter families"] += 1
            if left.shape[1] != right.shape[1]:
                stats["rectangular"] += 1
    assert stats["one-parameter families"]
    if h == 2:
        assert stats["rectangular"]
    print(
        "h",
        h,
        "admissible changes",
        stats["individual perturbations"],
        "families",
        stats["one-parameter families"],
        "rectangular",
        stats["rectangular"],
    )


def rankone():
    j = full(8, rand, True)
    counts = Counter()
    for q in product(range(P), repeat=4):
        c = np.array(q).reshape(2, 2)
        if rank(c) != 1:
            continue
        C = np.kron(c, eye(4))
        b = C.T @ j + (eye(8) - C).T @ j @ C
        x, y = np.kron(ker(c), eye(4)), np.kron(image(c), eye(4))
        z = 4 - rank(x.T @ j @ y)
        assert 8 - rank(b) <= 2 * z
        eq(b, -b.T)
        counts[z] += 1
    assert sum(counts.values()) == 384
    print("rank-one pencils by cross deficiency", dict(sorted(counts.items())))


def repair():
    stats = Counter()
    for m in (2, 4, 6, 8):
        for _ in range(48):
            j = full(2 * m, rand, True)
            a = full(2 * m, rand)
            v, u = a[:, :m], a[:, m:]
            g = max(m - rank(x.T @ j @ y) for x, y in [(v, v), (u, u), (u, v)])
            v0 = ndpart(v, j)
            d = m - v0.shape[1]
            z = ker(v0.T @ j)
            for i in range(100):
                w = np.hstack((v0, z @ rand(z.shape[1], d) % P))
                if invertible(w.T @ j @ w):
                    break
            assert invertible(w.T @ j @ w)
            h = inv(np.hstack((w, ker(w.T @ j)))) @ u % P
            lost = image(np.hstack((ker(h[:m]), ker(h[m:]))))
            assert lost.shape[1] <= g + 2 * d
            u0 = ndpart(u @ span_complement(lost) % P, j)
            t = m - u0.shape[1]
            assert t <= 3 * g + 4 * d and not t % 2
            for i in range(100):
                u1 = np.hstack((u0, rand(2 * m, t)))
                if (
                    invertible(u1.T @ j @ u1)
                    and invertible(w.T @ j @ u1)
                    and invertible(np.hstack((u1, w)))
                ):
                    break
            else:
                raise ArithmeticError("repair did not converge")
            dist = 2 * (rank(np.hstack((w, v))) + rank(np.hstack((u, u1))) - 2 * m)
            assert dist <= (16 if d else 6) * g
            for z in (1, 2):
                assert abs(rank(pencil(v, u, j, z)) - rank(pencil(w, u1, j, z))) <= dist
            stats[
                (
                    "changed" if dist else "exact",
                    "first singular" if d else "first nonsingular",
                )
            ] += 1
    assert sum(stats.values()) == 192
    print(
        "repair pairs",
        sum(stats.values()),
        "first half singular",
        sum(c for (_, kind), c in stats.items() if kind == "first singular"),
        "pairs changed",
        sum(c for (kind, _), c in stats.items() if kind == "changed"),
    )


if __name__ == "__main__":
    switching(2)
    switching(4)
    rankone()
    repair()
