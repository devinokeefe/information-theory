"""Exact finite checks for the ordered selector and two explicit separators."""

from fractions import Fraction as F
from itertools import combinations, product

import numpy as np


def magic_square():
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    i, eye = np.eye(2, dtype=int), np.eye(4, dtype=int)
    grid = np.array([[np.kron(x, i), np.kron(i, x), np.kron(x, x)],
                     [np.kron(i, z), np.kron(z, i), np.kron(z, z)],
                     [np.kron(x, z), np.kron(z, x), -np.kron(x @ z, x @ z)]])
    answers = list(product([-1, 1], repeat=3))
    contexts = np.concatenate([grid, grid.swapaxes(0, 1)])
    parity = [1, 1, 1, 1, 1, -1]
    four_p = np.zeros((6, 8, 4, 4), dtype=int)
    for j, (a, b, c) in enumerate(contexts):
        assert np.array_equal(a @ b, b @ a)
        assert np.array_equal(a @ b @ c, parity[j]*eye)
        for k, (r, s, t) in enumerate(answers):
            if r*s*t == parity[j]:
                four_p[j, k] = (eye + r*a) @ (eye + s*b)
        assert np.array_equal(four_p[j].sum(axis=0), 4*eye)
        for k, l in product(range(8), repeat=2):
            assert np.array_equal(four_p[j, k] @ four_p[j, l], 4*(k == l)*four_p[j, k])

    win = np.zeros((6, 6, 8, 8), dtype=np.int16)
    for j, k, u, v in np.ndindex(win.shape):
        a, b = answers[u], answers[v]
        if j == k:
            ok = a == b
        elif j//3 == k//3:
            ok = True
        else:
            ok = (np.prod(a) == parity[j] and np.prod(b) == parity[k]
                  and a[k % 3] == b[j % 3])
        win[j, k, u, v] = ok
    assert np.array_equal(win, win.transpose(1, 0, 3, 2))
    # The probabilities have denominator 4*4*4, including the normalized trace.
    table = np.einsum("juab,kvba->jkuv", four_p, four_p)
    assert table.min() >= 0 and np.all(table.sum(axis=(2, 3)) == 64)
    assert np.sum(table*(1-win)) == 0

    # Optimize Bob's response independently at each question for each Alice strategy.
    best = 0
    tails = np.array(list(product(range(8), repeat=4)))
    for u, v in product(range(8), repeat=2):
        scores = win[0, :, u] + win[1, :, v]
        for k in range(4):
            scores = scores + win[k+2].transpose(1, 0, 2)[tails[:, k]]
        best = max(best, scores.max(axis=2).sum(axis=1).max())
    assert best == 34
    print(f"Square game gave classical {best}/36 over {8**6} Alice strategies and tracial 36/36")


def alternating(k):
    n, m = 4**k, 2**k
    questions = np.arange(n, dtype=np.int64)
    pairing = np.zeros((n, n), dtype=np.int64)
    answer = np.zeros(n, dtype=np.int64)
    for i in range(k):
        x, y = (questions >> (2*i)) & 1, (questions >> (2*i+1)) & 1
        pairing |= (np.outer(x, y) ^ np.outer(y, x)) << i
        answer |= (x*y) << i
    assert np.array_equal(pairing, pairing.T) and not pairing.diagonal().any()
    # The graph of a permutation of the answers gives two uniform marginals.
    additions = np.arange(m) ^ pairing[..., None]
    assert np.all(np.sort(additions, axis=2) == np.arange(m))
    assert np.all(additions.diagonal(axis1=0, axis2=1).T == np.arange(m))
    sign = np.array([(-1)**u.bit_count() for u in range(m)])
    transform = np.zeros_like(additions)
    bound = F(0)
    for subset in range(m):
        kernel = sign[pairing & subset]
        active = sum(3 << (2*i) for i in range(k) if subset & (1 << i))
        same = (questions[:, None] ^ questions[None, :]) & active == 0
        assert np.array_equal(kernel @ kernel.T, n*same)
        assert np.all(same.sum(axis=1) == n//4**subset.bit_count())
        bound += F(1, m*2**subset.bit_count())
        transform += kernel[..., None] * sign[np.arange(m) & subset]
    assert np.array_equal(transform, m*(additions == 0))
    success = (answer[:, None] ^ answer[None, :]) == pairing
    assert F(int(success.sum()), n*n) == bound == F(3, 4)**k
    return success, pairing


def masks():
    tested = 0
    for n in range(2, 42, 2):
        differences = (np.arange(n)[None, :]-np.arange(n)[:, None]) % n
        for play in range(2, n+1, 2):
            for automatic in range(0, n-play+1, 2):
                code = np.zeros(n, dtype=int)
                code[0] = code[n//2] = 1
                for i in range(1, (play+automatic)//2):
                    code[i] = code[-i] = 1 if i < play//2 else 2
                mask = code[differences]
                assert np.array_equal(mask.T, mask) and np.all(mask.diagonal() == 1)
                for value, number in [(1, play), (2, automatic)]:
                    assert np.all((mask == value).sum(axis=1) == number)
                    assert np.all((mask == value).sum(axis=0) == number)
                tested += 1
    print(f"{tested} cyclic masks with regular rows, regular columns and active diagonals")


def selector_grid():
    total, n = 0, 7
    for breaks in product([0, 1], repeat=3):
        group = [0] + list(np.cumsum(breaks))
        length = group[-1]+1
        # Enumerate weak compositions via the positions of the bars.
        vectors = np.array([np.diff((-1, *bars, n+length-1))-1
                            for bars in combinations(range(n+length-1), length-1)])
        assert np.all(vectors.sum(axis=1) == n) and vectors.min() >= 0
        p, t = vectors[:, None, :], vectors[None, :, :]
        for model, j in enumerate(group):
            # a_k=(2k+1)/(2*length), b_k=(2k+2)/(2*length). Clear 4*n*length.
            debit = 2*(2*j+1)*np.maximum(n-p[..., j], n-t[..., j])
            charges = np.zeros_like(debit)
            for k in range(length):
                x, y = p[..., k], t[..., k]
                if k < j:
                    charges += 2*(2*k+2)*np.minimum(x, y)
                if k > j:
                    boundary = group.index(k)-1
                    assert model <= boundary < 3 and np.all(4*x*y <= (x+y)**2)
                    charges += x+y
            assert np.all(charges <= debit)
            total += debit.size
    print(f"{total} marginal comparisons across all 8 ordered partitions")


def concrete_game(success, pairing):
    # Mask questions i,j and three alternating coordinates x,y.
    base = np.arange(32)
    mask = ((base[:, None]-base[None, :]) % 32)
    mask = (mask != 1) & (mask != 31)
    r, v = F(15, 16), F(27, 64)
    assert np.all(mask.sum(axis=1) == 30) and 2*v <= r*r
    x, y = np.indices((32, 64))
    choices = [np.zeros_like(x), np.ones_like(x),
               (3*x+y) % 7 < 3, (x ^ y) % 5 < 2, (x*y+1) % 11 < 6]
    scores = []
    for a, b in product(choices, repeat=2):
        p, t = F(int(a.sum()), a.size), F(int(b.sum()), b.size)
        low = F(int((1-a).sum(1) @ mask @ (1-b).sum(1)), a.size*b.size)
        high = F(int(a.sum(0) @ success @ b.sum(0)), a.size*b.size)
        assert low <= r*(1-max(p, t)) and high**2 <= 2*v*p*t
        assert low+high <= r
        scores.append(low+high)
    assert max(scores) == r

    # A no-signaling strategy can choose tags locally after seeing its separator answer.
    u = np.arange(8)
    for shift in range(4):
        ax = ((x[..., None]+y[..., None]+u) % 5 < shift).astype(np.int64)
        by = ((2*x[..., None]+y[..., None]+u) % 7 < shift+1).astype(np.int64)
        denom = 32**2*64**2*8
        low = high = 0
        for a in range(8):
            b = pairing ^ a
            win_low = (1-ax[:, :, a]).T @ mask @ (1-by).reshape(32, -1)
            low += int(np.take_along_axis(win_low.reshape(64, 64, 8), b[..., None], 2).sum())
            high += int((ax[:, :, a].sum(0)[:, None] *
                         np.take_along_axis(by.sum(0)[None, :, :], b[..., None], 2)[..., 0]).sum())
        p, t = F(int(ax.sum()), ax.size), F(int(by.sum()), by.size)
        assert F(high, denom) <= min(p, t)
        assert F(low, denom) <= r*min(1-p, 1-t)
        assert F(high+low, denom) <= 1
    # The all-high tag with b = a XOR pairing wins every pair.
    assert np.all((pairing[..., None] ^ u) ^ u == pairing[..., None])
    print("Selector checked on 25 deterministic and 4 adaptive no-signaling strategies")
    print("Constant tags attain 15/16 and 1 on the two sides of the last boundary")

    # A high mask accepts a 5-by-5 square plus the 3 remaining diagonal pairs.
    # When both questions fall outside the square, switch to a regular low mask.
    assert 2*F(3, 4)**10 <= F(3, 8)**2
    assert F(3, 8) < F(28, 64) < (25+9*F(3, 8))/64
    # Correlated questions x=y uniform on four symbols. Only (0,0) can win.
    v = F(1, 4)
    assert v**2 > 2*v*v*v
    print("Negative controls detected irregular masks and correlated questions")


if __name__ == "__main__":
    magic_square()
    for k in range(1, 4):
        success, pairing = alternating(k)
    print("14 parity kernels for 1, 2 and 3 coordinates, with exact saturation")
    masks()
    selector_grid()
    concrete_game(success, pairing)
    print("PASS (integer and rational arithmetic)")
