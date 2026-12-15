"""Additional scalar test on rank-one 2 x 2 matrices over F_7.

With G the block Gram matrix on labels 0 and infinity, evaluate
C^T G + (I-C)^T G C with C = A tensor I_2 and A of rank one.
This ancillary check is independent of the asymptotic argument.
"""
from itertools import product

import numpy as np

from row_check import P, gram, det


def check():
    good = 0
    eye = np.eye(4, dtype=int)
    labels = (0, P)
    matrices = [
        np.block([[gram(i, j, k, s) for j in labels] for i in labels])
        for k, s in product(range(5), repeat=2)
    ]
    for a, b, c, d in product(range(P), repeat=4):
        if (a*d - b*c) % P or not any((a, b, c, d)):
            continue
        C = np.kron(np.array([[a, b], [c, d]], dtype=int), np.eye(2, dtype=int))
        assert any(det(((C.T @ G + (eye-C).T @ G @ C) % P).tolist())
                   for G in matrices), (a, b, c, d)
        good += 1
    print("Verified", good, "singular nonzero matrices.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O. The checks require assertions.")
    check()
