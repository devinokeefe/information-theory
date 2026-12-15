"""Examples 3.3 and 7.1. Exact rational inequalities and direct block contractions."""

from fractions import Fraction as R

import check_fixed as fixed
import check_qubits as qubits
import numpy as np


def rational_bounds():
    """Use the analytic log bounds proved in Example 3.3."""
    alpha = R(1, 65)
    beta = 4*alpha*(1-alpha)
    assert beta == R(256, 4225)
    assert alpha < R(1, 64) and beta < R(1, 16)
    assert alpha*(6+R(4, 3)*(1-alpha)) > R(1, 9)
    assert beta*(4+R(4, 3)*(1-beta)) > R(5, 16)
    # e < 3 and log base 2, so log(65e), log(50e) < 8.
    assert 65*3 < 256 and 50*3 < 256
    assert R(4, 65) < R(1, 15) < R(1, 36) + R(5, 128)
    # For the companion, use c < 29/50 and lambda > 11/20.
    assert (1 + R(8, 50))/2 == R(29, 50)
    assert 49 > 2**5 and R(1, 2) + R(5, 100) == R(11, 20)
    assert 1/(15*R(29, 50)) == R(10, 87) > R(16, 143) == R(4, 65)/R(11, 20)
    print("Exact rational comparisons for both examples passed")


def compare(measured, predicted, tol):
    assert np.max(np.abs(measured - np.array(predicted))) < tol


def two_qubits():
    n = 8
    h = fixed.h(1/65)
    h2 = fixed.h(256/4225)
    w = h/4 + h2/8
    one = qubits.dense(n, 1, qubits.ghz(1), qubits.ghz(1))
    two = qubits.dense(n, 2, qubits.ghz(2), qubits.ghz(2))
    compare(one, [h/2, .5+h/2, .5], qubits.TOL)
    compare(two, [2*w, .75+h2/4, .75], qubits.TOL)
    rates = np.array([1/15, 1/4])
    assert np.all(two/2 > np.r_[rates, rates.sum()])
    assert one[0] < rates[0] < w and two[0] < two[2]
    print(f"Qubits at n=8: one-use maximum {h/2:.10f}, two-use witness {w:.10f}")
    print(f"First-rate gain {w-h/2:.10f}, strict feasible pair (1/15, 1/4)")
    return w


def companion(w):
    # C basis per slot (Y,D) = (0,0), (0,1), (0,*), (1,0), (1,1), (1,*).
    mats = fixed.kraus()
    a = np.array([[1., 0.]])
    c = np.eye(6)[:2] / np.sqrt(2)
    zero = fixed.entropies(fixed.full_blocks(mats, 1), a, c)
    compare(zero, [0., fixed.C, fixed.C], fixed.TOL)
    a = qubits.ghz(2)
    c = np.eye(36)[[2*6+2, 5*6+5]] / np.sqrt(2)
    both = fixed.entropies(fixed.full_blocks(mats, 2), a, c)
    compare(both, [2*w, 2*w, 0.], fixed.TOL)
    mixture = (zero + both/2)/2
    rates = np.array([1/30, fixed.C/2 - 1/30])
    assert np.all(mixture >= np.r_[rates, rates.sum()] - fixed.TOL)
    ratio = rates[0] / (fixed.C - rates.sum())
    ceiling = fixed.T*fixed.H/fixed.LOSS
    assert ratio > 10/87 > 16/143 > ceiling
    print(f"Fixed channel: mixed pair ({rates[0]:.10f}, {rates[1]:.10f})")
    print(f"Mixed ratio {ratio:.10f}, one-use ceiling {ceiling:.10f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so checks are enabled.")
    rational_bounds()
    companion(two_qubits())
