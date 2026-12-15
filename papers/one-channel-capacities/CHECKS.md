# Reproducing the finite checks

Run the commands below from the directory containing [the paper](one-channel-capacities.pdf) and [the scripts](checks). The recorded runs used CPython 3.12.10 and NumPy 2.4.6. The first two commands require only the standard library. To run the other three in a fresh Python environment, use `python -m pip install numpy==2.4.6`. No script accesses the network or reads a data file. All use the control program, formulas and finite examples included here.

Run without `-O` or `-OO`, since assertions form part of the tests. The flag `-B` suppresses bytecode files and `-W error` turns warnings into failures. We use `-I` on the standard-library runs to isolate them from user packages. A successful run has exit status zero. Each script has a matching `.txt` file containing just the recorded standard output.

## Scope

| Command entry point | What is checked |
| --- | --- |
| [verify.py](checks/verify.py) | [pencils.py](checks/pencils.py) evaluates the two scalar substitutions from §31 at all 172 required ordered tests, using integer determinants modulo seven. It skips the four prescribed exceptional pencils. [observable.py](checks/observable.py) implements the 63 permutations and 38 colour bits in §36 and Appendix A. [witness.py](checks/witness.py) supplies a direct evaluator for comparison through program 982 and a 5,376-vertex truncation on which every local rule is evaluated. Three deliberate corruptions trigger failures of the expected rules. A separate accepting history has length 206 and omits the duration packing. |
| [orbit_check.py](checks/orbit_check.py) | On widths zero to four it folds decoded two-slot parity rows at a repeated question. It compares every assignment with the original predicate on two copies of the answer and checks malformed rows. On four points it tries every triple of permutations for one bit each of $x,y,z$, with two fixed choices of sign involution. The edges require equality on $xy$, inequality on $xz$, and a unary restriction on $x$ after a loop is replaced by a dummy question. One measurement for $x$ is reused throughout. Traces are evaluated with integers after doubling each projector. This exercise starts from small decoded constraints and omits the external machine-to-game algorithm. |
| [row_check.py](checks/row_check.py) | A second implementation of the scalar matrices tests all 112 ordered pencils with distinct labels on a $5\times 5$ grid until a witness is found or the grid is exhausted. The determinant has degree at most four in each variable. There are 24 seeded modular pullback tests for each listed $\ell$. They check the algebra of §§30–31 at small sizes, including values outside the asymptotic construction. |
| [doubled_check.py](checks/doubled_check.py) | This optional diagnostic uses the same scalar matrices. With $G$ the block matrix for labels zero and infinity and $C=A\otimes I_2$, it finds a nonsingular evaluation of $C^\top G+(I-C)^\top G C$ for each nonzero singular $2\times2$ matrix $A$ over the field of seven elements. The proofs do not depend on this diagnostic. |
| [state_check.py](checks/state_check.py) | In each of six modes the §41 check builds the symmetric isometry on all 49 Weyl labels. A pure input with a three-dimensional reference gives perfectly anticorrelated output bits. The script tests the independence statement after discarding $Y$ and $Z_d$, and the product reference after averaging fresh Weyls on $Z_d$. For §45 it forms the retain-or-erase state, including both coherent labels. Alice has $1+49$ basis states and Bob has $2\cdot7$. It diagonalizes the $700\times700$ Hermitian partial transpose on all of Bob's space. The absolute tolerance throughout this numerical script is $2\cdot10^{-11}$. |

These are finite tests. They give no effective threshold on the dimension of the alternating forms, no proof of the uniform entropy inequalities, and no numerical approximation to a noncomputable rate. The blocklength, degree and activation statements depend on the analytic proofs and on the external inputs in §1.

## Commands and recorded output

The dollar sign marks the shell prompt. All five commands completed successfully.

~~~text
$ python -I -B -W error checks/verify.py
0: 64 tests, 0 prescribed exceptions
  Missed by (5,1): (first label, second label, determinant at (0,0))
  [(1, 1, 1), (2, 2, 6), (2, 4, 1), (3, 0, 5), (3, 4, 6), (5, 0, 1), (5, 3, 5), (7, 2, 4)]
1: 54 tests, 2 prescribed exceptions
  Missed by (5,1): (first label, second label, determinant at (0,0))
  [(0, 3, 2), (3, 0, 2), (3, 4, 4), (4, 3, 4)]
2: 54 tests, 2 prescribed exceptions
  Missed by (5,1): (first label, second label, determinant at (0,0))
  [(3, 7, 2), (7, 3, 2)]
All 172 required ordered tests passed.
Local rule uses 63 permutations and 38 colour bits.
Counter outputs match direct programs 1 through 982
All local checks pass at each of 5376 truncation vertices
Three corruptions detected and an isolated accepting history checked
~~~

~~~text
$ python -I -B -W error checks/orbit_check.py
loop assignments 9362 and malformed rows passed
odd dimension 2: 13824 actions, 15 with a passing point
odd dimension 1: 13824 actions, 8 with a passing point
~~~

~~~text
$ python -B -W error checks/row_check.py
ordered pencils 112
pullbacks 2 24
pullbacks 4 24
pullbacks 8 24
pullbacks 12 24
~~~

~~~text
$ python -B -W error checks/doubled_check.py
Verified 384 singular nonzero matrices.
~~~

~~~text
$ python -B -W error checks/state_check.py
mode 1: marginals pass, 700 x 700 transpose norm 5.000000000
mode 2: marginals pass, 700 x 700 transpose norm 5.000000000
mode 3: marginals pass, 700 x 700 transpose norm 5.000000000
mode 4: marginals pass, 700 x 700 transpose norm 5.000000000
mode 5: marginals pass, 700 x 700 transpose norm 5.000000000
mode 6: marginals pass, 700 x 700 transpose norm 5.000000000
~~~
