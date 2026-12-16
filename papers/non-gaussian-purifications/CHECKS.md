# Rebuilding and checking the paper

From the paper directory, build with pdfLaTeX using a current TeX installation with the AMS classes, Latin Modern, microtype, hyperref and bookmark.

```sh
cd src
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
cd ..
```

The result is `src/main.pdf`. There should be no unresolved references in the final pass. The PDF in the paper directory has the descriptive file name. The checks below need Python 3.10 or newer and NumPy 1.26 or newer for the matrix tests. They were run with Python 3.12 and NumPy 2.4.6. They do not need network access, an optimizer or data files. Use the ordinary interpreter with assertions enabled. Each command has an expected output block below it.

## Exact inequalities at 4,096 copies

The standard-library calculation uses integer binomial coefficients for the mean point mass in Section 5. It encloses all logarithms with 160 rational terms and an explicit bound on the remaining series. Each printed interval is rounded outwards. The script certifies the two numerical margins in Theorem 1.1 given the entropy comparison. It never allocates a state vector on 4,096 copies.

```sh
python -B -W error checks/verify_thresholds.py
```

Expected output

```text
Bosons  n = 4096, m = 8192, t(1+s*t) = 3/4
  E[(T-m)_+] in [62.539637071756, 62.539637071757]
  d in [0.011465629385, 0.011465629386]
  2g(t)-g(p) = 0 (exact)
  gap in [0.023909120030, 0.023909120031]
Fermions  n = 4096, m = 1024, t(1+s*t) = 6003/80656
  E[(T-m)_+] in [11.054838124699, 11.054838124700]
  d in [0.087250598055, 0.087250598056]
  2g(t)-g(p) in [0.000006336790, 0.000006336791]
  gap in [0.245438561400, 0.245438561401]
```

## Gaussian rotations and changes of split

For each statistic the program constructs two pure thermal pairs, applies the beam splitter, and checks the covariance of the reduced state. With one to three copies and zero to two extra vacuum modes it tries every split after prescribed permutations and 24 seeded transformations per size. The bosonic frames include active squeezes. The fermionic frames cover both orthogonal components. It checks both complementary entropies against the weighted lower bound in Section 3. It also checks the determinant inequality on a six-point grid. The code takes the conjugate bosonic pencil and the opposite fermionic pair phase. Complex conjugation preserves the determinant, and a sign change on one member of a pair is a local change of coordinates.

The tolerance is $2\times10^{-9}$. The output gives excess over $nS(A)$ at both row parameters and at controls with a larger transmission. The negative controls check that always assigning the reference to Bob would be wrong at those altered transmissions. The bosonic control also detects that the conditional log determinant itself can have either sign before integration. Last digits may vary with the numerical library. These are sample checks of bounded frames. The universal claim rests on the proof.

```sh
python -B -W error checks/compression.py
```

Expected output

```text
boson  floor 1.9095425049  all-R slack 0.0000000000
  927 splits, 4176 logdet tests, weighted deficit <= 2e-09
  vacuum-subtracted logdet changes sign
  control eta=0.8751000000  excess -0.0006593863
  control eta=1.0000000000  excess -1.9095425049
fermion  floor 0.5623351446  all-R slack 0.0000063368
  927 splits, 4176 logdet tests, weighted deficit <= 2e-09
  control eta=0.6031549494  excess -0.0001023609
  control eta=1.0000000000  excess -0.5623351446
PASS
```

## Fermionic signs and coherent labels

A four-mode Jordan–Wigner matrix computation checks the two annihilator rotations, the signed ordering, the number-conditioned marginal states and their entropy slopes. For one through five copies the code evaluates the even vector with two flags, compares its entanglement with the two normalized branch entropies plus the binary entropy, and checks the marginal either by density matrix or by reversing the routing. At two copies an unsigned permutation changes the physical state. The four-copy case includes the boundary of the high event and the five-copy case has nonvacuum words in both branches.

Equality tests use absolute tolerance $2\times10^{-10}$ and zero relative tolerance. Eigenvalues at most $10^{-14}$ are omitted from the numerical entropy sums. This test exercises the explicit flag modes in Section 4. The optional encoding in Remark 4.2 follows by the argument there. The finite examples do not by themselves demonstrate a strict advantage at 4,096 copies.

```sh
python -B -W error checks/fermion_flags.py
```

Expected output

```text
The optical dilation, reference weights and both modular slopes passed.
Even flagged purifications passed marginal and entropy checks for n=1 to 5.
Omitting the signs of the routing permutation changed AB as expected.
```
