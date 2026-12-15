# Reproducing the finite checks

Run all three commands from this directory. The reference run used CPython 3.12.10 and NumPy 2.4.6. The first and third scripts need only the standard library. All input laws, amplitudes and enumeration ranges are specified in the scripts. Each runs offline, uses explicit exceptions, and exits with code 0 on success.

```sh
python -B -W error checks/check_exact.py
python -B -W error checks/verify.py
python -B -W error checks/verify_sharing.py
```

## Exact comparisons of digit channels

[check_exact.py](checks/check_exact.py) builds the transition matrices of the cyclic channels in [§8](src/noisy.tex) at alphabet sizes $4,8,16,32$. It checks strict positivity, both normalizations, nonzero determinant by rational elimination, $H(\nu)=2-2^{2-m}$ and the divergence lower bound $m/4-H(\nu)$. At $m=4$ it also checks (8.1) for $r=B_0=1/4$.

For the two-use examples below, the flag $R$ is a fair bit, the data dimension is $m^2$ and the extra flag $F$ is trivial. Digit 0 in the code corresponds to digit 1 in the paper.

| Example | Baseline mode | Active channel $\mathcal H$ | $r$ | $c_*$ |
| --- | --- | --- | --- | --- |
| Shift | Two-dimensional identity on basis inputs, with the shift control of §6(a) | Measured noiseless bit | $1$ | $1/2$ |
| Classical | Two measured bits under §6(b) | Measured noiseless bit | $1$ | $1/2$ |
| Noisy | Two measured digits through $W$ on four symbols when $R=1$ | One measured digit through $W$ | $1/4$ | $1/8$ |

The input digit pair is independent uniform with probability $1-\theta$ and a repeated uniform digit with probability $\theta$, for $\theta=0,1/4,1$. Every distinguished digit uses the active mode. The other free symbols, including any shifts, are independent and uniform. For each example the active channel has additive Holevo information with rate above $c_*$, so using all distinguished positions realizes the inner maximum. The inputs in the shift example exercise only the diagonal part of the identity wire.

The script constructs each conditional output law and computes entropy of the mean minus mean entropy, with both flags included across the two uses. Separately it computes the score for the chosen digit law in [(6.1)](src/exact.tex) or [(8.2)](src/noisy.tex), summing over the four subsets. Both calculations use rational coefficients of $\log_2 p$ for primes $p$, by factoring the numerators and denominators of the probabilities. The comparisons are exact. For the noisy example, all inputs are measured and all outputs are diagonal. The 20 rows of 32 transition probabilities give the diagonal entries of the unnormalized Choi matrix.

Expected standard output

```text
Cyclic noise, exact entropy, determinant and divergence: m = 4, 8, 16, 32
m = 4, r = 1/4: p D(W_3 || W_1) = 7/16 > 1/4
shift: 3 exact two-use Holevo comparisons passed
classical: 3 exact two-use Holevo comparisons passed
Noisy Choi matrix: 640 positive diagonal entries, minimum 1/128
noisy: 3 exact two-use Holevo comparisons passed
```

## Public lists and the deficit identity

[verify.py](checks/verify.py) uses NumPy and requests a single thread for common BLAS backends. There are no random draws.

1. **List average.** For qubit outputs form all eight signed cyclic shifts. With replacement these give 64 ordered lists of length two. Clear denominators and check the tracial average and the centered second moment from [Lemma 3.2](src/transform.tex) entry by entry with 64-bit integers. Each centered matrix entry before division has magnitude at most 6, so each sum of products has magnitude at most $64\cdot4\cdot6^2$.
2. **Entangled input.** Normalize $(1,-2i,1+3i,-2+2i)$, check Schmidt rank two and enumerate all 4,096 pairs of lists. Compare the result from superoperators with a direct average over four unitary choices and with its expansion into the four centered or tracial terms. The maximum entrywise tolerance is $10^{-13}$. For $\alpha=1.2,1.5,2$, test the centered norm, Jensen bound and subset bound. These use absolute tolerance $10^{-12}$, also used for unit trace. Eigenvalues between $-10^{-12}$ and zero are clipped to zero after the positivity check.
3. **Loss.** For [(9.1)](src/checks.tex) take $m=3$, $n=4$, $p=0.57$, $c_*=0.29$, and synthetic scores $\chi_k=2\lfloor k/3\rfloor$. Give string number $j$ in lexicographic order, starting at zero, weight proportional to $1+((j^2+31j+9)\bmod 73)$. Sum the marginal divergences over all 16 subsets and compare with the difference from the limiting score. The allowed error is $10^{-12}$. The weight-dependent term is checked for nonnegativity with tolerance $10^{-13}$. Evaluate the explicit positive lower bound and compare it to this trial deficit.

Expected standard output

```text
Exact tracial mean and centered second moment passed for 64 lists.
Direct average and subset expansion passed for all 4096 pairs with an entangled input.
alpha = 1.2   joint entropy deficit 0.746001142   Jensen bound 0.797346226
alpha = 1.5   joint entropy deficit 0.746001142   Jensen bound 0.865630692
alpha = 2.0   joint entropy deficit 0.746001142   Jensen bound 0.961654836
Finite deficit identity passed for 81 strings and 16 subsets.
Discrepancy below 1e-12, deficit 0.59316884, lower bound 0.05039283.
```

The final example tests only an algebraic identity for a synthetic score sequence. The checks neither optimize over all input laws and block lengths nor validate the external hardness results.

## Binary sharing

Expected output

```text
j=2 w=1 cuts=10 orbits=[135, 120] peak=2/27 <= 1/12, factor=11/3 < 4
j=3 w=1 cuts=35 orbits=[2079, 2016] peak=13/693 <= 5/252, factor=223/63 < 4
j=2 w=2 cuts=10 orbits=[32895, 32640] peak=8/1935 <= 1/240, factor=79/15 < 8
j=4 w=1 cuts=126 orbits=[32895, 32640] peak=8/1935 <= 1/204, factor=179/51 < 4
j=1 w=2 cuts=3 orbits=[135, 120] outside range: peak=1/9 > 17/240
```

[verify_sharing.py](checks/verify_sharing.py) checks the survival bound in [Lemma 2.2](src/sharing.tex). Each row uses `2j+1` shares of `w` qubits, with `s=2jw` auxiliary qubits.
The script constructs the binary sharing matrix T from the basis permutation
and obtains the phase action by inverting its transpose. In these configurations every nonidentity
Pauli on B tensored with auxiliary identity reaches all shares. Thus tracing
out even one share kills these terms, including any reference coefficients,
when the auxiliary input is independent and maximally mixed.

The two orbit sizes count nonzero auxiliary Pauli labels of even and odd
X-Z dot product. The script traverses generator orbits and checks their
sizes and parity. A uniform group element gives a uniform orbit point.
For each B label and each orbit it counts support inside every set of
`j+1` shares and compares with a closed formula. The largest probability
is compared with `beta = (1 + 2^(-2w))/(2^s - 1)`. The factor is
`1 + 2^((2j+1)w) beta`. The final row checks a predicted failure for j < 2.

These are exhaustive finite checks. The script does not optimize entropy
or coherent information, or verify the general many-use inequalities.

## Rebuilding the paper

The [figure](src/list.pdf) is included. Optional regeneration uses [figures.py](src/figures.py) with the Vera fonts distributed with ReportLab. The reference environment used ReportLab 5.1.3. This command replaces the included figure and emits no text on success.

```sh
python -B -W error src/figures.py
```

Use pdfLaTeX with the AMS article class, Latin Modern, mathtools, array, booktabs, needspace, enumitem, geometry, graphicx, xcolor, microtype, hyperref and bookmark. The bibliography is a LaTeX source file. From the root run

```sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The commands write main.pdf in the source directory. The last run should finish without unresolved citations or cross-references. The reference build with pdfTeX 1.40.28 produced 21 pages.
