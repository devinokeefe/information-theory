# Seven-label entanglement of purification check

The one-copy bound of [Lemma 9.2](../src/purification.tex) gives a **positive two-copy comparison at all five tested orders**, down to $p=1.01$. For $p=3/2$, $\epsilon=2^{-28}$, the comparison using $t=1/10$ exceeds zero by approximately $2.9027212850172883\times10^{-24}$. The more conservative coefficient $g$ still gives approximately $1.8628861798793659\times10^{-24}$.

At $p=3/2$, $\epsilon=4\times10^{-4}$, the $t=39/200$ trial beats the square of an explicit one-copy trial by $5.29094362919\times10^{-15}$. The upper bound on the one-copy optimum is too loose to certify this larger $\epsilon$. At $4.30\times10^{-4}$ the same one-copy witness already rules out a positive comparison for that particular two-copy trial.

These are differences of root-fidelity quantities for independent labels, before any entropy logarithm. The calculation takes Lemma 9.2 as an input. The uniform estimate for arbitrary ancillas and the passage to finite registers are analytical arguments in Sections 9.2 and 9.4–9.5.

## Reproduce

Run in the directory containing [check_ep_precision.py](check_ep_precision.py) with Python 3.10 or newer. Only the standard library is needed.

```sh
python -B -X utf8 -S check_ep_precision.py --bits 768
python -B -X utf8 -S check_ep_precision.py --bits 1024
python -B -X utf8 -S check_ep_precision.py --bits 1536
```

All three runs passed under Python 3.12.10. Only the root precision on the first line changed. The [complete expected output](expected_precision.txt) uses the default 768 bits. It starts with the following lines and ends with `PASS`. The tables below give the expected results to fewer digits.

```text
root bits 768  | displayed interval relative widths < 1e-75
g 1.79368622448979591836735E-7
kappa 1/10 2.54296638321394113531941E-7
kappa 39/200 5.53128906965773079540719E-7
kappa 1/5 5.51148921199907407363524E-7
```

## What each comparison means

In this report $g$ denotes the lower bound $g_\ast=9/50176000$ in Eq. (9.18). The manuscript also uses $g(\rho)$ for the squared product fidelity of a state. Here $P$ and $Q$ are trace-one qubit-pair densities, so they include the factors of $1/4$ in the two local tests of Section 9.5.

Let $H_1=\sup_{\|M_T\|_q\le 1}\Gamma_\epsilon(T)$ and define $H_2$ by the same supremum for two independent labels. Write $c=c_\epsilon=(4+17\epsilon/8)/14$. Let $F$ be the feasible one-copy value below, $U=c+C_p\epsilon^{2p}$ the one-copy upper bound from Lemma 9.2 and $L_t=c^2+\kappa(t)\epsilon^2$ the value of a product trial across the two laboratories on two copies. Then

$$
 F\le H_1\le U,\qquad L_t\le H_2,\qquad
 L_t-U^2\le L_t-H_1^2\le L_t-F^2.
$$

A positive $L_t-U^2$ certifies $H_2>H_1^2$ under the stated bound. A positive $L_t-F^2$ alone leaves the optimum unresolved. A negative $L_t-F^2$ rules out this particular $L_t$ as a witness at that point. Other two-copy trials could still succeed.

## Two independent labels

The code forms $16(P\otimes Q)=(I+tH)\otimes(I+tH)$ with $H=|00\rangle\langle11|+|11\rangle\langle00|$. It groups the physical bits as $A_1A_2B_1B_2$, compresses each of the 49 products $W=Z_r\otimes Z_s$ to its support and computes $\operatorname{tr}\sqrt{W(P\otimes Q)W}$. Orthogonal unnormalized Bell vectors keep the entries rational. For a positive two-dimensional block $D$, the root trace is $\sqrt{\operatorname{tr}D+2\sqrt{\det D}}$. The script checks that each compressed matrix splits into blocks of size one or two.

The 45 pairs containing any spectator or the active label $c$ have zero change from $t=0$. The four remaining pairs all carry $\epsilon^2$. With $z=1/4$, $b_0=5/8$, $x=t^2/2$, the independent radical check uses

$$
\begin{aligned}
196\,\kappa(t)={}&
\sqrt{1+x+z^4+2z^2\sqrt{1-x}}-1-z^2\\
&+2b_0(\sqrt{1-x}-1)+b_0^2(\sqrt{1+x}-1).
\end{aligned}
$$

The factor 196 is $49\cdot4$ from uniform averaging and the square root of the tracial factor. The enclosures from the matrix calculation and the radical overlap for all three tested $t$. Each exceeds $g=9/50176000$. The value at $39/200$ reproduces a coefficient near $5.53\times10^{-7}$ without assuming optimality.

## Comparison using Lemma 9.2

For $q=2p/(2p-1)$ the constants tested are

$$
 k_q=(2-2^{q/2-1})^{1/q}-1,\qquad
 C_p=\frac{1}{4p}\left(\frac{7}{4q k_q}\right)^{2p-1}.
$$

The exponent called $m$ in this script is $L$ in Eq. (9.19) of the manuscript. The code selects the least integer $m\ge0$ for which $A=C_p\,2^{-m(2p-2)}\le g/2$ and sets $\epsilon=2^{-m}$. If $2p-2=a/d$ in lowest terms, it compares $2^{ma}$ with $(2C_p/g)^d$ and checks the preceding integer. This avoids rounding a logarithm near an integer.

| $p$ | $m$ | $\epsilon$ | $C_p$ | $A$ |
| ---: | ---: | ---: | ---: | ---: |
| 3/2 | 28 | 3.72529029846e−9 | 21.2020177345 | 7.89836709743e−8 |
| 5/4 | 55 | 2.77555756156e−17 | 13.2592786968 | 6.98546013245e−8 |
| 11/10 | 137 | 5.73971850987e−42 | 14.3123963012 | 8.08147198713e−8 |
| 21/20 | 278 | 2.05902303579e−84 | 20.2695072539 | 8.67379815844e−8 |
| 101/100 | 1479 | 5.97910820466e−446 | 71.5966443573 | 8.92124355918e−8 |

For any coefficient $K$, the code evaluates the difference without subtracting two nearly equal numbers,

$$
 D_K=(c^2+K\epsilon^2)-U^2
     =\epsilon^2\big[K-(2c+\epsilon^2 A)A\big].
$$

For $0<\epsilon\le1$, $c\le7/16$. Thus $A\le g/2$ implies $D_g\ge g\epsilon^2(1-7/16-g/4)>g\epsilon^2/2$. Each row also satisfies this inequality by direct interval comparison.

| $p$ | $g\epsilon^2/2$ | $D_g$ | $D_{\kappa(1/10)}$ | $D_{\kappa(39/200)}$ |
| ---: | ---: | ---: | ---: | ---: |
| 3/2 | 1.24461984086e−24 | 1.86288617988e−24 | 2.90272128502e−24 | 7.04985209939e−24 |
| 5/4 | 6.90902802116e−41 | 1.07429687636e−40 | 1.65152131413e−40 | 3.95364137225e−40 |
| 11/10 | 2.95459300416e−90 | 4.38782034116e−90 | 6.85627651247e−90 | 1.67011169121e−89 |
| 21/20 | 3.80223441059e−175 | 5.50314166097e−175 | 8.67977173570e−175 | 2.13489924647e−174 |
| 101/100 | 3.20619035302e−898 | 4.58991160648e−898 | 7.26856831223e−898 | 1.79517427027e−897 |

## One feasible dual witness

Take one qubit of purifier on each side. Before normalizing the dual vector, put

$$
 u=\frac{9\epsilon}{112c},\quad v=\frac{3\epsilon}{112c},\quad
 a=u^{2p-1},\quad b=v^{2p-1},\qquad
 N_T=\frac12
 \begin{pmatrix}
 1+a&0&0&2b\\
 0&1-a&0&0\\
 0&0&1-a&0\\
 2b&0&0&1+a
 \end{pmatrix}.
$$

Rows of $N_T$ index $AB$ and columns index $A'B'$. The $AA':BB'$ reshuffling has singular values $1,a,b,b$. Normalizing by $(1+a^q+2b^q)^{1/q}$ gives a feasible vector. At $p=3/2$ the code directly verifies the reshuffled spectrum and evaluates all seven label matrices. At $5/4$ and $11/10$ it also evaluates the unscaled label sum and $q$-norm separately.

With $s=ua+2vb=a^q+2b^q$, summing the seven trace norms gives

$$
 F=\frac{c(1+s)+\delta}{(1+s)^{1/q}},\qquad
 \delta=\frac{4b^2}{7\left(\sqrt{(1+a)^2+4b^2}+1+a\right)}.
$$

The following 16 fixed comparisons use $t=39/200$. The script additionally prints $L_{1/10}-F^2$ at every point. The different scales of the last two columns show how much room Lemma 9.2 leaves.

| $p$ | $\epsilon$ | $L_t-F^2$ | $L_t-U^2$ |
| ---: | ---: | ---: | ---: |
| 3/2 | 4.30e−4 | −1.09597533e−15 | −9.63379960e−10 |
| 3/2 | 4.25e−4 | +1.03284823e−16 | −9.30159306e−10 |
| 3/2 | 4e−4 | +5.29094363e−15 | −7.75464348e−10 |
| 3/2 | 2e−4 | +1.17228612e−14 | −9.69116826e−11 |
| 3/2 | 1e−4 | +4.23093438e−15 | −1.21105510e−11 |
| 3/2 | 1e−8 | +5.53115903e−23 | +4.31974519e−23 |
| 5/4 | 4e−4 | −9.81050131e−12 | −2.42506037e−8 |
| 5/4 | 3.3e−8 | −9.14495100e−24 | −1.49827710e−18 |
| 5/4 | 3.2e−8 | +1.80148062e−25 | −1.38732921e−18 |
| 5/4 | 1e−9 | +4.55380332e−25 | −2.39044133e−22 |
| 5/4 | 1e−15 | +5.53031159e−37 | +3.13531645e−37 |
| 11/10 | 4e−4 | −1.83393389e−10 | −2.73715119e−7 |
| 11/10 | 1.2e−20 | −5.10996503e−49 | −1.22064605e−43 |
| 11/10 | 1.1e−20 | +7.32674930e−49 | −1.00797542e−43 |
| 11/10 | 1e−22 | +3.39448582e−51 | −3.25039305e−48 |
| 11/10 | 1e−38 | +5.52994084e−83 | +3.47693969e−83 |

For each of the six comparisons below, 272 rational bisections maintained opposite strict signs of $L_t-F^2$ at the endpoints. Continuity gives a zero within the final bracket. The computation establishes neither uniqueness nor a threshold for the one-copy optimum.

| $p$ | Initial interval | Zero at $t=1/10$ | Zero at $t=39/200$ |
| ---: | ---: | ---: | ---: |
| 3/2 | [1e−6, 1e−3] | 1.95569189240123239e−4 | 4.25439912982448513e−4 |
| 5/4 | [1e−10, 1e−7] | 6.76797047260859399e−9 | 3.20203651266290709e−8 |
| 11/10 | [1e−22, 1e−19] | 2.38714452177329811e−22 | 1.16223742631478076e−20 |

## Error checks and scope

The arithmetic uses rational endpoints. A nonintegral power is enclosed by scaling to integers and verifying the neighboring integer powers on both sides of the root. For very small $s$ the script uses $s/[p(1+s)]\le (1+s)^{1/p}-1\le s/p$, obtained by integrating the derivative. All reported numerical intervals have strict signs and relative width below $10^{-75}$ before printing. Both endpoints must round to the same 24 significant digits. The rounded numbers in these tables are for reading, with the code performing all comparisons on endpoints.

The seven-label ensemble is finite. A flagged state $Z_N$ instead uses an $N\times N$ label array. For example, with $N=7^j$, the dot product construction and label zero assigned to $[00]$, every nonzero row is uniform and the zero row is constant. The empirical law is $(1-1/N)$ times the uniform law plus mass $1/N$ at $[00]$. With tracial flag factors the corresponding trial for $h_p(Z_N^{\otimes2})/N^2$ is

$$
 \left((1-1/N)c+\frac{1}{2N}\right)^2
 +(1-1/N)^2\kappa(t)\epsilon^2 .
$$

The finite one-copy bound for $h_p(Z_N)/N$ also has a discrepancy term. [Section 9.5](../src/purification.tex) gives a sufficient register size using the uniform discrepancy estimate. The script builds no flagged state and supplies no numerical value of $N$. The illustrative dimension estimates in Section 9.6 are separate extrapolations. These interval calculations do not test their assumed finite-size behavior.
