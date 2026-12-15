# Reproducing the finite checks

Run each command from the directory containing this file. Use Python 3.11 or later with assertions enabled and NumPy installed. The recorded runs used CPython 3.12.10 and NumPy 2.4.6. The scripts run offline and create no files. Each should exit with status zero, write nothing to standard error and print the lines shown below.

## Shield states and partial transpose

```sh
python -B -W error checks/shields.py
```

```text
4 private states and 28 ordered padding blocks checked
Exact integer checks passed for the measured key, Eve and modulus squares
PPT and transpose mixtures passed with one and two shield pairs
Complex rotations and conjugated instruments matched on 16 paths
Negative controls detected reduced padding and missing conjugations
PASS (absolute tolerance 2e-11, negative-control gap above 1e-6)
```

The full matrices use toy sizes $(M,N)=(2,1),(2,2),(4,2),(4,1)$, where $M$ is the key alphabet size and $N$ counts shield pairs. The four word lists are $(0,1)$, $(00,11)$, $(00,01,10,11)$ and $(0,0,1,1)$. The final case includes two different labels with the same word. These sizes make direct matrix calculations feasible. The largest joint dimension is $M^2 4^N=256$. The code selection check below uses the actual length $5m$.

The script constructs the signed permutations on binary strings. A purification of the tracial shield has one column per Eve basis vector. Before normalization the Gram matrix on Eve is the identity for each matching key outcome, and zero for every mismatched outcome. Reshaping the amplitude and retaining Alice's key gives the identity on her key and Eve, again before normalization. Both checks use integers.

For each ordered pair of unequal labels, write $h$ for the Hamming distance. The square of the partially transposed relative permutation is exactly $2^h$ times the diagonal projection onto equal shield bits at the differing positions. Singular values give a separate numerical check of the modulus and its normalized trace $2^{-h/2}$. The script tests positivity of the state, its partial transpose and both components of the transposed mixture.

With two key labels the script also replaces each key independently with probability $1/5$ and averages two complex basis choices per side. It compares the direct partial transpose to the explicit clean and exceptional mixture with Bob's bases conjugated. For each shield size, a binary instrument at Bob, a conditional binary measurement at Alice and a final conditional binary measurement at Bob give eight complete classical paths. Their probabilities agree after conjugating Bob's instruments on the transposed input. Halving the padding creates a negative eigenvalue. Omitting conjugation changes both the clean mixture and the path probabilities.

## Four transcript laws and retained uncertainty

```sh
python -B -W error checks/transcripts.py
```

```text
4096 integer rectangle tests including 356 with zero defect
5184 switch posteriors checked including zero-weight events
144 clipped mass and entropy tests with 12 coupled laws of positive defect
32768 binary transcript partitions checked up to complement
Negative controls detected three coefficient changes and excess conditioning
PASS (exact grid inequalities and absolute tolerance 3e-11 elsewhere)
```

Use $a,b,c,d$ for the four conditional probabilities when keeping both signals, Alice's alone, Bob's alone or neither. The integer grid takes each square root from $0,1,2,3,4,7,8,16$. It tests the rectangle inequality and, for $\Lambda=1,4,9,16,64$, the bound

$$
\min(b,\Lambda d)-\min(a,\Lambda d)
 \le \Lambda(d-c)_+ + 2\sqrt{\Lambda}\left|\sqrt{ad}-\sqrt{bc}\right|.
$$

The grid includes zeros and detects reducing the factor two in the ordinary rectangle bound to one, dropping $\Lambda$ from the first clipped error term or dropping its square root from the second. A separate numerical grid checks the posterior determinant identity. The square of the determinant of the entrywise square-root matrix is bounded by the squared Frobenius distance to the corresponding matrix for the product of the marginals. The grid also checks the relative entropy bound in bits. It includes zero weights and entries as small as $10^{-35}$.

For alphabets of size 4, 8 and 16 the classical signals use a mixture of the true symbol and uniform noise. The two weights on the true symbol are $(1/2,0)$, $(1/2,1/128)$ or $(1,1)$. Each party's replacement probability is $1/4$ or $1/16$. In half the experiments a shared fair bit shifts both outputs by the same amount modulo the alphabet size. It contributes one bit of initial mutual information. The other experiments use no resource. The tests include an impossible transcript.

For each experiment the script checks the information bound for the switches, the output correlation bound and the clipped mass and conditional entropy inequalities for $\Lambda=1,2,4,8$. For $\Lambda=1$ it also compares the lost mass with total variation. Two laws of disjoint support test the zero-mass entropy convention separately.

The final test takes two independent fair switch bits on each side. It verifies the opposite chain orders for every binary function of these four bits, identifying a function with its complement. The parity function exposes a failure if one conditions on every other switch. The two diagonal terms then sum to two bits although the full conditional mutual information is one bit. These are tests of the chain rule for classical laws, without a requirement that each binary function alone be a complete public transcript.

## Code selection, masks and explicit finite estimates

```sh
python -B -W error checks/constants.py
```

```text
All 1024 ordered five-bit word pairs gave the predicted mean
Four selected codes checked exactly over 65534 ordered label pairs
704 list bounds checked for small mask subfamilies
Negative controls detected identical words and an omitted overlap term
m     local qubits  mask bits    before LB     after LB     after UB      loss LB
2^16        393216        192        65149        32381        32866        32283
2^24     100663296        288     16776637      8388029      8388737      8387900
2^32   25769803776        384   4294966525   2147482877   2147483805   2147482720
Padding below m^-32 and full-mask upper bound below 3 m^-3 in all three rows
PASS (integer and rational tests, matrix tolerance 2e-11)
```

The script averages over all pairs of five-bit words and independently computes the binomial sum by Hamming distance. For $m=1,2,4,8$ it selects $2^m$ words of length $N=5m$. At each new bit the two choices are compared by their total contribution against earlier words. All unchosen positions have the same expected multiplicative factor for either choice. After selection the script recomputes the ordered sum and checks it against the independent-word mean. Powers of two clear denominators and the two coefficients of $1,\sqrt 2$ are compared by integer arithmetic. Choosing every word identical exceeds the mean.

In dimensions 4, 8 and 16 the small mask tests use the computational basis and tensor powers of the Hadamard basis with and without a phase on its second row. For each subfamily of two or three bases they compare the largest eigenvalue of the averaged list projection to the Gram matrix bound from the pairwise overlaps. The lists have size at most two and at most a quarter of the dimension. Ignoring the overlaps fails. Separately, averaging every cyclic shift sends each label exactly to the tracial state.

### Reading the three large rows

Only scalar estimates are evaluated for these rows. Put $s=\log_2 m$. The local qubit count $6m$ excludes Alice's stored register. The mask bit count $12s$ is the length of a full index among $L=m^{12}$ bases. The rate columns concern the one-bit construction, with $t=1$ and $r=0$ before or $r=1$ after erasure. LB and UB mean lower and upper bounds in bits per copy, rounded outwards. The last column subtracts the upper bound after erasure from the lower bound before erasure. The final line about all masks concerns the separate case $r=t=12s$.

The script uses $\alpha=m^{-2}$, $\varepsilon=m^{-4}$ and $\Lambda=m^2$ for the one-bit estimates. It bounds the two natural logarithms of the union bounds for the bases by numbers below $-2$. For the first bound use $2\ln 9+\ln 2<7$ and $L\varepsilon^2/32>8$. For the second, $s/2<\ln m<s$, $M=2^m\ge m^5$ and $M-1\ge M/2$ reduce the check to

$$
  (24s+2)/m^5+(1+2s+12)/m^2 <16s/m^2 .
$$

For the correction weight, $1/\sqrt{2}<17/24$ gives $\xi<2(41/48)^5<15/16$. Since $(15/16)^{16}<1/2$ and $m/16\ge32s$, the weight $b$ is below $B=m^{-32}$. Then $p=1-(1-b)(1-\alpha)^2$ is below $P=3/m^2$. The binary entropy bound $h_2(x)\le x\log_2(\mathrm e/x)$ and monotonicity up to $1/2$ give $h_2(b)\le(32s+2)B$ and $h_2(p)\le(2s+2)P$. The forward lower bound used in the table is

$$
 2^{-r}m-2Pm-2(2s+2)P-2(1+12s).
$$

For the upper bounds put $D=(32s+2+12m)B$ and $R_0=4/m^{15}\ge\sqrt{12(\ln 2)mb}$. Using $\beta^2\Lambda+\alpha\beta\le\beta\Lambda\le\Lambda$, $\beta\le1$ and $\log_2\mathrm e<2$ gives the one-bit post-loss estimate

$$
 2s+D+(m+2)\left(\frac12+
 \frac{\lceil16\sqrt{s}\rceil}{m}+\Lambda\varepsilon+
 \frac{2mR_0}{\alpha}\right).
$$

With all $12s$ bits lost, take the cap equal to one and use both full-list variation estimates. The script checks $D+(m+2)(2\varepsilon+2R_0/\alpha)<3m^{-3}$. All calculations for the large rows use integers and rational numbers.

## Scope

These are finite algebra and arithmetic checks. The large rows evaluate consequences of the paper's inequalities without constructing the corresponding states, bases or protocols. Existence of the large basis families, the converse for arbitrary interactive protocols, security against a purifying adversary and the asymptotic rates require the mathematical arguments in the paper.
