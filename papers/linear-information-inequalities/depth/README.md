# Exact two-counter tests for Lemma 2.2

These are separate implementations of the local estimates and binary witnesses in [Section 2](../simulation.tex). Run from the directory containing this file. They use the Python standard library. The recorded run used CPython 3.12.10 with assertions enabled.

~~~sh
python -B -W error depth2.py
python -B -W error exact_depth.py
python -B -W error full_binary.py
python -B -W error verify_charges.py
~~~

Each command should exit with status zero and empty standard error. The complete expected standard output for each script has the same base name and the extension `.txt`. Compare as text, allowing the platform’s line endings. No optimization software is needed.

| Script and output | What the check establishes |
| --- | --- |
| [depth2.py](depth2.py) · [Output](depth2.txt) | Integer Shannon-inequality decompositions for 47 row instances and 348 directed edges. Two successive conditional draws for each counter. |
| [exact_depth.py](exact_depth.py) · [Output](exact_depth.txt) | Binary row reduction in 112 edge tests. Vary the moved counter, displacement, direction, depth and recovery rules. |
| [full_binary.py](full_binary.py) · [Output](full_binary.txt) | A 26-edge machine with 21,975 bits per carrier. At base $(1,1)$ both readout directions have source and target sums of 128 bits. The two readouts are 16 and 8. |
| [verify_charges.py](verify_charges.py) · [Output](verify_charges.txt) | Exact rational verification of two local inequalities using [edge.txt](edge.txt) and [vertical.txt](vertical.txt), plus a binary counterexample to omission of each displayed charge. |

## Integer entropy identities

The program in `depth2.py` starts with two increments, one per counter. It empties the first counter and then the second by decrementing until a zero branch is taken. A no-operation leads to the halt. With the two readout rows the system has 38 edges, 528 variables and 2,081 summands in $\delta$.

For each of the two counters the script takes two successive draws. On returning to the first layer it keeps a fresh copy. At every step the old bundle has the original marginal. Sampling conditional on that bundle restores the joint marginal of the two bundles and their connecting shifts. The new shifts are independent of the rest of the history conditional on the old bundle. The checker uses this equality and verifies which terms it can pay for with one copy of $\delta$, including their multiplicities.

Take the base grades in $\{0,1,2\}^2$ for which all occurrences also lie in this box. This gives 12 increment, 6 zero-branch, 12 decrement, 9 no-operation and 8 directed readout instances. For each, the script checks the order in which the observations, labels and other arrivals become available. It cancels coefficients on each set of entropy variables, using conditional entropies and conditional mutual informations as nonnegative terms. In particular the no-operation at $(2,2)$ uses two consecutive squares on each chain.

The symbolic comparison uses $r=\min(2,1+\max_c f_c)$. At height two all needed observations are already present at depth two. This shorter prefix suffices for the tested rows. The coefficient 626 is the largest row charge in this finite run. The coefficient $E=1536$ is the paper’s uniform multiplier before multiplication by $1+\max_c f_c$. Neither value is asserted to be optimal.

With independent three-bit carriers, a positive control has zero defect and $2s(N,(2,2))=s(H,(2,2))=4$. Three altered versions show the roles of the hypotheses. Omitting a second square leaves one bit undetermined. Sharing a draw between counters leaks a bit per track. Dropping the other arrivals from the conditioning allows two identical arrivals to be counted twice.

## Direct binary checks

The edge model in `exact_depth.py` computes every entropy as a binary matrix rank. Conditioning subtracts the rank of the conditioning matrix. The output lists the two observation errors of Lemma 2.2 followed by the source and target residuals. On unaltered instances these are $(0,0,1,2)$. In the altered cases a designated recovery fails and the observation at the target is missing one bit. The script compares the prefixes of lengths two and three when both suffice for the tested observations. It also checks that an original index-one test and a fresh index-zero test can be different random variables even though one recovers the other given the shift.

In `full_binary.py` the entry increments counter two and halts. The input is $g=(2,1)$, $L=4$. For $0\le f\le g$ coordinatewise there are $4^{|f|}\binom{|g-f|}{g-f}$ readout nodes at $f$. There are also 256 entry nodes and 512 halt nodes. Each of the 879 nodes indexes a copy of the $5\times5$ grid. The modulus is three greater than the largest populated coordinate, as in the paper. The script injects the lists of source nodes into the lists of target nodes and checks both paths around the squares on basis coordinates. It also checks recovery of the other arrivals.

Shift elimination is triangular. Given each shift, every fresh coordinate is a specified old coordinate plus a known offset. After eliminating those pivots, conditional entropy equals a count of still hidden independent coordinates. The partial injection defining a horizontal label lets the script count the unknown images directly. It tests bases in $\{0,1,2,3\}^2$. The reported 832 directed instances count both horizontal orientations by track symmetry.

## Local linear-programming certificates

The two text certificates were found by linear programming. The verifier needs only exact fraction arithmetic. Write $H(X\mid Y)$ for a conditional entropy and $I(X:Y)$ for mutual information. In [edge.txt](edge.txt) the variable $T$ includes the target observation and the other arrivals. The verified inequality is

$$
\begin{aligned}
H(V\mid KL)\ \le\ &H(J\mid LT)+I(X:G)+I(XG:L)+H(V\mid X)\\
 &{}+H(K\mid LX)+H(V\mid GY)+H(T\mid LGK)+H(Y\mid JT).
\end{aligned}
$$

For [vertical.txt](vertical.txt), write $\operatorname{TC}$ for the sum of the individual entropies minus joint entropy. The verified inequality is

$$
\begin{aligned}
I(ABU:ST)\ \le\ &\operatorname{TC}(A,B,C,D)+H(U\mid AB)+I(A:S)\\
 &{}+I(B:T)+H(S\mid CA)+H(T\mid DB).
\end{aligned}
$$

Each record gives a positive rational multiplier, an `H` or `I` and the variable lists. The last list is the conditioning set, with `-` for the empty set. Subtract the left side from the right. The verifier checks equality to the indicated nonnegative combination by evaluating every unit-coordinate set function. The first certificate has 32 multipliers and 255 nonempty coordinates. The second has 17 multipliers and 127 nonempty coordinates.

For each charge the program also finds a two-bit law that fails if just that charge is omitted. In a reported code, 0 is a constant, 1 and 2 are the two fair bits, and 3 is their sum modulo two. The output gives the label order, gap before the charges and value of the omitted charge. These are tests of local inequalities. The laws need not extend to a whole machine.

All these computations are finite. The general induction, the passage to the closed entropy cone and the final finite conic representation rely on the proof.
