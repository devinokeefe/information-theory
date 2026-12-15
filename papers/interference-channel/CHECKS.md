# Reproducing the finite checks

[Paper](interference-channel.pdf) · [Claims and review scope](README.md#claims-and-checks) · [Prior work](PRIOR_ART.md)

The programs check finite consequences of the definitions and compare several implementations. They neither estimate the capacity nor verify the game compression theorem, the asymptotic bounds or the oracle reductions.

## Running the checks

Run these commands separately from this directory. All three work offline. Each command exits with a nonzero status if an assertion fails. Keep Python assertions enabled. The linked transcripts give the full standard output in the reference environment.

| Command | Requirements | Expected output |
| --- | --- | --- |
| `python -I -B checks/run.py` | Python 3.10 or newer, standard library | [12 programs](checks/expected/standard.txt) |
| `python -B checks/run.py --numerical` | Python with NumPy and SciPy, including `differential_evolution` with `rng` and the HiGHS solver | [Two additional programs](checks/expected/numerical.txt) |
| `node checks/counts.cjs` | Recent Node.js, no third-party packages | [Independent counts](checks/expected/counts.txt) |

The reference run used CPython 3.12.10, NumPy 2.4.6, SciPy 1.18.1 and Node.js 24.11.1. Figure regeneration used ReportLab 5.1.3. The [Python driver](checks/run.py) starts each program in a fresh process and treats warnings as errors. To run one standard check, use its own path, for example `python -I -B checks/check_hk.py`. The numerical command runs only the two additional programs. The standard run ends with `Passed 12 programs.` and the numerical run ends with `Passed 2 programs.` The JavaScript command prints counts and constants without a separate pass banner. The randomized examples use fixed seeds. Numerical optimization, precision and printed formatting can vary with the platform and libraries. Use the assertions for pass or fail.

## The fixed channel

The four files in [instance](instance) give the one-use implementation and examples. [observable.py](instance/observable.py) constructs the word and colour queries, the transition rule and the local score. [channel.py](instance/channel.py) defines the two input types `User1` and `User2`. Its function `transmit(x, y)` returns the two outputs of one channel use. The inputs must obey the one-letter field restrictions. Each bit of a raw word or payload takes one byte. Slots, colour bits, tags and letter alphabets start at zero. Permutation names run from 1 to 63 and negative names denote inverse steps. Walks are stored in walking order. Reports process them in reverse.

| Python symbol | Paper | Value or role |
| --- | --- | --- |
| `M`, `W`, `L` | $m,w,L$ | 354,762 positions, 10,200 selected, 125,856,431,776 tags |
| `K`, `READS` | $k,\lvert\mathcal R\rvert$ | 84 fixed-point queries, 352 transported colour bits |
| `J` | $J$ | 1,516 including the added unit |
| `Q` | $q=32K_4$ | Baseline of the bonus alphabet |
| `M1`, `M2` | $L_1,L_2$ | Private alphabet sizes |

[verify.py](instance/verify.py) compares the counter program to direct digit execution for integers 1 through 982. On the three-point test action, program 973 has outputs $(0,1,0)$ and program 981 has outputs $(1,1,1)$. The direct evaluator also checks program 983, outside the comparison with the counter program.

The verifier uses [witness.py](instance/witness.py) to test all 5,376 vertices of a small complete truncation and to detect three corruptions. This truncation precedes the first acceptance. A separate history reaches the accepting tick 206 and leaves the duration requests at its root unfilled. Decoder examples cover identity, odd cycles and random actions at lengths 1, 3 and 6.

### Running the four files separately

~~~sh
python -I -B instance/channel.py
python -I -B instance/verify.py
python -I -B instance/observable.py
python -I -B instance/witness.py
~~~

The first two commands reproduce the text under the corresponding file names at the start of the [standard transcript](checks/expected/standard.txt). The last two print the following lines in order.

~~~text
Counters, permutations and bits of colour: 6 63 38
Transported colour bits and fixed-point tests: 352 84
Total transmitted steps: 1515
Maximum path length: 5
Exact truncation without violated rules: 5376 vertices
~~~

## Independent reconstructions

A reader given the revised mathematical statements and construction data wrote [counts.cjs](checks/counts.cjs) without access to the Python implementation. It rebuilds the reduced walks from the rules. The 352 colour reads take 393 steps. The 84 fixed-point walks take 374 steps, each carried on three binary wires. Thus $J=1+393+3\cdot374=1516$. The forest has 1,700 cells on 185 components. Large constants use exact integers, printed with a trailing `n` in Node.js. The last line with entropy values is a floating-point diagnostic. The integer printed as `q` agrees with `bonus_q` in the standard transcript.

A different reader working from statements and construction data wrote two standard-library programs. Neither imports the channel.

* [check_masks.py](checks/check_masks.py) checks all 40,320 bijections of the three-bit cube with uniform input and finds 48 zero-loss maps. For the particular permutation produced by its rounding procedure the largest observed excess divided by $K$ is 4. It also checks 786,432 pairs of mask comparisons under 12 laws, the character bound for all 65,536 Boolean functions on four bits, 880 chain trials and the filler construction on five small forests. The triple-intersection example is an alternative coupling. The paper uses four-way intersections, checked separately below. Entropy comparisons allow $10^{-8}$.
* [check_hk.py](checks/check_hk.py) examines 4,096 uniformly driven binary examples and 3,000 further seeded examples. It checks the seven compact inequalities against split rates at 21,114 vertices, allowing a change of law that drops a common symbol. Of these vertices 17,813 used the base split, 335 used an extra lower bound and 1,474 and 1,492 dropped the first and second common symbols respectively. Vertices are deduplicated to eight decimal places. Feasibility allows $10^{-8}$ and split comparisons allow $3\cdot10^{-8}$. This checks finite instances of the split-rate argument over the union of laws. It does not test convergence or the least block length. The convergence proof uses approximation, equalization and padding in [Section 7.1](src/grouping.tex). The eventual lower bound on block length also uses Lemma 7.1.

## Checks against the written argument and implementation

A reader of the proof supplied three programs. The last two use the channel implementation in this repository.

* [check_selector.py](checks/check_selector.py) checks entropy inequalities on 3,876 laws of four equiprobable atoms on pairs of two-bit words, allowing $10^{-10}$. It identifies the 48 signed coordinate permutations among the three-bit bijections. For every binary matrix of five rows and zero through three columns, it counts full-rank restrictions and tests the union bound for every selector. The rank calculation is exact and covers 33,825 matrices and 32 selectors.
* [check_forest.py](checks/check_forest.py) reconstructs all 354,762 adjacency lists and checks the two ends of each of 354,823 consecutive nonedge intervals. These intervals account for 62,927,506,364 nonedges. It also tries three data assignments on 13 singleton groups and 11 nonedge groups.
* [check_decoders.py](checks/check_decoders.py) reconstructs the query list, counts the 1,515 binary steps and checks two seven-use blocks. It exercises odd cycles, constant probes, incorrect declarations, bonus clipping and both recoveries.

The following three checks were written during a separate audit of the implementation.

* [check_roundtrip.py](checks/check_roundtrip.py) constructs its own encodings and recovery maps around `transmit`. The 16 blocks contain 95 letters with 33,702,390 raw bits of $V$ and 969,000 payload bits. Some examples incur penalties. The test measures exact recovery.
* [check_score.py](checks/check_score.py) compares all 8,192 control rows with a separately written rule and the query inventory with Appendix A. On a 1,344-point witness it checks 8,668 targeted bit flips and 111 permutation swaps. A 61-level linear program gives an error coefficient within $10^{-6}$ of the finite rational dual sum. That sum is less than 864 by less than $10^{-10}$. The proof uses the infinite series and charges 1,024.
* [optimize_masks.py](checks/optimize_masks.py) minimizes the worst excess over all coordinate permutations and chooses a minimizing partner for each uniform input mask in computing $K$. The largest observed ratios for all 256 two-bit maps and all 40,320 three-bit bijections are $4/3$ and $8/3$. Optimizing the permutation explains the difference from the rounding test above. The script also makes a numerical search over two-bit joint laws and samples perturbed three- and four-bit examples. Those searches are not exhaustive. The exhaustive tests of two-bit maps and three-bit bijections use slack $10^{-12}$. The perturbation test skips $K<10^{-14}$ and allows slack $10^{-13}$. The reference platform had 53 bits of significand precision for `longdouble`.

## Additional exact checks for this revision

* [check_reduction.py](checks/check_reduction.py) tests 74,896 parity substitutions for repeated questions with one through five bits and one constant. For all 14,049 triples of permutations on one through four points, it compares the test on orbits with traces on the odd space of the sign permutation. It tries all 16 predicates on two single-bit answers and all four unary predicates. A separate 15-point example has a noncommuting remainder, an order-four action and a three-cycle of the sign permutation.
* [check_compiler.py](checks/check_compiler.py) tests 140,554 marked-cycle configurations, including arbitrary binary markers, and 70,245 three-generator configurations. For the latter the ambient size is at most four and the number of simulated names ranges from one to five. It checks both directions of a simulated edge and includes 9,312 retained steps whose intermediate legs go outside the eligible set.
* [check_truncation.py](checks/check_truncation.py) uses the control program with identity data permutations for durations up to 206. It checks 21,528 duration and age pairs by integer multiplicities, with $8^{206}/4^t$ roots of duration $t$. It verifies the prescribed maps on index intervals, suffix lengths and slot counts. At duration 206 there are $2^s$ signals at age $s$, including one signalled root. The resulting mean is $1/(28\cdot8^{206})$. The program calls the supplied control rule. It does not construct the whole action or choose permutation extensions on unconstrained points.
* [check_coupling.py](checks/check_coupling.py) checks the four-mask grouping of Lemma 4.1 with 16 tags on three vertex groups and two nonedge groups. It tests all eight target masks and 8,192 single-entry replacements in the spare group. For one leaf it checks all 12,870 balanced perturbations by $\pm\eta$ and obtains minimum resampling mass $31/512$.
