# Independent calculations and the revised bounds

Run the commands below from this directory using Python 3.10 or later with assertions enabled. The reference check used CPython 3.12.10. Only the shuffle tests require NumPy. All commands exit with status zero and no standard error. These checks are in addition to the [original checks](../CHECKS.md).

Two independent calculations expand the basic bounds in all $2^8-1=255$ coordinates. Each starts from the definitions of the forms. The spectral and limiting arguments in the paper remain necessary.

## 1. Symmetry certificates

The [first verifier](basic/verify.py) checks (7.15), including the common nonnegative remainder. The two files `six_1.txt` and `six_2.txt` list the displayed six- and ten-term sums before permutations. In these two files `a,A,b,B` mean $A_1,A_2,B_1,B_2$ and `c,d` are whole two-site blocks. In `sharp_3.txt` lowercase denotes site 1 and uppercase denotes site 2 for all four labels. Each row has a positive rational coefficient, `I` or `W` and three disjoint sets. A dash denotes the empty set. The script expands the grouped inequalities both directly and via elementary strong subadditivity and weak monotonicity. It also checks the deduction of (7.16), its expanded coefficient and the reduction to repetitions.

~~~sh
python -B -W error basic/verify.py
~~~

Expected output

~~~text
PASS sharp_3.txt 25 grouped terms, 109 elemental terms, 255 exact coefficients
PASS 1 24 symmetrized terms, 39 grouped terms including common part, 133 elemental terms, 255 exact coefficients
PASS 2 20 symmetrized terms, 35 grouped terms including common part, 101 elemental terms, 255 exact coefficients
PASS strengthened index 2 and expanded penalty, 255 exact coefficients
PASS exact repetition coefficient identities
~~~

## 2. Direct certificates

The [second verifier](basic/direct.py) uses separate positive integer certificates for twice each slack. Its tables are embedded in the file and use uppercase for site 1. A search for coefficients used linear programming. Verification needs only integer arithmetic. Both codes check the deduction **assuming** the strengthened law at $s=3$. Neither proves that law. The final line deliberately evaluates two nonbasic inequalities on the excluded basic table.

~~~sh
python -B -W error basic/direct.py
~~~

Expected output

~~~text
Lambda - 7 eps verified in 255 coordinates with 26 rows
Z - 26 Lambda - 18 eps verified in 255 coordinates with 32 rows
2 G + w_A - 24 Lambda - 19 eps verified in 255 coordinates with 38 rows
Final slack equals extra s=3 slack + 4 times the last certified slack
Basic witness verified. Both extra and final slacks are -5.
~~~

## 3. Rate accounting

The [rate check](basic/rates.py) covers all 16 choices for the smaller of each pair of frame deficits. It checks the linear identities on a basis after writing $\theta=\Delta/2+dt$ and $\eta=m+de$. The truncation errors have squared norm exponent $-2dt$ and the squared overlap loss has exponent $-de$, ignoring subexponential factors. These identities yield the $6\Lambda$ and $14\Lambda$ subtractions in (7.5) given the analytic operator estimates. No finite calculation can establish uniformity in the growing family of atoms.

~~~sh
python -B -W error basic/rates.py
~~~

Expected output

~~~text
PASS revised rate identities, 16 orientations and 25 basis directions
~~~

## 4. Face and section

The [geometry check](geometry/check.py) expands the repetition identities, constructs the nine binary examples in Proposition 7.2 and computes the signed determinant in the stated order. It also checks the basic rays of the section and three finite realizations. It does not test definability or quantify over all states.

~~~sh
python -B -W error geometry/check.py
~~~

Expected output

~~~text
Repetition identities verified on all 15 basis tables.
Coordinates: A B C D AB AC AD BC BD
1 0 1 0 1 1 1 1 0
0 1 1 0 1 1 0 1 1
1 1 1 0 1 1 1 1 1
1 0 0 1 1 1 1 0 1
0 1 0 1 1 0 1 1 1
1 1 0 1 1 1 1 1 1
1 0 1 1 1 2 2 1 1
0 1 1 1 1 1 1 2 2
1 1 1 1 1 2 2 2 2
determinant = -1
Section map, monotonicity and submodularity of all four rays,
and finite classical realizations of three rays verified.
~~~

## 5. Permutation and chain calculations

For this part only, install NumPy in a Python 3.12 environment with `python -m pip install numpy==2.4.6`. The [program](shuffle/checks.py) uses a fixed pseudorandom seed. It averages all permutations on one side of 27 small bipartite examples. This checks the paired rank bound for the canonical purification, the relative entropy identity, the conditional chain and the trace distance bound. It also tests two-copy antisymmetric identities in dimensions 2 through 6. The final four lines show the growing trace distance from a product in a classical example. The proof controls average local replacements and does not require closeness of the entire state. The last digits of floating-point outputs can vary by platform.

These calculations do not evaluate the regularized entanglement or prove its asymptotic inequality.

~~~sh
python -B -W error shuffle/checks.py
~~~

Expected output

~~~text
shuffle and chain checks 27
largest attained paired-rank fraction 1.0
antisymmetric identity error below 1e-12 for d=2,...,6
classical-bit trace distance 10 0.8238029479980469
classical-bit trace distance 100 0.9436515209907436
classical-bit trace distance 1000 0.9821609888541457
classical-bit trace distance 10000 0.9943581746877795
~~~

## 6. Affine encoder

The [separate instructions](encoding/CHECKS.md) give three further commands from the encoding directory, expected outputs and the distinction between dense, compressed and symbolic tests. The first negative-$G$ case is checked with sparse arithmetic in a field of order $2^{118}$. The full input space is never enumerated.
