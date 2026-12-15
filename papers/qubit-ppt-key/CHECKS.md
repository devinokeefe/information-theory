# Rebuilding and checking the paper

From the paper directory, build with pdfLaTeX using a current TeX installation with the AMS classes, Latin Modern, microtype, hyperref and bookmark.

```sh
cd src
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
cd ..
```

The result is `src/main.pdf`. There should be no unresolved references in the final pass. The PDF in the paper directory has the descriptive file name. The checks below need Python 3.10 or newer and use only the standard library. They were run with Python 3.12. They do not need network access, an optimizer or data files. Use the ordinary interpreter with assertions enabled. Each command has an expected output block below it.

## Theorem 1.1 and Example 4.1

The program constructs both eight-dimensional sources and their partial transposes, verifies block determinants and ranks, and compares the full Eve matrices in common Gram coordinates. It checks the integer bounds on the final error ratios and the exact survivor counts in the pairing procedure. The analytic estimate uses ln 2 > 2/3.

```sh
python -B -W error checks/rates.py
```

Expected output

```text
trace 140 R and PT block determinants [0, 720, 0, 0] [0, 0, 0, 20] ranks 5,5
Eve operators equal, matched block masses (384, 864, 384, 84)
binary law [[1716, 1714], [1714, 1716]] denominator 6860
rounds 11 bias 1/1715 entropy cost below 1/2 rate above 1/7024640
trace 522 R and PT block determinants [0, 3600, 0, 0] [0, 0, 0, 729] ranks 5,5
Eve operators equal, matched block masses (20480, 22400, 20480, 5796)
binary law [[69156, 68913], [68913, 69156]] denominator 276138
rounds 10 bias 27/15341 entropy cost below 1/5 rate above 27/19636480
```

## Theorem 1.2

The program tests the filter, two matched outcomes and the determinant for 279 rational parameters, each at five real corners. It checks an intentionally altered measurement, the zero determinant at the excluded endpoint and the filter giving the trace-140 matrix. The paper proves the formula on the full domain. The last block cancels entry by entry even for a complex corner.

```sh
python -B -W error checks/family.py
```

Expected output

```text
279 values of a and 1395 exact tables checked
Corner endpoints, interior t, a=1 determinant and trace-140 filter checked
All damaged tables broke Eve equality. All raw agreements were below one half.
```

## Theorem 1.3

After multiplying by the positive denominator 1−r², the relevant expressions have degree at most eight. The script checks the polynomial identities at nine points with exact rational arithmetic, as well as the signs on the two intervals and the effect bounds. The matrix coordinates use the reversed Alice order and the triangular Bob change of basis in the paper.

```sh
python -B -W error checks/horodecki.py
```

Expected output

```text
0 < r < 3/5: matched operators equal, scalar negative
3/5 <= r < 1: matched operators equal, scalar negative
```

## Theorem 1.1 and Corollary 5.2

The charge labels are part of the Gram vectors. The script uses exact radical arithmetic, verifies swap symmetry and compares every reduced entry for the two separate extensions of the trace-140 source. It also checks the Choi normalization.

```sh
python -B -W error checks/extensions.py
```

Expected output

```text
Alice extension verified (16 x 16, trace 140)
Bob extension verified (32 x 32, trace 140)
```

## Proposition 5.1

The script verifies the extensions for the two unfiltered families. The polynomial identities are checked at twelve distinct rational nodes, after clearing denominators, and at both signs of the real corner. The dependence on the normalized corner is affine. Local phases cover complex corners. Positivity conditions on the parameters are given in the proof. No script simulates the asymptotic secrecy theorem or all adaptive channel protocols.

```sh
python -B -W error checks/branches.py
```

Expected output

```text
Horodecki: Alice and Bob extensions verified
AGKL: Alice and Bob extensions verified
```
