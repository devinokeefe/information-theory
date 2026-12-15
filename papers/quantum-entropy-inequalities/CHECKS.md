# Finite checks for quantum entropy inequalities

## Reproduction

For the original checks below, use Python 3.10 or later with the standard library and assertions enabled. See [supplementary checks](replication/CHECKS.md) for the two independent basic certificates, the revised constants and additional geometric, shuffle and encoding tests. The reference output uses CPython 3.12.10. Omit `-O` and `-OO` and leave `PYTHONOPTIMIZE` unset. Keep the four Python files and [eight-system-forms.tsv](eight-system-forms.tsv) together. The launcher requires the UTF-8 table for comparison. The individual scripts run without it. No network, TeX installation or external datasets are needed.

Run from this paper’s folder.

~~~sh
python -B -W error run_checks.py
~~~

[The launcher](run_checks.py) stops on failure and starts each script in a fresh interpreter with `-I -S -B`. Its children do not inherit the launcher's `-W error`. The following direct invocations turn warnings into errors within each check and exercise both output modes of [check.py](check.py).

~~~sh
python -B -W error check_faces.py
python -B -W error check.py
python -B -W error check_encoding.py
python -B -W error check.py --terms
~~~

## Expected output

All commands exit with status 0. The launcher uses both output streams on success. Their interleaving can vary by terminal.

**Launcher standard output** begins with a blank line.

~~~text

[check_faces.py]
k=1: both retractions and exposed faces OK
k=2: both retractions and exposed faces OK
k=3: both retractions and exposed faces OK
k=4: both retractions and exposed faces OK

[check.py]
Distributed coefficient table matched.

[check_encoding.py]
All 2,398,788 outside minors passed in GF(256).
All 513 edges passed 87,723 affine basis tests and one dense test per edge.
Support-size identities and symmetrized coordinates passed.

All finite checks passed. These checks do not prove the general theorems.
~~~

**Launcher standard error** contains the ten progress lines from `check.py --terms`.

~~~text
Classical identities and conditional-copy recurrence OK
Eight-register cuts, label identification and balance examples OK
Truncation, cap signs and limiting costs OK
8 systems: nonnegative, 65536 SSA and WM each, tight 31406 and 10405
9 systems: nonnegative, 262144 SSA and WM each, tight 83622 and 83622
Repeated table and its pure lift: (G,Z,wA)=(-1,0,2), gap at s=2 is -1 OK
Basic zero-face certificate and nine-dimensional determinant OK
Section identities, four basic generators and both sectors OK
Figure 1 intersections and active inequalities OK
Irredundancy witnesses for 3 <= s <= 100 against indices 1 to 200 OK
~~~

The standalone commands have the following outputs.

| Command suffix | Standard output | Standard error |
| --- | --- | --- |
| `check_faces.py` | The four lines beginning with `k=` above | Empty |
| `check.py` | The ten progress lines above | Empty |
| `check_encoding.py` | The three lines under `[check_encoding.py]` above | Empty |
| `check.py --terms` | The entire [coefficient table](eight-system-forms.tsv), including its header and 32 data rows | The ten progress lines above |

The launcher captures the generated table and compares the complete text with the distributed file after normalizing line endings. The table uses tabs. The least significant bit of each subset mask denotes A1, followed by A2, B1, B2, C1, C2, D1 and D2. Missing masks have zero coefficients in all three forms.

## Scope

- [Faces and retractions](check_faces.py). For each of $k=1,2,3,4$, the script tests the identity $RJ=I$ on a basis of tables with empty coordinate zero, for both the flagged and four-copy lifts. It also checks the correction on an independent-bit example and computes the equivalence classes of cuts under the prescribed identifications. The proofs justify why saturation forces those identifications and why the maps preserve the relevant cones in general.
- [Inequalities and examples](check.py). Exact linear and rational calculations cover the entropy identities, the conditional-copy coefficient recurrence for indices 1 through 127, the Zhang–Yeung comparison, the truncation and packing arithmetic with the original coarser maximum-deficit estimates, and examples with a single independent bit and a shared bit. The script enumerates every disjoint triple for strong subadditivity and weak monotonicity on the eight-system test table and its nine-system pure lift. The value $-1$ at $s=2$ is the intended violation by the test table. Passing the basic inequalities alone does not establish realizability by a quantum state.
- **Geometry.** The same script checks a zero-face certificate, a determinant of $-1$ for nine binary examples, section identities, four generators, both sector decompositions and the five plotted vertices for indices 3 through 6. For each $3\le s\le100$, the irredundancy example has slack $-1/4$ at its own index and nonnegative slack at the other tested indices from 1 through 200.
- [Affine encoder](check_encoding.py). At $j=1$, the tag group has 171 elements. For each of 513 edges the program tests the zero word, 170 basis words of the parity hyperplane over GF(256) and one dense word. The printed 87,723 includes the zero words and excludes the dense words. It also tests all outside two-column minors and arithmetic identities for the proposed support sizes and symmetrized coordinates. The extension from basis values to all words uses affinity at fixed tags.

The calculations do not test all states or arities, prove the asymptotic extraction estimates, cover the full growing family of encoders or establish nonsemialgebraicity. The scripts implement the formulas directly and do not read the manuscript or verify the proofs.
