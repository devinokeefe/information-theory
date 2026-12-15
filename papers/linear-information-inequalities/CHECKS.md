# Finite checks for linear information inequalities and bag containment

## Reproduction

Use Python 3.10 or later with the standard library and assertions enabled. The reference output uses CPython 3.12.10. Omit `-O` and `-OO` and leave `PYTHONOPTIMIZE` unset. The six Python files can run together offline without TeX, input data or either companion paper.

Run from this paper’s folder.

~~~sh
python -B -W error run_checks.py
~~~

[The launcher](run_checks.py) runs the five checks in order, stops on failure and uses a fresh interpreter with `-I -S -B` for each script. Its children do not inherit the launcher's `-W error`. Run these commands as well to turn warnings into errors within each check.

~~~sh
python -B -W error check_machine.py
python -B -W error check_controls.py
python -B -W error check_bounds.py
python -B -W error check_interpreter.py
python -B -W error check_queries.py
~~~

## Expected output

All six commands exit with status 0 and empty standard error. The launcher writes the following to standard output, starting with a blank line. Each individual command prints just the lines under its bracketed filename, through the last line before the next blank line.

~~~text

[check_machine.py]
2010 nodes, 50250 bits per carrier, 30 edges, 420 variables
2128 active matches, 908 unused target slots
All compiler constraints verified, delta = 0, readouts = [8, 8]

[check_controls.py]
Input (0,), 15 nodes, readouts (0,)
Input (0, 0), 29 nodes, readouts (0, 0)
Input (2, 0), 469 nodes, readouts (8, 0)
Input (0, 2), 2005 nodes, readouts (0, 8)
Input (1, 1, 1), 19806 nodes, readouts (24, 24, 24)
Input (1, 2, 4), 213829647 nodes, readouts (180, 360, 720)
Input (1,), 63 nodes, readouts (4,)
Deleted match, H(V | X_j,G) changed from 0 to 1 bit. delta > 0.
Misassigned arrival, H(P_j,J_other | F,G) changed from 0 to 1 bit. delta > 0.
Incomplete test, H(W[0,m] | W[1,i],L) changed from 0 to 1 bit. delta > 0.
All seven runs and three negative controls passed.

[check_bounds.py]
History, transport, arrivals and the lower time bound passed.
Row budget, discounted tails and final D bound passed.
Quadratic selector and penalty identities passed.
Population counts and upper time bound passed.

[check_interpreter.py]
92 nonhalting instructions, 52 tests, p = 94, t = 144
336 row edges, 4672 classical variables, bound 6048
All 144 transitions exercised across runs and macro tests.
Decoded runs matched the 152-bit program and the backward jump.
Matched 2940 short programs for up to eight decoded fetches each.

[check_queries.py]
7 query pairs on 4 weighted tables, join trees and assignment counts passed.
Exact entropy gaps and both flat-support tests passed.

All finite checks passed. These checks do not prove the general theorems.
~~~

## Scope

- [Worked machine run](check_machine.py). For the input (1, 1), the script constructs the populations and checks the five compiler items on the entire 5 × 5 residue grid for each node. It checks guards, matching, recovery, translation including wraparound, and both readouts. The coordinate calculation uses independent fair bits and partial permutations. The four orientations share the same maps up to renaming. The zero defect applies to this witness.
- [Additional runs and negative controls](check_controls.py). Seven inputs exercise a decrement loop, with intervals representing repeated nodes. The script counts 213,829,647 nodes for input (1, 2, 4) by adding interval lengths. On input (1,), binary rank calculations show that each of three separate corruptions raises a designated conditional entropy from zero to one bit. This gives a positive lower bound for the defect without evaluating its full value after corruption.
- [Algebra and bounds](check_bounds.py). The script compares entropy coefficients, checks the polynomial identities for the budgets and selector on finite interpolation grids, and solves the population recurrence at indices 1, 2, 5 and 12. The upper time calculation treats the exponential time factor as a formal affine input. The discounted recurrences alone leave the tail limit to the proof.
- [Interpreter](check_interpreter.py). Counts refer to the assembled 13-counter program. The 4,672 variables fit within the paper's uniform bound of 6,048. Transition coverage combines runs and component tests. The larger examples begin after validation and accelerate program loading and reading. Agreement for at most eight decoded fetches gives a prefix comparison for programs still running.
- [Query construction](check_queries.py). Seven pairs use three payload positions plus an anchor and a private filler, giving arity five. The checks compare direct assignment counts with a marginal formula on two set relations, an integer bag and a rational rescaling. They also test the empty-table formula, join trees, exponentiated entropy and divergence identities, and flat projections for parity and a type class. Reversing strong subadditivity on parity yields counts 512 and 256.

These finite tests do not establish correctness for arbitrary machines, laws or database instances. They leave the general simulation estimate, closure and type-class limits, undecidability and database domain bounds to the proofs. The query checks do not instantiate arity 6,050.

## Separate statement-only checks

The [independent implementation](replication/CHECKS.md) includes a different 13-counter recognizer, expansion of its coefficient template, direct binary row reduction for a smaller witness and a separate enumeration of weighted examples. Its printed times belong to its own interpreter. Run the commands from the replication subdirectory.

## Additional checks for Lemma 2.2

The [depth guide](depth/README.md) lists four more commands, exact expected outputs and the coefficient conventions for the two certificates. One implementation checked 47 rows of a two-counter machine by symbolic entropy identities. A separate implementation used binary row reduction and a 26-edge example with 21,975 bits per carrier. At base $(1,1)$ the two directed readout rows each compare 128 bits with 128 bits. The readouts are 16 and 8 bits.

The constants in Section 2 are upper bounds. In a separate review of the original version, the reviewer reported local linear-programming optima of 1 or 2 in tests with a budget of 21. We did not receive those programs. These figures concern individual comparisons and do not give optimal values of $E$ or $D$. The included vertical certificate independently checks a bound of one defect per draw for the joint shift leakage, compared with the eight used in the proof. The depth tests include negative controls and leave the unbounded-depth limit to the argument in the paper.
