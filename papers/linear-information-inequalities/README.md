# Undecidability of Linear Information Inequalities and Bag Containment

Anonymous manuscript and reproducibility supplement, 14 December 2026.

## Building the paper

Extract all files into one directory. From that directory run the following command three times to produce **main.pdf** and resolve the cross-references.

~~~text
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
~~~

The manuscript uses the AMS article class (amsart), Latin Modern, the AMS math packages, mathtools, array, booktabs, needspace, enumitem, geometry, xcolor, microtype, hyperref and bookmark. A TeX Live or MiKTeX installation with those packages suffices. The test build used pdfTeX 1.40.28 with MiKTeX 25.12. Pagination can vary with fonts and package versions.

The bibliography is in **references.tex**. The paper compiles offline without BibTeX, Python, external graphics or shell escape. Its proofs are independent of the optional checks.

## Reading the source

| Files | Contents |
| --- | --- |
| main.tex, style.tex | Document structure, typography and notation |
| introduction.tex | The decision problem, proof outline, entropy conventions and disclosure |
| simulation.tex | Theorem 2.1 and Lemma 2.2, with the entropy constraints, uniform error estimate and exact finite witnesses |
| laws.tex | Theorem 3.1 on weak validity, Proposition 3.2 on violation size and Proposition 3.3 on fixed alphabets |
| interpreter.tex | The thirteen-counter interpreter in Section 3.2, included from laws.tex |
| containment.tex | Counting equivalence in Proposition 4.1, query construction in Corollary 4.2 and the database domain bound |
| references.tex | Bibliography |

## Running the finite checks

Python 3.10 or later suffices. The programs use only the standard library and require no downloads or input datasets. The following command was tested with Python 3.12.10.

~~~text
python -I -S -B run_checks.py
~~~

The launcher runs each script in a fresh interpreter with assertions enabled. It stops at the first failure and exits with a nonzero status. A successful run ends with the following message.

~~~text
All finite checks passed. These checks do not prove the general theorems.
~~~

To inspect one check separately, substitute its filename for **run_checks.py** in the command above. Keep assertions enabled by omitting the optimization flags **-O** and **-OO**.

## What the programs check

| Script | Scope |
| --- | --- |
| check_machine.py | Reconstructs the worked run on (1, 1) in Section 2.5. It checks all five compiler items using exact coordinate maps on the whole grid, with the four orientations identified by renaming. The example has 2,010 nodes, 50,250 bits per carrier and 420 variables. The defect is zero and both readouts are eight bits. |
| check_controls.py | Checks matches, guards, translations and readouts for seven inputs to a decrement loop, including (1, 1, 1) and (1, 2, 4). Three separate corruptions each raise a designated conditional entropy from zero to one bit, certifying a positive defect. |
| check_bounds.py | Compares coefficients in entropy identities, checks the row and discount estimates and the quadratic selector, and computes population counts and witness bounds for k = 1, 2, 5, 12. |
| check_interpreter.py | Assembles the interpreter, checks the instruction and transition counts, exercises all 144 transitions across runs and component tests, and compares 2,940 short programs against direct execution for up to eight decoded fetches each. |
| check_queries.py | Compares direct assignment counts with the marginal formula for seven query pairs on two set inputs, one integer bag and one rationally weighted input. It checks join trees, exact entropy identities and two examples with uniform marginals on their supports. |

**Interpreter counts.** The assembled program has 92 nonhalting instructions and 52 tests. Counting both branches of each test gives 144 transitions. With the halt and readout letters there are 94 letters and 336 row edges, giving 4,672 variables. Section 3.2 uses the looser bounds of 102 letters and 200 transitions to prove that 6,048 variables suffice. Extra variables can be ignored. The query construction adds two positions to this arity, giving the relation of arity 6,050 in Corollary 4.2.

**Scope.** The small interpreter examples run one counter step at a time. The larger decoded examples start after input validation and use arithmetic shortcuts to load and read the encoded program. A matching prefix leaves subsequent behavior undecided. The query examples use three payload positions to keep direct enumeration feasible. The tests cover selected instances and algebraic identities. The general error estimates, limiting arguments and computability conclusions rely on the proofs in the paper.

## Disclosure

OpenAI Codex and parallel AI agents were used extensively in developing the results and proofs, searching the literature, preparing the manuscript, implementing the checks and conducting critical reviews. These reviews were AI-assisted. Neither external peer review nor formal proof verification is claimed.
