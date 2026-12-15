# Arity and Witness Bounds for Information Inequalities and Bag Containment

[Paper](undecidability-of-linear-information-inequalities-and-bag-containment.pdf) · [LaTeX](main.tex) · [Prior work](PRIOR_ART.md) · [Checks and expected output](CHECKS.md)

First posted 14 December 2026. Revised 15 December 2026. The existing PDF filename is retained for links to the original posting.

**Correction of attribution.** The first version omitted [Franks](https://github.com/brofranks/math/blob/038bfc42fad22190f458a4e66233c69429cdc0ef/information-inequalities/paper/main.pdf), [Chen on containment](https://github.com/Crykkkk/math/blob/3075afae29b43fb649e9905bd6183f7265a6246b/preprints/bag-containment/source/main.tex#L53-L67), [Chen on images](https://github.com/Crykkkk/math/blob/3075afae29b43fb649e9905bd6183f7265a6246b/preprints/universal-images/source/main.tex#L372-L389), [EW](https://github.com/EwigeKlarheit/bag-containment/blob/103d74c2b881206bed229d6fa22b588fb63f375d/PAPER.md#L6-L26) and the [note posted by Jaakkola](https://github.com/ReijoJaakkola/ReijoJaakkola.github.io/blob/8fc5b8b906334d809d98173125695b61a042a1ed/cqc-lean/note.pdf). These public postings predate ours. We claim no priority for the two undecidability results, the three-form test or the binary witnesses. The [comparison](PRIOR_ART.md) explains which statements are direct consequences of earlier constructions.

## Abstract

For each fixed number of variables $n\ge6048$ we give a counter-machine proof of co-c.e.-completeness of weak validity for Shannon entropy inequalities. The specific arity and two-sided estimates quantify this implementation. We track its entropy loss through a comparison of marginal sums on one array. Both connected Boolean queries have join trees of depth at most two over a single relation of arity 6,050. They have the same number of atoms and work on sets, bags and nonnegative real weights. The domain bound is for a factor-two violation with a positive second count.

## Main results and scope

For accepted $g_k=(1,k,k^2)$, let $m=1+k+k^2$ and let $T$ include validation and decoding by the interpreter. With $P_k=2kB-k^2A-C$ and $a_k=m6^m2^T/\binom m{g_k}$, Proposition 3.2 gives

$$
 a_k \le \inf_{P_k>0}\frac{H_{\rm all}}{P_k}\le 6(m+T+3)^{13}a_k.
$$

The same bounds hold among binary linear laws. In §4.3, a first query count at least twice a positive second count requires a domain of size $d\ge2^{a_k/n}$. Franks and the note posted by Jaakkola use a binary relation, and EW uses a ternary relation and gives a separate binary variant. Our relation has much larger arity. The depth-two realization and the comparison on real weights are short specializations of earlier constructions. EW’s domain lower bound has a stronger violation quantifier for EW’s families.

## Claims and checks

The internal review covered each proof below. A separate reviewer derived the results from a statement packet, including an alternative interpreter of the same size. The timing bounds use the running time of the chosen interpreter. These computations sample finite cases.

| Claim | Checks and dependencies |
| --- | --- |
| Theorem 2.1 and Lemma 2.2, simultaneous approximation and finite witnesses | Separate derivation of the horizontal records, transport, budgets, summation and exact witnesses. [Two-counter checks](depth/README.md) include 47 symbolic row instances, exact binary witnesses and two rational Shannon certificates. Separate statement checks reproduced the diagonal limit and finite conic representation. These are analytic steps. |
| Theorem 3.1, fixed weak validity | Separate counter construction, three-form selection and reduction. The assembled interpreter test counts 92 nonhalting instructions, 52 tests and 144 transitions. Its prefix comparisons do not decide nontermination. |
| Proposition 3.2, size of a violation | Separate population and discount derivation. The bounds script exercises four indices. The estimate uses the full recognizer running time. |
| Proposition 3.3, fixed alphabets | Separate stationary-point derivation, using effective real quantifier elimination. The method is credited to the earlier Agentic Information Theory contribution. |
| Proposition 4.1, one-array comparison | Separate weighted entropy argument and reverse implication via type classes. Direct counts, entropy identities and uniform ratios were tested. |
| Corollary 4.2 and §4.3, two queries and domain size | Separate tree and slice constructions. Finite tests use small payloads. The general domain estimate follows by summing the multiplicative bound, including zero slices. |

See [the checks](CHECKS.md) for the original commands, [the statement-only replication](replication/CHECKS.md) for the second implementation and [the depth checks](depth/README.md) for the additional exact calculations. Section 2 now spells out eligibility in both readout directions, the composition of recoveries, the closed-cone limit and the finite representation of the limiting vector. The constants and theorem statements are unchanged.

## How the paper was produced

The research was carried out in an AI research session using OpenAI Codex and parallel agents. AI agents developed the mathematical arguments, checked proofs, searched the literature, wrote and ran the scripts, and drafted and revised the text. The separate statement-only review was an AI review with the statements and definitions as input. It was conducted without the draft proofs or their check scripts. An outside Claude reviewer examined the 14 December version, wrote a separate compiler for twelve runs on seven small machines, checked one depth step by linear programming in both directions and tested the query construction by direct counting. The reviewer reported no error in Theorems 2.1 and 3.1, Lemma 2.2, Proposition 4.1 or Corollary 4.2. The multi-counter argument beyond depth one was read by hand in that review. The expanded proof and the extra depth checks here came later. The outside report does not cover those changes. These are AI reviews. The manuscript has not been peer reviewed or formally verified.

## Building the paper

From this paper’s folder run the following command three times to produce **main.pdf** and resolve the cross-references.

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
| depth/ | Two-counter tests, exact Shannon certificates, expected outputs and explanations |

**Interpreter counts.** The assembled program has 92 nonhalting instructions and 52 tests. Counting both branches of each test gives 144 transitions. With the halt and readout letters there are 94 letters and 336 row edges, giving 4,672 variables. Section 3.2 uses the looser bounds of 102 letters and 200 transitions to prove that 6,048 variables suffice. Extra variables can be ignored. The query construction adds two positions to this arity, giving the relation of arity 6,050 in Corollary 4.2.

**Scope.** The small interpreter examples run one counter step at a time. The larger decoded examples start after input validation and use arithmetic shortcuts to load and read the encoded program. A matching prefix leaves subsequent behavior undecided. The query examples use three payload positions to keep direct enumeration feasible. The tests cover selected instances and algebraic identities. The general error estimates, limiting arguments and computability conclusions rely on the proofs in the paper.
