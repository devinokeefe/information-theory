# One classical bit can halve distillable key

[Read the paper](locking-distillable-key.pdf) · [LaTeX source](src/main.tex) · [Reproduce the checks](CHECKS.md) · [Prior work](PRIOR_ART.md)

## Abstract

Discarding one classical bit at Alice can reduce the secret key rate by a fixed fraction of the logarithm of the local dimension. We construct states with positive partial transpose on $6m$ qubits per party, plus a single bit at Alice. With that bit, both the forward one-way and two-way key rates are $m+O(\log m)$ bits per copy. Without it, both are $m/2+O(\log m)$. Eve holds a purification of the state being evaluated. The converse needs only secrecy from the public messages. Its main step bounds how much a collective interactive protocol can learn about classical labels encoded in independently chosen local bases.

## Main results

**Theorem 1.1.** For large powers of two $m$, Alice can have $t$ uniform basis bits, for any $0\le t\le12\log_2 m$. Losing any $r$ of them leaves a rate of $2^{-r}m+O(\log m)$ uniformly in these choices. With all $12\log_2 m$ bits lost, the rate is $O(m^{-3})$. These estimates apply to forward key, two-way key and two-way key against an adversary who starts with no system and sees the public transcript.

This addresses the secret-key part of [Open Quantum Problem 25](https://oqp.iqoqi.oeaw.ac.at/lockable-entanglement-measures) in the [purifying-adversary formulation](https://qiqc-op.com/problem/op_f1e5a1cad168b38b/). It leaves the separate question about two-way distillable entanglement open.

**Theorem 2.1.** Randomly replacing each local signal by its average makes it possible to bound, across all slots, how much an auxiliary correlated state can help an interactive protocol learn. The bound charges the auxiliary state by its mutual information and allows arbitrary collective local processing. After transposition, the rare exceptional slots in the private-state construction provide precisely such a resource.

**Lemma 3.1.** One list of bases controls both the total variation of the posterior for the full list and the mass of every small subset of labels for every sublist. The second estimate gives the factor $2^{-r}$ in Theorem 1.1.

The states use basis lists and binary words whose existence follows by averaging. The large numerical rows in [CHECKS.md](CHECKS.md) evaluate finite inequalities. For example, at $m=65{,}536$ they imply a one-bit loss of at least 32,283 bits per copy. They do not instantiate the full states or optimize a key protocol. At each fixed $m$ the rate takes the asymptotic limit in the number of independent copies first.

## Production and checks

The construction, proofs and check programs were developed in an AI research session. Separate AI readers reconstructed the transcript and state arguments from their mathematical statements and reviewed the combined proof. The reconstruction briefs identified the proposed ingredients. The comparisons and finite tests are internal checks. This paper has not undergone journal peer review or formal verification. No outside referee report is claimed.

| Claim | Internal mathematical checks | Executable checks and dependencies |
|---|---|---|
| Theorem 1.1, including the one-bit and full-loss cases | Separate derivations of the state construction, coherent purification estimate, conditioning on exceptional slots and the combined rate argument. Full manuscript read. | [shields.py](checks/shields.py) tests small private states and conjugated instruments. [constants.py](checks/constants.py) checks the code average and finite rate bounds. Forward achievability uses Devetak–Winter, Theorem 1. |
| Theorem 2.1, both inequalities | Independent information-budget and posterior reconstructions, including a proof using a different posterior estimate. | [transcripts.py](checks/transcripts.py) tests the determinant, cap, entropy and chain-rule estimates. The converse for all protocols rests on the proof. |
| Lemma 3.1, both estimates | Independent checks of the net cardinalities, tail estimates and all-sublist bound. | [constants.py](checks/constants.py) tests small list compressions and evaluates sufficient inequalities for large parameters. The existence argument is analytic. |

## Build

Run the following in this folder with a current pdfLaTeX installation including the AMS and Latin Modern packages.

```sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The build produces `src/main.pdf`. The exact commands, dependencies, expected outputs and limits of the three Python checks are in [CHECKS.md](CHECKS.md).
