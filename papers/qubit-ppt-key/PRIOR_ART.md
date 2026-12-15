# Prior work and scope

Literature comparison through 15 December 2026. The references below use the versions linked in the paper. The search covered the small-dimension PPT-key question, both matrix families, symmetric extensions, key agreement after local readout and the channel interpretation. All 17 cited papers were read in full. Other citing records were screened by title, abstract or relevant text. The search cannot exclude every earlier posting.

## Theorem 1.1 and Example 4.1 — smallest joint dimension

* [K. Horodecki, M. Horodecki, P. Horodecki and Oppenheim](https://arxiv.org/pdf/quant-ph/0309110v2#page=2) established secret key from PPT entanglement. [K. Horodecki, Pankowski, M. Horodecki and P. Horodecki](https://arxiv.org/pdf/quant-ph/0506203v1#page=3) gave a four-level pair with positive **one-way** rate. [P. Horodecki and Augusiak, §4, p. 9](https://arxiv.org/pdf/0712.3999v1#page=9) identified the two-qutrit and qubit–ququart dimensions as missing cases for nonzero key.
* [Ozols, Smith and Smolin, Fig. 2, Table II and Corollary 3](https://arxiv.org/pdf/1305.0848v2#page=3) supplied the two-qutrit case, using PT invariance and local randomization. [Kraus, Cirac, Karnas and Lewenstein, Theorem 2](https://arxiv.org/pdf/quant-ph/9912010v1#page=8) prove separability under invariance with respect to transposing the qubit. The present protocol imposes equality on Eve for two outcomes of a measurement. It leaves the initial matrix free to change under partial transposition.
* [M., P. and R. Horodecki, Theorem 3](https://arxiv.org/abs/quant-ph/9605038v2) give the low-dimensional PPT criterion. Their [distillation result](https://arxiv.org/abs/quant-ph/9801069v1) rules out EPR-pair distillation from PPT. The added conclusion is a PPT source of two-way key in joint dimension eight, with an exact rational certificate for a positive rate. No one-way positive example in this dimension is asserted.

## Theorem 1.2 — the second cyclic family

[Augusiak, Grabowski, Kuś and Lewenstein, §III.C, Eq. (6)](https://arxiv.org/pdf/0907.4979v3#page=5) studied these states in the geometry of PPT entanglement. The paper here uses their matrix, extends the last corner to a complex phase and checks positivity directly by two-dimensional blocks. The state of Theorem 1.1 is obtained from their real endpoint by a local change of basis and a filter. The new calculation gives local success filters, exact equality of the two correct-event Eve operators, and a strictly positive determinant for every parameter in the stated domain. It includes the rank-changing boundaries in the corner parameter.

## Theorem 1.3 — the 1997 family

* [P. Horodecki, §IV.B, p. 11](https://arxiv.org/pdf/quant-ph/9703004v2#page=11) exhibits the PPT entangled state. We use the explicit matrix just before its partial transpose, also [Augusiak et al., Eq. (4)](https://arxiv.org/pdf/0907.4979v3#page=5). This choice matters because the earlier vector in the preprint’s Eq. (30) uses a different basis index from the displayed matrix. The original question about entanglement distillation is distinct from secret key. The new calculation uses polynomial multiplication to design local measurement pairs and covers the full interval by two certificates.
* [Pauwels, Gisin and Renner, Corollary 3 and Appendix I.7](https://arxiv.org/pdf/2607.25838v2#page=20) establish two-way key for a different Horodecki family on **two qutrits**, including the whole bound-entangled range. Their standard-basis readout gives Eve orthogonal classical flags. Our second family has a qubit on one side and uses nondiagonal measurements. No priority is claimed for positive key on a whole parameter family in general.

## Lemma 2.1 — processing the public transcript

[Maurer, §V](https://crypto.ethz.ch/publications/files/Maurer93a.pdf) gives a classical advantage-distillation protocol. [Gottesman and Lo, Protocol 2, step 3](https://arxiv.org/pdf/quant-ph/0105121v2#page=17) use the parity comparison with the first bit kept on success. [Devetak and Winter, Theorem 1](https://arxiv.org/pdf/quant-ph/0306078v1#page=2) give the one-way quantum-side-information rate. We use these tools with local balancing, exact equality on the two matched events and an explicit telescoping survivor count. We claim no general novelty for advantage distillation or privacy amplification.

## Proposition 5.1 and Corollary 5.2 — why the direction matters

[Moroder, Curty and Lütkenhaus, Observation 1](https://arxiv.org/pdf/quant-ph/0603270v1#page=4) give the one-way obstruction from symmetric extension in the QKD setting. [Myhr and Lütkenhaus, Lemma 5](https://arxiv.org/abs/0812.3667v1) connect the output extension with antidegradability. [P., M. and R. Horodecki](https://arxiv.org/abs/quant-ph/9904092v1) develop the corresponding PPT channel construction. [Jin and Yang, Example 7](https://arxiv.org/pdf/2010.15554v1#page=13) already discuss the cyclic matrices up to partial transposition as Choi data, in the context of channel composition. Ozols, Smith and Smolin also discuss channels from their two-qutrit examples.

We supply separate symmetric extensions throughout the two stated families and for the fixed filtered example. In combination with the positive protocols this separates one-way and two-way key in both directions and gives the qubit-input channel comparison. We make no priority claim for the general symmetric-extension obstruction, the channel–state correspondence or the existence of PPT channels with private capacity.
