# Replicating the affine entropy construction

Run the three commands below from this directory with Python 3.10 or later. The programs use only the standard library. They need no input files beyond the four Python sources in this directory. Each command raises an exception on a failed check. The first command does most of the computation.

The tests distinguish complete decoding on small instances, a sparse calculation at the first negative value of $G$, and exact entropy identities. There is no enumeration of the entire source alphabet, even for $j=1$.

## 1. Encoder and complete decoder

```sh
python -B -W error roundtrip.py
```

Expected output

```text
j=1 seeds=513 affine_inputs=87723 hidden_rank=2 independent_targets=513 beta_sweep=254
j=2 seeds=568125 dense_roundtrips=5 hidden_rank=24 independent_targets=5
j=3 p=9 moments=728 hidden_unknowns=728 independent_rows=6 full_decode=ok
negative_controls beta=0:AC beta=1:BC duplicate_label:CD collisions=3
roundtrip PASS
```

* **Field and group arithmetic.** The shared model.py represents field elements by polynomial coefficient bit strings, with addition by XOR. At degrees 8, 15, 24 and 118 the monic moduli have lower coefficient masks 0x1b, 0x3, 0x1b and 0x65 respectively. Each modulus is checked for irreducibility. Its degree is the binary length of $m$, so $m<q\le 2m$. The labels are one plus mixed-radix rank in the group, except at $j=2$ where they run in descending order from $q-1$. No assumption about the primality of $p$ is made.
* **Geometry.** At $j=1,2$ the program enumerates the translates $c+\mathcal S$ and verifies that, for each $u$, those with $\pi(c)=u$ partition $\mathcal G$. It compares these lookups with the formula for $z_u$, excludes every nontrivial midpoint, checks all $(t,s)$ against their recovered values and confirms the bijection of discrete seeds $(t,s)\leftrightarrow(u,d)$.
* **Affine tests at $j=1$.** For each seed the source words tested are zero and $e_v+e_t$ for every $v\ne t$. This is the origin and a basis for the sum-zero space over the field. The test compares all rows against direct power evaluation, measures the rank of the hidden matrix by row reduction, checks $A/B$ replacement, decodes all four triples and the pair $CD$, and inverts one independently sampled product-alphabet target. The parameter $\beta$ cycles through the permitted values across seeds. An additional fixed nonzero word and seed test all 254 permitted values. There is no exhaustive sweep of all words at each $\beta$.
* **Larger instances.** At $j=2$ five dense sum-zero words have all rows checked, including cases at group boundaries. Five independent targets are also decoded and re-encoded. Random fixtures use a fixed seed. At $j=3$ the residue modulus is the composite number 9. All 728 hidden coordinates other than $t$ are nonzero. The visible part is sparse with implicit zeros. The program generates the full moment vector and decodes all hidden values with a polynomial implementation of the Vandermonde inverse. Six rows are additionally evaluated using literal powers and an independent search for every active center.
* **Negative controls.** The prohibited choices $\beta=0$ and $\beta=1$ create actual collisions of the center given $AC$ and $BC$, respectively. Duplicating a field label creates a collision of $CD$. Those collisions are the expected outcomes of the deliberately invalid examples.

## 2. Compressed test at the first negative value of G

```sh
python -B -W error sparse.py
```

Expected output

```text
j=9 m=229432483135295454724212005446930137 r0=2460686496619787545743873 field_bits=118 G<0
sparse_roundtrips=4 hidden_terms=0,1,2,2 zero_leading_pair=1 selected_rows=8 last_row=2460686496619787545743871
sparse PASS
```

The four fixtures have zero, one, two and two nonzero hidden terms after removal of the distinguished position $t$. To decode, the program receives only the visible payload, the seed information $u,d$ and the first four moments. It subtracts the known contribution and identifies the unknown field nodes, without receiving their positions. It solves a binary linear system for the roots of a quadratic when two nodes are present. One fixture forces cancellation of the zeroth moment despite two nonzero hidden terms.

Missing entries of the sparse word $A$ are zero. The $D$ payload stores the nonzero visible entries, with implicit zeros on the rest of the visible set. For $C$, the program compares the coefficient lists of the symbolic exponential sums before and after decoding and under $A/B$ replacement. It also evaluates eight actual rows including the last one. The coefficient lists are used for verification only.

The four-moment decoder relies on the promise of at most two nonzero surviving hidden terms. It does not decode arbitrary dense $j=9$ inputs. A dense $A$ would require $m$ field elements of 118 bits each. Even the $C$ vector has $r_0-1$ field entries, over $2.46\times10^{24}$.

## 3. Entropies and growth

```sh
python -B -W error counts.py
```

Expected output

```text
j=1 AB AC AD BC BD seed_images=171 fiber_size=3 (u,d)_images=513 fiber_size=1
symbolic_tables=66 masks_per_table=256 first_negative_G=9
  j q_bits        delta         -G/Z
  1      8     5.832890    -0.288045
  2     15     9.828136    -0.254582
  3     24    13.682665    -0.217496
  8     97    32.690950    -0.006816
  9    118    36.440218     0.037252
 16    319    62.359444     0.350873
 64   4333   236.437600     2.553968
128  16851   466.875200     5.515482
256  66463   926.750400    11.452652
counts PASS
```

The initial line counts actual seed images at a fixed nonzero $A$ and separately at a fixed $B$ of sum one. The symbolic calculation then uses the exact uniform-support counts justified by the affine inverse. It represents the logarithm of $q^a m^b r_0^c$ by the integer triple $(a,b,c)$. The exponents can be negative in linear forms. For $j=1,2$ the program also checks the product cardinalities as integers.

For $j=1,\ldots,64,128,256$ it forms the repeated entropy table of the independent product with a $C,D$-swapped copy, which is twice the symmetrized table. It checks all 256 register subsets including the empty set against the section coordinates, and evaluates every term of $\epsilon$, then $\Lambda,G,Z,w_A$ directly on the eight registers. The sign test uses the integer inequality $r_0^3>m^2$. Only the two displayed numerical columns for $\delta$ and $-G/Z$ use rounded logarithms. The table calculation is algebraic. It does not estimate entropies by sampling the large alphabets or simulate large quantum states.
