# Prior work on the arithmetic of Shannon capacity and the powers that attain it

This note follows the numbering of the manuscript. We use $\Theta$ for the ordinary, unlogged, zero-error capacity of a finite graph under strong powers and $\mathcal L(G)$ for the positive lengths $n$ with $\alpha(G^{\boxtimes n})=\Theta(G)^n$. Page numbers refer to the linked versions, using journal pagination for Shannon, Lovász and Lavi–Sason.

**What follows from earlier work?** The Petersen value $13/2$ is a direct consequence of several earlier results. The interval formula also has a short spectral proof, and the weighted inequality follows from the probabilistic refinement of the spectrum. The main claims to assess separately are the prescription of the **entire set** $\mathcal L(G)$ together with the possible degrees, and the realization of **every sufficiently late term** $na+b$ for real algebraic $a>0$ and $b$. We found no matching statements of those two results in the sources below. This comparison makes no claim of exhaustive priority.

## Proposition 1.1 · A rational value on twenty vertices

[Lavi and Sason][LS], §8, questions 1 and 3, p. 2786, ask about a nonintegral rational capacity and about finite attainment that first occurs after length two. Their own results already imply the answer to the first question. Here are three ways to check the implication for the Petersen graph $P$.

1. **A biased split of coordinates.** [Lavi and Sason][LS], Theorem 7.7, (7.15), pp. 2783–84, applies with $k=13$ and proportions $p=(8/13,5/13)$. Pair five of the eight $P$ coordinates with the five $\overline P$ coordinates. Each pair has ten diagonal choices and each unpaired $P$ has four choices. With entropy in nats this gives

   $$
   \Theta(P\sqcup\overline P)^{13}\ge e^{13H(p)}10^5 4^3=(13/2)^{13}.
   $$

   The matching theta bound is $4+10/4$ by Theorem 2.51 and Example 2.57, pp. 2759–60, and Theorem 7.9, (7.29), p. 2785. Compare [Alon][Alo], Theorem 2.1, pp. 2–3, whose equal split gives $2\sqrt{10}$. A related fixed-distribution identity follows for vertex-transitive components from [Charpenay, Le Treust and Roumy][Add], Lemma 2, (20), p. 7, Theorem 7, p. 10, and Proposition 9 and Corollary 4, p. 14.
2. **Spectral minimization.** By [Zuiddam][Zui], Theorem 1.1(ii), p. 2, capacity is the minimum of the spectral evaluations. Each evaluation $f$ is additive on disjoint unions and multiplicative on strong products, and bounds the independence number from above. Hence $u=f(P)\ge4$ and $u f(\overline P)\ge10$. The minimum of $u+10/u$ for $u\ge4$ is $13/2$. Theta realizes this bound by [Lovász][Lov], Theorems 7–8, p. 5, Theorems 12–13 and Corollary 6, pp. 6–7. See also [Zuiddam][Zui], §5.1, p. 7.
3. **A general union inequality.** In [Mergen][Merg], Theorem 1, (4), p. 7, use $\Theta(P)=4$, $\Theta(\overline P)\le5/2$ and $\Theta(P\boxtimes\overline P)=10$. The last equality follows from the diagonal and theta. The choice $t=5/2$ gives the same lower bound.

We did not find this particular graph and value stated together in these sources. The manuscript supplies an elementary finite-length proof. It evaluates the mixed summands exactly whenever the number of $P$ coordinates is at least the number of $\overline P$ coordinates. It leaves $\Theta(\overline P)$ individually undetermined. The appearance of $13/2$ in [Zeiss][Zei], Table G.1, p. 42, is a spectral bound in a different construction. The feedback value in [Shannon][Sha], Theorem 7 and example, pp. 17–19, concerns a different communication model.

## Lemmas 2.1–2.2 and Corollary 2.3 · Complementary graphs

The handle bound is [Lovász][Lov], Lemmas 1–3 and Theorem 1, p. 2. The two maps in a rank certificate are the matrix pair of [Bukh and Cox][BC], Proposition 5, p. 3. Their Theorem 1, p. 1, credits Blasiak for the fractional bound. Theorem 3, pp. 2 and 6, proves multiplicativity. The rule for a complete join is the maximum at each spectral point by [Vrana][Vra], Proposition 4.3, p. 13. Lemma 2.1 implements these rules directly on certificates.

**The pair and the endpoint costs have direct precedents.** On odd-weight binary vectors of length six, $X$ has edges for dot product one and $Y=\overline X$ for dot product zero. [Zeiss][Zei] uses clique codes for OR powers. Thus his $U_6$ is $Y$ as an abstract graph and represents the present strong-power problem on $X$. His Lemma 2.1, p. 6 and pp. 22–23, explains the conversion. Lemma E.1, pp. 26–27, gives the independent sets and the tight costs $6$ on $X$ and $4$ on $Y$. Equation (G.1), p. 38, gives the other fractional rank bound $32/6$ on $Y$ by transitivity. The other theta cost $8$ on $X$ follows from [Lovász][Lov], Theorem 8, p. 5. [Zeiss][Zei], Proposition E.2, p. 27, combines these arguments with interpolation for $U_8$.

Corollary 2.3 follows by taking the smaller of the two product bounds and matching each possible $X,Y$ pair by its diagonal. This gives $32^{\min(a,b)}6^{(a-b)_+}4^{(b-a)_+}$ for the independence number of the mixed product with $a$ copies of $X$ and $b$ of $Y$. The same endpoint data and [Mergen][Merg], Theorem 1, (4), with $t=32/6$, already yield the value $34/3$ for $X\sqcup Y$ in §5.1.

## Theorem 3.1 and Lemma 3.2 · What the spectrum supplies

### The minimum over one interval

For an expression $G$ in $X,Y,K_1$, the function $F_G(x)$ substitutes $x,32/x,1$ at the leaves and multiplication, addition and maximum at strong products, disjoint unions and complete joins, respectively.

[Vrana][Vra], Propositions 4.2–4.3, p. 13, and (67), p. 15, give the complementary product inequality, the maximum rule and logarithmic interpolation. The proof of Proposition 4.5, pp. 15–16, already uses a join of scaled powers. [Luchnikov, Wittebol and Zuiddam][Uni], Lemma 5.1, pp. 5–7, gives simultaneous geometric interpolation on vertex-transitive graphs. Compare Lemma 7.3, p. 11, and the proof of Proposition 8.2, p. 13, where joins implement maxima of polynomials for an order-embedding problem. [Zeiss][Zei], (G.2), p. 39, applies the constraint $uv\ge32$ to $\max(u,v+1)$.

In fact every spectral pair $(u,v)=(f(X),f(Y))$ satisfies $u\ge6$, $v\ge4$, $uv\ge32$. It therefore dominates $(x,32/x)$ for $x=\min(u,8)$. The two endpoint pairs $(6,32/6)$ and $(8,4)$ occur by the rank and theta bounds and the product constraint. Interpolation gives every intervening pair. Even the geometric upper bound of [Zeiss][Zei], (2.3), p. 6, suffices, since the two upper bounds multiply to $32$. Multiplication, addition and maximum all preserve coordinatewise inequalities between positive values. [Zuiddam][Zui], Theorem 1.1(ii), now gives $\Theta(G)=\min_{6\le x\le8}F_G(x)$ for the entire class. The manuscript gives a direct proof using finite codes.

### The weighted inequality and equality

There is also a short route from [Vrana][Vra], Theorem 1.1, pp. 2–3, and Corollary 3.11, (50)–(51), p. 10, to (3.1). Take a spectral point with pair $(s,32/s)$ and let $R_s(H,Q)$ be its logarithmic probabilistic refinement for a distribution $Q$ on the vertices of an expression $H$. Write $d=a-b$ for the difference of the two leaf counts. Induction gives

$$
R_s(H,Q)+\mathbb E_Q[d]\log(x/s)\le\log F_H(x).
$$

At a leaf use the upper bound by the unrefined value. Products use subadditivity on marginals. At a union the binary entropy term gives the logarithm of a sum after maximization over the split. At a join the affine mixture gives at most the larger value. On a distribution supported on an independent code the refinement equals Shannon entropy by monotonicity and the edgeless-graph identity. Apply the inequality to the power and choose probabilities proportional to $(x/s)^{d(z)}$ on the code. This gives (3.1) exactly. If any exponent is nonzero, the sum of the weights is strictly convex in $\log s$ and cannot attain its upper bound at $s=x$ in the interior. Consequently every word of an attaining code has $d(z)=0$ whenever the minimum is interior.

### A code at every length

[Vrana][Vra], Lemma 3.9, p. 10, gives induced subgraphs for fixed types. [Mergen][Merg], Lemma 1(4), (2), p. 5, and the proof of Theorem 1, pp. 7–8, count component choices and round a type for disjoint unions. Lemma 3.2 recursively tracks a prescribed slope through products, unions and joins. A union keeps the binomial multiplicity, while a tied join uses a single schedule. The conclusion controls the exponent difference to bounded error and the log size to $O(\log(n+1))$ for every $n$. This yields the polynomial loss in (3.2), a quantitative conclusion beyond the limiting spectral identity.

## Theorem 1.2 and §4 · Which positive lengths attain capacity?

**Late jumps and first attainment.** [Alon and Lubetzky][AL], Theorems 1–2, p. 2, construct large jumps at prescribed places in the normalized independence numbers. Their inequalities compare terms of the sequence without identifying a term with its supremum. [Csonka and Simonyi][Myc], Theorem 1, printed p. 2, use finite attainment as a hypothesis in the OR convention. In Example 4.1 the known spectral machinery already suffices once the graph is chosen. The join of $X^{\boxtimes 2}$ and ten disjoint copies of $Y$ has value $\min\max(x^2,320/x)=320^{2/3}$ on the interval. A diagonal code of length three realizes its cube. The value has degree three, so only multiples of three can attain. This answers question 3 of [Lavi and Sason][LS], p. 2786, without needing the full equality analysis.

**Prescribing all lengths.** Additive closure follows by concatenation. If $\Theta(G)^n$ is integral and $\Theta(G)$ has degree $d$, the norm has absolute value $\Theta(G)^d$. Bézout then makes $\Theta(G)^{\gcd(n,d)}$ rational, forcing $d\mid n$. These restrictions are elementary. The substantive converse in §§4.1–4.2 chooses a common interior tie among scaled copies of $Y$ and $X^{\boxtimes(k_i-1)}$ for generators $k_i$ of the desired additive set $S$. The diagonal realizes each generator. The constraint on **each word** gives $c_0=\sum_i(k_i-1)c_i$ for the part counts, hence $n=\sum_i k_i c_i$. This excludes every extra length even at integer capacity. The complete join makes the graph connected. Scaling to an integer multiple of $2^{1/d}$ realizes each degree $d\mid\gcd S$ when $S$ is nonempty.

**The empty set.** [Lavi and Sason][LS], Theorem 5.2, p. 2773 and Appendix D, pp. 2790–91, give the Guo–Watanabe criterion for a union with a universal graph. Their Theorem 5.6, pp. 2774–75, excludes attainment arithmetically. Their Theorem 5.10, pp. 2776–77, attaches an even path. Even a connected example of integer capacity with no attaining length follows from existing results. [Sason][Sas], Proposition 1, p. 8 and Corollary 3, p. 22, give $\alpha(C_5\circ C_5)=4$ and $\Theta(C_5\circ C_5)=5$ for the lexicographic square. Attaching a two-vertex path as in Theorem 5.10 gives capacity six and excludes every finite length.

[Kripner, Rozhoň, Šámal, Šindelář and Zámečník][KRS], Lemma 3.1 and §3.1, pp. 4–5, explicitly give the pentagon square example and a delayed code with $5^{n-1}$ words. Section 4.3 uses a related graph. Represent the outer cycle by differences $\pm2$ and the inner by $\pm1$. The manuscript adds edges to the lexicographic product when both differences are in $\{\pm1\}$. This permits a clique partition by coordinate difference. Four allowed endpoint pairs in the path construction and the matching upper bound give the exact sequence $4\cdot5^{n-1}$. The ensuing remark treats the corresponding sign relations on finite abelian groups.

## Theorem 1.3 and §5 · Prescribing numerical values

**Graph polynomials.** [Schrijver][Sch], Theorem 3, pp. 4–5, characterizes when substitution of the individual capacities works for every polynomial in disjoint union and strong product. [Lavi and Sason][LS], Theorems 3.4 and 3.7 and Example 3.5, pp. 2762–63, give sufficient conditions and explicit families including sums of square roots. Here individual substitution already fails on $X\boxtimes Y$, whose capacity is $32>6\cdot4$. Minimizing over **joint** evaluations allows a different range of exact values.

**Rational denominators.** [Buys, Polak and Zuiddam][BPZ], Theorems 1.2–1.3, pp. 3–4, show that the absolute gap to $p/q$ tends to zero for fraction graphs as $p/q$ grows. In §5.1 an exact crossing at $x=32d/(4d+r)$ produces $32d+4+r/d$ for $1\le r<d$, on at most $192d+32$ vertices before an optional universal vertex. Integer translations give the rest of the stated range. Adding a universal vertex preserves every code size by the adjacency-reducing map principle of [Shannon][Sha], p. 13.

**The general progression.** Lemmas 5.1–5.2 pass from evaluating a graph polynomial to prescribing its value and derivative simultaneously. For the monomial functions $h_j$ of §5.2, the vectors $(h_j(x),j h_j(x))$ generate a cone containing the open half-space positive at the chosen real embedding in the first coordinate. The proof eliminates contributions from the other embeddings by averaging the leading phases. The two power bases, with positive and negative indices, give coprime denominator clearings after the same rational rescaling of $x$. This yields signed integral representations for $(a,0)$ and $(b,0)$. A positive representation for $(La,0)$ absorbs the finitely many remainder and translation terms. The resulting fixed list of graph powers works for every sufficiently large $n$ in $na+b$, with an effective threshold. The claim gives no classification of all capacities.

For comparison, [Charpenay and Le Treust][VL], Theorem III.4, (20), p. 9 and Proposition V.2, pp. 15–16, compute algebraic growth factors for specified coding schemes. Their intermingled code reaches the known value $1+\sqrt5$ for the pentagon plus an isolated vertex. A general growth factor for a chosen code supplies only a lower bound on unrestricted capacity. The cubic in the proof of [Csonka and Simonyi][Myc], Theorem 2, (3), printed p. 9, describes a complementary theta parameter. In §5.5 the interval minimum itself gives the capacity $5x^4+2x$ with $4x^5+x^2-31424=0$. The factorization test used to certify the Galois group $S_5$ is Dedekind's theorem as stated in [Conrad][Con], Theorem 1, p. 1, applied after monic rescaling. The graph and its minimum supply the example beyond radicals.

## Proposition 6.1 · Every power for expressions without joins

[Schrijver][Sch], (22), pp. 4–5, expands a power of a union of monomials by the multinomial theorem. Corollary 2.3 evaluates each summand exactly for this pair. Normalizing by $F_G(x)^n$ turns the expansion into the expectation in Proposition 6.1. For nonconstant exponent difference, the law of large numbers and the ordinary and lattice local central limit estimates give the three regimes at a minimizer. The ratio is of order $n^{-1/2}$ at an interior minimum. At an endpoint it tends to $1/2$ for zero derivative and to one otherwise.

The exact correction factors also distinguish equality from convergence. If all exponent differences have one weak sign, every length attains. With both signs present no length attains. This explains why replacing the join in Example 4.1 by the disjoint-union construction in §6 changes the attaining set even though the minimizer is the same.

## Sources and versions

- N. Alon, [*The Shannon Capacity of a Union*][Alo]. Combinatorica 18 (1998), 301–310, author’s PDF.
- N. Alon and E. Lubetzky, [*The Shannon capacity of a graph and the independence numbers of its powers*][AL]. arXiv:cs/0608021v1.
- B. Bukh and C. Cox, [*On a fractional version of Haemers’ bound*][BC]. arXiv:1802.00476v2.
- P. Buys, S. Polak and J. Zuiddam, [*A group-theoretic approach to Shannon capacity of graphs and a limit theorem from lattice packings*][BPZ]. arXiv:2506.14654v1.
- N. Charpenay and M. Le Treust, [*Variable-Length Coding for Zero-Error Channel Capacity*][VL]. arXiv:2001.03523v1.
- N. Charpenay, M. Le Treust and A. Roumy, [*On the Additivity of Optimal Rates for Independent Zero-Error Source and Channel Problems*][Add]. arXiv:2407.02281v3.
- K. Conrad, [*Galois groups over Q and factorizations mod p*][Con]. University of Connecticut, undated one-page note.
- B. Csonka and G. Simonyi, [*Shannon capacity, Lovász theta number and the Mycielski construction*][Myc]. arXiv:2312.09224v1.
- M. Kripner, V. Rozhoň, R. Šámal, M. Šindelář and A. Zámečník, [*A finite-delay code for lexicographic graph products*][KRS]. Hexagon 2610.00268v1.
- N. Lavi and I. Sason, [*Advances in the Shannon capacity of graphs*][LS]. AIMS Mathematics 11 (2026), 2747–2796.
- L. Lovász, [*On the Shannon Capacity of a Graph*][Lov]. IEEE Transactions on Information Theory 25 (1979), 1–7.
- A. Luchnikov, J. Wittebol and J. Zuiddam, [*Universality of asymptotic graph homomorphism*][Uni]. arXiv:2512.05357v1.
- G. Mergen, [*Quantitative Water-Filling Bounds, Projective Antiflag Graphs, and Low-Threshold Superadditivity of Shannon Capacity*][Merg]. Author’s preprint dated 7 December 2026, [archived version](https://doi.org/10.5281/zenodo.25173249).
- I. Sason, [*Shannon Capacity and Related Graph Invariants for Lexicographic Products*][Sas]. arXiv:2608.06573v5.
- A. Schrijver, [*On the Shannon capacity of sums and products of graphs*][Sch]. Indagationes Mathematicae, article-in-press PDF accepted 25 August 2022.
- C. E. Shannon, [*The Zero Error Capacity of a Noisy Channel*][Sha]. IRE Transactions on Information Theory 2 (1956), 8–19.
- P. Vrana, [*Probabilistic refinement of the asymptotic spectrum of graphs*][Vra]. arXiv:1903.01857v1.
- J. A. Zeiss, [*Hedetniemi’s conjecture for Shannon OR-capacity: counterexamples and asymptotic separation*][Zei]. arXiv:2610.41977v1.
- J. Zuiddam, [*The asymptotic spectrum of graphs and the Shannon capacity*][Zui]. arXiv:1807.00169v2.

[Alo]: https://web.math.princeton.edu/~nalon/PDFS/shann3.pdf
[AL]: https://arxiv.org/pdf/cs/0608021v1
[BC]: https://arxiv.org/pdf/1802.00476v2
[BPZ]: https://arxiv.org/pdf/2506.14654v1
[VL]: https://arxiv.org/pdf/2001.03523v1
[Add]: https://arxiv.org/pdf/2407.02281v3
[Con]: https://kconrad.math.uconn.edu/blurbs/gradnumthy/galois-Q-factor-mod-p.pdf
[Myc]: https://arxiv.org/pdf/2312.09224v1
[KRS]: https://hexagonmath.org/pdf/2610.00268v1
[LS]: https://doi.org/10.3934/math.2026111
[Lov]: https://doi.org/10.1109/TIT.1979.1055985
[Uni]: https://arxiv.org/pdf/2512.05357v1
[Merg]: https://www.gokhanmergen.com/agentic-information-theory/papers/shannon-union-antiflag.pdf
[Sas]: https://arxiv.org/pdf/2608.06573v5
[Sch]: https://ir.cwi.nl/pub/32139/32139.pdf
[Sha]: https://doi.org/10.1109/TIT.1956.1056798
[Vra]: https://arxiv.org/pdf/1903.01857v1
[Zei]: https://arxiv.org/pdf/2610.41977v1
[Zui]: https://arxiv.org/pdf/1807.00169v2
