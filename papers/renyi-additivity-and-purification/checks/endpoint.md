# A second certificate for order one half in local dimension 18

This note gives an alternative one-copy bound for the state in [Section 6](../src/half.tex). The two-copy test uses $H=|11\rangle\langle00|+|00\rangle\langle11|$ on the two qubits in each laboratory and the identity on the label registers. The accompanying [check_18.py](check_18.py) verifies the rational coefficients and directly contracts the compressed two-copy blocks. It requires only the Python standard library and takes no input files.

## Result

For $z=19/25,\ b=7/25,\ L=10^9,\ (d_0,d_1,d_2)=(0,0,1)$, the exact one-use optimum is
$$
 g(\rho)=\frac{a_1^2}{18a_2}
 =\frac{10000000026600000017689}{90000000000000000098748}.
$$
The two-use trial at $t=1/10$ gives
$$
 g(\rho^{\otimes2})-g(\rho)^2>\frac{99}{10^{27}}.
$$
The proof gives a global one-use inequality including complex coherences and singular inputs. The state can be made positive definite with rational tracial noise, retaining a squared-fidelity gap greater than $98/10^{27}$. Here $g(\sigma)=F_{1/2}(\sigma)^2$.

## State and normalization

Use label pairs $u=(r,i)$ and $v=(s,j)$ in $\mathbb Z_3^2$. Write $P=\Phi_++z[10]$ and $N=b\Phi_-$, where $[w]=ww^*$ and $\Phi_\pm$ project onto $(|00\rangle\pm|11\rangle)/\sqrt{2}$. At $s=r$ use $P$ for $i\ne j$ and $N$ for $i=j$, giving 18 blocks $P$ and 9 blocks $N$. At $s=r+1$ there are 9 blocks $L[00]$ with $j-i=d_r$ and 18 blocks $z[01]$ otherwise. At $s=r+2$ there are 9 each of $L[01], L[10], L[11]$, respectively at $j-i=0,1,2$. These 81 label pairs specify the block-diagonal operator $Z$.

The projectors within each block are orthogonal, so for $h=1,2$, powering $Z$ simply powers the eigenvalues. Fix a label on either side. The two positive Bell terms and one negative Bell term contribute $(1+b^h/2)I_2$ to the partial trace. The two $z^h[10]$ terms and two $z^h[01]$ terms contribute $2z^h I_2$ together, and the four $L^h$ terms contribute $2L^h I_2$. Hence both partial traces of $Z^h$ equal $a_h I_{18}$, with
$$
 a_1=\frac{100000000133}{50},\qquad
 a_2=\frac{2500000000000000002743}{1250}.
$$
The Bell projectors themselves are real rational, so $\rho=Z^2/(18a_2)$ is a real rational state with tracial marginals.

Write $X=18 A,\ Y=18 B$ for the scaled one-use local densities. Both have trace 18. Set
$$
 T(X,Y)=\operatorname{Tr}\sqrt{Z(X\otimes Y)Z}.
$$
The one-use objective before squaring is $T(X,Y)/\sqrt{18^3a_2}$. At $X=Y=I$ we have $T=18a_1$.

We may first dephase both labels. Conjugate $X,Y$ by independent diagonal sign matrices on their labels, acting trivially on the qubits. These unitaries commute with $Z$, so the value is unchanged for every sign choice. Their average product equals the product of the dephased matrices. Concavity of the trace square root therefore gives an upper bound at the dephased pair. For this concavity use
$$
 \operatorname{Tr}\sqrt M=\inf_{D>0}
    \tfrac12(\operatorname{Tr}D+\operatorname{Tr}MD^{-1}).
$$
The upper bound for each $D$ follows from the squared Hilbert-Schmidt distance of $D^{1/2}$ and $D^{-1/2}\sqrt M$. Taking $D=\sqrt M+\varepsilon I$ and letting $\varepsilon\downarrow0$ gives equality. This applies also to singular $M$.

## A uniform one-use certificate

From now on use the label-diagonal matrices. In the block for labels $u,v$ write
$$
 X_u=\begin{pmatrix}x_0&p_u\\\overline p_u&x_1\end{pmatrix},
 \qquad
 Y_v=\begin{pmatrix}y_0&q_v\\\overline q_v&y_1\end{pmatrix}.
$$
The $x_i,y_i$ denote the entries for these particular labels. Let $D$ be the largest absolute deviation of any of the 36 diagonal entries from 1, and let
$$
 C=\sum_u|p_u|^2+\sum_v|q_v|^2.
$$
Positivity and the two trace constraints imply $D\le17,\ C\le162$. Indeed $|p_u|^2\le x_0 x_1\le (x_0+x_1)^2/4$, giving a sum at most $18^2/4$ on that side, and likewise on the other.

The one-use bound is
$$
 \boxed{\quad
 T(X,Y)\le 18a_1-\frac{54653323321}{35640} D^2-\frac{C}{1100}.
 \quad} \tag{1}
$$
For arbitrary inputs the right side can be evaluated on the dephased matrices. The zero-deviation case attains the optimum at the tracial pair.

### Individual blocks

Use $p=p_u,\ q=q_v,\ E=(x_0y_0+x_1y_1)/2,\ R=x_1 y_0,\ U=\operatorname{Re}(pq)$. A block $P$ compresses the matrix under the square root, on the orthonormal vectors $(|00\rangle+|11\rangle)/\sqrt2,\ |10\rangle$, to
$$
 M=\begin{pmatrix}
 E+U & z(p y_0+x_1\overline q)/\sqrt2\\
 z(\overline p y_0+x_1 q)/\sqrt2 & z^2 R
 \end{pmatrix}.
$$
In particular
$$
 \det M=z^2\left(RE-\tfrac12(y_0^2|p|^2+x_1^2|q|^2)\right).
$$
This is where the complex cross terms cancel. For a positive two-by-two matrix the trace square root is $\sqrt{\operatorname{Tr} M+2\sqrt{\det M}}$. Apply the scalar tangent inequality $\sqrt u\le(c+u/c)/2$ first to $\det M/z^2$ with $c=1$, then to the outer square root with $c=1+z$. The resulting upper bound for $P$ is
$$
 \begin{split}
 1+z&+\tfrac12(E-1)+\tfrac z2(R-1)
 +\frac{U}{2(1+z)}
 +\frac{z}{2(1+z)}(R-1)(E-1)\\
 &-\frac{z}{4(1+z)}(y_0^2 |p|^2+x_1^2 |q|^2).
 \end{split} \tag{2}
$$
For $N$, the contribution $b\sqrt{E-U}$ is at most
$$
 b+\tfrac b2(E-1)-\tfrac b2 U. \tag{3}
$$
For a product block of weight $w$ at $|i j\rangle$ the contribution is exactly
$$
 \tfrac w2(x_i+y_j)-\tfrac w2(\sqrt{x_i}-\sqrt{y_j})^2. \tag{4}
$$
Keep the negative term for $w=L$ and drop it for $w=z$.

### Diagonal terms

Expand every $x_i y_j-1$ as $(x_i-1)+(y_j-1)+(x_i-1)(y_j-1)$. In (2)–(4) the baseline is $18a_1$. The linear terms add to zero because each qubit diagonal entry has coefficient $a_1/2$ by the one-site partial traces of $Z$, and each side has trace 18. The quadratic remainder in either $E-1$ or $R-1$ is bounded by $D^2$ in absolute value. The entirety of either difference is bounded by $(2+D)D\le19D$. Thus the positive diagonal error, before the cycle term, is at most
$$
 \left(18\left[\frac{1+z}{2}+\frac{19^2z}{2(1+z)}\right]
                  +\frac{9b}{2}\right) D^2=\frac{312417}{220}D^2. \tag{5}
$$

The edges in (4) with $w=L$ form a connected degree-two graph on all 36 diagonal entries. Use $A_i(r,k),B_i(s,j)$ for vertices with qubit bit $i$. A four-edge portion is
$$
 \begin{split}
 A_0(r,k)&\longrightarrow B_0(r+1,k+d_r)
 \longrightarrow A_1(r-1,k+d_r-1)\\
 &\longrightarrow B_1(r+1,k+d_r+1)
 \longrightarrow A_0(r-1,k+d_r+1).
 \end{split}
$$
Three such steps return the first label coordinate and increment the second by $1$ modulo 3 since $\sum_r d_r=1$. Thus the cycle visits all nine $A_0$ vertices and hence all 36 vertices.

Let $R_*$ be the range of the square roots of the 36 entries. They bracket 1, and each is at most $\sqrt{18}$, so $D\le(1+\sqrt{18})R_*\le6R_*$. Traversing the cycle, the sum of absolute increments of the roots is at least $2R_*$. By Cauchy-Schwarz the sum of their squared increments is at least $R_*^2/9$. Consequently the retained negative contribution from (4) is at most
$$
 -\frac L{648}D^2. \tag{6}
$$

### Off-diagonal terms

At each fixed $r$, the cross terms $U$ in (2) and (3) sum to the real part of a complex bilinear pairing between two triples with real coefficient matrix
$$
 W=\frac{\boldsymbol 1\boldsymbol 1^\top-I_3}{2(1+z)}-\frac b2 I_3.
$$
The constant direction and its orthogonal complement give
$$
 \|W\|_{\rm op}=\frac{\max\{|2-b(1+z)|,\,|1+b(1+z)|\}}{2(1+z)}
            =\frac{471}{1100}.
$$
The real part of the bilinear pairing is bounded above by the operator norm times the two Euclidean norms, and thus by half the operator norm times the sum of their squares. Summed over $r$ this costs at most $\|W\|_{\rm op} C/2$. Each $p_u,q_v$ appears twice in the last term of (2), with $x_1^2,y_0^2\ge1-2D$. The net bound is
$$
 -\mu C+k D C,\qquad
 \mu=\frac z{2(1+z)}-\frac{\|W\|_{\rm op}}2=\frac1{550},
 \qquad k=\frac z{1+z}=\frac{19}{44}.
$$
Young's inequality and $C\le162$ give
$$
 k D C\le\tfrac{\mu}{2} C+\frac{162k^2}{2\mu}D^2
       =\frac{C}{1100}+\frac{731025}{88}D^2 .
$$
Combining this with (5) and (6) proves (1), since
$$
 \frac{10^9}{648}-\frac{312417}{220}-\frac{731025}{88}
 =\frac{54653323321}{35640}>1500000 .
$$
This global estimate requires no hypothesis that the test is near tracial. The normalization now gives $g_0=a_1^2/(18a_2)$ as asserted.

## Two-use trial

In each laboratory the scaled test is $I+tH$, with the registers untouched. Its eigenvalues are $1+t,1-t,1,1$ on the two qubits, so division by $18^2$ gives a local density matrix. On the regrouped laboratories put $W_t=(I+tH_A)\otimes(I+tH_B)$. The objective before squaring is
$$
 \frac{T_2(t)}{18^3a_2},\qquad
 T_2(t)=\operatorname{Tr}\sqrt{(Z\otimes Z)W_t(Z\otimes Z)} .
$$
At zero $T_2(0)=(18a_1)^2$ and $T_2(0)/(18^3a_2)=g_0$. For this section set $h=t^2/2$.

Compress each ordered pair of label blocks to the product of their spectral supports. If either block is a computational-basis product projector, all terms involving $H_A$ or $H_B$ vanish on compression, because they flip at least one pinned bit of that copy. Only ordered pairs from $P,N$ contribute a change.

Write $\varphi_\pm=(|00\rangle\pm|11\rangle)/\sqrt 2$ and $u=|10\rangle$. The unscaled basis matrix for $H_A H_B$ exchanges $|a b\rangle^{\otimes2}$ with $|1-a,1-b\rangle^{\otimes2}$ and kills unequal copy words. On the Bell-Bell basis element this contributes $+1/2$ for equal signs and $-1/2$ for different signs. The $u\otimes u$ vector maps outside all these supports, and mixed $u$ and Bell components have no equal copy words. Single $H_A$ or $H_B$ terms vanish on a pair with $N$, as their one-bit flip leaves the $N$ component orthogonal to its support. In the $P,P$ pair they connect only $\varphi_+\otimes\varphi_+$ to $u\otimes u$, with coefficient $1/2$ for each of the two laboratories. For example the $A$-flip requires $00$ to go to $10$ in both copies or the reverse, and the $B$-flip requires $11$ to go to $10$ in both copies or the reverse. A mixed vector cannot execute both transitions in the same direction.

After multiplying by the two eigenvalue factors on each side of the compression, the $P,P$ matrix on the ordered basis $(\varphi_+\otimes\varphi_+,\varphi_+\otimes u,u\otimes\varphi_+,u\otimes u)$ is
$$
 \begin{pmatrix}
 1+h&0&0&t z^2\\
 0&z^2&0&0\\
 0&0&z^2&0\\
 t z^2&0&0&z^4
 \end{pmatrix}.
$$
Its corner block has determinant $z^4(1-h)$. The $P,N$ and $N,P$ matrices are diagonal with entries $b^2(1-h),\,b^2 z^2$, and $N,N$ gives $b^4(1+h)$.

Thus if $s_-=\sqrt{1-h}$, $s_+=\sqrt{1+h}$ and $s_0=\sqrt{1+h+z^4+2z^2s_-}$, the total gain is
$$
 \Delta=T_2(t)-T_2(0)=324(s_0-1-z^2)+324b(s_--1)+81b^2(s_+-1).
$$
Here $324=18^2$ for the first term and $324=2\cdot18\cdot9$ for the second. The script recomputes each compressed matrix by enumerating its computational-basis elements, including the test on the grouped copies. It checks all 49 ordered block types and the zero-trial sum.

At $t=1/10$ we have $h=1/200$. Use the positive rational lower bounds
$$
 l_-=\frac{99749686}{10^8},\qquad
 l_+=\frac{100249688}{10^8},\qquad
 l_0=\frac{157826808}{10^8}.
$$
Their exact squaring slacks in the required order are
$$
 \begin{aligned}
 1-h-l_-^2&=\frac{35725351}{2500000000000000},\\
 1+h-l_+^2&=\frac{873479}{156250000000000},\\
 1+h+z^4+2z^2l_- - l_0^2&=\frac{50799}{156250000000000}.
 \end{aligned}
$$
All are positive. Substitution gives
$$
 \Delta>\frac{10213371}{1953125000}>\frac{13}{2500}.
$$
Let $m_*=(13/2500)/(18^3a_2)>445/10^{27}$. The trial root fidelity exceeds $g_0+m_*$, so
$$
 g(\rho^{\otimes2})-g_0^2>2 g_0 m_*>\frac{99}{10^{27}}.
$$
This suffices for $I_{1/2}(\rho^{\otimes2})<2 I_{1/2}(\rho)$ since $I_{1/2}=-\log g$.

## Positive-definite rational variant

Put $\varepsilon=10^{-60}$ and $\rho'=(1-\varepsilon)\rho+\varepsilon I_{324}/324$. This is positive definite, real rational and still has tracial marginals. Here is a uniform margin check independent of the optimizing tests. For any density $\tau$, the root fidelity equals $\|\sqrt{\sigma}\sqrt\tau\|_1$ by singular values. Its change on replacing $\sigma$ by $\sigma'$ is bounded by $\|\sqrt\sigma-\sqrt{\sigma'}\|_2$ by the triangle inequality and Hilbert-Schmidt Cauchy-Schwarz for the trace norm. For commuting states this is at most $\sqrt{\|\sigma-\sigma'\|_1}$ by the scalar inequality on their joint eigenbasis. The old and new states commute both before and after tensoring. The one-use trace distance in norm is at most $2\varepsilon$, and the two-use norm at most $4\varepsilon$ by telescoping. Thus either maximum root fidelity, and also either fixed trial, changes by at most $\eta=2\cdot10^{-30}$. All these fidelities lie in $[0,1]$, so squaring the two-use root value costs at most $2\eta$ and taking the fourth power of the one-use root value costs at most $4\eta$. The squared-fidelity gap of the perturbed state is therefore greater than $99/10^{27}-6\eta>98/10^{27}$. The original, unperturbed state is the one for which tracial optimality was proved.

## Complementary Choi realization of the original state

Let $a$ index the first 18-dimensional system, $e$ the second, and $k$ all 324 columns of $Z$. Define an isometry from an input of dimension 18 to an output indexed by $k$ and an environment indexed by $e$, with entries
$$
 V_{ke,a}=Z_{ae,k}/\sqrt{a_2}.
$$
The partial trace of $Z^2$ over the second system is $a_2 I$, proving $V^*V=I$. The complementary channel has normalized Choi matrix $Z^2/(18a_2)=\rho$. The ordinary channel has unnormalized Choi entries $\sum_e Z_{ae,k} Z_{a'e,k'}/a_2$, which are real rational. The coding consequence appears in [Section 7](../src/generation.tex).

## Reproduction

Run from the directory containing this note with assertions enabled.

    python -B -X utf8 -S check_18.py

The script uses integer and rational comparisons. The proof of (1) supplies the upper bound for all one-use tests. See the [reproduction guide](../CHECKS.md) for the complete expected output.
