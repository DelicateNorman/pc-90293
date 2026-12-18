# A polynomial characterization of quantum state exchange

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90293 / 18 December 2026

## 1. Result

We give a regularized state functional for [1]. Each finite test
minimizes a polynomial at the centers of two density-matrix sets,
with two curvature constraints and an obstacle given by a matrix
norm of the state. There are no channels, measurements, numbers of
rounds or communication trees in those tests. We prove equality by
a converse using the polynomials and an achievability construction
from their envelope. The formula is not single-letter. In particular
we give **no effective cutoff on block size or Bell amplification**.

Write $\rho=\operatorname{Tr}_R|\psi\rangle\langle\psi|$ and use bits.
The input to the functional is just $\rho$ with the ordered spaces
$A,B$. For any block $n$, integer $q\ge0$ and integer $t\ge0$, set
$$
 K=2^{q+t},\quad L=2^t,\quad
 \mathcal X=A^n\otimes\mathbb C^K,\quad
 \mathcal Y=B^n\otimes\mathbb C^K,\quad
 \mathcal U=B^n\otimes\mathbb C^L,\quad
 \mathcal V=A^n\otimes\mathbb C^L .
$$
Powers of spaces mean tensor powers. Let $d,e$ be the dimensions
of $\mathcal X,\mathcal Y$, $X,Y$ variables in their respective
density sets, and $o=(I_d/d,I_e/e)$. Use rectangular complex arrays
$M:\mathcal X\to\mathcal U$, $N:\mathcal Y\to\mathcal V$, with
$M_{ba},N_{ab}$ their $L$-by-$K$ blocks. In product bases define
the complex bilinear form
$$
 T(M,N)=\frac{1}{\sqrt{KL}}
 \sum_{a,b,a',b'}(\rho^{\otimes n})_{ab,a'b'}
 \sum_{i=1}^L\sum_{j=1}^K
 (M_{b'a})_{ij}(N_{a'b})_{ij}.                    \tag{1}
$$
The inner pairing has **no** complex conjugation.


Define $P_{nqt}(j)$ for nonnegative integer $j$ as the infimum of
$p(o)$ over real polynomials in affine Hermitian coordinates of total
degree at most $j$, subject to the following universal inequalities:

1. The two pure Hessian blocks $p_{XX},p_{YY}$ are negative semidefinite
   on the respective trace-zero directions throughout the product of
   density sets. No condition is imposed on the mixed block.
2. For all $X,Y$ in these sets and all rectangular arrays as above,
   $$
   M^\dagger M\preceq X,\quad N^\dagger N\preceq Y
    \ \Longrightarrow\quad p(X,Y)\ge de\,|T(M,N)|^2 .       \tag{2}
   $$

These are finite real polynomial problems: use real and imaginary
parts and principal minors. For algebraic input data one can decide
strict threshold tests by real quantifier elimination. Constant $de$
is feasible, by the overlap interpretation below. Local basis changes
are absorbed by isometries of the domains and changes of variables.


**Theorem 1.** Put $c=\lceil\log_2\dim A\rceil+\lceil\log_2\dim B\rceil$.
Use the order of limits shown:
$$
 H_n(q)=\lim_{t\to\infty}\lim_{j\to\infty}P_{nqt}(j),
 \qquad
 b_n(\delta)=\min\{0\le q\le cn:\ q\text{ integer},\
 H_n(q)>1-\delta\}.
$$
Then for the net rate of [1], with no separate growth restriction on
the two Bell counts,
$$
 \boxed{\displaystyle
 \Upsilon(A;B)_\psi
 =\lim_{\delta\downarrow0}\limsup_{n\to\infty}
                  \frac{b_n(\delta)}n .}                    \tag{3}
$$
The inner polynomial limit decreases, the amplification limit
increases, and the outer limit increases as the tolerance decreases.
The $\limsup$ is intentional. This is an independent characterization
by regularization, not an efficient evaluation method. Even for fixed
$n,q$, evaluating the entire amplification limit may be difficult.

For context, Oppenheim and Winter [2] introduced state exchange and
derived bounds and special cases. Lee et al. [3] improve bounds
using common subspaces and referee assistance. Ji et al. [4] study
estimation of bounds. Our approach instead uses the pure target overlap
as a linear score on outputs and dualizes arbitrary local refinement
to separate curvature. In §§6–7 we also prove a classical formula with
a catalyst-uniform converse and solve the whole four-term example
of [3, Eq. (39)].

## 2. The overlap and the polynomial converse

Fix $n,q,t$. Denote by $|\xi\rangle$ the input
$|\psi\rangle^{\otimes n}|\Phi_K\rangle$ and by $|\tau\rangle$ the
exchanged target with $|\Phi_L\rangle$, where $\Phi_s$ denotes a
maximally entangled pair of **rank** $s$ in matching bases.
All comparisons include the reference. Direct expansion gives
$$
 T(M,N)=\langle\tau|(M\otimes N\otimes I_R)|\xi\rangle ,
$$
where $I_R$ here acts on the entire block reference. The initial
reference index is summed against the conjugate final coefficient,
which gives $(\rho^{\otimes n})_{ab,a'b'}$. This proves (1) and
explains why neither a choice of purification nor a transposition of a
Bell index between the two arrays is needed.


**Lemma 2.** Every admissible $p$ upper bounds the final target
probability $F=\langle\tau|\omega|\tau\rangle$ by $p(o)$.

For positive input effects $S,T'$ define the homogeneous perspective
$$
 W(S,T')=\frac{\operatorname{Tr}S\operatorname{Tr}T'}{de}
 p\left(\frac S{\operatorname{Tr}S},\frac{T'}{\operatorname{Tr}T'}\right),
$$
zero if either argument vanishes. Separate concavity is equivalent
here to superadditivity in either slot separately, by normalization.
In a finite local protocol refine the classical paths by each Kraus
index, including the final discarded systems. Each path carries a pair
of accumulated local matrices $A_0,B_0$ out of the original input
spaces. Initial private pure workspace can be included by isometries;
classical randomization by refinement. At an Alice step, the new
$S_i=A_0^\dagger C_i^\dagger C_i A_0$ sum to $S=A_0^\dagger A_0$,
while $T'=B_0^\dagger B_0$ is fixed. The same holds with roles
reversed. Thus the sum of leaf perspectives is at most
$W(I,I)=p(o)$. This uses no restriction on intermediate dimensions:
the effects always act on the *original* spaces.

At a leaf the matrices have the final rectangular sizes. Substitute
them divided by their Hilbert–Schmidt norms in (2). Each perspective
is at least the squared modulus of the unnormalized leaf amplitude.
These squared moduli sum to $F$, proving the claim. In particular
the proof does not replace LOCC by the larger class of arbitrary
product-Kraus channels.

Sums can be replaced by integrals using Jensen with the trace weights
for local instruments with measurable outcomes (use Kraus densities
against the scalar trace of the Choi measure). Alternatively take the
usual finite-dimensional LOCC definitions of [5, §2]: unbounded-round
channels lie in the closure of finite-round ones. The bound passes
to this closure by continuity for the fixed input and target. The
achievability proof will use only finite protocols.


## 3. Why polynomial tests suffice

Let $g(X,Y)$ be the maximum right side in (2) under the two constraints.
It is continuous even at rank changes. Indeed, every admissible $M$
is $U\sqrt X$ with $\|U\|\le1$: put $U=M X^{+1/2}$ on the support
and zero elsewhere (the superscript denotes the square root of the
pseudoinverse). Conversely this factorization suffices. The analogous
formula for $N$ gives a continuous objective over fixed compact balls.

For a bounded function $h$ let $D_X h$ be the supremum of the average
of its values at the endpoints of a chord in the $X$ variable, with
barycenter $X$ and $Y$ fixed. Include degenerate chords; define
$D_Y$ likewise. Set
$$
 h_0=g,\qquad h_{i+1}=\max(D_X h_i,D_Y h_i),\qquad
 h_*=\sup_i h_i .
$$
This sequence increases and is bounded by $de$. A two-point
average of limiting values is a limit of the corresponding averages
at the **same** $i$. Hence $h_*$ is separately concave and it is the
least such majorant of $g$ by induction. In particular
$h_*(o)\le\inf_j P_{nqt}(j)$.


**Lemma 3.** $\inf_j P_{nqt}(j)=h_*(o)$.

Here is a smoothing argument to avoid any assumption of continuity of
the envelope on singular matrices. Work in affine Euclidean coordinates
on the product $D$ of the two density sets, dropping zero-dimensional
factors. If both are points the result is immediate. For $\eta>0$
contract the domain a little toward $o$:
$z\mapsto o+(1-\alpha)(z-o)$ with $0<\alpha<1$. Composition with
$h_*$ gives a bounded separately concave function on a product
neighborhood of $D$. On compact subsets of the relative interior,
bounded separate concavity gives local Lipschitz continuity: in one
slot at a time bound slopes by the oscillation divided by the available
margin to the boundary, then add. Choose $\alpha$ small enough that
the composed function majorizes $g-\eta$ on $D$ by uniform continuity
of $g$. Its center value is unchanged.


Convolve with a nonnegative smooth probability kernel supported in a
sufficiently small ball. This preserves separate concavity on a
smaller neighborhood and changes values on $D$ by at most $\eta$.
Approximate the smoothed function by a real polynomial $p_0$ with
value error at most $\eta$ and both Hessian block errors at most
$\eta$ in operator norm on $D$. For detail, multiply by a smooth
cutoff equal to one near $D$, supported inside the neighborhood.
Convolution with a narrow Gaussian approximates this compactly
supported smooth function and its derivatives through order two
uniformly, by uniform continuity applied to each derivative. In that
convolution integral expand the exponential in powers of the squared
distance and truncate. The series with its first two derivatives
converges uniformly for observation and integration points in the
relevant compact sets, so integration of the truncation gives the
required polynomial.

For $R_0=\max_{z\in D}\|z-o\|$, use
$$
 p(z)=p_0(z)+3\eta+\eta(R_0^2-\|z-o\|^2).
$$
It majorizes $g$ and has negative semidefinite pure Hessian blocks.
Its value at $o$ is at most $h_*(o)+(5+R_0^2)\eta$. Taking $\eta$
arbitrarily small proves the lemma. The smoothing and inward
contraction are needed only to establish equality, not to impose
a regularity condition on input states.

## 4. Constructing matching protocols

**Lemma 4.** For every $\nu>0$ a finite two-way protocol attains
$F>h_*(o)-\nu$ with the exact specified input and output spaces.

Choose $i$ so that $h_i(o)>h_*(o)-\nu/2$. Recursively choose chords
within $\nu/(2i+2)$ of their supremum down to $g$, allowing a choice
of slot at each point. The resulting finite weighted average of leaf
values of $g$ exceeds $h_*(o)-\nu$, since the local losses are
averaged at each level. These are barycentric weights, not necessarily
physical probabilities.


At a node with coordinates $X,Y$, maintain cumulative local operators
$\sqrt S,\sqrt{T'}$ where
$S=d\,u X,\ T'=e\,v Y$; $u,v$ are products of the barycentric
fractions taken at Alice and Bob steps, respectively. At the root the
operators are identities. An Alice chord $X=\sum_i w_iX_i$ gives
$S_i=d\,u w_iX_i$ with sum $S$. Ignore zero weights.
Use local Kraus operators
$$
 C_i=\sqrt{S_i}\, S^{+1/2}
$$
and a completion equal to the kernel projection of $S$. Indeed
$\sum_i C_i^\dagger C_i$ is the support projection, and
$C_i\sqrt S=\sqrt{S_i}$ since $S_i\preceq S$. The completion has
zero amplitude on this path and can have any continuation. Broadcast
$i$ and continue; the other slot is identical in construction.

At a leaf take maximizing contractions $U,V$ in the factorizations of
§3. Use each as a success Kraus operator, adding failure Kraus operators
with the prescribed output sizes (diagonalize the positive remainder
and map each eigenvector to a fixed output ket with the appropriate
amplitude). This is **not** postselection: include all outcomes in
the output. The both-success contribution to $F$ is exactly
$$
 |T(U\sqrt S,V\sqrt{T'})|^2=uv\,g(X,Y),
$$
and all other contributions are nonnegative. No output flags need be
retained. Summing proves the lemma, including dimension-decreasing
leaves and singular inputs.

**Finite evaluation consequence.** Lemmas 2–4 identify the inner
limit with the supremal full target probability. At fixed $n,q,t$,
$h_i(o)$ and $P_{nqt}(i)$ give increasing lower and decreasing upper
bounds. Each lower test is finite real algebra too: optimize over
binary chords with compact density and weight domains and the
compact arrays of (2), with a finite choice of slot. For algebraic
data one can bisect both values with outward errors going to zero
and stop when the certified gap is small enough. This concerns fixed
resources; no rate of convergence for (3) is asserted.


## 5. Net rates without bounding borrowed entanglement

We give a dimension-uniform converse useful also in the examples.
Split the reference isometrically as $R_1R_2$, before and after.
Consider the cut with $R_1$ on Alice's side and $R_2$ on Bob's.
Write $s=S(AR_1)$ initially and $s'=S(BR_1)$ finally, **excluding**
the Bell factors. For arbitrary counts $k,\ell$, asymptotically
faithful exchange requires
$$
 \liminf_n (k_n-\ell_n)/n\ \ge\ s'-s . \tag{4}
$$
This is the reference-splitting bound of [2] with explicit care for
unbounded catalysts. For any fixed $\gamma>0$, truncate the initial
source Schmidt spectrum to eigenvalues at least
$2^{-n(s+\gamma)}$ and the target spectrum to eigenvalues at most
$2^{-n(s'-\gamma)}$, then normalize. The retained masses $p,p'$
tend to one by the law of large numbers for self-information on the
positive eigenvalues. Leave both Bell factors untouched. The truncated
input has Schmidt rank at most $2^{k+n(s+\gamma)}$. Every refined
pure product branch preserves this upper bound. The truncated target
has largest squared Schmidt coefficient at most
$2^{-\ell-n(s'-\gamma)}/p'$. The squared overlap of a normalized
rank-$r$ vector with a target is at most $r$ times the largest
squared Schmidt coefficient by projecting onto its local support.
Averaging and taking closures preserves this bound. Thus the truncated
target probability is at most
$$
 2^{k-\ell-n(s'-s-2\gamma)}/p'.
$$
Replacing both vectors costs at most $\sqrt{1-p}+\sqrt{1-p'}$ in
probability by trace-distance contraction. This proves (4) and even
decay to zero below the bound by a fixed margin, regardless of $\ell$.
Choosing $R_1$ trivial or all the reference gives
$|S(A)-S(B)|$, in particular nonnegativity.


Now $F$ and the required half trace distance $\varepsilon$ satisfy
$1-F\le\varepsilon\le\sqrt{1-F}$ by testing against the pure target
and, for the upper bound, decomposing the output into pure states
and using concavity of the square root. The amplification limit in
(3) exists: an extra shared Bell pair can pass through untouched.
The choice $q=cn$ always works by teleporting both full padded
registers, so the minimum exists. We use only standard qubit
teleportation: Bell measurement on the sent qubit and one half of
a pair induces one of the four Pauli maps divided by two on the other
half, and communicating the outcome and undoing that Pauli gives the
identity channel, including on entangled inputs.


Given a faithful sequence, if $k_n-\ell_n<0$, discard excess
returned pairs so as to return exactly $k_n$. This cannot increase
error and by (4) the change in normalized cost tends to zero. If
the net count exceeds $cn$, substitute full teleportation. For
each fixed $\delta>0$ the resulting count eventually bounds
$b_n(\delta)$ from above by Lemma 2. This proves the converse in (3).

Conversely take the right side $u$ of (3). For each integer $j\ge2$
choose increasing thresholds $n_j$ tending to infinity with
$b_n(1/j)/n\le u+1/j$ for every $n\ge n_j$. For
$n_j\le n<n_{j+1}$ take $q=b_n(1/j)$. By strict inequality in the
definition, some finite $t$ gives inner limit greater than $1-1/j$.
Lemmas 3 and 4 supply a finite protocol with $k=q+t,\ell=t$ and
$F>1-1/j$. Use full teleportation on the finite prefix. The full
error tends to zero and the net limsup is at most $u$, proving the
theorem on **all** block lengths.

## 6. A second converse and classical sources

For $\rho$ diagonal in a product basis with distribution $p(a,b)$,
(3) gives
$$
 \Upsilon=H(A|B)+H(B|A).                                   \tag{5}
$$
This agrees with [2, Eq. (7) and discussion]. Here is a separate
check which handles simultaneous reference preservation and arbitrary
borrowed ranks. Use the canonical purification recording $(a,b)$;
any other purification gives the same score (1).

Write $u,v$ for the two block marginal distributions of the original
product-of-copies law. Condition that law on the usual joint and
marginal information-typical strings, where the three negative log
probabilities per symbol are within $\gamma$ of their entropies.
Denote the conditioned probabilities by $p_*$ and the retained mass
by $w\to1$. Replacing the input and target by their normalized
restrictions changes the score by at most $2\sqrt{1-w}$.


Put $J=2H(AB)-H(A)-H(B)$. On the support of $p_*$,
$$
 \frac{p_*(a,b)^2}{u(a)v(b)}
       \le w^{-2}2^{-n(J-4\gamma)}=:C_* .
$$
Here $a,b$ denote strings. Apply Cauchy–Schwarz in (1) using
$\sqrt{C_*u(a)v(b)}$ in place of $p_*$ after taking absolute
values. For any leaf,
$$
 |T_*(M,N)|^2\le
 \frac{C_*}{KL}\operatorname{Tr}[M^\dagger M(\operatorname{diag}u\otimes I_K)]
 \operatorname{Tr}[N^\dagger N(\operatorname{diag}v\otimes I_K)] .
$$
In particular the right side with $M^\dagger M,N^\dagger N$ replaced
by $X,Y$ and multiplied by $de$ is a degree-two certificate for
(2) on the restricted source. At the center it gives $C_* K/L$,
also for arbitrary $K=2^k,L=2^\ell$. Hence fidelity tends to zero
below $J$ by a fixed margin. The use of the Bell **ratio** here
does not require either individual Bell logarithm to be linear in $n$.

For achievability each party coherently computes a hash of its string,
of length $\lceil n(H(A|B)+3\gamma)\rceil$ for Alice and analogously
for Bob. Teleport these fixed-size registers. Decoding by the unique
jointly typical candidate with the received hash and the local string
succeeds jointly with probability tending to one for suitable fixed
hashes: for each typical side string there are at most
$2^{n(H(A|B)+2\gamma)}$ candidates in that direction, so uniform
independent random bins give expected collision probability at most
$2^{-n\gamma}$ per direction. Use a union bound and fix the hashes.


Decode reversibly into clean registers and erase the received hashes
by recomputation from the decoded strings. On the normalized good
superposition each now holds both strings. To erase Alice's original
$a$, measure it in the Fourier basis of the string alphabet, report
the outcome and cancel the associated diagonal phase on Bob's copy
of $a$. Do the same for $b$. Each outcome gives the same corrected
state because Fourier entries have constant modulus. These operations
exchange exactly on the good superposition without revealing a
string. On the full source the trace error is at most twice the square
root of the bad mass by contraction. Sending $\gamma$ to zero gives
(5).

**Finite equality test.** If the distribution is uniform independent
on two bit strings of total length $b$, then for any block and integer
Bell counts the optimal target probability is exactly
$\min(1,2^{k-\ell-nb})$. The certificate above applies without
truncation with $C_*=2^{-nb}$. If $k\ge\ell$, set aside the returned
pairs, teleport as many individual bits coherently as possible, then
measure and classically exchange all remaining bits in their known
basis. For the canonical product purification each such measured bit
halves the probability of passing the full pure target test. If
$k<\ell$, do the latter for all bits, pass through the supplied pairs
and append $\ell-k$ product pairs $|00\rangle$; each also costs a
factor of two. The polynomial test is already tight at degree two in this uniform case: both weighted trace
factors in the majorant are constant on the trace-one domains, and
the bound one at the center is separately certified by
$de\operatorname{Tr}[\xi_{\mathcal X\mathcal Y}(X\otimes Y)]$,
which here is **not** necessarily constant when $K>1$.

As a nontrivial asymmetric example take the rows of $p$ to be
$(1/2,1/4)$ and $(1/8,1/8)$. The answer in bits is
$7/2-h_2(3/4)-h_2(5/8)$, where $h_2$ is binary entropy.
For the separate zero-rate checks of [2], a **support wholly in one swap eigenspace** (symmetric or
antisymmetric) needs no operation, and any pure
bipartite state can be swapped by aligning Schmidt bases locally.
In either case (4) precludes a negative rate. A symmetric reduced
density operator alone is not sufficient: two independent uniform
classical bits have cost two by (5).


## 7. Coherently flagged transfers

Consider a pure state in local direct sums, written after local
identifications as
$$
 \sum_i\sqrt{p_i}\,|i,i,i\rangle_{A_fB_fR_f}
  |\alpha_i\rangle_{A_1 R_a}
  |\beta_i\rangle_{B_1 R_b}
  |\chi_i\rangle_{A_2 B_2} .
 \tag{6}
$$
All three factors in each sector are pure. Dimensions may vary by $i$;
pad or use direct sums. Known local changes of basis cost nothing,
and the reference identification need only be mathematical. Then
$$
 \boxed{\displaystyle
 \Upsilon=\sum_i p_i\big[S(A_1)_{\alpha_i}+S(B_1)_{\beta_i}\big].}
 \tag{7}
$$

For (4), assign $R_a$ to Alice's side, $R_b$ to Bob's and isometrically
duplicate the orthogonal reference flag onto the two sides. Before
exchange, the entropy across this cut is $H(p)$ plus the average
entanglement of $\chi_i$. Afterward both formerly local purifications
cross the cut, adding exactly (7). The flag terms and $\chi_i$ cancel.


For achievability keep both local flags **unmeasured**. The pure
$\chi_i$ factors are locally exchangeable by Schmidt-basis changes
controlled by those flags. For the other two factors use fixed-length
conditional compression. In the eigenbases on $A_1$ let $r_i(j)$ be
the eigenvalues. With $\bar S_A=\sum_i p_i S(A_1)_{\alpha_i}$, for
each flag string $i^n$ reserve all index strings satisfying
$$
 -\log_2\prod_{s=1}^n r_{i_s}(j_s)
          \le n(\bar S_A+\gamma).
$$
There are at most $2^{n(\bar S_A+\gamma)}$ for **each** flag string.
On their span, Alice isometrically encodes the ordered index into
that many slots rounded up to a power of two, resetting the original
workspace. Extend to an isometry on all strings with extra local
garbage initialized to a fixed ket on the reserved span; enough
extra dimensions allow the bad strings to use orthogonal garbage.
Teleport the fixed register and let Bob decode controlled by his
identical flag, uncomputing the index register. Use the analogous
construction in reverse for $\beta_i$. All good components use the
same blank garbage regardless of label, and teleportation is the
identity including on superpositions. No memory of a variable
length or typical type is retained.

Both reserve conditions hold with probability tending to one in the
Schmidt expansion, by the law of large numbers for the two conditional
self-informations. On the normalized joint good projection the exchange
is exact, including all relative phases; the full trace error is at
most twice the square root of the excluded mass. Letting $\gamma$
decrease proves (7).


**Application to Lee et al. [3, Eqs. (39), (47)–(50)].** In their
$A,B,R$ order the four normalized sectors are
$$
 \frac{|000\rangle+|011\rangle}{\sqrt2},\qquad
 \frac{|122\rangle+|223\rangle}{\sqrt2},\qquad
 \frac{|334\rangle+|444\rangle}{\sqrt2},\qquad
 |555\rangle .
$$
Their supports are disjoint locally at each of the three sites,
giving (6) with probabilities $p_i=c_i^2$, starting at $i=0$.
The first two sectors have respectively a $B$-reference and an
$A$-reference Bell pair. The third has an $AB$ Bell pair and the
last is product. Thus **the cost is $c_0^2+c_1^2$**, including zero
coefficients. This achieves the lower expression in [3, Eq. (47)].
For their Eq. (50) it gives $1-3x/8$; at $x=0$ it gives one, while
their displayed upper bound (48) gives $1+h_2(5/8)$. There is no
additional cost of communicating the sector, since it is already
available on both sides in coherent form.

## References

1. Liang Yan, [Physics Commons PC-90293](https://github.com/OpenRSI-Foundation/physics-commons/issues/2866), task, net Bell accounting and requested regularization.
2. J. Oppenheim and A. Winter, [Uncommon information (the cost of exchanging a quantum state)](https://arxiv.org/abs/quant-ph/0511082), Definition 2, Theorem 2 and Eq. (7).
3. Y. Lee, J. Bae, H. Yamasaki and S. Lee, [Improved bounds on quantum uncommon information](https://arxiv.org/abs/2406.14879v2), §§II, IV–VI.
4. D. Ji et al., [Bounding quantum uncommon information with quantum neural estimators](https://arxiv.org/abs/2507.06091v3), abstract and §II.
5. E. Chitambar, D. Leung, L. Mančinska, M. Ozols and A. Winter, [Everything You Always Wanted to Know About LOCC (But Were Afraid to Ask)](https://arxiv.org/abs/1210.4583v2), §§2.2–2.3.

Equal solver contributions (50% each): supervision and computational
resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research,
proof, code and writing. Supplementary tests are diagnostics only. The
general result is the ordered limits in (3), not a claim of efficient
or uniform approximation in the asymptotic parameters.
