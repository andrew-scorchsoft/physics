# A setting entropy bound for flat changes of basis

D50 · 27 December 2026 · Independent working proof, no specialist review

## Statement

Measure $n$ Bell pairs directly in local orthonormal bases, one basis for
each setting. Let $d=2^n$. Use the complex conjugates of Bob's basis
vectors throughout, so the conditional law on any supported setting
pair is
$$
P_{xy}(a,b)=d^{-1}|\langle x_a,y_b\rangle|^2.
$$
The settings have an arbitrary finite joint law, independent of the
state. Write $E$ for the minimum average relative entropy in bits from
this law of answers to a local model, as in [D45](../BOUNDS.md). Put
$h=\min\{H(X),H(Y)\}$.

Suppose that, for each supported pair $(x,y)$, the nonzero squared
overlaps are all $1/K_{xy}$. The integer $K_{xy}$ can vary between
edges. Every row and column then has $K_{xy}$ nonzero entries, since
both sum to one. Put $k=\mathbb E\log_2 K_{XY}$.

**Proposition.** For every positive integer $T$,
$$
h\ \ge\ T(E-1)-\binom{T}{2}k
\ \ge\ T(E-1)-\binom{T}{2}(n-E).                 \tag{1}
$$
Consequently, if $1<E<n$ then
$$
h\ge\frac{(E-1)^2}{2(n-E)}.                        \tag{2}
$$
In particular, $n-o(n)$ bits of evidence require superlinear entropy on
**each** side. A loss of at most $O(\log n)$ requires at least
$\Omega(n^2/\log n)$ bits per side. Equivalently, if $h\le Cn$ for a
fixed $C>0$, (2) gives
$\limsup E/n\le\sqrt{C^2+2C}-C<1$.

The result covers every pair of stabiliser bases. It also covers
experiments that discard some of the basis outcome information by local
processing, by data processing applied to both the target and a local
model for the full answers. It does not settle the unrestricted problem.

## Proof

All logarithms are base two. The product of the two uniform answer
marginals is local and gives divergence $n-\log K_{xy}$ on each pair.
Thus $E\le n-k$. More generally the first inequality in (1) only
requires a bound $K_{xy}$ on the number of nonzero entries per row
and column. Flatness is where we infer $k\le n-E$.

### 1. A shared reference basis

For any fixed basis $w$, the players share a uniform index $c$ in it.
At setting $x$ Alice draws $a$ with probabilities
$|\langle x_a,w_c\rangle|^2$ and Bob does the corresponding thing at
$y$, independently given $c$. This gives a local model
$$
Q^w_{xy}(a,b)=d^{-1}\sum_c
|\langle x_a,w_c\rangle\langle w_c,y_b\rangle|^2 .
$$
If each $x_a$ has support at most $L$ in basis $w$, the identity
resolution and Cauchy–Schwarz give $P_{xy}\le L Q^w_{xy}$ pointwise.
The same argument uses $y$ in place of $x$. Thus the divergence is at
most $\log L$. There is no requirement that $(x,w)$ or $(y,w)$ occurs
in the experiment.

### 2. Choosing the same reference locally

Fix a pair of settings. The two sides have distributions $p$ and $q$
on references, computed from their own settings alone. Suppose
$p\ll q$. They share independent unit-rate exponential variables $R_w$,
one per reference, independent of all settings, and choose the
minimisers of $R_w/p_w$ and $R_w/q_w$, taking zero denominators as
infinite. For $p_w>0$ the probability that both choose $w$ is
$$
m_w=\int_0^\infty e^{-r}
\prod_{v\ne w}\exp\!\left[-r\max\{p_v/p_w,q_v/q_w\}\right]dr
=\frac{1}{\sum_v\max\{p_v/p_w,q_v/q_w\}}
\ge\frac{1}{1/p_w+1/q_w}.
$$
Use additional independent shared uniforms for the reference indices
in step 1. Even on a mismatch each player gives an answer using their
own chosen reference. Thus the resulting local law $Q$ dominates
$\sum_w m_w Q^w$ pointwise. The log-sum inequality, comparing against
$\sum_w p_w P=P$, gives
$$
D(P\Vert Q)\le\sum_w p_w D(P\Vert Q^w)
+\sum_{w:p_w>0}p_w\log(p_w/m_w).
$$
The last sum is at most
$$
D(p\Vert q)+\sum_{w:p_w>0}p_w\log(1+q_w/p_w)
\le D(p\Vert q)+1
$$
by Jensen's inequality. The use of $p$ to split the target is only for
the comparison. The shared random variables in the model are independent
of the settings.

### 3. Walk backwards from a test edge

Start $Z_0=W$ on the lower-entropy side with its marginal law. Walk
alternately to the other side using the two conditionals of the setting
law. Each edge $(Z_t,Z_{t+1})$ has the original law, possibly with sides
reversed. Vertices with zero marginal weight can be omitted.

For a fixed $t\ge0$, apply step 2 to the actual test edge with
$$
p=\mathcal L(W\mid Z_t),\qquad
q=\mathcal L(W\mid Z_{t+1}).
$$
These are local prescriptions because the two sides know $t$ and their
own vertices. The Markov property gives
$\mathcal L(W\mid Z_t,Z_{t+1})=p$, hence $p\ll q$ on every supported
edge. The average penalty beyond the one bit is
$$
\mathbb E D(p\Vert q)
=I(W;Z_t\mid Z_{t+1})=I(W;Z_t)-I(W;Z_{t+1}).
$$

Along any path from $W$ to $Z_t$, the change of basis is the product of
the changes on the edges. Each row of the product has support at most
$\prod_{j=0}^{t-1}K_{Z_j Z_{j+1}}$, by taking a union of supports at
each multiplication. For a reversed edge use the adjoint change of
basis. At $t=0$ this product is one. Thus the first divergence in step 2,
averaged with weights $p$ and then over the test edge, is at most
$\sum_{j=0}^{t-1}\mathbb E\log K_{Z_j Z_{j+1}}=tk$. The path enters
only in bounding the divergence, so nobody has to know the intermediate
vertices.

For **each** $t$ we have exhibited a local model, hence
$$
E\le tk+1+I(W;Z_t)-I(W;Z_{t+1}).
$$
Sum from $t=0$ to $T-1$. The information terms telescope to at most
$H(W)=h$, proving (1). For (2) sum the positive terms
$E-1-t(n-E)$ over nonnegative integers $t$. Their sum is at least
the area under the positive part of this decreasing line on the
nonnegative real axis. If $E=n>1$, (1) already contradicts finite $h$.

## Why stabiliser measurements qualify

For each maximal commuting Pauli group modulo phases, choose Hermitian
representatives $P$ and label a joint eigenstate by its signs $s(P)$.
Its projector is $d^{-1}\sum_P s(P)P$, by Pauli orthogonality and the
joint eigenvalue equations. The trace of two such projectors is
$d^{-1}\sum_{P\in L\cap L'}s(P)s'(P)$, using the same representatives
on the intersection. The ratio of the two sign rules is a character
there, since the Pauli multiplication signs cancel. The sum is zero
unless the character is trivial, when it is $|L\cap L'|$. Complex
conjugation preserves the stabiliser class. Therefore
$K_{xy}=d/|L_x\cap L_y|$ works. This includes all choices of distributions
on the bases in the [Pauli agreement games](../../price-of-conspiracy/PROOF.md).

## What remains open

For a non-flat transition, Shannon entropy may be small despite full
support. A proof based on deleting small entries must control the
accumulated error in products of the resulting matrices. Small average
squared error alone does not give a dimension-independent operator norm
bound on a truncated matrix. Equation (1) with the actual support sizes
then gives little information. Can a different measure of spread replace
support size in step 3 for arbitrary bases or general measurements?
