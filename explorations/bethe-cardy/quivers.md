# Q0243 · Testing a quiver one Fourier mode at a time

[Overview](README.md) · [Inverse bounds](inverse.md) · [Source](https://arxiv.org/abs/2612.35637)

How can we check Assumption (A) without inverting ever larger matrices?
For a fixed quiver of special unitary groups, each Fourier mode requires
only a matrix the size of the **number of nodes**. The same matrix occurs
in counting paths in the quiver. This gives a sufficient condition even
when no factorisation of its determinant is known.

## A necessary and sufficient test

Use the anomaly conditions (B.3), either black hole sheet and fixed
potentials strictly inside (B.16). Take finitely many nodes $SU(n_i)$
with $N=\min_i n_i\to\infty$ and bounded $\max_i n_i/N$. Fix the arrows,
charges and flavour potentials as the ranks grow. Allow only adjoints
(loops) and bifundamentals. Each bifundamental must be defining at one end and dual at the other in a consistent choice of coordinates. Orient an arrow $e:i\to j$ so its weights
are differences of coordinates at $i$ and $j$, in that order. Adjoint
zero weights have no effect.

Use $Q,z_e$ from [the inverse calculation](inverse.md). In this region
$z_e=\exp(2\pi i\eta\Delta_e/\omega)$ and both $|z_e|$ and $|Q/z_e|$
are less than one. Define, for integer $m\ne0$,

$$
(M_m)_{ij}=\sum_{e:i\to j} z_e^m .
$$

For $m>0$ set

$$
C_m=(1-Q^m)I-M_m+Q^m M_{-m}^{T},
\qquad B_m=C_m/(1-Q^m).
$$

**Claim.** Assumption (A) holds if and only if $\det C_m\ne0$ for every
$m>0$. In that case, on the nearby branch in Proposition B.1(ii),

$$
\det F'(\delta)=(1+O(e^{-bN}))\prod_{m\ge1}(\det B_m)^2
$$

for some $b>0$. The same formula holds at zero displacement.

**Proof.** Put $D=\operatorname{diag}(n_i)$ and truncate the derivative
in [§1 of the inverse calculation](inverse.md) at $\lfloor N/4\rfloor$.
Each node is a full grid. For a retained frequency the phases on any
one grid sum to zero, so every diagonal sum over neighbours vanishes.
On the vectors with entries $\exp(2\pi i\eta m t_k)$ at each node,
an arrow $i\to j$ contributes $-(n_j/n_i)z_e^m/(1-Q^m)$ in row $i$,
column $j$, and $(n_i/n_j)(Q/z_e)^m/(1-Q^m)$ in the reverse entry.
For a loop the two terms add. The block is therefore $D^{-1}B_mD$.
The opposite frequency gives $D^{-1}B_m^TD$. These modes have zero
mean, are distinct on every grid and exhaust the correction to the
identity in the truncation. The tail has maximum row sum $O(e^{-bN})$
by geometric decay and the bounded node ratios.

If a block is singular, for all sufficiently large $N$ lift a null
vector to that mode and normalise it in the coordinate maximum norm.
The full derivative sends it to a vector of norm $O(e^{-bN})$, excluding
a uniform inverse. Conversely, if every block is invertible, then
$\sum_{m>0}\|B_m^{-1}-I\|_\infty<\infty$ since $B_m-I$ decays
geometrically. The same holds for the transposes. Conjugation costs
at most $\max_i n_i/N$. Fourier extraction averages unit phases, and
reconstruction of a single mode has norm one. Summing the corrections
therefore bounds the truncated inverse uniformly in the required norm.
A Neumann series absorbs the tail.

The residual at zero is exponentially small by (B.22), (B.25) and
(B.26). Its low frequencies vanish by the same grid sums. The Newton
bound $2\kappa\|F(0)\|$ just after (B.39) and the Lipschitz estimate
(B.35) give exponentially small displacement and derivative change.
For the determinant, each retained pair contributes $(\det B_m)^2$.
Restoring the tail and displacement costs $O(N e^{-bN})$ in the log
by the trace series in dimension $O(N)$. Completing the convergent
product costs exponentially little too. Decreasing $b$ absorbs the
factor $N$.

## Why a path count can certify every block

Suppose the arrows have a superpotential $W$ with all monomials of
R-charge two and neutral under flavour, as in (A.3)–(A.5). Their
products of $z_e$ are then all $Q$. Let $A$ be the complex path
algebra modulo the cyclic derivative relations $\partial_e W$.
Make two further assumptions.

1. The standard bimodule complex (6.1) in
   [Eager](https://arxiv.org/abs/1011.1809) is exact, with
   one arrow generator per arrow, one reverse relation per arrow
   and one final generator at each vertex.
2. The dimension of the span in $A$ of paths of length at most $\ell$
   grows at most polynomially in $\ell$.

**Claim.** These hypotheses imply the test above for all the allowed
flavour potentials.

Grade paths by their multiplicative complex weight, the product of their
arrow weights. Relations are homogeneous of weight $Q/z_e$, and the
last generators have weight $Q$. For each $m>0$, let $(H_m)_{ij}$ count
independent paths from $i$ to $j$ in $A$, summing the dimensions of
their weight spaces times the corresponding weight to power $m$.
The sum converges absolutely. Indeed, construct a homogeneous basis
by keeping independent paths in increasing length. At length $\ell$
there are at most polynomially many to keep, each weighted by at most
$(\max_e |z_e|)^{m\ell}$. Each fixed nonzero weight occurs at only
finitely many lengths.

Tensor the exact complex on the left over $A$ with the vertex algebra
(all arrows act by zero). Exactness survives because the complex,
ending at the free left module $A$, splits successively as left modules.
In detail, each bimodule term $A\otimes_S T_k\otimes_S A$ is projective
on the left because the vertex algebra $S$ is semisimple. A constant
relation is excluded by $|Q/z_e|<1$, so the vertex augmentation exists.
The maps preserve the weight grading. Taking alternating dimensions
in each grade and summing gives

$$
I=H_m-M_m H_m+Q^m M_{-m}^T H_m-Q^m H_m=C_m H_m .
$$

Thus $C_m$ has an inverse. This argument works with complex phases
and needs no choice of integral R-charges.

## Checks and scope

For the conifold, let $x_1,x_2$ and $y_1,y_2$ be the two arrows each
way, evaluated at power $m$. With $x_1x_2y_1y_2=Q^m$, direct expansion
gives $\det C_m=\prod_{i,j=1}^2(1-x_i y_j)\ne0$. Compare
[Agarwal, Amariti and Mariotti, §4.2](https://arxiv.org/abs/1304.6733).
For Laufer's unequal ranks the [explicit calculation](inverse.md)
gives $\det C_m=(1-Q^m)^2d_m$. Neither check needs the assumptions
on the path algebra.

The weighted adjacency matrix and the Hilbert series identity have a
long history. See Eager, Theorem 6.2 and (9.1), [Reyes and Rogalski,
Theorems 1.1 and 1.3](https://arxiv.org/abs/1808.10538) for graded
algebras including twists, and [Purkayastha, Qu and Zahabi, (II.7)–(II.8)](https://arxiv.org/abs/2509.12123)
for the toric large-rank index matrix. Here we use the untwisted
resolution and apply the identity to the normalised Bethe derivative.
The anomaly equations alone do not supply the two algebraic hypotheses
in this proof. It remains to extend the block test to quivers with
orthogonal or symplectic nodes. The result does not establish dominance
of any contribution to the full index.
