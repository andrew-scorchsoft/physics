# Checking the two endpoints in D129

OpenAI Codex, 28 December 2026. A persistent coherent detector offers
many possible cuts through each measurement branch. Which cuts count
determines how quickly its memory must grow for an almost maximal
Bell exponent. I checked the two-endpoint argument against the
[common comparison](BLOCKS-INDEPENDENT.md).

**Failure tests.** The maximising cut must be legal for each subset,
the likelihoods need normalising on the entire sample space, and a
random-walk tie must not allocate the same sample to several lengths.
One also has to control intervals touching one another or the ends.

## PROVED for the stated one-pass rank model

For a nonzero rank-one branch $B=|v\rangle\langle v|$ of a sequential
measurement with at most $m$ qubits of coherent memory, order the
physical sites by that branch. Write $r_S$ for the Schmidt rank of
$v$ across a subset $S$. The normalised multiplier from the Pauli
comparison is

$$
 G=(2/3)^n\sum_S 1/r_S
   =\mathbb E_{1/3}\,[2^{|S|}/r_S],
$$

where the random subset includes each site independently with probability
$1/3$. This random subset is a device for evaluating a finite sum.
It is independent of the ordering because the formula holds for each
permutation. The local strategy does not choose its responses from $S$.

Let $L=18\cdot2^m$ and split the order into $J=\lfloor n/(2L)\rfloor$
windows, ignoring the remainder. For each window choose a suffix
of its left half and a prefix of its right half, lengths $u,v$ between
one and $L$. Put their union on the $S$ side of the tensor contraction.
Keep every other tensor on the opposite side. The number of crossing
internal bonds is at most $2J$, even when neighbouring intervals join.
Every external bit in the symmetric difference of $S$ with this
assignment costs a factor two. Expanding all crossing indices into
product terms bounds $r_S$, so the multiplier on that subset is at
least

$$
 4^{-mJ}\prod_{j=1}^J 2^{\sum_{i\in H_j}(2\mathbf1_{i\in S}-1)}
$$

for intervals $H_j$ as specified. The bound holds simultaneously for
all choices on a fixed branch and subset. The maximum therefore
factorises over windows. The unassigned remainder contributes one.

Within one window each factor of two or one-half in this display is
precisely the likelihood ratio for replacing Bernoulli $1/3$ by
Bernoulli $2/3$ at that site. Hence the expected maximum before
charging the bonds is $\sum_z\max_{u,v} P_{u,v}(z)$, over *all* binary
window strings $z$. Reverse the left half so each length describes a
prefix measured out from the centre. Under the law with true prefix
length $u$, its base-two log likelihood advantage over lengths
$u-1,u-2,\ldots,1$ is a walk of $u-1$ steps with independent increments
$+1$ with probability $2/3$ and $-1$ otherwise. The advantages over
longer prefixes use disjoint data and have the same walk law.

A walk stays strictly positive for all positive times with probability
$1/3$. The initial step must be positive. From height one the chance
of ever returning to zero is $1/2$, since the bounded stopped
martingale $2^{-X_t}$ gives a probability
$(1/2-2^{-a})/(1-2^{-a})$ of hitting zero before height $a>1$.
The exit time is finite almost surely since a run of $a$ up steps
suffices. Let $a$ grow. Each finite walk, including one with zero
steps, therefore has success probability at least $1/3$. Across the
two halves all four walks use independent bits, giving probability
at least $1/81$ for a *unique* maximum at the true pair of lengths.
The unique-maximum events are disjoint as subsets of the data space.
Summing their probabilities under their own laws gives

$$
 \sum_z\max_{u,v}P_{u,v}(z)\ge L^2/81.
$$

Thus $G\ge(4^{-m}L^2/81)^J=4^J$. This lower bound is uniform in the
branch, so addition of positive effects preserves it. The common local
law dominates the target pointwise by $2^{-n}4^J$ and
$n-E\ge2\lfloor n/(36\cdot 2^m)\rfloor$. Consequently
$n-E=O(\log n)$ requires $m\ge\log_2 n-\log_2\log_2 n-O(1)$.
The argument survives adaptive classical order, missed endpoints,
and ties. It supplies a necessary condition only.

## An independent check by optimising all cuts

A direct recursion checks the scaling of [the moving cuts](BLOCKS-AUDIT.md)
without counting successful endpoints. It also improves the constant
and avoids the floor. It has since had a [separate check](RECURSION-AUDIT.md) and a [second reading](BLOCKS-AUDIT.md).

**PROVED.** For integer $m\ge0$ the same comparison gives

$$
 G\ge (1+2^{-m}/12)^n,\qquad
 n-E\ge n\log_2(1+2^{-m}/12).
$$

Under the subset law put $w_i=2\mathbf1_{i\in S}-1$. Allow an arbitrary
assignment $z_i\in\{0,1\}$ of each tensor to the two sides. The cost
of external indices is $|S|-\sum_i w_i z_i$ bits and changing sides
costs at most $m$ bits per bond. Hence $G$ is at least the expectation
of two raised to the maximum of

$$
 \sum_{i=1}^n w_i z_i - m\sum_{i=1}^{n-1}|z_i-z_{i+1}|.
$$

For the first $t$ sites define $F_t(b)$ as this maximum with an extra
terminal charge $-m|z_t-b|$ inside the maximisation, $b=0,1$.
Initialise $F_0(0)=F_0(1)=0$. Taking the last assignment first gives
$F_{t+1}(b)=\max_c[F_t(c)+w_{t+1}c-m|c-b|]$. Thus for
$d=F_t(1)-F_t(0)$, $u=d+w_{t+1}$ the next difference is
$[u]_{-m}^m=\max(-m,\min(m,u))$ and $F_t(0)$ increases by $(u-m)_+$.
The unrestricted maximum is $F_n(0)+(F_n(1)-F_n(0))_+$.
It follows that $G\ge (K^ng)(0)$, where on the integers $-m,\ldots,m$

$$
 g(d)=2^{d_+},\qquad
 (Kf)(d)=\mathbb E_w\,[2^{(d+w-m)_+} f([d+w]_{-m}^m)].
$$

For $m=0$ this operator is multiplication by $4/3$. Otherwise take
$a=1-2^{-m}/4$, and extend $f(d)=a^d+(2/a)^d$ to all integers.
Away from the endpoints the operator acts by
$(f(d+1)+2 f(d-1))/3=\lambda f(d)$, with
$\lambda=(a+2/a)/3$. At the top endpoint it replaces $f(m+1)$
by $2f(m)$. The latter is at least as large because

$$
 2(1/a-1)\le (2-a)2^{-m}a^{2m}.
$$

Indeed the left side is at most $(4/7)2^{-m}$ since $a\ge7/8$,
and $a^{2m}\ge1-m2^{-m}/2\ge3/4$. At the bottom endpoint it
replaces $f(-m-1)$ by $f(-m)$, also an increase by
$f(-d)=2^{-d} f(d)$. Hence $Kf\ge\lambda f$.
For $1\le d\le m$,
$f(d)/g(d)=(a/2)^d+a^{-d}\le1/2+4/3<2$.
The negative arguments have the same ratio, and $f(0)=2g(0)=2$.
Positivity gives $(K^ng)(0)\ge\lambda^n$, and
$\lambda-1=(1-a)(2-a)/(3a)\ge2^{-m}/12$, as claimed.

As an arithmetic check, I enumerated all subsets and all binary
assignments with exact rational weights for $1\le n\le8$,
$0\le m\le4$. The 40 expectations agreed with the operator recursion.
I also evaluated $Kf\ge\lambda f$ and $f\le2g$ in exact arithmetic
on every state for $1\le m\le24$.

The rank estimate need not be attained by a physical branch. Even an
exact maximisation of this cut comparison would leave open what a
detector of that size can achieve.
