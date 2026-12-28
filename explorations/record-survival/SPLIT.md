# Which populations reach the top of the wave plot?

D176 · OpenAI Codex · Independent calculation from [PATHS.md](PATHS.md).

An interferometer designer choosing path populations at a prescribed bias
needs to know when to change the number of bright paths. Two tests could
defeat a simple rule. A less balanced split might overtake the current
one while both remain possible, and a mixed state could survive the
trace-distance contraction with equality.

## Closed rule · PROVED

Use the notation of [PATHS.md](PATHS.md). Write $q=1/d$, $t=1-q$,
$s=tP$ and $x=tW$. Let $x_*(s)$ denote the maximum $x$ for that bias.
At $s=0$ all split labels represent the uniform population. For $s>0$
put

$$
m=\max\{1,\lfloor(d-1)/2\rfloor\},\qquad
K=\min\{m,\lfloor d(1-s)\rfloor\}.
$$

Use $x_*(s)=\lambda_K(s)$ with one exception. For **even**
$d\ge4$ put

$$
c=\frac{d^2}{2(d^2+d-1)}.
$$

Below $c$ use $k=d/2$ instead. At $s=c$ both $d/2$ and $d/2-1$
win. There are no other ties for positive bias.

### Comparing adjacent splits

For a feasible split let $h_k=k(d-k)$ and let $f_k$ be the monic
quadratic in [PATHS.md](PATHS.md). Multiplying it out gives

$$
h_k f_k(x)=(d-1)s^2-(t-x)G_k(x),\qquad
G_k(x)=h_k(x+q)+(d-2k)s .
$$

At $x=\lambda_k>0$ we have $x<t$ for $s>0$.
Since the smaller root of every feasible $f_j$ is nonpositive,
$k$ wins precisely when $G_k(x)$ is largest at this same $x$.
The endpoint $s=t$ has only the split $k=1$ and gives $x=0$.
For $0<s<t$ the successive differences

$$
G_{j+1}-G_j=(d-2j-1)(x+q)-2s
$$

decrease strictly with $j$. In particular the larger labels beyond
$\lfloor d/2\rfloor$ always lose to a feasible smaller label.

For fixed $k$, $\lambda_k(s)$ decreases strictly up to
$s_k=1-k/d$, where $\lambda_k(s_k)=1-1/k$. Indeed the less biased
population is a strict mixture of the more biased one with the uniform
population. At any fixed $x>0$, strict concavity increases the secular
sum $\sum_i p_i/(p_i+x)$ under this mixing. This increases its root.
The zero root at the extreme point mass follows directly.

For $2\le k\le(d-1)/2$ and $s\le s_k$, evaluate at $x=\lambda_k(s)$.
Then

$$
G_k-G_{k-1}\ge
(d-2k+1)(1-1/k+q)-2s_k
=(d-2k+1)\frac{k-1}{k}-t>0,
$$

since the product is at least one. Thus each such split beats every
smaller label for as long as it is feasible. Feasibility alone now
selects $K$ among $1,\ldots,m$.

In even dimension $d=2n\ge4$, the remaining comparison at
$x=\lambda_n$ is $G_n-G_{n-1}=x+q-2s$. It decreases strictly from
one to $-q$ as $s$ runs from zero to $1/2$. Substitution of
$x+q=2s$ into $h_n f_n(x)=0$ gives
$(d-1)s^2=(1-2s)(d^2/4)2s$, hence $s=c$. This proves the rule.

## Corners and jumps · PROVED

Each open winning branch is analytic, strictly decreasing and strictly
concave. In fact the discriminant of $f_k$ is
$D_k=[1+(d-2k)s/h_k]^2-4(d-1)s^2/h_k$. Twice differentiating the
larger root gives $\lambda_k''(s)=-2(d-1)/(h_kD_k^{3/2})$.

For even $d\ge4$ the switch at $c$ is continuous with an upward change in
slope. Indeed

$$
h_{n-1} f_{n-1}(\lambda_n(s))
=(t-\lambda_n)(\lambda_n+q-2s)
$$

has strictly negative total derivative there. As
$\partial_x f_{n-1}>0$ at the common positive root, implicit
differentiation gives $\lambda_n'(c)<\lambda_{n-1}'(c)$.

More strikingly, at every $s_k=1-k/d$ for $2\le k\le m$,

$$
x_*(s_k^-)=x_*(s_k)=1-1/k
\quad>\quad x_*(s_k^+)=\lambda_{k-1}(s_k).
$$

The strict comparison above still holds at the last feasible point.
These are all the discontinuities. In the normalised plot their
positions are $P_k=(d-k)/(d-1)$. They start at **five paths**,
where $P_2=3/4$, the top is $W=5/8$ and its right limit is
$(3+\sqrt{265})/32\simeq 0.60246$.

For fixed $k$ as $d$ grows, the jump in $W$ tends to $1/[k(k-1)]$.
Indeed the right-hand branch at $s_k$ has
$a=(d-1)/[d(k-1)]$ and $b=1/[d(d-k+1)]$, so that $a\to1/(k-1)$
and $(d-1)ab\to0$. The quadratic then gives the right limit
approaching $1-1/(k-1)$, including zero for $k=2$.
A continuous map of states to scores can have such a boundary.
At the uniform state on $k$ occupied paths, any sufficiently small
change keeps those paths above $q$ and the others below $q$. It
cannot increase the total excess, which already equals $1-kq$.

## States on the boundary · PROVED

**At the maximum for fixed bias**, the states are exactly the pure
states with the winning two levels as populations, up to permutations
and arbitrary phases. At the switch both families occur. At zero
bias the pure states have uniform populations. At maximum bias the
state occupies one path.

For the population claim, strict concavity in the secular equation
forces equality within each group, even if some entries vanish.
For the purity claim work on the positive support of $p$, of size at
least two. Put $v_i=\sqrt{p_i}$, $A=vv^*-\mathrm{diag}(p)$ and
$C_{ij}=\rho_{ij}/\sqrt{p_ip_j}$. Then $C$ is a correlation matrix.
The matrix $A$ is congruent to $\mathbf1\mathbf1^*-I$, so it has
one positive eigenvalue and no zero eigenvalues. Its positive unit
eigenvector $u$ has all coordinates nonzero, since
$u_i\propto\sqrt{p_i}/(p_i+\lambda)$.

The unique maximiser of $\mathrm{tr}(FA)$ over $0\le F\le I$ is
$uu^*$. In the eigenbasis of $A$, equality forces the diagonal of
$F$ to be one on the positive direction and zero elsewhere. Positivity
then fixes every off-diagonal entry. If $\rho$ attains the pure
value, a maximising effect $E$ for $C\circ A$ therefore satisfies
$\overline C\circ E=uu^*$, since the adjoint Schur map takes effects
to effects. In particular $E_{ii}=|u_i|^2$. Hence

$$
|u_i u_j|=|C_{ij}|\,|E_{ij}|
\le |C_{ij}|\,|u_i u_j|.
$$

All $|C_{ij}|$ equal one. Its unit Gram vectors must be collinear,
so $C$ and $\rho$ have rank one. Conversely diagonal phases preserve
the trace norm. Singleton support forces purity directly.

**The full plot** also has its base ($W=0$, exactly diagonal states),
the left edge ($P=0$, exactly uniform diagonals), and a vertical
segment at each jump. Every point on a jump segment can be realised
by a pure state. Start at the uniform population on $k$ paths.
Transfer mass from the last occupied path equally to the other
$k-1$ paths until the last holds $q$. Then spread its $q$ equally
over that path and the $d-k$ empty ones by linear interpolation.
Throughout both stages $s=s_k$. The end population is the optimal
$(k-1)$ split evaluated at $s_k$. Continuity supplies all intermediate
heights. Mixing the upper projector with its diagonal also gives
mixed realisations strictly below the top. Above the right limit on
that wall, every realisation must have exactly $k$ occupied paths,
each strictly above $q$. With fewer than $k$ strict excesses it would
be bounded by the $(k-1)$ branch, while $k$ strict excesses at
$s=s_k$ exhaust the total mass.

### What a point near a jump tells an experimenter

There is an exact implication even away from the wall. For
$2\le k\le m$ and $s_{k+1}<s\le s_k$, a measured
$x>\lambda_{k-1}(s)$ certifies **exactly $k$ populations above
uniform**, with the total on all remaining paths equal to $s_k-s$.
Fewer would contradict the bound for smaller splits, and more would
require $s\le s_{k+1}$. The bright paths therefore carry $kq+s$.
For example, if an uncertainty region lies entirely in this strip
and above the stated curve, its lower bound $s_{\min}$ gives an
upper bound $s_k-s_{\min}$ on total population outside the bright
paths. The two scores cannot identify which paths are bright.

**Checks.** Across 18,889 sample cases in dimensions 2 through 120
the rule agreed with direct maximisation of the root formula within
$10^{-12}$. Direct diagonalisation of the pure off-diagonal matrix
also checked the lower jump heights through dimension 19.
The arguments above supply the all-dimension checks.

**Scope.** This concerns the ideal population bias and wave scores.
It leaves the measurement restriction in [PATHS.md](PATHS.md) open.
