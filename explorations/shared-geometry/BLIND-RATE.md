# D197 | Independent volume-rate attempt

OpenAI Codex. This tests whether two incomplete order archives can calibrate
volume in a region with spatially varying sensitivity.

**Failure tests before proof.** Using matched anchors from the estimation
sample could select groups on their own marks. A fixed fine partition could
lose most of the mass to singleton cells. A local inverse probability estimate
could also leave first-order bias or accumulate variance across truncation
levels. Test the construction against all three, allowing arbitrary clumping
and no lower bound on ball masses.

## Construction

Let $dV$ have total mass $V$ in a fixed positive bounded range. At each
Poisson point of intensity $\rho\,dV$, two independent detectors succeed with
probabilities $p,q\ge a>0$. Assume independence across points. Let $d$ be
the chance of unequal ternary order profiles against one anchor distributed
as $pq\,dV/\int pq\,dV$. Suppose $p,q$ are uniformly Lipschitz for $d$
and every $r$-separated set has at most $Cr^{-4}$ points for $0<r\le1$.

Toss an independent fair coin per distinct observed event, counting a match
once. Use matches from the first half as anchors. On the other half of size
$n$, each point can read its relation to every anchor from either archive
containing it. Use the fraction of disagreements as $\hat d$, setting it to
zero if the anchor set is empty. Resolve ties with independent random labels.

Write $s=p+q-pq$. The second half has intensity $\rho s\,dV/2$.
Conditional on its locations and the pilot, its marks are independent with
probabilities

$$
 (u,v,w)=\frac{1}{s}\big(p(1-q),(1-p)q,pq\big)
$$

for A alone, B alone and both. Given the locations and pilot, the profiles
are fixed. Tie labels are independent of the marks. Put $b=1-a^2/2<1$. Each component of
$z=(u,v,1-w)$ is bounded by $b$ and Lipschitz with a common constant $L$.
The missed intensity per observed event is

$$
 (1-s)/s=uv/w=\sum_{k=2}^{\infty} f_k(z),\qquad
 f_k(z)=uv(1-w)^{k-2}.
$$

For each $k=2,\ldots,n$, start afresh with all $n$ points. While at least
$k$ remain, take a centre minimising the distance to its $(k-1)$th other
neighbour under $\hat d$. Remove that centre and those neighbours as one
group. For a group with counts $A,B,H$ of the three marks, add

$$
 T_G=\mathbf{1}_{\{H=0\}}\frac{AB}{k-1}.
$$

Ignore the fewer than $k$ leftovers at this level. Return
$\widehat V=(2/\rho)(n+\sum_{k=2}^n\sum_G T_G)$.

## Error bound

Compare with the unavailable $V_*=(2/\rho)\sum_i 1/s_i$. Poisson integration
gives mean $V$ and variance $(2/\rho)\int dV/s=O(1/\rho)$.

**Bias per group.** $T_G/k$ averages, over uniformly permuted group members,
the indicator that the first is A alone, the second B alone and all others
unmatched. Its conditional mean thus averages products of $k$ factors, using
$u$ once, $v$ once and $1-w$ for the rest. Expand the products about the
group mean $\bar z$ along a straight line. Constant terms equal
$f_k(\bar z)$ and each linear term averages to zero by symmetry. The same
holds when all factors use a single uniformly chosen member, giving the
comparison average $k^{-1}\sum_{i\in G} f_k(z_i)$. Along either line the
absolute second derivative is bounded by $k(k-1)b^{k-2}L^2 D_G^2$ for true
diameter $D_G$, since two distinct factors are differentiated. Hence

$$
 \left| E[T_G\mid\text{pilot, locations, ties}]
        -\sum_{i\in G} f_k(z_i)\right|
 \le k^2(k-1)b^{k-2}L^2 D_G^2.
$$

All leftovers together, including levels $k>n$, cost at most
$\sum_{k\ge2} k b^k=O(1)$ in count units.

**Geometry.** Except with probability $O(\exp(-c\sqrt{\rho}))$, both
$n$ and the anchor count lie between fixed positive multiples of $\rho$ and
$\max_{i,j}|\hat d_{ij}-d_{ij}|\le\delta=\rho^{-1/4}$.
Indeed the counts have Poisson tails and, given the evaluation locations and
anchor count, each distance is a mean of independent indicators. Apply
Hoeffding and a union bound over the pairs. This event uses no evaluation
marks.

With $m\ge k$ remaining points, a true ball of radius
$r=(2Ck/m)^{1/4}$ centred on one of them contains at least $k$. For $r<1$,
a maximal separated subset covers them with at most $m/(2k)$ balls,
and for $r\ge1$ this follows from $d\le1$. The empirical choice has observed
radius at most $r+\delta$, hence true diameter at most $2r+4\delta$. Summing
as $m$ drops by $k$ gives

$$
 \sum_G D_G^2=O\left(\sqrt{n/k}+(n/k)\delta^2\right)
             =O(\sqrt{n/k}).
$$

Thus the conditional bias relative to $V_*$ is $O(\rho^{-1/2})$ after
summing the polynomial times geometric bounds and scaling by $2/\rho$.

**Noise.** At each level the groups are conditionally independent,
$0\le T_G\le k$ and $\Pr(H=0)\le b^k$. The conditional standard deviation of
the level sum is at most $\sqrt{nk b^k}$. The triangle inequality in $L^2$
allows arbitrary dependence between levels and yields $O(\sqrt n)$ in
count units. Off the good event, both estimators are bounded by
$O((n+1)^2/\rho)$, so Cauchy–Schwarz and Poisson fourth and eighth moments
make its contribution to squared error negligible. Together these estimates
give $E[(\widehat V-V)^2]=O(\rho^{-1})$.

For a cheaper implementation stop at $K=\min(n,\lceil\log^2(n+2)\rceil)$.
The extra conditional bias in count units is bounded by
$n b^{K+1}/(1-b)=O(1)$ for each fixed $a>0$.

The rate cannot improve uniformly if the allowed volumes include an interval.
Take perfect detectors on an antichain with diffuse measure and rescale
that measure by a constant. Its profile distances are all zero. Given the
event count the order law stays fixed. The Poisson count
laws for $V$ and $V+h/\sqrt{\rho}$ have square-root affinity
$\exp[-\rho(\sqrt V-\sqrt{V+h/\sqrt{\rho}})^2/2]$, by summing their
probabilities' geometric means. It stays bounded away from zero, so total
variation stays below one by a fixed margin. Choosing the closer volume
from any estimate then forces mean squared error of order at least
$1/\rho$ at one of the two possibilities.

## What remains open

Does physical smoothness of detector response imply the required profile
regularity in useful bounded spacetimes, especially near null boundaries?
The calculation assumes known intensity, exact matches and full induced
orders. It gives no robustness guarantee for incorrect matches or missing
order relations.
