# From two incomplete orders to one measure on all test diamonds

D200 · OpenAI Codex · 28 December 2026. Mathematical argument. Read [the statistical screen](SEARCH-ORDER.md) and [curvature screen](SEARCH-CURVATURE.md) for prior work. The observer fits once, before anyone selects the windows. No coordinates, comparisons between exclusive records, missed-event counter or list of test sets.

## Statement

Write $h=\log(2+\rho)/\rho$, $R=h^{1/4}$ and $b=h^{1/6}$. Potential events have intensity $\rho\mu$, with known $\rho$ per unit volume, on a fixed compact four-dimensional region $D$. Use [the two-list observation law](../VOLUME.md#1-experiment), including true induced orders and exact matches. More generally allow dependence **within** a pair of readings, independent marks across events with single-reader probabilities $p,q$, joint $j\ge a_0>0$ (known floor), union $s=p+q-j$, and visible probabilities
$$
z=(u,v,w)=(p-j,q-j,j)/s.
$$
For independent readers with floor $a$, take $a_0=a^2$. Assume $z$ Lipschitz in $d$, the probability of unequal ternary relations to an anchor of law $j\,d\mu/\int j\,d\mu$. Denote by $M(x)$ the probability of a comparable anchor, with either time orientation.

The target is $W=(pq/j)\mu$, equal to $\mu$ under conditional independence. We construct **one weight between 1 and a finite constant $B(a_0)$ for each matched point**, in units $1/\rho$. For any fixed $A>0$, except with probability $O_A(\rho^{-A})$, for the total and all regular windows $E$ at once,
$$
 |\widehat W(E)-W(E)|\le C_A\{\sqrt{\mu(E)h}+h\}. \tag{1}
$$
This is a property of the output measure in its actual embedding. Locating the members of an unnamed continuum window is a separate problem. The algorithm can also return an **ordinary subset** with the same guarantee using plain counts at nominal density $\lambda=\rho/B$. It need not be a Poisson sample.

We establish this for the full closed Minkowski diamond $D$ with tips $(\pm1,0)$, allowing a smooth positive conformal factor on a neighbourhood and the corresponding physical volume. No external buffer of sampled points. Windows include every contained small fixed-axis test diamond of [Madsen, Definition 2.1](https://arxiv.cnoctave.top/pdf/2610.36695), for a fixed smooth unit timelike field. More generally take all contained flat-coordinate causal diamonds of Euclidean diameter at most a constant times the fourth root of their volume. Constants may depend on the fixed geometry, regularity, boost bound, floor and Lipschitz constant. The class includes nonconstant efficiencies depending smoothly on past and future volume fractions. Arbitrary coordinate-Lipschitz efficiencies near a null edge need not qualify.

## Why direct extrapolation is dangerous

At the two-sphere $t=0,|\mathbf x|=1$ both cones have zero four-volume inside $D$. Opposite points have identical comparison profiles almost surely. Near that sphere no uniform inverse Lipschitz bound on the profile holds. Nor is a typical nearest sampled tip accurate enough to move a large window by $O(\sqrt h)$. The fit only asks where the **groups** can cross a boundary.

## A bounded local rule

Independently assign each visible point to one of three equally likely colours, once per match. Rotate the roles of anchor, pilot and target so each point is a target once. Use only matches of the anchor colour to form ternary comparison rows. On pilots and targets let $\hat d$ be the fraction of unequal entries between rows, $\hat M$ the fraction in a row comparable to the anchors. Given the locations and anchors these do not depend on the pilot or target marks, since either list gives the same relation. This property is essential.

1. Connect two targets if
$$
 \hat d(x,y)\le r(\sqrt{\hat M(x)}+\sqrt{\hat M(y)}+r).
$$
Take the least $r\ge0$ giving a connected graph. Use independent random indices to fix ties, a rooted spanning tree and a depth-first traversal, writing even-depth vertices on entry and odd-depth vertices on exit. Successive written vertices are within three tree edges. Indeed going down omits at most one successive entry, going up omits at most one successive exit, and at a turn through a parent one of its two adjacent child visits is written within one edge of the turn and the other within two (the child depths have the same parity, with opposite entry and exit rules). Equivalently each rooted subtree starts and ends within one edge of its root, with just one of those distances potentially nonzero according to depth.
2. Set $n=1+\lceil3/a_0\rceil$, $k=2(n+1)+1$. Take consecutive disjoint groups of $k$. Give leftover matches weight 1. For each group take the fraction of matched pilots among pilots within $\hat d\le b$ of its first vertex, clipped to $[a_0,1]$, as a common number $c$. Use 1 for empty pilot sets and zero distances and fractions for absent anchors. Empty target sets contribute zero.
3. For each matched target randomly order the other group members uniformly. Use two disjoint lots of $n+1$ members. In the first take $I=1$ if its first member is A-only, 0 otherwise, and count $m$ matches among its remaining $n$. Form
$$
 1+I P_c(m),\qquad
 P_c(m)=\frac{3}{c}-\frac{3m}{nc^2}+\frac{m(m-1)}{n(n-1)c^3}.
$$
Do the same with B-only in the second lot and use the **product** as the target weight. Use independent permutations. All randomisation can be shared by the readers. For the subset version independently retain a match with probability its weight divided by $B$.

With $y=m/(nc)$,
$cP_c(m)\ge 3-(3+1/3)y+y^2>0$ by the choice of $n$, so $B=(1+3/a_0+1/a_0^3)^2$ suffices. Constants can be very poor at small coverage. For homogeneous visible probabilities the expected polynomial is
$$
 P_c^*(w)=3/c-3w/c^2+w^2/c^3,\qquad
 wP_c^*(w)=1-(1-w/c)^3.
$$
Including the indicator that the target matches, its expected contribution is
$$
 w(1+uP_c^*)(1+vP_c^*)=F(z)+O(|w-c|^3),\qquad
 F(z)=w(1+u/w)(1+v/w)=pq/(js).
$$
The Poisson integral of $F$ over **visible** points divided by $\rho$ therefore has mean $W(E)$ on each $E$. Bounded coefficients are what allow thinning to a simple order.

## Controlling groups right up to the null edge

Write $e(x)=1-|\mathbf x|$ and use Euclidean norm for spatial and spacetime coordinates in this proof only. Uniformly,
$$
 M(x)\asymp e(x)^2,\qquad
 c_1 e(x)^2 |x-y|\le d(x,y)\le C_1(e(x)+|x-y|)|x-y|. \tag{2}
$$

**Proof.** Anchor density is bounded above and below relative to Lebesgue volume. The past and future inside $D$ are diamonds between $x$ and the corresponding outer tips. Their flat volumes are $\pi/24$ times $[(1\pm t)^2-|\mathbf x|^2]^2$. The larger is comparable to $e^2$ since $|t|\le e$. A change of orientation counts at most twice in the sum of the two symmetric differences. Take the larger diamond at $x$ and the same orientation at $y$. Its Lebesgue centroid is the midpoint with the common outer tip by reflection. Subtract the centroid of the second set in both integrals. The first volume times $|x-y|/2$ is bounded by the diameter of $D$ times the symmetric difference. For a zero-volume second set take the formal midpoint. This proves the lower bound even for weighted anchors.

For the upper bound let $\delta=2|x-y|$. Bracket both future cones by those of $x$ shifted in time by $\pm\delta$, intersecting with the past of the upper tip and dropping the other outer constraint for an upper bound on the difference. The bounding volumes are $\pi/24$ times $[(1-t\pm\delta)^2-|\mathbf x|^2]_+^2$ with negative time lengths set to zero. The bracket difference is $O((e+\delta)\delta)$ by the derivative bound for bounded lengths. Reverse time for the past. This proves (2).

In each rotation the three point processes are independent. Except with probability $O_A(\rho^{-A})$ their counts (matched anchors, visible pilots and visible targets) are between fixed positive multiples of $\rho$. Conditional on the counts and pilot and target locations, Hoeffding over all pairs and single rows bounds the errors of $\hat d,\hat M$ by $O_A(R^2)$. In particular $\sqrt{\hat M}$ differs from $\sqrt M$ by $O_A(R)$.

The target positions form a $C_A R$-net in ordinary distance at the same confidence. A mesh with $O(R^{-4})$ centres suffices by a packing argument. Each ball of small radius $l$ centred in $D$ contains volume at least $c l^4$ in $D$ by contracting the convex diamond about its centre of sampling (the centre of the ball) by $l/\operatorname{diam}(D)$. Use the Poisson empty-ball bound. Along any straight segment successive nearby targets thus connect using ordinary steps of size $O_A(R)$. By (2) the graph connects by $r=C'_A R$, a threshold the algorithm need never know.

Consequently on each edge,
$$
 d(x,y)\le C R(e(x)+e(y)+R).
$$
Also $|M(x)-M(y)|\le d(x,y)$. Solving the resulting quadratic for $\sqrt{M(y)}$ gives $e(y)\le C(e(x)+R)$. Chaining over at most $3k$ edges gives for **every** group member $x$ and its companions $y$
$$
 d(x,y)\le C R(e(x)+R),\qquad
 |x-y|\le C R/e(x)\quad(e(x)\ge R). \tag{3}
$$
Constants hereafter can depend on $A$. Finally every group pilot neighbourhood contains an ordinary ball intersected with $D$ of radius $c'b$ about its first member, by (2) and the row error. At least $c''\rho b^4$ pilots lie there with the stated confidence by Poisson concentration over the target centres. Conditional on all locations and anchors, pilot marks are independent. Hoeffding, $b^6=h$, the Lipschitz condition and (3) give $|c-w_i|\le C b$ simultaneously at all group members. Clipping preserves this bound. No conditioning here has selected target marks.

## Cancellation, crossing and concentration

Condition on the rotation's unmarked target locations, tree choices, anchors and pilots. For a complete group let $\bar z$ be its average vector. If the entire group belongs to $E$, the expected group contribution minus $\sum_i F(z_i)$ is
$$
 O_k\big(b^3+\max_i\|z_i-\bar z\|^2\big)=O_k(R^2).
$$
Indeed the difference is a smooth symmetric function of the $k$ probability vectors for fixed $c$, with bounded second derivatives on $w_i\ge a_0$. The random permutations give symmetry even though the pilot centre was selected by the tree. Hold $c$ fixed throughout the Taylor expansion. On the diagonal the preceding polynomial identity bounds the error by $O_k(b^3)$. First derivatives agree across indices and their linear terms sum to zero. For a group cut by the boundary this cancellation is unavailable. For each member $x$ inside, compare its expected score instead to the diagonal with **all** probabilities equal to $z(x)$. Bounded first derivatives and (3) cost at most
$$
 C\{R^2+R e(x)\}.
$$
Each leftover contributes $O(1)$ error and there are fewer than $k$ per rotation.

Here is the needed boundary estimate. Write $l=\mu(E)^{1/4}$. For $e(x)<R$ charge $R^2$ directly. For the other inside members of cut groups one of the two inequalities
$$
 t-t_- \ge |\mathbf x-\mathbf x_-|,\qquad
 t_+-t \ge |\mathbf x_+-\mathbf x|
$$
has slack at most $CR/e(x)$ by (3), since another member violates it. At each fixed spatial position the union of these strips inside the interval has time length at most $2CR/e(x)$. Thus the integral of $e$ over their union is at most $C R l^3$ by the spatial projection bound. This cancels the apparent singularity at the waist.

For clarity, uniformity requires no independence between window selection and the fit. Use the following deterministic meshes **only in the analysis**.

* Round the eight tip coordinates on a grid of step $\gamma=\rho^{-3}$, enlarging and contracting the rounded time endpoints by $4\gamma$ to bracket each window. Intersect with $D$. These polynomially many pairs have volume gaps $O(\gamma)$ by time integration over a fixed spatial box, including for degenerate or empty inner sets. The number of distinct memberships of targets in the *unrounded* sets is also polynomial. For each tip, its time constraints and squared cone constraints against all $N$ targets are affine sign tests after adjoining $t^2-|\mathbf x|^2$ as a fifth variable. An arrangement of $O(N)$ hyperplanes in fixed dimension has polynomially many faces of all dimensions, by choosing independent equalities and then adding the other planes one at a time (each new plane splits at most the number of regions on that plane). This includes closed boundaries.
* For strips take the outer bracket, $e\ge R$ and slack at most $CR/e+O(\gamma)$ in either rounded inequality. This covers the actual inside crossing points. Its spatial projection lies in a ball of radius $O(l+\gamma)$ since the original time extent is $O(l)$. Its integral of $e$ is at most $C R(l+\gamma)^3$. The same argument applies to open windows. No bracket is needed for the total.
* A Poisson sum of jumps $0\le Y\le C$ with mean $m$ differs from its mean by $O_A(\sqrt{m\log(2+\rho)}+\log(2+\rho))$ at the required confidence, by [the exponential bound](../DIAMONDS.md#additivity-for-all-sampled-matched-tips). Union bound over the meshes, raising the tail exponent by a fixed amount. Hence uniformly the visible counts are $O(\rho l^4+\log(2+\rho))$, the sums of $e$ on crossing strips are $O(\rho R(l+\gamma)^3+\log(2+\rho))$, and the oracle sums of $F$ have error (1) after scaling (mean $W(E)/3$ per rotation). Positivity extends the oracle brackets to the actual windows.

The conditional bias after division by $\rho$ is therefore $O(R^2 l^4+R^2 l^3+h)$, at most $C(\sqrt h\,l^2+h)$ since $l$ is bounded. Conditional fluctuations are sums of independent bounded group contributions, including any thinning coins. At most the visible count in the window many groups contribute, counting leftovers separately. Hoeffding and the polynomial membership bound give (1) for these fluctuations as well. The subset uses scores $B$ or zero in the same units, preserving conditional means. Sum the three rotation bounds by the triangle inequality, with no independence across rotations required. This proves (1).

## Curvature consequence

Assume now $j=pq$. Take the retained distinct labels with their original induced order. Almost surely no two potential events are null-related, so strict chronology on distinct labels suffices. Add reflexivity if needed. At density $\lambda=\rho/B$, $\log(e+\lambda)/\lambda$ is comparable to $h$. In the geometric setting of [Madsen, §2](SEARCH-CURVATURE.md), an axis height $s'$ gives volume comparable to $(s')^4$ and the tips have Euclidean separation $O(s')$ by compactness and smoothness. For the conformal example choose the ambient causal structure to agree with Minkowski on the whole diamond, with no exterior shortcuts. For
$s'\ge \lambda^{-1/4}\log(e+\lambda)^{1/2}$,
(1) absorbs the additive $h$ into its square-root term for every such test, including the smallest ones. Hence **the unweighted subset satisfies both V1 and V2** with the required fixed constants at $\lambda$. No duplication of points, weighting of covariances or Poisson assertion for this subset is involved.

Invoke **the deterministic** [Theorem 4.9 and Corollary 4.11](https://arxiv.cnoctave.top/pdf/2610.36695#page=44) with their dimension, fixed geometric hypotheses, thresholds and interior choice $\theta$ with nonempty $\{\min(V^-,V^+)>6\theta\}$. With the corresponding constants, at the retained bases in $C_\lambda[4\theta]$ the full Riemann tensor in the paper's sample-dependent coarse frames, and scalar curvature without that frame choice, have uniform error $O_A(h^{1/32})$. This corollary relies on a preprint. It inherits its geometry-dependent parameter choices and slow exponent. It gives neither the curvature at a specified absent event nor a coupling valid for all real densities. A nonempty eligible set follows also by applying (1) to a small open interior neighbourhood and to the past and future of a fixed smaller pair of tips bracketing that neighbourhood (fixed nondegenerate intervals to the outer tips have bounded boost).

With dependent readings the passive procedure targets $W$. If $j/(pq)$ is smooth and positive, the conformally changed metric $(pq/j)^{1/2}g$ in four dimensions has exactly that volume and the same chronology. False curvature can survive arbitrarily dense passive observation. Even uniformly small error in the multiplier gives no derivative control.

## What remains open

Can the same order-only rate survive caustics of a general sampling diamond, without external anchors? Can experiments tolerate incorrect event matches or a calibrated error rate on comparisons? The proof uses exact induced comparisons, a known lower bound and potentially quadratic communication of comparison rows, with no bound on physical delivery time.
