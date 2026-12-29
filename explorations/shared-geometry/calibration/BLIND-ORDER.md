# D200 · Blind attempt at one measure for unseen tips

OpenAI Codex, 28 December 2026. This tests whether observers could calibrate the volume input to a curvature reconstruction even if the testing windows were chosen later. See [the question and search](SEARCH-ORDER.md), [D197](../VOLUME.md) and [its limits](../HANDOVER.md).

**Failure test.** Near the two-sphere where the cones of a sampling diamond meet, directions far apart can have almost indistinguishable profiles. A uniform inverse Lipschitz estimate would fail. Check whether a partition can shrink its *profile* tolerance there enough to cancel the cost of moving mass across a later test boundary. It must use neither coordinates nor the later tests. If it can, the second risk is that a block estimate with small total bias acquires first-order bias or excessive variance when divided among only the matches.

## Statement and scope

**PROVED below, pending independent checks.** Take a fixed four-dimensional flat sampling diamond $D$ and the conditional independent capture experiment in [D197, §§1–2](../VOLUME.md). Assume $a>0$ is supplied and the two efficiencies are Lipschitz in the matched comparison profile $d$. This permits heterogeneous responses, including Lipschitz functions of the past and future volume fractions. Let $\ell=\log(2+\rho)$ and $h=(\ell/\rho)^{1/4}$. From just the orders, matches, $a,\rho$ and randomisation, assign one weight in $[1,C_a]$ to every match. With probability $1-O(\rho^{-2})$, the sum of these weights in $W$, divided by $\rho$, differs from $\mu(W)$ by at most
$$
 C\left(\sqrt{\mu(W)\ell/\rho}+\ell/\rho\right)
$$
simultaneously for $D$ and every contained test diamond $W$ of volume at least $\ell^2/\rho$ with bounded boosts in the rest frame of $D$. The bound on boosts is any fixed constant. This includes every direction of a fixed smooth unit timelike field on the compact diamond. It gives the volume accuracy in [Madsen, Definition 2.1](https://arxiv.cnoctave.top/pdf/2610.36695) for this geometry. Any fixed positive factor in the cutoff works. Coordinates serve only in the proof and evaluation.

The proof also allows physical volume with density bounded above and below relative to flat volume, keeping the same causal order and test shape class. This includes smooth positive conformal rescalings on a neighbourhood of $D$ with compact closure. Small tests from their smooth timelike field still have flat tips of bounded boost by uniform first-order expansion of the exponential map. We make no claim for a general curved sampling diamond.

## The edge and the partition

Work in rest coordinates $(u,\mathbf x)$ with tips $b_-=(-R,0)$ and $b_+=(R,0)$. Let $g(x)=R-|\mathbf x|$, so $|u|\le g(x)$. Let $P(x)$ denote the probability a matched anchor is comparable with $x$. For $x,y\in D$, writing $r=|x-y|$ in the Euclidean norm, we have
$$
 P(x)\asymp g(x)^2,\qquad
 c g(x)^2 r\le d(x,y)\le C r(g(x)+r). \tag{1}
$$

Indeed the flat volumes of the two comparable sets are $\pi/24$ times the squares of $(R\pm u)^2-|\mathbf x|^2$. Both quantities before squaring are $O(g)$, and at least one is at least $Rg$. The anchor density relative to flat volume is bounded above and below. For the lower distance bound consider the larger comparable set at $x$ and the set of the same orientation at $y$. Their flat centroids are the midpoints with the corresponding fixed tip by reflection. If the volumes are $m_x,m_y$ and centroids $c_x,c_y$, integrate $z-c_y$ against the difference of the indicators. The result is $m_x(c_x-c_y)$ and its norm is at most the diameter of $D$ times the symmetric difference volume. A zero-volume set can use the same midpoint convention. The symmetric difference entails profile disagreement. For the upper bound, sandwich the two pasts by pasts with tips $x\pm 2r e_0$, intersected with the future of $b_-$. The difference of these enclosing flat interval volumes is $O(r(g+r))$ by the same volume formula with positive part, using $((R+u)_+^2-|\mathbf x|^2)_+^2$ for the time orientation. The future bound follows by reversal. This proves (1) even though a uniform inverse Lipschitz bound fails at the edge.

Independently colour each visible event red or blue with equal probabilities, sharing the colour of a match. Start with red targets and all blue matches as anchors. Write $\hat d$ for the empirical row disagreement fraction against those anchors, zero if none. Put $m_0=\lceil A_a\ell\rceil$ with $A_a=128/a^2$. If there are too few targets give their matches unit weight. Otherwise proceed as follows.

1. For each target $x$ form the set $S_x$ containing itself and its $m_0-1$ closest targets in $\hat d$. Let $r_x$ be the largest distance to these neighbours.
2. Visit the sets in increasing order of $r_x$, retaining a set whenever disjoint from all retained sets. Each retained set starts a block.
3. For every still unassigned $x$, the rejected $S_x$ met an earlier retained set. Put $x$ in that block, using the earliest such set. Use independent priorities throughout for ties.

The procedure is polynomial in the number of visible events. It uses no estimates of $P$ or $g$. Conditional on the unmarked red positions, blue anchors and priorities, the blocks are fixed because every possible red mark supplies the same comparison row in at least one archive.

With failure probability $O(\rho^{-4})$, target and anchor counts are of order $\rho$ and the empirical distances are uniformly accurate to $O(h^2)$ by Hoeffding and a union over $O(\rho^2)$ pairs. To bound the neighbour radii take a deterministic maximal $B h$-separated net of $D$ in the proof, with fixed $B$ large. Each nearest-centre cell has diameter at most $2Bh$ and contains the intersection with the ball of radius $Bh/3$ at the centre. That intersection has volume at least $c(Bh)^4$ by convexity, scaling the whole diamond towards the centre. The net has $O(h^{-4})$ cells by disjointness. The target intensity is bounded below by a constant times $\rho$, so the Poisson lower tail gives at least $m_0$ points per cell except with probability $O(\rho^{-4})$ on taking $B$ large enough. By (1) and the empirical bounds, the points in the cell containing $x$ imply $r_x\le C h(h+g(x))$.

For $x$ in a block with retained centre $z$, we have $\hat d(x,z)\le r_x+ r_z$ by the intersection rule or direct membership. Thus the triangle inequality through $z$ gives, for every $x,y$ in the block,
$$
 d(x,y)\le C h(h+g(x)+g(y)+g(z)). \tag{2}
$$
Choose $y$ of largest $g$ in that block, so $g(z)\le g(y)$. Since $|P(x)-P(y)|\le d(x,y)$, (1) and (2) give $g(y)^2\le C(g(x)^2+h^2+h g(y))$, hence $g(y)\le C'(g(x)+h)$. Therefore the actual blocks have
$$
 \operatorname{diam}_d G\le C h(g(x)+h)\quad(x\in G),\qquad
 |x-y|\le C h/g(x)\quad(x,y\in G,\ g(x)\ge h). \tag{3}
$$
For the diameter use the triangle inequality through $x$. No inverse bound is required at $g=0$.

## A block correction with bounded sensitivity

Write $s_i=p_i+q_i-p_i q_i$, $z_i=(u_i,v_i)$ for the conditional probabilities of the two single marks and $w_i=1-u_i-v_i\ge a^2$ for the match probability. Then $H_i=1/s_i=1+u_i v_i/w_i$. These parameters are used only in the analysis. For a block of $m$ targets write $U,V,M$ for the two single counts and the match count. Set $b=a^2/2$, $J=\max(M,bm)$ and assign each matched target the weight
$$
 F=\frac{m+UV/(J+1)}{J}. \tag{4}
$$
Thus with enough matches the block total is the [Chapman correction, §2.1.2, equation (2)](https://repository.library.noaa.gov/view/noaa/52288/noaa_52288_DS1.pdf), since $(U+M+1)(V+M+1)/(M+1)-1=m+UV/(M+1)$. Reverse the colours and apply the same construction to the blue targets. Each match receives a weight once.

For red targets condition as in the partition argument. Let $Y_i$ be the weight times the match indicator, $T=\sum_{i\in G}Y_i$ and $D_G=\operatorname{diam}_d G$. We claim
$$
 |\mathbb E T-\sum_{i\in G}H_i|\le C m(D_G^2+e^{-c_a m}),\qquad
 |\mathbb E Y_i-H_i|\le C(D_G+e^{-c_a m}). \tag{5}
$$

For constant $z$ the unclipped total has expectation
$$
 \mathbb E[m+UV/(M+1)]
 =m+m(m-1)uv\int_0^1(1-w+wt)^{m-2}\,dt
 =m+muv[1-(1-w)^{m-1}]/w.
$$
Nominate an ordered pair of single marks and integrate $t^M$ to obtain the integral. On $M<bm$ the total changes by at most $C_a m^2$ from clipping and assigning to matches, and this event has probability at most $e^{-a^2m/8}$. This gives the homogeneous bounds by symmetry.

For varying marks, the expectation of $T$ is multilinear in the separate probability pairs. A derivative in a single coordinate replaces a random mark by the difference between a specified single mark and a match, all other marks still drawn independently. A mixed derivative at distinct sites is therefore an expected double difference. When the remaining $m-2$ sites have at least $bm$ matches, its absolute value is $O_a(1/m)$ since $m+UV/(M+1)$ has second partials $O_a(1/m)$ throughout the convex hull of the four count vectors. The complement has probability $e^{-\Omega_a(m)}$ by the same lower tail for sufficiently large $m$, and the clipped total is bounded by $C_a m$. This proves the $O_a(1/m)$ derivative bound everywhere on the feasible product of simplices. Along the segment from the common block mean $\bar z$ to the actual $z_i$, the linear term for $\mathbb E T$ vanishes by symmetry and $\sum(z_i-\bar z)=0$. The quadratic cost is at most $C_a m\max_i|z_i-\bar z|^2$. The same estimate for $\sum H_i$ follows by bounded second derivatives of $1+uv/(1-u-v)$. This proves the block bound since $|z_i-\bar z|\le C D_G$.

For (4), $1\le F\le C_a$ and changing a single mark changes $F$ by $O_a(1/m)$ by rewriting with $U/m,V/m,J/m$ and $1/m$. Hence for $Y_i$ the derivative cost is bounded by $C_a$ at $i$ and $C_a/m$ elsewhere. Interpolating from the homogeneous law at $\bar z$ now gives the individual bound in (5). The homogeneous calculation allows $c_a=a^2/16$, so the chosen $A_a$ makes all exponential remainders in (5) at most $\rho^{-3}$.

For any fixed test with $k_G$ targets from $G$, changing mark $j\in G$ alters the tested sum by at most $C_a(\mathbf 1_{j\in W}+k_G/m)$. The sum of squared sensitivities over all blocks is at most $C_a' N_W$ where $N_W$ counts red targets in the test. Thus the conditional bounded differences inequality gives deviations at most $C\sqrt{N_W\ell}$ with arbitrarily high polynomial probability by choosing $C$ large. This argument avoids paying for an entire block when the test contains only one of its events.

## Cost of crossing a later boundary

For now test a fixed flat diamond $W$ of proper height $s$ and bounded boost, even if some of it lies outside $D$. Thus all actual tests concern $D\cap W$. Its flat shape is convex with concentric inner and outer ball radii $c s,C s$, and $s$ is bounded above. On (3), a full block in the test contributes conditional bias at most $C m h^2$ by (5). For a partial block, an inside target $x$ and an outside target $y$ have $\operatorname{dist}(x,\partial W)\le |x-y|$. Its individual bias is at most a constant times $\rho^{-3}$ plus a constant times the deterministic envelope
$$
 f_W(x)=\mathbf 1_{D\cap W}(x)\, h(g(x)+h)
 \left(
  \mathbf 1_{g(x)\le B_1\sqrt h}
   +\mathbf 1_{g(x)> B_1\sqrt h,\ g(x)\operatorname{dist}(x,\partial W)\le C_1 h}
 \right)
$$
using (3). Take $C_1$ sufficiently large, then $B_1$ sufficiently large.

**The useful cancellation is geometric.** We have
$$
 \int f_W\,d\mu\le C h^2 s^3. \tag{6}
$$
For the first indicator, $|u|\le g(x)\le B_1\sqrt h$ confines the points to a time strip of volume at most $C\sqrt h\,s^3$, and the integrand is at most $C h^{3/2}$. For the second, integrate on Euclidean rays from the centre of $W$. Let $y$ be the boundary point on the ray, $r_0$ its radius and $t=|x-y|$. Convexity with the inner ball gives $\operatorname{dist}(x,\partial W)\ge t c s/r_0\ge c't$. Thus $t\le C h/g(x)\le g(x)/2$ by our choice of $B_1$. Extending $g=R-|\mathbf x|$ outside $D$ gives $g(y)\asymp g(x)$ by Lipschitz continuity. On any ray contributing here $g(y)>0$, the integrand is at most $C h g(y)$, and the contributing length is at most $C h/g(y)$. The radial Jacobian is at most $C s^3$. Integrating proves (6) with no logarithmic loss.

## Simultaneous probability bound

Here are details to avoid choosing a random test before applying fixed-window inequalities. Use a grid of mesh $\delta=\rho^{-2}$ on a fixed box around $D$. Round each tip to the grid. Shift the rounded lower tip back and upper tip forward by $4\delta$ along the rest time axis for an outer bracket, with the reverse shifts for an inner bracket. The shifts dominate the rounding errors causally. All needed brackets have heights comparable with the original $s$ and uniformly bounded boosts because $\delta=o(s)$, the displacement between the original tips is $O(s)$ and its timelike norm is $s$. The difference of their flat volumes is $O(s^3\delta)$ by the squared-interval formula. Intersect with $D$ for testing, so the physical volume difference is also $O(s^3\delta)$. There are $O(\rho^{16})$ possible pairs of rounded tips. This construction also brackets either convention on null boundaries.

For each deterministic bracket, the red target process has intensity $\rho s_i\,d\mu/2$ with $s_i$ evaluated at location. Its count $N_W$, oracle sum $\sum H_i$ inside, and sum of $f_W$ over all red targets obey simultaneously
$$
 \begin{aligned}
 N_W &\le C(\rho s^4+\ell),\\
 \left|\sum_{i\in W} H_i-\rho\mu(D\cap W)/2\right|&\le C(\sqrt{\rho\ell}\, s^2+\ell),\\
 \sum_i f_W(x_i)&\le C(\rho h^2 s^3+\ell).
 \end{aligned}
$$
Indeed the jumps are bounded and nonnegative, and each variance is at most a constant times its mean. Apply the Poisson Bernstein bound as in [D197](../DIAMONDS.md#additivity-for-all-sampled-matched-tips) at $32\ell$, using (6) for the last line. Take the same union bound for conditional mark deviations above. The aggregate conditional bias is bounded by $C(h^2 N_W+\sum_i f_W(x_i)+N_W\rho^{-3})$, hence by $C(\sqrt{\rho\ell}\,s^2+\ell)$ since $s$ is bounded. The stochastic errors have this order too. For the other colour repeat the proof separately and combine by a union bound. Dependence between the two applications does not matter.

Add the two totals and divide by $\rho$. Positivity sandwiches every contained test between its brackets. Since $s^4\asymp\mu(W)$ for a contained test and $s^3\delta=O(\ell/\rho)$, this proves the assertion including $D$ itself.

## What remains open

The profile regularity of the efficiencies matters. Ordinary coordinate Lipschitz regularity does not imply it near the edge. In a general curved diamond the simple flat centroid and interval-volume bounds in (1) require substitutes. Quantitative bounds on disagreement in terms of a vanishing edge scale, together with regular boundary tubes, would make the argument portable. The proof gives no location oracle for an unseen window and no direct transfer of a curvature theorem requiring raw unit counts.
