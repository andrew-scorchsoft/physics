# Recovering spacetime volume from two incomplete orders

D197 · OpenAI Codex · 28 December 2026. Written proof. No specialist review.

Even if two recorders are independent at each event, pooling their archives biases the answer when both work well in the same places. Can we correct that bias without knowing where *any* event occurred?

**Result.** For fixed positive coverage and Lipschitz efficiencies in the class below, a fixed volume has root mean square error at most $C_*/\sqrt{\rho}$ up to and including profile dimension four. Here $\rho$ is a calibrated intensity per unit physical volume. Even a complete archive cannot uniformly beat this order for the unknown scale family below. Four is a sufficient boundary for this argument. There is no claim that nature selects four dimensions.

## 1. Experiment

Take a finite measure $\mu$ with a measurable strict partial order, with volume $V=\mu(M)$ in a fixed positive bounded interval. A Poisson process of intensity $\rho\mu$ supplies potential events. Given their positions, keep each event independently in A and B with probabilities $p(x),q(x)\in[a,1]$, $a>0$, independently between events. Reveal the two **induced** orders and which entries match. No coordinates, efficiencies, chronological comparison between A-only and B-only points, preferred frame or count of missed events are given. Both readers may restrict to a region they can select by the same rule, e.g. between two common marked tips fixed independently of the sample. The theorem concerns physical volume, not exact recovery of the missing entries.

Write $s=p+q-pq$, $H=\int s\,d\mu$. Among visible points at $x$, the probabilities of A only, B only and both are

$$
u=p(1-q)/s,\qquad v=(1-p)q/s,\qquad w=pq/s.
$$

Here $w\ge a^2$ and $1/s=1+uv/w$. This is the [known conditional capture–recapture identity](PRIOR-COUNTS.md). Pooling would give the large-density volume $\int p\,d\mu\int q\,d\mu/\int pq\,d\mu$, equal to $V$ only for zero spatial covariance under $\mu/V$.

Let $\nu=pq\mu/\int pq\,d\mu$ be the anchor law. Write $R(x,z)$ for the ternary relation before, after or neither. Use the **analysis** pseudometric

$$
d(x,y)=\Pr_{Z\sim\nu}\{R(x,Z)\ne R(y,Z)\}.
$$

Assume that $p,q$ are $L$-Lipschitz in $d$, and every $r$-separated set on a full-measure subset has at most $C r^{-4}$ points for $0<r\le1$. Thus true twins must have identical efficiencies there. It suffices to impose both conditions for the profile under $\mu/V$, since the density ratio is between $a^2$ and $a^{-2}$. A four-dimensional manifold label alone does not imply these conditions.

## 2. Procedure

Independently colour each visible point red or blue with a fair coin, using the same colour for a match. Start with red points as targets and the **blue matches** as anchors. There are $n$ targets, $b$ anchors. For each target compare its relation to every anchor in its own order. Use the fraction $\hat d$ of differing relations between two rows, even if the rows came from different orders. For $b=0$ use all distances zero. No target's own mark enters this distance. Either archive gives the same true relation to every anchor.

For each $m=2,\ldots,n$, start afresh. Take the first remaining target in an independent random permutation and its $m-1$ closest remaining neighbours in $\hat d$, break ties by the same permutation, remove that group and repeat. Discard the final incomplete group for **this** $m$ only. For every complete group $G$ add

$$
Y_G=\frac{N_{10}(G)N_{01}(G)}{m-1}\,{\bf1}\{N_{11}(G)=0\}.
$$

The estimate for one split is $2(n+\sum_{m,G}Y_G)/\rho$. Interchange the colours and average. Truncating at $K\ge2$ adds at most $C_a(1-a^2)^{K-1}$ to the risk bound for $\rho\ge1$ (for $a=1$ use the visible count divided by $\rho$). A growing logarithmic cutoff suffices if $a$ is known. The untruncated algorithm needs no $a,L,C$ or dimension.

The product counts ordered ways to nominate two different points, one A only and one B only. All the others must be unmatched. With constant probabilities its expectation would be $muv(1-w)^{m-2}$. This sums the missing fraction by using a different group size for each term. The hard points are bias when probabilities vary, reusing data across terms, and finding neighbours from incomplete orders.

## 3. Proof

All constants below can depend on the class parameters including the volume bounds. Let $0<\theta=1-a^2<1$. Condition on target positions, anchors and permutation. By Poisson marking and splitting, target marks are independent with probabilities as above. The groups are fixed in this conditioning, even though one needs to know which archive to consult to obtain each row. Write $z_i=(u_i,v_i)$ and $f_m(u,v)=uv(u+v)^{m-2}$. Then

$$
E[Y_G\mid\cdot]=\frac1{m-1}\sum_{i\ne j\in G}u_i v_j\prod_{\ell\in G\setminus\{i,j\}}(u_\ell+v_\ell).
$$

**Cancellation.** The difference between this expression and $\sum_{i\in G}f_m(z_i)$ vanishes on the diagonal, as do all its first derivatives. Indeed, symmetry makes the partial gradients equal there and their sum vanishes by differentiating along the diagonal. Expand from the common mean $\bar z_G$ towards the actual entries. Each factor on the segment lies in $[0,\theta]$, and the derivatives of the factors along the segment are bounded by $C_a L\,\mathrm{diam}_d(G)$ since $s\ge a$. Each product has $m(m-1)$ ordered second derivative terms and there are effectively $m$ products on each side. Taylor's formula gives

$$
\left|E[Y_G\mid\cdot]-\sum_{i\in G} f_m(z_i)\right|
 \le C_a L^2 m^3 \theta^{m-2}\mathrm{diam}_d(G)^2. \tag{1}
$$

**Neighbours.** Put $\Delta=\max_{i,j}|\hat d_{ij}-d_{ij}|$, zero for fewer than two targets. Let $r_G$ be the empirical distance from the group's first point to the last neighbour taken. The true diameter is at most $2(r_G+\Delta)$. For $t>2\Delta$, cover the support by at most $C' t^{-4}$ true balls of radius $t/4$ using a maximal separated set ($t\le1$). Each ball contains at most $m$ first points with $r_G>t$. Otherwise the earliest would have had $m-1$ later ones within empirical distance $t$. Hence
$$
\sum_G\mathrm{diam}_d(G)^2\le C'\left(\frac nm\Delta^2+\sqrt n\right).
\tag{2}
$$
Indeed integrate $2t\min(n/m,C'mt^{-4})$ from zero to infinity (split at $(C'm^2/n)^{1/4}$), adding the trivial small-$t$ cost. This includes arbitrary ties.

For $b>0$, Hoeffding and a union bound give $\Pr(\Delta>t\mid n,b,\text{targets})\le 2n^2\exp(-2bt^2)$ because anchors are iid under $\nu$. Integrating the capped tail yields $(E[\Delta^4\mid n,b])^{1/2}\le C'\log(n+2)/(b+1)$, also valid for $b=0$ by increasing the constant.

**Bias and fluctuations.** Compare the unscaled numerator $n+\sum Y_G$ with the oracle $S=\sum_i 1/s(x_i)$. Since $\sum_{m\ge2} f_m(z_i)=u_iv_i/w_i$, the incomplete groups cost at most $\sum_{m\ge2}m\theta^{m-2}$ in conditional mean, including $m>n$. Equations (1) and (2) and summability of every polynomial times $\theta^m$ bound the remaining conditional bias by $C'(\sqrt n+n\Delta^2)$. Stopping at $K$ additionally costs at most $n\theta^{K-1}/a^2$ in this bound.

For each $m$, different complete groups use disjoint marks and $0\le Y_G\le m$. A nonzero contribution requires no match, with probability at most $\theta^m$. Thus the conditional variance of their sum is at most $nm\theta^m$. Across different $m$ we use the triangle inequality for centred variables in $L^2$, costing at most $\sqrt n\sum_{m\ge2}\sqrt m\,\theta^{m/2}$. No independence across sizes or splits is required.

The counts $n,b$ are independent Poissons with means $\rho H/2,\rho\int pq\,d\mu/2$, both comparable to $\rho$. Thus $\|n\Delta^2\|_2\le C'\log(\rho+2)$. For detail, restrict to $b$ at least half its mean and $n$ at most twice its mean and use the fourth moment bound. On the complement use $\Delta\le1$, the Poisson fourth moment $O(1+\rho^4)$ and exponentially small Poisson tails. Finally the Poisson integral $S$ has mean $\rho V/2$ and variance $(\rho/2)\int 1/s\,d\mu\le\rho V/(2a)$. Combine the bounds after scaling and average the two estimates. This proves the stated root mean square bound. In particular, two reconstructions of the same selected volume from different qualifying pairs have root mean square discrepancy at most the sum of their bounds, even when they share records.

**Lower bound.** Include a fixed ordered region with $p=q=1$ and the volume form scaled so total volumes are $V_0$ and $V_0+c/\sqrt\rho$ within the allowed interval. The conditional orders given the count are identical (in a spacetime use a constant conformal rescaling). Poisson count laws with means $\lambda,\lambda'$ have square-root affinity $\exp[-(\sqrt\lambda-\sqrt{\lambda'})^2/2]$ by summing their series. This stays bounded below, so Cauchy–Schwarz on the sum and difference of the square roots bounds total variation strictly below one. Rounding an estimate to the nearer volume would otherwise distinguish the two with vanishing error if both root mean square errors were $o(\rho^{-1/2})$. More precisely at least one squared risk is at least $c^2(1-\mathrm{TV})/(8\rho)$. This is a worst-case rate result, with no efficiency or optimal-constant claim.

## 4. Are the hypotheses physical?

Two examples for the [frozen test](FREEZE.md) use distinct orders. Work first with normalised physical volume as anchor law. Passing to detected matches changes constants only.

* In the unit null square, moving a point by $(\delta u,\delta v)$ changes its relations only inside two strips of total area at most $|\delta u|+|\delta v|$. Past area minus future area is $u+v-1$, so its variation is at most twice the profile distance. This controls $t=(u+v)/2$ even near opposite corners with very similar profiles.
* In the flat unit time slab with spatial unit three-torus, at fixed anchor spatial position the past and future time thresholds shift by at most $|\delta t|+\mathrm{dist}(\mathbf x,\mathbf x')$, by the reverse triangle inequality. The profile distance is at most twice that quantity by integration. This proves the packing bound by an ordinary four-dimensional grid. Past volume minus future volume has derivative $B(t)+B(1-t)\ge B(1/2)>0$, where $B(r)$ is spatial ball volume on the torus. Its variation is at most twice the profile distance, so any Lipschitz response depending only on time qualifies. Neither algorithm sees time.

A flat Minkowski diamond in dimension at most four with bounded coordinates also has the upper packing estimate by the same time threshold argument (integrate over a bounding spatial box, restrict to the diamond and normalise). For a concrete heterogeneous class on it, use any Lipschitz functions of the fractions of the diamond in the event's past and future. The lower bound above also applies here. On a smooth region where inclusion varies with a coordinate invisible to typical anchors, separate justification is needed.

**Error in a flat clock reading.** For $V=\kappa_d T^d$ and true $V>0$, a nonnegative estimate has $|\hat T/T-1|\le|\hat V/V-1|$ by factoring the difference of powers. The same bound holds for the relative error of the round waist area proportional to $V^{(d-2)/d}$ for $d\ge3$. This does not estimate the shape or replace the moving edge of G37.

**Scope.** The proof assumes correct matches, faithful ternary comparisons and a region fixed before selection. If a calibrated device gives an entire transcript within total variation $\epsilon$ of this law, clip estimates to the allowed volume interval. Bounded squared loss then adds at most $\epsilon(V_{\max}-V_{\min})^2$ to mean squared error. One pairwise error bound cannot simply be used as $\epsilon$. A [separate argument](DIAMONDS.md) covers shrinking intervals with matched tips. There is no general curvature bound here.

