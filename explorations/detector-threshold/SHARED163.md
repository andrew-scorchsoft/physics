# A finite shared scan restores the quadratic sample rate

D163 · 28 December 2026 · [Plan](PLAN163.md) · [Five-setting obstruction](FIVE163.md) · [Prior work](PRIOR163.md)

**PROVED within the finite G21 model.** Consider [the two weak profiles](COST134.md) at $T=X=\rho=1$, with known $0<a\le1$. Use identical ordinary pulses and the same point sample for **2,402** scalar readings in two tilted scans. Almost every choice of shifts in the intervals below works. A bounded function of this vector distinguishes the profiles with $\Theta(a^{-2})$ independent samples at 95% success. With a fresh sample per scalar, even these poses require $\Omega(a^{-4})$ readings. [The original five](FIVE163.md) still require $\Omega(a^{-4})$ groups even when shared.

This is an existence result for measurement design. It uses real numbers at extraordinary precision and very rare pairs of points. It provides neither a useful budget nor a solution with just two scalar readings. The last section explains what survives quantisation.

## 1. Two scans of the same field

Centre coordinates at $(t,x,y,z)=(2,2,0,0)$ and denote centred time by $s$. Write $r=(x-2,z)$ using laboratory $x$. Take $b=1/6,1/5$ and
$$
 n=(1,b)/\sqrt{1+b^2},\qquad u=(-b,1)/\sqrt{1+b^2}.
$$
The two unit cubes at a given setting have centres $(s,r,y)=(\pm2,(m,0)\pm2n,0)$ and axes time, $n,u,y$. Take 1,201 shifts $m$ in each open interval $J_b$ of radius $10^{-180}$ about $b/5$. These are ordinary rigid spatial poses. No endpoint data, chain counts or variable gains are supplied to the observer.

Use one Poisson process with intensity $1+a g_p$ for $p=37,50$ where
$$
 g_p=s(1-s^2)^p(z^2-y^2)\mathbf1_{|s|\le1}.
$$
Use the box $|s|\le5/2,\ |x-2|\le4,\ |y|,|z|\le3$. Every hull fits. For local axial coordinate $l$ the causal inequalities give $|l-s|\le1$. Each local transverse extent is at most $5/2$ by [FINITE134 §2](FINITE134.md). For $|s|\le3/2$ this gives $|l|\le5/2$ and after rotation $|z|\le(5/2)(1+b)/\sqrt{1+b^2}<3$, $|x-2|<4$. For $|s|>3/2$ we have $|l|\le7/2$ and each transverse coordinate is bounded by $3/2$ since the nearer end is within one time unit. Thus $|z|\le1.5+3.5b$ and $|x-2|\le3.5+1.5b+0.041<4$. On the entire box $|g_p|\le9(74/75)^{37}/\sqrt{75}<0.64$. Outside it the field can be cut off. All endpoints are homogeneous. The pulse slab $|s|\le1$ has volume 576.

For **one** pose, central inversion of space and time about its midpoint fixes the reading and negates $g_p$ on its hull. The sign-mixture argument in [FIVE163](FIVE163.md) applies to fresh draws with $Q\le576$, also for adaptive choices by iterating the conditional second moment. Without mixing, the raw likelihood has second moment at most $\exp(576a^2)$ per box. Thus the same distance argument gives $N\ge\log(1+0.9^2)/(576a^2)$ even with the whole box. We next prove the upper rate.

## 2. What a scalar scan determines

Write $P(v)=\exp[-\log^2(1/4-v^2)]$ on $|v|<1/2$, zero otherwise. The [ordinary pulse](../finite-detectors/FIXED.md) is the product of four copies. On a shift interval with fixed endpoint membership, every source $i$ and receiver $j$ contribute to the [reading](../smearing-limit/PROOF.md) a constant times
$$
 P(n\cdot r_i+2-n_xm)P(n\cdot r_j-2-n_xm)
 P(u\cdot r_i-u_xm)P(u\cdot r_j-u_xm).                    \tag{1}
$$
The constant is the product of two positive time-and-$y$ weights, the fixed positive normalisation and the signed sum of chain weights between these points. That sum depends only on the open diamond and is rational by the [six-layer coefficients](../smearing-limit/MEAN.md) at unit smearing. Drop zero terms. All factors are positive on the interval. Write each as $P(c(m-d))$ with positive slope $c=|n_x|$ or $|u_x|$. Within each term the right boundaries $d+1/(2c)$ are distinct almost surely, by absolute continuity. Distinct pairs give distinct products almost surely.

**Independence of the products as functions.** For a fixed tilt consider distinct multisets of factors of the same length with distinct right boundaries within each multiset. On a common open interval of positivity the products are linearly independent. Induct on length, starting with constants. Continue a linear relation to the earliest right boundary $B$. Terms not ending there are analytic through it, and their sum vanishes to all orders because the other terms are flat there. Hence that sum vanishes locally. Group the ending terms by slope of the ending factor. Each group is that factor times an analytic germ. For $v=B-m\downarrow0$ the ending factor is $\exp[-\log^2(cv(1-cv))]$. The ratio for the two slopes is asymptotic to a nonzero constant times $v^{\pm2\log(1/b)}$, with exponent nonintegral ($3<2\log 5,2\log 6<4$). It cannot be the ratio of two nonzero analytic germs. Each residual sum therefore vanishes, and induction after removing the common factor kills its coefficients. Repeat with the surviving terms.

**Finite sampling.** We use [Sontag’s generic sampling principle](FINAL163.md) and include the argument to make the countable discrete choices explicit. Restrict to at most 200 endpoints per tilt. For each discrete choice of source and receiver counts and rational chain matrix there are at most 600 real parameters, two projected coordinates and a positive weight per endpoint. There are countably many such families. For almost every tuple of 1,201 shifts the sampled values determine the entire nonzero product list and signed coefficients within this class.

Indeed, compare two lists giving distinct functions. Their difference $D$ is analytic on the interval, with at most 1,200 real parameters between the lists. At any colliding sample tuple let $k_i\ge1$ be the finite multiplicity of each zero. For fixed multiplicities impose $\partial_m^{k_i-1}D(m_i)=0$. The Jacobian in the sample coordinates is diagonal and nonsingular. Locally the tuples lie on a smooth graph over at most 1,200 parameters. The projection to the 1,201 sample coordinates has measure zero (cover compact chart pieces by small cubes and use the Lipschitz bound). Countably many charts suffice by second countability, then take the countable union over multiplicities and families. The independence just proved identifies the lists from identical functions.

The decoder can be measurable. Require strict membership on the closed shift interval, distinct right boundaries within terms and distinct nonzero products after sorting. The allowed finite parameter sets are countable unions of compact sets, by bounding coordinates and separating strict inequalities from equality. On each compact piece the evaluation map is continuous, and so is the sorted product list after splitting by the finitely many orderings. The list is constant on evaluation fibres, hence continuous on the compact image. Use the earliest piece containing the data, returning the empty list off all images. Boundary coincidences in the true configuration have probability zero.

**Matching the tilts.** Each product gives the two unordered pairs of arguments in (1) at $m=0$ and hence the projected midpoint $(r_i+r_j)/2$. Distinct physical endpoint pairs have distinct midpoints almost surely. Match terms by that midpoint. If the true projected separation is $d=r_j-r_i$, the possible reconstructions at one tilt are
$$
 4n+E(d-4n)
$$
where $E$ flips either or both signs in the $n,u$ basis, or neither. The two bases share no axis. Different linear parts can coincide only on null affine sets of $d$. The common choice $-I$ gives different offsets $8n$. Only $I$ survives almost surely. This recovers both projected endpoints of each common nonzero term and its sign. Discard ambiguous matches and cap the number counted below at 10,000. These operations involve only the scalar vector.


[Continue to the signed test, error control and what remains open](SIGN163.md).
