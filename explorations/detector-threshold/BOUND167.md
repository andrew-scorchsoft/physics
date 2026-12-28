# The sign survives private points and all chain counts

D167 · [Geometry and notation](TWO167.md) · [Arithmetic](check_two167.py)

## 3. Expand the covariance at one shared point

Write $S_A,S_B$ for the two ordinary readings. Clip each reading to $[-M,M]$, $M=10^{300}$, after independent Gaussian read noise of standard deviation $0\le\sigma\le1$. Let $f$ be the expected clipped value given the reading. The secant slopes lie in $[0,1]$, and on $|S|\le10^{294}$ they differ from one by at most $10^{-11}$ by Chebyshev for the clipping tails. A slope at coincident values may be set to one. The covariance is unchanged if independent noises are actually drawn instead of averaging them.

Use the Poisson covariance identity of [Last and Penrose, Theorem 20.3](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf#page=224). At $0\le t\le1$ give the two configurations a common process of intensity $t\lambda$ and separate independent processes of intensity $(1-t)\lambda$. With $\Delta_r$ denoting insertion of a point at $r$,
$$
 \operatorname{Cov}(f(S_A),f(S_B))
 =\int_0^1 dt\int dr\,\lambda(r)\,\mathbb E_t[\Delta_r f(S_A)\Delta_r f(S_B)].        \tag{2}
$$
Differentiating the product expectation in $t$ proves this directly. The two single increments from the common insertion cancel those from the two private processes. The endpoints of the interpolation are independence and full sharing.

Only $r$ in both hulls contributes. It lies in neither window. Write each increment as the secant slope $c_i$ times the increment of the reading. The latter is a sum over endpoint pairs enclosing $r$ of $\kappa$ times the pulse weights times the insertion change $D_i$ in the point-to-point chain sum. Here $0.6<\kappa=170737\sqrt6/(8\cdot79403)<1$. Expand the product and integrate over four fixed endpoints. The windows are mutually disjoint, outside the opposite hull, with intensity one. Singling out these points in the Poisson series gives four volume elements and leaves the other processes unchanged. Each fixed endpoint belongs only to its own reading. One can assign common and private labels to the endpoints with probabilities $t,1-t$ and ignore them in the other reading. All slopes still use the complete readings with these points present.

Differentiate (2) in $\theta$ and divide by $a$. After removing the positive factor $\lambda(r)\kappa^2$ and the four pulse weights, the integrand is
$$
 \mathbb E_t[c_A c_B D_A D_B\, L],\qquad
 L=\frac{h(r)}{\lambda(r)}+
 \sum_{j=0}^2\left(\sum_{v\in\Pi_j}\frac{h(v)}{\lambda(v)}
               -\alpha_j\int h\right),\qquad
 (\alpha_0,\alpha_1,\alpha_2)=(t,1-t,1-t).                            \tag{3}
$$
Use the whole box for each residual process $\Pi_j$. The compensators are retained even though their full-box integrals vanish. These identities follow by differentiating the finite-volume exponential series. Every chain is specified by an ordered subset and each edge weight has modulus below 55. Thus exponential moments of the total Poisson count dominate all expansions here, including products and first derivatives.

## 4. A uniform bound for the four fixed endpoints

The target inside (3) is $b_0^4 h(r)/\lambda(r)$ where $b_j$ are [the six-layer weights](../smearing-limit/MEAN.md), zero above five. Indeed $\mathbb E L=h(r)/\lambda(r)$. We bound the error from replacing the product before taking expectations.

**The short legs.** Count the residual Poisson points in the four open legs from the endpoints to $r$, within their corresponding configurations. Count a common point only once if it is used by both. The pooled count $n$ is Poisson with mean below $7\cdot10^{-12}$ by §2. For each pose let $N_i$ count points in the full open diamond before insertion. If $n=0$,
$$
 D_i=b_0^2+b_{N_i+1}-b_{N_i}.
$$
The only chain using $r$ goes straight through it. An old chain can change only if one edge straddles $r$, and all its interior vertices then belong to the short legs. With no leg points this leaves only the direct edge. With $n=1$ the visited contribution per pose is either $b_0^2$ or $b_0(b_1+b_0^2)$, of modulus below 11. The changed old chains cost at most $110(1+b_0)$ in absolute value. Hence $|D_i|<240$. For general $n$, each subset of leg vertices gives at most one chain of each kind, with at most one straddling edge, so
$$
 |D_i|\le(55^2+110)56^n<3200\cdot56^n.
$$
Given $n$ and the positions in those legs, the remaining independent Poisson pieces give $\mathbb E[|L|\mid\text{legs}]\le130+3n$, since $\int|h|<28$, $\sum\alpha_j\le2$, and $|h|/\lambda<3$. Thus the error on $n\ge1$ is below $0.00006$ by summing
$$
 (240^2+2)133m+
 \sum_{j\ge2}(3200^2\,3136^j+2)(130+3j)m^j/j!,\qquad m=7\cdot10^{-12}.    \tag{4}
$$

**The direct edges.** For each pose keep only its diamond outside the other diamond and outside the four legs. The two retained counts are independent of each other and of the pooled count. Each mean exceeds 33, since the intersection is confined to an $x$ strip of width $d$ in the box and each original volume exceeds 33.4. For either specified region the probability of at most five points is bounded by $p=e^{-33}\sum_{j=0}^5 33^j/j!<2\cdot10^{-9}$. A changed direct weight requires this low count. On $n=0$, conditioning also on one or both low counts costs at most $160$ for the conditional mean of $|L|$, by the same estimate with at most ten additional fixed points. With $0\le c_A c_B\le1$, replacing $D_A D_B$ by $b_0^4$ there costs at most
$$
 160(2 b_0^2\cdot110p+110^2p^2)<0.00008.                               \tag{5}
$$

**The slopes.** It remains to replace $c_A c_B$ by one on $n=0$ against $b_0^4$. Under the four-endpoint construction, with probability at least $1-10^{-38}$ both readings before and after insertion have modulus below $10^{294}$. To verify this, the total number of random endpoints in the four windows has mean four and exceeds 200 with probability below $10^{-100}$. For each pose every possible endpoint diamond has volume below 33.6 by maximal time 5 and axial distance at least 3. For a selected pair, excluding the fixed endpoints, the selected points themselves and the inserted point, the count has mean below 34. The expected number of pairs with at least 160 such points is at most $8\Pr\{\mathrm{Pois}(34)\ge160\}$ by singling out the random endpoints, with two choices (fixed or random) at each end of each pose. This is below $10^{-45}$. On the good event each diamond thus has at most 164 interior points even after insertion, and the total magnitude is at most $204^2\cdot55\cdot56^{164}<10^{294}$ per reading. Finally $\mathbb E L^2<200$ from the Poisson variance formula and $\int|h|<28$. Cauchy–Schwarz on the exceptional event and the secant bounds elsewhere give a slope cost below $10^{-8}$.

Combining (1), (4), (5) and the slope error gives
$$
 \mathbb E_t[c_A c_B D_A D_B L]>0.002.                                \tag{6}
$$
Nothing here assumes that an endpoint-conditioned law is reversal symmetric.

## 5. A positive volume and a two-bit consequence

Take each endpoint $10^{-10}$ to $2\cdot10^{-10}$ inside each of the three extreme faces used in §2, with $|z-1|<10^{-10}$. Take the insertion within $10^{-10}$ in each coordinate of $(s_*,0,lA_*-kB_*,1)$. Relative to the touching configuration at $d=0$ the spatial vector from either ideal endpoint to the central insertion shortens in its outward $x$ component by $d/2$. Its outward unit component exceeds 0.7 for both legs. Squaring the length shows a gain of more than $0.3d$ in time slack before the small perturbations, which together cost below $10^{-9}$. Both diamonds contain the insertion. This region has 20-dimensional volume at least $10^{-200}$. Each of the sixteen pulse factors exceeds $10^{-300}$ from its distance to the face and the [pulse formula](../finite-detectors/FIXED.md). Integrating (6), including the positive prefactors, gives
$$
 \partial_\theta\operatorname{Cov}(f(S_A),f(S_B))>10^{-5004}a.          \tag{7}
$$
The estimate is deliberately loose. It applies throughout the stated range of $d$, including a known placement error in that separation.

Integrate the covariance of upper-threshold indicators on the noisy readings over $[-M,M]^2$. This equals the clipped covariance by writing each clipped variable as an integral of indicators minus $M$. Integrate (7) in $\theta$, divide by $a$ and let $a$ decrease to zero. The finite-box likelihood is differentiable in total variation, so we may interchange this limit with bounded threshold integration. Each marginal derivative is zero by reversal. Therefore the derivative contrast for the event that **both bits are one**, averaged over the threshold square, is above $10^{-5605}$. For each specified $d,\sigma$ there exists a fixed threshold pair, independent of $a$, that does at least this well.

An explicit randomised version uses independent uniform thresholds on $[-M,M]$, or equivalently adds independent uniform noise and thresholds at zero. Draw these afresh on every trial. The same lower bound holds for the joint event after averaging over this randomisation. See [prior work on dithering](FINAL167.md). For sufficiently small $a$ the gap is at least $10^{-5606}a$. Comparing joint event frequencies with the midpoint of the two model probabilities and using Hoeffding's inequality gives 95% success on each alternative with $\lceil2\log(20)\,10^{11212}/a^2\rceil$ independent pairs. This is an existence bound. [What the very small overlap costs](NOISE167.md) is a separate question.
