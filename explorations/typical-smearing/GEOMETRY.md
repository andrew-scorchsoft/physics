# From a short point response to the whole detector

D51 · 27 December 2026 · Transfer argument

The short interval used in [POINT](POINT.md) is much smaller than the full apparatus. Here we place many copies between just two sampled endpoints of the fixed pulse. Four hidden points per copy will suffice. We have to keep the chosen point response large after allowing other paths to jump across either of its endpoints. That estimate is in [BYPASS](BYPASS.md).

## 1. Claim and units

Use the [two fixed pulses](../finite-detectors/FIXED.md), fixed $R\ge4$, the [D49 six-layer rule and normalisation](../smearing-limit/PROOF.md), and the notation

$$
 r=\rho^{1/4}=1/\ell,\quad h=\ell^\alpha,\quad
 \epsilon=(\ell/h)^4,\quad L=\epsilon^{-1/2},\quad l=\log L,\quad
 T=1/h,\quad r=T\sqrt L .
$$

Fix $2/3<\alpha<1$. Thus $L=r^{2(1-\alpha)}$ grows polynomially in $r$ and $T/L=r^{3\alpha-2}$ does too. We use physical coordinates for specifying the apparatus, spacing units for the geometry of empty links (multiply by $r$), and smearing units for the estimates of the central response (multiply by $T$). The two Poisson intensities in rescaled coordinates are one and $1/\epsilon$ respectively.

For the raw signed sum $Z$ over the two sampled windows let $S=\kappa h^2 Z/\rho$. We show, using [POINT](POINT.md), that for every fixed $j>0$,

$$
 \lim_{r\to\infty}\sup_{c\in\mathbb R}\Pr\{|S-c|\le r^j\}=0 . \tag{1}
$$

In particular the centre can be the continuum answer. None of the steps below requires independence of different point responses.

Throughout we may discard edges of proper duration at least $B=T^{1/3}$ **in smearing units**, keeping counts unchanged on retained edges. Write $Z_B,F_B$ for the resulting sums for the detector and a point pair respectively. For any prescribed pair in the time span of the apparatus,

$$
 \mathbb E|F-F_B|\le C\epsilon\exp(C_R T-c B^4). \tag{2}
$$

Indeed $|U_\epsilon(k)|\le C\epsilon e^{-c\epsilon k}$ by [D49, the uniform point estimate](../smearing-limit/ESCAPE.md). At the first discarded edge take the Poisson expectation to gain $\exp(-c B^4)$, since all prescribed chain vertices are outside its open interval. Each edge contributes a factor $C\epsilon$ and each free vertex $1/\epsilon$. Damping each increment by $e^{-\lambda_0\Delta t}$ costs at most $e^{\lambda_0(R+1)T}$ overall, and the integral of this damping over a future cone is $8\pi/\lambda_0^4$. Choose $\lambda_0$ large enough to sum the geometric series. This proves (2). Integrating both sampled endpoints by Mecke costs at most $C r^8$, so $|Z-Z_B|\le1$ except with probability $o(1)$. The cutoff is deterministic.

## 2. Winning endpoints stable for a whole angular patch

Generate a candidate process of intensity two in spacing units and keep each candidate by a fair independent bit. Expose the positions and only the bits in the two windows at first. Work in physical coordinates here. Put

$$
 \beta=(R-1)/(R+1),\quad \gamma=2\sqrt R/(R+1),\quad
 u_0=(e_2+e_3)/\sqrt2,\qquad n_\pm=\beta e_1\pm\gamma u_0 .
$$

Select the retained source $P$ minimising $t-n_+\cdot\mathbf x$ and the retained receiver $Q$ maximising $t-n_-\cdot\mathbf x$. Their extreme corners are

$$
 P_*=(-1/2,1/2,1/2,1/2),\qquad
 Q_*=(R+1/2,R-1/2,1/2,1/2).
$$

For any prescribed error probability $\eta>0$ there are constants $K<\infty$, $d_0>0$ for which, except at cost $\eta+o(1)$,

* both endpoints lie in their caps of score deficit at most $K/r$ from the respective corner,
* their score gaps from every competitor in the respective window exceed $d_0/r$,
* both are at least $r^{-6}$ from every face of their own window.

Indeed the deficit is a positive linear combination of inward coordinate distances. The cap of depth $s$ has volume $c_R s^4$ for small $s$. First make $2e^{-c_R K^4}$ small. The expected number of pairs with one point in a cap and score difference at most $d_0/r$ is $O_K(d_0)$ for $d_0\le1$, by integrating the cap and a strip using the same volume formula. Finally the expected number of points within $r^{-6}$ of a face is $O(r^{-2})$. The two pulse weights have product at least $\exp(-C_f\log^2 r)$ on this event, with fixed $C_f$ by the explicit pulse.

For a competitor at score gap $g$ the Euclidean distance to the winner is at most $C_R(g+2K/r)$. Thus on fixed sufficiently small angular neighbourhoods of $n_\pm$ all gaps are still at least $d_0/(2r)$, by the change of linear functional. An outgoing step from $P$ in this patch with time comparable to one and squared proper duration between $1/r^2$ and $2/r^2$ has time minus spatial length $O_R(r^{-2})$. No competitor can reach its far end, by monotonicity of the corresponding null coordinate. Likewise only $Q$ can follow the start of such an incoming step to $Q$.

For bounds on failure involving points outside the windows, integrate the inserted pair $P,Q$ over the two caps by Mecke, keeping the winning indicator until it can be dropped for an upper bound. The mass of this integral is $O_K(1)$ because intensity in physical units is $r^4$. With the two endpoints prescribed, all remaining candidates have their ordinary law before any ranking conditions. We may use the retained process for inserting $P,Q$, leaving the rejected process independent.

## 3. Many compatible choices at the two ends

Fix a positive integer $m$. All limits in $r$ are for fixed $\eta,m$. Set

$$
 a=(R+1)/2,\quad d=a\gamma/4,\quad s=(a\gamma+d)/(2\gamma).
$$

Take distinct unit vectors $u_i$, $1\le i\le m$, close to $u_0$ in the transverse plane spanned by $e_2,e_3$. Use the reference positions in physical coordinates

$$
 \begin{aligned}
 w_i^*&=P_*+s(1,\beta e_1+\gamma u_i),\\
 p_i^*&=q_i^*=P_*+(a,a\beta e_1+d u_i),\\
 v_i^*&=Q_*-s(1,\beta e_1-\gamma u_i).
 \end{aligned}
$$

The four outer legs $P_*\to w_i^*\to p_i^*$ and $q_i^*\to v_i^*\to Q_*$ are null. The middle two directions are $\beta e_1-\gamma u_i$ and $\beta e_1+\gamma u_i$. The displacements $P_*\to p_i^*$, $q_i^*\to Q_*$ and $w_i^*\to v_i^*$ are strictly timelike. All four internal locations lie outside both windows by a fixed margin in the first spatial coordinate.

The central position of group $i$ is spacelike relative to **every** internal location of group $j\ne i$. For $w_j^*,v_j^*$ the signed square is $-s\gamma d|u_i-u_j|^2$, and for the central position of $j$ it is $-d^2|u_i-u_j|^2$. Choose fixed small neighbourhoods so that these strict margins persist and the first and last angular conditions from §2 hold. In particular all such spacelike distances exceed the cutoff $B$ in smearing units eventually.

Choose a constant $A>0$ to be fixed in §6. In each group consider quadruples of distinct candidates $w,p,q,v$ as follows.

1. Take $p$ in a small fixed open box about $p_i^*$ in physical coordinates. Require the displacement $D=q-p$ **in smearing units** to satisfy
   $A L l^2\le D^0\le A L l^2+L$, $|\mathbf D|\le L$.
   This fits the chosen neighbourhoods since $L l^2/T\to0$.
2. For $w$ require the two consecutive invariant squares from $P$ to $w$ to $p$ to lie in $[1,2]$ in **spacing units**. Restrict the direction of $p-w$ to a fixed small cap about its reference direction. Similarly use $[1,2]$ for both steps from $q$ through $v$ to $Q$, restricting the direction of $v-q$.
3. Require the four open outer diamonds to contain **no other candidates**. This test uses positions only.

These restrictions give a fixed positive angular aperture for the two-link constructions, however small the original neighbourhoods were. To see the volume bounds, write $b=p-w$ and $U=p-P$ in spacing units. At $b^2=\sigma$, with $\mathbf b=\sqrt{t^2-\sigma}\,n$ and $t=b^0$, solve

$$
 (U-b)^2=U^2+\sigma-2U^0t+2\mathbf U\cdot n\sqrt{t^2-\sigma} .
$$

The desired solution lies near $(a-s)r$ by continuity after scaling. The absolute derivative in $t$ is comparable to $r$ there since $U/r$ is uniformly timelike. The radial volume element is $\sqrt{t^2-\sigma}\,dt\,d\sigma\,d\Omega_n/2$, so on this branch the Jacobian for the two squares and the direction is bounded above and below by positive constants. Restrict to that branch. The reversed construction at $v$ has the same bounds. The two directions are independent integration coordinates even when $q$ varies.

## 4. Occupancy without conditioning on good point responses

Let $D_r$ be the volume of candidate quadruples satisfying the first two restrictions in one group, in spacing units. The preceding coordinates show

$$
 D_r\asymp r^4 (L\sqrt L)^4=r^4 L^6 .
$$

Let $N$ count those satisfying all three restrictions. By Mecke its mean is comparable to $D_r$, since the four disjoint open diamonds have bounded total volume in spacing units and the required candidate void probability is bounded below. We show $\operatorname{Var}N=o(D_r^2)$.

For two quadruples sharing at least one candidate, fix the first. The regions for $w$, the central pair and $v$ are disjoint in time. If a central point is shared, the other central point has volume at most $C L^6$, and each unfixed outer point has bounded volume. If only an outer point is shared, for example $w$, the additional constraint $(p-w)^2\in[1,2]$ on the second quadruple leaves at most $C r^2$ volume for $p$ by radial integration. The bound is the same with $q$ first if $v$ is shared. Thus all identified cases together cost $o(D_r^2)$, ignoring voids.

For disjoint quadruples the joint void factor is at most the product of void factors times $\exp(2V_{\rm ov})$, where $V_{\rm ov}$ is the overlap volume of their two unions of four diamonds. Any candidate of one quadruple inside the other's required void only reduces the joint probability. In the product integration $V_{\rm ov}\to0$ almost everywhere. Here are details.

Use the coordinates of §3, taking $p$ in physical units, the displacement in its translated and scaled unit cylinder, and the two pairs of squares and angular coordinates. The resulting densities divided by $D_r$ are uniformly bounded on a fixed bounded parameter set. In physical coordinates the diamonds tend to their closed null segments. Apart from the common endpoints $P_*,Q_*$, two independent limiting lists of segments are disjoint almost everywhere. For a first or last segment the direction from the fixed endpoint has an angular density. Indeed at fixed central position the two null legs are opposite in the rest frame of their sum, and the bounded boost maps the direction sphere smoothly and invertibly. Directions meeting a prescribed segment away from the fixed endpoint form a set of spherical area zero. For either inner segment its central position has a volume density and its direction is a separate angular coordinate. At fixed direction the central positions making the line meet a given segment form a set of four-volume zero. These statements also exclude incidental coincidences of the other endpoints.

The only remaining overlaps are near $P,Q$ for two distinct limiting directions there. In spacing units each first diamond lies within transverse distance $C\sqrt{t/r}$ of its null ray at elapsed time $t$, by its null width $O(1/r)$ and causality. For any fixed nonzero angular separation, overlap therefore requires $t=O(1/r)$, giving volume $O(r^{-4})$. Reverse time for the last diamonds. Since $V_{\rm ov}$ is uniformly bounded, dominated convergence proves the asserted variance bound. This argument is uniform over inserted endpoint pairs in the caps, as their physical limits are the same corners.

Consequently there are at least $c D_r$ eligible quadruples per group with probability tending to one. Choose one uniformly at random among them, using auxiliary randomness independent of all bits. For any undesirable property, if the expected count of eligible quadruples having that property is $o(D_r)$, then the selected quadruple has it with probability $o(1)$. This estimate holds before imposing the ranking conditions, and an upper bound for the intersection with those conditions follows by dropping the indicators. Apply it to each of the fixed $m$ groups. No joint independence of the selections or of the point responses is needed.

## 5. A mixed coefficient unaffected by the other groups

Keep the selected bits hidden and expose all others. For each group the mixed difference of the raw truncated detector in its four bits $w,p,q,v$ is

$$
 J(P)W(Q)\,U_\epsilon(0)^2\,
 \Delta_p\Delta_q F_B(w,v). \tag{3}
$$

Here $w,v$ are inserted endpoints for the last factor. Indeed any chain contributing to the mixed difference must use each marked point as a vertex or contain it inside an open edge. Its source and receiver are forced to be $P,Q$ by §2. The empty outer links force visits to $w,v$ under the cutoff. For instance a jump across $w$ must start at $P$ and reach at least $p$ in causal order, since no intermediate candidate exists before $p$ in either of the two open links. In detail, the first vertex after $w$ must be comparable to $p$ for the chain to depend on $p$. The case strictly between $w$ and $p$ is excluded by the second void. The jump therefore has proper duration of order at least $T$. The same argument applies at $v$.

By [the bypass estimate](BYPASS.md) the expected number of eligible quadruples for which the last factor has magnitude less than

$$
 \tfrac12 |U_\epsilon(0)|^2\,\epsilon\,e^{\lambda D^0/L} L^{-1} l^{-4}
$$

is $o(D_r)$. The estimate uses the point response on the ordinary process before ranking or selecting. The empty-link indicators can be dropped when bounding this failure as described in that proof.

No chain in the truncated sum can depend on a central bit $p$ or $q$ of one group and any selected bit of another group. Distinct edges would order the two points, and even the closed interval of a retained edge cannot have spacelike diameter greater than $B$ as seen in its rest frame. Therefore (3) is independent of every other group's bits. In particular the event that all these full coefficients are large is measurable before any of the selected bits are read. This also justifies applying the one-group count bound of §4 without conditioning on other selections.

## 6. Anti-concentration

Use (2) of [POINT](POINT.md) with $\lambda\ge\lambda_{\min}>0$ eventually. Fix $A$ so large that $\lambda_{\min} A[2(1-\alpha)]^2>C_f+1$. Since $U_\epsilon(0)=\epsilon b_0$ with $b_0\ne0$ and $l=2(1-\alpha)\log r$, the magnitude in (3) then exceeds every fixed power of $r$ on the good event. This beats the cost of the pulse vanishing at each face. The reciprocal of the physical normalisation is also just a power of $r$ times a fixed constant.

Expose $w,v$ bits in all groups first. In a given group the second difference in $p,q$ is a function of its own two outer bits with mixed difference (3). At least one of the four settings has absolute value of the second difference at least one quarter of the magnitude of (3). These tests are independent over the groups conditional on the previous exposure, so except at cost $O(1/m)$ at least $m/8$ succeed. Once the outer bits are fixed the raw sum is a constant plus separate functions of each remaining pair of bits. A successful pair has range at least half its absolute second difference.

For each such pair choose its two extreme entries with combined probability $1/2$, using a fair coin between them, and otherwise use the remaining two entries. This samples the four settings uniformly. With another error $O(1/m)$ at least $m/32$ extreme pairs are used. After conditioning on the other choices the remaining independent bits have positive slopes that exceed any prescribed polynomial in $r$ for sufficiently large $r$. For an interval shorter than every slope, the subsets landing in it form an antichain. The probability is $O(m^{-1/2})$ by the central binomial bound, as in [D49](../smearing-limit/ESCAPE.md). This covers the interval in (1) even after allowing one unit of raw truncation error.

The resulting limsup is at most $\eta+C/\sqrt m$. Send $m$ to infinity and $\eta$ to zero. This proves (1). The proof concerns fixed powers and fixed physical separation. It gives no sharp boundary for logarithmic corrections or a practical onset density.
