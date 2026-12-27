# A fixed experiment as the spacing goes to zero

D43 · Proposed corollary of the G13 point estimate · 27 December 2026

The source, receiver, their separation, their duration and both smooth test functions can **all stay fixed**. This removes the large-distance limit from the question of whether averaging restores propagation. The restriction on the rule is essential. Its weight at a given interval count stays fixed as the density increases.

## 1. Claim

Use the full Poisson sprinkling and notation of [the two-window calculation](RECURSIVE.md#1-what-is-measured). Take the unit cubes there, centred at zero and $(R,R e_1)$ in the laboratory frame, with **any fixed** $R\ge4$. Use its nonnegative smooth pulse at both ends. Explicitly, in local coordinates set

$$
f(x)=\prod_{j=0}^3\exp[-\log^2(1/4-x_j^2)]\quad (|x_j|<1/2\text{ for every }j),
$$

and set $f=0$ elsewhere. At a face every derivative tends to zero because $\exp(-\log^2 v)$ decays faster than every power of $v$ as $v\downarrow0$. Both tests are in $C_c^\infty$.

Let $Z$ be the sum of $f(p)f(q)$ times the response from sampled source $p$ to sampled receiver $q_R$, over both windows. The response is the sum over all future chains between those endpoints of the product of edge weights $U(j)$, with $j$ the number of sprinkled points in the open edge interval. Use a **fixed** nonzero real sequence with $|U(j)|\le B b^j$ for $0<b<1$. Then for every fixed $m>0$,

$$
\lim_{\rho\to\infty}\sup_{a\in\mathbb R}\Pr\{|Z-a|\le\rho^m\}=0.
$$

Consequently the corresponding random retarded kernels cannot converge weakly against all smooth tests in probability, or even have tight laws on this one test, under any deterministic overall normalisation with reciprocal at most polynomial in $\rho$. This includes $\rho^{-2}$ for the two volume sums and any additional fixed power of the density. Arbitrary deterministic subtractions are harmless. The claim concerns the distribution of a sampled response. It says nothing against a limit for its expectation, the action of a wave operator on smooth functions, density-dependent weights, or a different propagator.

**Proof inputs.** Work at intensity one by dilation by $r=\rho^{1/4}$. Use [G13 v4, Theorem 10](https://github.com/andrew-scorchsoft/physics/blob/716d0358c47ef3f422e8e5310c556dd3b1977ffa/papers/gravity/gravity-13/noise.tex), in the form

$$
\Pr\{|F_t|\le\exp(0.1 t^{0.01}\log t)\}=O(t^{-0.005})
$$

for point endpoints of proper separation $t$ in an otherwise unconditioned unit process, and the [F.1 edge truncation estimate](../../papers/gravity/gravity-13/typical.tex). The latter bounds expected absolute error at cutoff $L$ by $C\exp(Ct-c L^4)$. Constants below can depend on $R,U$. The proof does not use G13 v5, or require a limiting rate of growth.

## 2. A broken light ray with isolated ends

First work in undilated laboratory coordinates. Write $w=(e_2+e_3)/\sqrt2$ and put

$$
b_1=\frac{R-1}{R+1},\quad b_2=\frac{2\sqrt R}{R+1},\quad
n_\pm=b_1e_1\pm b_2 w .
$$

These are unit directions, with all three components nonzero. Select the source minimising $t-n_+\cdot x$ and the receiver maximising $t-n_-\cdot x$ (translation adds a constant). These are unique almost surely when the windows are populated. The corresponding continuum extrema are the corners

$$
p_*=(-1/2,1/2,1/2,1/2),\qquad
q_*=(R+1/2,R-1/2,1/2,1/2)
$$

in global coordinates. Their proper separation is $2\sqrt R$. The two future null segments from $p_*$ to $(p_*+q_*)/2+(0,\sqrt R\,w)$ to $q_*$ have precisely directions $n_+,n_-$. This choice, rather than projection along the line of sight, exposes a single corner at each end.

Call the inward difference in either score from its corner the deficit $v$. It is a sum of the four inward coordinate distances with strictly positive coefficients $1,b_1,b_2/\sqrt2,b_2/\sqrt2$. Thus the volume with deficit at most $s$ is $c_R s^4$ for all sufficiently small $s$, by the simplex volume formula.

Fix $K>0$. Discard the event that either cap $v\le K/r$ is empty, at cost at most $2\exp(-c_R K^4)$. Integrate over a candidate extreme pair in these caps by two-point Mecke insertion. The total mass of the pair integral is $c_R^2 K^8$, independent of density. The inserted endpoints differ from the corners by $O_K(1/r)$. Require each to win its score by more than $r^{-5/4}$. In the unrestricted inserted process the expected number of competitors within that score distance of either insert is $O_K(r^4 r^{-3}r^{-5/4})=o(1)$. Only this narrow strip is discarded at small cost. We keep the indicator that nobody has a better score in the pair integral. Also discard the event of any sampled endpoint within $r^{-6}$ of any face, of probability $O(r^{-2})$ in the original process. On the remaining event the two pulse weights have product at least $\exp(-C\log^2 r)$.

## 3. Many alternative switches near one bend

Pass to the dilated rest frame of the inserted pair, with duration $T=(2\sqrt R+O_K(1/r))r$. Use the pure boost along the actual pair displacement and keep the spatial axes of the standard boost. It differs by $O_K(1/r)$ from the limiting boost along $e_1$. Set

$$
D=T/2,\quad H=T^{0.34},\quad L=T^{0.26},\quad M=\lceil T^{0.001}\rceil .
$$

At time $D$ centre a box at spatial position $\sqrt{D^2-H^2}\,w$. Its time and $w$ half-widths are $10^{-3} H^2/D$, its two remaining half-widths $10^{-3}H$. Every mark $y$ in the box gives two successive steps with squared durations between $H^2/2$ and $2H^2$ by expansion. In the original laboratory frame the box tends uniformly to the null bend in section 2, outside both windows. Its two step directions differ from $n_+,n_-$ by $O_K(H/T+1/r)$.

**Exclusion.** Only the winning source can causally precede such a mark. For an emitter displacement $d$ from the winner in laboratory coordinates, let $g$ be its score gap. Its Euclidean length is $O_K(g+1/r)$ by the positive deficit coefficients. For the actual unit direction $n$ of the first step,

$$
d^0-n\cdot\mathbf d \ge g-O_K((H/T+1/r)(g+1/r))\ge g/2 .
$$

Here $g>r^{-5/4}$ and $r^{-1}H/T=O(r^{-1.66})$. But the first step itself has time minus spatial length $O_K(H^2/r^2)=O_K(r^{-1.32})=o(g)$. If the alternative emitter preceded $y$, monotonicity of $t-n\cdot x$ would give the opposite inequality. The reversed last step excludes every other receiver in the same way, taking $d$ from a competitor to the winner. Hence a detector term sensitive to a mark, whether as a chain vertex or in an interval count, must have the selected endpoints.

**Selection.** The box has volume $V\asymp H^6/D^2\asymp T^{0.04}$. Superpose background intensity $1-\lambda/2$ and candidates of intensity $\lambda=2M/V$, retaining each candidate with a fair coin. Reveal positions and labels, and the coins outside the box. With probability tending to one there are at least $M$ candidates in the box. The expected number of pairs closer than $2L$ in the two transverse coordinates is $O(M^2(L/H)^2)=o(1)$. Except for these failures all are mutually spacelike at distance greater than $L$ because the time width is $o(L)$. Choose $M$ by position and expose the other coins. No edge of proper time below $L$ can see two selected candidates, even as endpoints. Distinct edges of a chain would order them. Thus the truncated detector is affine in the remaining independent bits.

## 4. Computing the slopes without assuming independence

Use null coordinates along $w$ in the rest frame. In the incoming step the small component of any forward displacement inside that step is $O(H^2/D)$ by monotonicity. The outgoing step interchanges signs. Require that the incoming end near the mark with remaining plus component below $4L$ and the outgoing beginning with minus component below $4L$ contain no points. These are subsets of the open child intervals and exclude the mark itself. The two tip volumes together are $O(L^2(H^2/D)^2)=O(T^{-0.12})$ by integrating the transverse area at most $\pi u^+u^-$. The whole steps exceed the tip threshold.

Any contributing chain bypassing the mark in an interval count would have a jumping edge spanning displacements $u$ before and $v$ after the mark. Its proper time is at least

$$
\sqrt{u^+v^-}-\sqrt{u^-v^+}\ge 4L-O(H^2/D)>L,
$$

by the transverse Cauchy inequality. Discarding edges of proper duration at least $L$ therefore removes every bypass. A visited mark splits a chain into two independent choices of subchain in the algebraic sum. Its slope is exactly

$$
f(p) f(q)\, F_L(p,y) F_L(y,q_R),
$$

where the subscript denotes the cutoff, using the dilated coordinates. Other sampled points are still included in all counts. Without exclusion this identity for the whole detector would fail.

Both tip tests and both child responses are independent of the hidden bits on the separation event, since no other candidate in the box is comparable with the tested one. Bound failures before selection by counting all bad candidates with ordinary independent coins elsewhere. Mecke insertion of a candidate, with the two original endpoints fixed, gives an ordinary unit process in each open child interval. The opposite endpoint lies outside. The cost is at most

$$
C M\big(T^{-0.12}+H^{-0.005}+\exp(CH-cL^4)\big)=o(1)
$$

for a tip failure or a truncated child below $\exp(c_0 H^{0.01}\log H)$ in magnitude, for some $c_0>0$. This follows from the two point estimates in section 1, using $0.001<0.34(0.005)$. The point estimates concern the inserted process **before** ranking or conditioning on window contents. We bound failure intersected with the endpoint restrictions by dropping the latter for these individual tests.

Their log magnitudes are at least $2c_0 H^{0.01}\log H-C\log^2r$ with $H^{0.01}\asymp\rho^{0.00085}$. The resulting slopes exceed $4(\rho^m+1)$ in absolute value eventually, even with the lower bound on the weights in section 2. The endpoint conditions are measurable outside the hidden box. Complement negative bits. The subsets landing in an interval of radius $\rho^m+1$ form an antichain, of probability at most $\binom{M}{\lfloor M/2\rfloor}2^{-M}=o(1)$ uniformly over the centre.

Finally, untruncate. As in [section 3 of the outgoing proof](RECURSIVE.md#3-avoiding-a-conditioning-loss), integrate all other endpoint choices by Mecke and split at visited inserted points. The expected absolute error is at most $C(1+\rho)^2\exp(CT-cL^4)=o(1)$ because $L^4=T^{1.04}$. Integrating the inserted-pair failure bounds at fixed $K$ and then sending $K$ to infinity proves the assertion.

## 5. A control in exactly the same apparatus

The [direct-link calculation](DIRECT.md) also gives a fixed-distance control. For fixed $R\ge4$ the shell substitution gives the continuum integral with **exact** $r_{\rm space}=|Re_1+\mathbf y-\mathbf x|$ in place of the far-field approximation. To see concentration at fixed distance, the four-endpoint covariance argument needs a small modification because the fixed-axis slab bound there need not vanish. Use the following second-moment argument.

Write $N_f$ for the direct sum of $f(p)f(q)$ over links. Then

$$
\frac{N_f}{2\pi\sqrt6\,\rho^{3/2}}
\longrightarrow
\int d^4p\,d^3\mathbf y\,
\frac{f(p)f(p^0+r_{\rm space}-R,\mathbf y)}{4\pi r_{\rm space}}
$$

in mean square. The right side is positive since the pulse interiors overlap in retarded time. In the mean, substitute $z=\sqrt\rho\,s$ exactly as in DIRECT §2. The Jacobian after cancelling the density power tends to $1/(2r_{\rm space})$. Separation bounded below by three gives domination.

In the normalised second moment identical links contribute $O(\rho^{-3/2})$. For three distinct endpoints the two free times cost $O(\rho^{-1})$ together after integrating the joint void probability, bounded by $\exp[-\pi(z_1^2+z_2^2)/48]$ as in DIRECT §3. The three intensity factors cancel the normalisation. For four different endpoints subtract the product of the means and change both receiver times. The same Gaussian times a constant dominates the difference after the density powers cancel. For almost all fixed integration variables the two limiting null segments are disjoint. Indeed, conditional on both spatial endpoint pairs and the first emission time, an intersection would pin the other emission time to the spatial crossing. Collinear spatial lines have measure zero. Each closed diamond approaches its null segment in the sense that every limit point belongs to that segment, by boundedness and closed causality. Thus eventually the diamonds are disjoint and neither pair blocks the other. The difference tends to zero by dominated convergence. This argument also holds along any sequence of separations tending to a fixed value at least four.

The direct rule therefore recovers the fixed-apparatus massless signal while the specified recursive class cannot converge to **any** finite target under the normalisations in §1. The calculation does not assert that every recursion has the correct continuum mean. Nor does it rule out taking a nonlocality length that changes relative to the mean point spacing.

## What remains open

Which density-dependent coefficients allow a recursive inverse to recover this pulse? The proof uses the constants of a single fixed count sequence at every density. In particular it gives no obstruction uniform as a smearing parameter is sent to zero. The very small exponents do not estimate the first density where the effect becomes large.
