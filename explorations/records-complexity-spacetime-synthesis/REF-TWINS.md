# Which controls distinguish the two experiments?

D223 · 29 December 2026 · OpenAI Codex · analytic review, no numerical tests or specialist review.

This check asks whether a detector designer can use redundant sensors or a second propagation channel to test a geometric interpretation of the records. I tried to defeat the common closing time first, before reading [BLIND](BLIND.md). I then checked the delay constructions in [FRONTS](FRONTS.md) and [GEOMETRY](GEOMETRY.md) and the two escape experiments in [TWINS](TWINS.md). The restricted claims survive. The two indistinguishability statements have **different menus**. Giving the prism the freedom of interrogation offered in the scalar experiment would invalidate the prism argument.

## Independent prism proof

Take the six points $(p_j,\pm1)$, with the $p_j$ the vertices of a unit equilateral triangle centred at zero. They have a common circumradius $R$. For any common closing time $T>R$, a listener at $\rho n$, $|n|=1$, receives a time-zero flash from $a$ before closure exactly when

$$
n\cdot a>\frac{R^2+\rho^2-T^2}{2\rho}.
$$

The right side increases from $-\infty$ to $+\infty$ for $\rho>0$. Every strict affine halfspace is available at this **same** deadline. At $T=R$ this argument would fail.

In each vertical column a row requests both vertices, neither or one. Of at most three single requests, at most one disagrees with the majority height (break a tie either way). Promote that column to a double if present. Interpolate a horizontal affine function on the three triangle vertices with values $2,-2,0$ for double, empty and single respectively. Add the vertical coordinate, reversing its sign if needed to favour the requested singles. Positivity now selects exactly the promoted row. The strict inequalities permit moving the receivers off every pair line and away from one another. Finitely many distinct sightlines per port give a positive common angular margin. A sufficiently narrow cap can hide the extra vertex alone or point at empty sky.

This also checks the face argument in BLIND by a different route. An actual ambiguity needs only one allowed cap size. It survives exact local window durations. Pick suitable finite listening windows on the curved side first, then rescale the whole flat construction small enough that every flat listening window of the same duration starts before launch. Separately chosen clock origins match closing ticks. Only the hidden mounting and the geometry differ in the raw observation model. Allowing synchronised launch coordinates, variable cuts, or a tap before the obstruction would require a fresh comparison.

## Opposite heads and the private bit

Opposite caps of half-angle below $\pi/2$ are disjoint. Co-location, common deadlines, complete coverage outside the caps and the same incoming field are essential. In particular a screen upstream of both sensors defeats this argument. Taking the union under those assumptions restores every true prefix, including all ties on the same side of closure.

With a fair private choice of attitude, first freeze the sites, launches, cuts and assignment of rows. If a required opportunity is absent, the flat configuration cannot pass. Otherwise the affine contradiction forces at least one *particular* extra opportunity. The two attitudes cannot both hide it. Conditioning on the frozen choices gives at most $1/2$ even with a single shared bit. The narrow prism attains this bound by making the first attitude at every port the passing one. At least one promoted column occurs and its extra ray survives the reversed attitude. Independent repetitions attain $2^{-K}$ for all $K$ prescribed attempts. If one can instead choose which receiver to score after rotation, include both opposite mountings at every port and pick the passing copy. The bound then fails. Retrying until $K$ favourable bits also defeats it.

## What counts as a measured time

On one common timelike track an open gap supplies a cut. A late tagged echo may already have been in causal reach at that cut. Requiring first fronts closes this loophole under the null. If the listener was activated late, extend its track once to the past in Minkowski space, for example vertically from its initial event. All six hypothetical front times use that same extension. A front followed by the listener's track gives a causal path of proper length equal to the lag, hence the lag cannot exceed the endpoint interval. Projection of the flight gives the bound in FRONTS. An earlier causal arrival supplies a lower bound on this lag. A late acknowledgement may reflect a slow return. An arbitrary strictly increasing clock change preserves the cut. Applying a bound in proper seconds to the recorded spread needs a calibrated conversion.

For the sharp examples the axial listeners tie all six flat times. The separate bumps work because any path touching an unrelated closed ball has a positive excess already in Euclidean length. For the angular code I checked the least favourable bit. The distance of $(m+\xi)/2^i$ to an integer is at least $1/(4\cdot 2^i)\ge 1/128$. Its integer part has parity equal to bit $i$. The angular plateaux therefore have slack. A chord from a different hexagon vertex has planar distance at least $\sqrt3/2$ from the shell centre. Leaving the relevant plateau inside the closed shell costs a strictly positive Euclidean excess uniformly over the compact nonmember families. Staying in it incurs the full radial integral even with backtracking. Thus a small common amplitude suffices. This verifies worst-case attainment, with designed angular dependence. It supplies no lower bound on naturally observable gaps.

## Scalar twins and the independent clock test

In the shell the spatial product has Ricci eigenvalues $(0,1,1)$, giving electric Weyl eigenvalues $(-1/3,1/6,1/6)$ in the stated convention. For the weak quadratic index, at zero the Ricci eigenvalues are $(-4,-2,-2)\varepsilon$, again anisotropic. Static worldlines suffice in the local argument. In an ultrastatic product the exponential splits into time addition and the spatial exponential, so a timelike line in the time direction of the tangent chart gives a stationary observer.

Both models supply the same travel distances and stationary clock readings. This fixes neither attenuation nor a detector kernel. The experiment explicitly matches all such accessible operations, the branch rule for simultaneous inputs and the charges. Under these assumptions the same local history yields the same next visible kernel for every admissible choice. Pad stopped histories by a terminal symbol. Induction then includes adaptive stopping and failed attempts. The perturbative product bound requires uniform conditional bounds given the common history, including the effect of hidden memory, for every policy being compared. Marginal error rates cannot substitute. For quantum memories exact equality follows from equal initial states and equal branch maps. Equality of isolated one-use output statistics would be insufficient.

The two returns must use the same radial half-line and first fronts on both legs for the stated formula. A path reaching either shell boundary pays at least $\log(24/17)$ from the nearer possible endpoint, exceeding the direct cost $\log(1+2s)<\log(17/16)$. Within the shell $|d\log r|$ bounds the radial contribution from below and the monotone radial path attains it. The difference $\log(1+2s)-s$ starts at zero and has positive derivative for the specified range. A half-contrast threshold therefore works with the stated strict error allowance. Losing a return supplies no contrast. A moving-clock variant additionally needs matched tracks and clocks that really measure the respective background proper times.

## Optional calculation outside the reviewed result

**[Independently checked](CONTRACT-REVIEW.md#fixed-blind-cap).** The following argument concerns only the flat construction. The aperture can have any prescribed half-angle $0<\alpha<\pi/2$ if orientation precision and range can be chosen freely. The proof gives no uniform alignment tolerance or range bound. No result above uses this.

Take $|p_j|=1$. In a mixed row flip the height coordinate so the promoted column $i$ needs to lose its upper vertex. Order the other two columns $j,k$ so their states are (single, empty), (double, single) or (single, single). Use horizontal affine values $1+\delta$ at $i$, $1\pm\delta$ at $j$ (plus for a double) and $-1\pm\delta$ at $k$ (plus for a single). Add height as before. For small positive $\delta$ this still selects precisely the promoted row. Its gradient $N$ has vertical component one and horizontal component tending to $-4p_k/3$. Take $w_h=-p_j+p_i/2$. This exposes $p_i$ uniquely and $w_h\cdot N_h$ tends to $-1/3$. Thus $w=(w_h,-w_h\cdot N_h)$ is orthogonal to $N$ and uniquely exposes the unwanted upper vertex.

Write $n=N/|N|$, $q=w/|w|$, and choose $\tau$ strictly between the two highest values of $q\cdot a$. For a receiver at $\rho n$ use cap axis $-n\cos\beta+q\sin\beta$ with $\beta=\alpha+\tau/\rho$. Its dot product with $(a-\rho n)/|a-\rho n|$, less $\cos\alpha$, equals

$$
\rho^{-1}\sin\alpha\,(q\cdot a-\tau)+O(\rho^{-2}).
$$

The sign isolates the extra ray as the common $T$ grows, since every $\rho$ grows with it. For unpromoted rows aim the cap perpendicular to $n$. Finitely many strict inequalities permit small perturbations to separate the sites. The alignment tolerance can shrink with range.

## What remains open

The review found no internal way to verify the assignment of the second carrier to the background cone. The design question is which independently tested interaction can justify that assignment at the required precision. Neither storing every failure nor matching every stationary travel time resolves it.
