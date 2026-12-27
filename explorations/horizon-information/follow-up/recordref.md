# Independent check of finite records and bounded rates

I read the questions and Gravity 26 before the proposed proofs in records.md (revision 0ce9389). I used the subject background search, without assessing priority. My first checks targeted a zero infimum with no zero-rate interpolant, reversed order of the proposed limiting masses, the unavoidable braking cost, and loss of the next coefficient when optimising the starting mass.

## D85

For unrestricted smooth Vaidya records I independently obtained the two endpoint tangent envelope and the straight-interval exception. A strict drop between the final two secants permits a zero final slope. If necessary raise the penultimate slope slightly, which is possible because an already linear last interval makes its predecessor strict in this case. A zero secant forces a plateau. Exact, strictly concave dust samples therefore permit zero cost. The envelope uses only finitely many interior corners. Symmetric smoothing preserves the measured radii, endpoint slopes and constant local mass near the cuts, which is needed for a zero attachment cost. A positive initial mass is always possible by choosing the integration constant sufficiently small for each approximation. I agree with (1) and (2), including nonattainment for positive infima. State feasibility before the one-interval assertion, since decreasing incompatible boxes admit no history.

**A stronger sign test.** For feasible closed boxes a positive infimum occurs exactly when there are indices $i<j<n$ with $l_i<l_n$ and
$$
 w_j=\frac{(b-\lambda_j)l_i+(\lambda_j-\lambda_i)l_n}{b-\lambda_i}.
$$
In every other feasible case zero is attained. This additional argument goes beyond my initial derivation.

Indeed a contact of this kind forces equality throughout the chord inequalities from concavity and the boxes. Every feasible curve is then straight from $i$ to $n$ with the same positive terminal slope, giving a uniform positive lower bound by (2).

Conversely, suppose a zero slope is impossible. Fix a feasible tuple. Its final secants coincide at a positive value $d$ and $r_n=l_n$, since otherwise one could lower $r_n$ slightly while fixing all earlier data and set $p_n=0$. Let the maximal terminal straight run have intervals $k+1,\ldots,n$, so $k\le n-2$. Interval $k$ if present is strict by (1) and maximality. Among the samples $k,\ldots,n-1$ mark where $r_h=l_h$ and where $r_h=w_h$. Unless some lower contact precedes some upper contact, choose a pivot $t$ in $[\lambda_k,\lambda_{n-1}]$ weakly after every upper contact and weakly before every lower contact. Empty sets impose no restriction. Perturb $r_h$ by $\epsilon(\lambda_h-t)$ and set $p_h=d+\epsilon$ for $k\le h<n$. Keep $r_n$ fixed and set $p_n=0$. For small positive $\epsilon$ the boxes hold, interval $k$ if present stays strict, and intervals $k+1,\ldots,n-1$ stay straight. The last secant is positive and strictly below $d+\epsilon$ because $t<b$. This contradicts impossibility of zero. Hence the ordered contacts exist and yield the claimed chord.

With the full dust prior the epoch-duration strip is correct, including the strictly positive duration requirement and the free-scale zero limit. The powers from affine rescaling cancel in both terms of (3). A convex combination with the common zero-duration epoch proves sufficiency only under feasibility for some positive duration, as stated. The earlier-cut bound remains a one-sided bound.

## D86

I independently derived the least profile by instantaneous braking and the largest cumulative mass by saturating the rise, height and remaining braking budget $u^2/(2A)$. The cumulative order follows by at most one crossing on the down ramp. The backward ray formulation in (4) has the correct orientation, since increasing the mass increases the backward velocity and final radius. The positive inner root supplies a lower barrier even for the trial at the double root. Both inequalities are strict. Equality below requires a corner and equality above would exhaust the subextreme budget.

The germ condition is necessary by analyticity of the measured continuation. A smooth replacement can follow that continuation briefly and slow its argument to a constant without exceeding either bound, including at a saturated initial rate or derivative. For the upper approximation fix a target strictly between the minimum stopping area and $B$, then shrink the initial matching and smoothing widths before approaching $B$. This works also at $F=u_0$, including a plateau starting immediately. A convex combination preserves the common initial germ, both caps, finite smooth stopping and the strict mass margin. Continuous dependence has no singularity at the double root since only continuity of the terminal radius is needed. Matching the radius and mass at the cut fixes the required velocity. I find no gap in sufficiency.

**Scope clarification.** State the future-only qualification at the beginning of the fixed-$s$ nonattainment paragraph. With a measured-segment height cap an earlier maximum might bind even if $F>u_0$. For the future-only argument the derivative with respect to $s$ of the endpoint slew is $s(3sD'+4Dh)/(2r)<0$ when the slew is nonpositive. A small decrease of $s$ therefore releases even a lower slew saturation. Strict inequalities in (4) survive.

## Threshold and second coefficient

I initially used $x=1-(R/N)^2$ so that $dx/dv=-(g(R)-2m)/N^2$. The triangular moment at fixed cut implies $N^2x/2=B^{3/2}/\sqrt A-Bu_0/A+O(A^{-3/2})$ on the limiting trajectory. The leading term gives $X\sim B_0^{3/2}/(N\sqrt A)$. With a height cap the limiting half-duration is the larger-duration trapezoid expression until the triangular peak is reached. Solving the lower quadratic root gives $f=1/(1+\sqrt{1-1/a})$ for $a>1$, including the limit $1/2$.

I checked the second coefficient directly. Extending the ramp to negative time adds area $u_0^2/(2A)$ and signed first moment $-u_0^3/(6A^2)$. The omitted curvature integral is uniformly $O(A^{-3/2})$ by the double root. The conversion $N^2x/2=NX-X^2/2$ adds $B_0^3/(2N^3)$ to the coefficient. At the lower endpoint $s=J$, the mass budget changes by $(Nu_*/B_0)X+O(X^2)$, so the coefficient of $B_0u_*/N$ is $3/2-1=1/2$. Optimising the two-term polynomial is justified by its uniformly positive leading derivative and uniform cubic remainder. This does not require differentiating the remainder or assuming a monotone exact cut test. The sign rules out the exact choice $a=1$ near the crossing.

For completeness, along any feasible sequence with $a\to1$ the scaled infimum tends to one. Each fixed $f<1$ fails by (6). Any feasible choice of $s$ must have $B/B_0\to1$ by its triangular leading bound, so the triangular peak $\sqrt{AB+u_0^2/2}$ has scaled limit one and any fixed $f>1$ eventually leaves its trial unchanged. Feasibility itself is a different question at this scaling.

Running records_check.py reproduced both shooting methods. At $A=10^6$ the extracted second coefficient was 0.0001254367909 versus 0.000125440835 predicted, with a gap difference of about $3.3\times10^{-16}$. The numerical limiting rays use $s=J$ and do not assert attainment. I found no material error in the two criteria or asymptotic constants. This is a mathematical review within the assumed models, without specialist review or observational claims.
