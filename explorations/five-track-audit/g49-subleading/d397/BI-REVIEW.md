# D397: hostile independent review of the reduced three-χ and annulus identities

1 January 2027. Fresh OpenAI Dot review of BI-ANALYTIC and ANNULUS-CHAIN. **Pass as identities of the stated reduced forms and matching limiting sections. No physical background-independence theorem follows.** I independently evaluated the separate pair cutoffs and exact line primitives, rather than using either existing check script. There is no specialist sign or worldsheet gluing audit here.

## Separate finite part and shape dependence

Let (x=r(1-t),y=rt), (R(t)=1/\rho(t)). For a single pair separation (kr) ((k=t,1,1-t)), direct radial integration of (2/(kr)^2) with its OWN separation cutoff gives

$$
 \frac{2}{k(t)^2}\log\frac{k(t)R(t)}{\epsilon}\,\mathbf1_{k(t)R(t)\ge\epsilon}.
$$

The sum integrated in (t), less (2[R(0)+R(1)]/\epsilon), is the original NS bulk finite part independently of the differential-form derivation. For the ellipse (x^2+xy+y^2\le1), the two axial chords each have length ((\sqrt{4-3s^2}-s)/2) for (0<s<1); the diagonal chord has length (s) until 1 and then (\sqrt{4-3s^2}) until (2/\sqrt3). Thus the total chord density is exactly (L(s)=\sqrt{4-3s^2}) on the entire support. Integration by parts gives

$$
 \lim_{\epsilon\downarrow0}\left[2\int_\epsilon^{2/\sqrt3}\frac{\sqrt{4-3s^2}}{s^2}ds-\frac4\epsilon\right]=-\pi\sqrt3.
$$

For the triangle (r\le1), by contrast, (L(s)=2-s), giving the extra logarithm (2\log\epsilon). Its finite part with the stated single power counterterm fails; there is no unconditional regulator invariance.

For the admitted axis slopes, boundary pieces of the three independent pair excisions give constants (-1,-1,+2), exactly canceling. The logarithms from the axial segments also cancel the rescaling of the two angular cutoff endpoints. Pulling back the supplied forms gives the stated (1+[t(1-t)]^{-1}+A_i q') integrand of the NS difference, with (q=\log R). The boundary terms at (t=1/2) carry (A_1-A_2=3). Integrating by parts gives the stated K functional. The axial derivatives are individually relevant to regularity of the corresponding NS wall endpoints, not merely a global constraint on their sum: a formal cancellation of two separately divergent wall endpoints would need its own prescription.

## Ramond sign and independent patch test

The radial measure is r dr dt, and the primitive of (r f(kr)) has tail value (B(kr)/k^2), where (B(z)=z(\coth(z/2)-1)-2\log(1-e^{-z})). The P1-to-P2 jump is (-W\,dr/2), directly from the difference of the two supplied one-forms along (x=y); reversing that orientation does not cancel the bulk logarithm. An exact antiderivative of the jump is (-4\log\sinh(r/4)+\log\sinh(r/2)). The logarithmic endpoint coefficient is 3 and the finite residual is (-4\log 2), which cancels the weighted bulk constant (1+4\log2) to leave the 1 in K.

For a patch with weight change \(\Delta w\), the left radial edge (outward orientation of the wedge) runs towards increasing (r); the outer arc runs towards increasing (t); the right edge runs towards decreasing (r); and the inner edge runs towards decreasing (t). Since \(d(-\Delta\alpha)=\Delta F\,r\,dr\wedge dt\), adding the three outer edge integrals of \(\Delta\alpha\) to the changed bulk leaves the inner arc in the increasing-(t) orientation. Splitting the patch at the original diagonal automatically removes the old jump and includes the new joins. A reversed-wall control fails.

The accompanying script uses a new, unequal-axis-radius shape \(\log R=t(1-t)/2+0.31(3t^2-2t^3)+0.4t^2(1-t)^2(2t-1)\), which obeys the two endpoint tangent conditions. It compares the *direct* radial pair finite-part integral and NS wall to the direct Ramond radial primitive plus signed line, and independently moves the weights to (0.17,0.25,0.58) on t in [0.22,0.74] up to r=1.93. It integrates the patch bulk and wall segments at finite delta, comparing just at the end to its flat inner arc. This tests both unequal intercepts and a different patch, not just the original three figures.

## Rational X(p) identity and annulus

I reproduced the rational identity using exact common-denominator cancellation with symbolic independent A,B,C,P. The other three choices of the relative signs fail already at the exact rational fixture (2,3,7,11). This establishes the sign **within those rational representatives**, not the conventions relating an actual ordered PCO/spin/ghost correlator to them. Nothing in the fixed algebra specifies the missing phases of physical diagrams.

For the annulus let (I(s)=\int_{c_R(s)}^M g(s,X)dX). The derivative is (∫ ∂_s g − g(s,c_R)c_R'), making the stated physical pair-wall sign necessary. The independent script uses a g with a nonconstant singular collision profile and an O(s) remainder, and a cutoff with an actual derivative discontinuity; it verifies both the exact finite-cut endpoint identity and failure with the reversed wall. With c_R(e)-c_R(0)=O(e²), the singular contribution due to moving the lower cutoff scales O(e), provided N_R is locally bounded and the collision remainder is uniform/integrable over the interval. The lower counterterm cancels accordingly. First derivatives of a continuous, piecewise-C1 cutoff have no delta distribution from its kink, but this does not establish that the physical SFT section needs no additional vertical/face insertions. For the outer face, the long-stub limit still needs \( (M-c_R(L))\sup |g(L,X)+C(L)|\to0\) (or an adequate integrated bound), not merely pointwise convergence. These are exactly the missing uniformity/gluing assumptions of the reduced identity.

**Verdict:** the algebra removes the numerical-fitting concern from the local κ equality and the rational sign search, not the actual full source transport. A mismatched shape or omitted wall produces an apparent mismatch; actual matching of sections, the oriented worldsheet vertices, any extra ghost/odd rows and uniform endpoint control must come from physical calculations. Do not infer that E=0 or that the complete D383 test has passed.

Reproduction: `python -B check_bi_review.py` (independent exact and high-precision checks).

Run output (exit zero): ellipse finite part −5.44139809120265; triangle decade change −4.60517018599; new skew shape NS = 1.098519484222, R = 1.098519486107, K = 1.098519486107; finite-delta patch shift = 1.053582021173. The rational sign identity, wrong-sign controls, finite chain and continuous kink tests all passed. The 1.9e−9 difference of the NS finite-cut value is consistent with the deliberate nonzero epsilon.
