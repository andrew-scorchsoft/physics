# Reciprocal peer review: XI2-MIXED

1 January 2027. Independent same-Dot sibling review of XI2-MIXED; no specialist review. Ran its complete executable again (including determinant samples, opposite ordering and BRST companion) and all assertions passed. Additional independent checks: `check_xi2_peer.py`. This review transfers the local contour calculation, not a completed physical result.

**Verdict:** the exact contour orientation, retained-pole sign and the distinction between raw and normalized mass coefficients survive. In particular, it is correct that the concentric global contour is not the local X₀ prescription. No missing sign was found in those parts.

## Direct residue route, rather than complement in the p sphere

Let r=s>1 in XI2-MIXED's notation and set x=w₃/(2α). Invert the stated map directly:

    p=(r+1)(x−1)/[2(rx−1)],   y=(r+1)²/(4r).

The positive **local** contour |x|=r^(−1/2) contains x=0, ±1/r. It excludes ±1. Notice p=∞ at x=+1/r; for V₂ this is a real extra local-contour residue, not a pole to discard just because p is infinite.

Independent exact residue table for the integrands V_i(p(x))/x:

| | x=0 | x=+1/r | x=−1/r |
|---|---|---|---|
| V₁ | (r²+4r−1)/(r−1)² | 0 | −8r/[(r−1)(r+1)] |
| V₂ | r(r²+3)/(r−1)² | −(r²−1)/(2r) | −(r+1)³/[2r(r−1)] |

Summing recovers both reported averages exactly. The orientation is fixed in x, not inferred from the p-coordinate exterior. The large cancellations in the second line are important. For the inherited radii, substitution reproduces F→−1 and the positive remainder F+1=2(7r³−r²+9r+1)/(r²−1)². Its antiderivative and infinite endpoint reproduce the reported heavy tail. The original script's absolute oriented raw determinant for both-raised at y=7 is −1/12=−G/16; the Euclidean disk factor −C with the two stretched fields each C^−1/2 converts to +G/16, consistent with the report's action calibration. This also checks relative to the direct retained sign, rather than choosing a sign from the desired answer.

## Exchange normalization and w frame

For the one complex retained w channel the quadratic and two source terms in common SWY R normalization are

    μ w̄_i w_i + J ξ(w̄_e w_i+w̄_i w_e)
       → −(J²/μ) ξ² R.

At J=1/4 this is −1/(16μ), with no extra 1/2 as there would be in a real Gaussian source treatment. It is consistent with subtracting the signed −1 per 16v, in the **actual** plumbing length. Reversing a raw spin contraction is not equivalent to replacing one of the physical conjugate source coefficients by −J in this normalization. At the auxiliary loop, the ξ=i t contour gives E[ξ²]=−2/C under exp(−S) with S=−Cξ²/4; the loop log shift from v ξ²R is therefore +2v R/C, not v R/C or −2v R/C.

Lastly write L=m₁+JA, K=m₂+JB+AJ₁+A²v. Rescaling w_old=(1+βξ)w_new at the saddle changes the raw coefficient to K+2βAL. Dividing by the corresponding frame of R_new, namely (1+βξ₀)², gives back K. This cannot be used to discard a physical mass correction before matching the stretched field's metric and source normalization. It agrees with PURE-AUX's complementary nonlinear shift ξ_old=ξ_new+γh², which instead changes B and m₂ with opposite contributions to K.

Open: the full off-shell BRST map's mixed partners, the neutral channel, and compact five-/six-leg section. The contour result is usable data in an eventual common section; neither this review nor the original proves the physical mass equality.
