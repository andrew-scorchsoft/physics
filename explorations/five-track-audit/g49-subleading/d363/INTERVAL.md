# A comparison with the double-top insertion at three couplings

[PR #187](https://github.com/andrew-scorchsoft/physics/pull/187) supplies a useful calibration that can be compared directly to [the signed moment](FORWARD.md). Here is a finite-window decision rule. It does not require taking the derivative of an asymptotic series, differentiating a spectral density with moving thresholds, or differentiating a finite-area approximation before decompactifying.

Use t=log y and F(t)=R(exp t) with the instanton exponential removed as in [PROBE](PROBE.md). Let Q(t) be the measured, matched, simultaneous two-top scalar source. Use [D364's convention](../d364/SOFT-HESSIAN.md). Divide the amputated identical-scalar insertion by **−2 b²** with b=√2 κ₁₀, as well as the four-photon tensor C and its leading charge-one exponential. This b is the scalar coupling, distinct from β/r in TRANSFER. [D365](../d365/TOP-SOURCE.md) verifies the finite connection and measure terms for the stated leading sources. Its [external-leg check](../d365/SOFT-CUTS.md) tests the cancellation of the raw photon normalisation. For a fully matched background derivative the target would be 4Q=F″+F′. This is a hypothesis for the complete source.

Choose any one fixed L>0. Put r=exp(−L/2), and form the positive kernel and integral

    I_L(u) = 1 for 0 ≤ u ≤ L, and 0 otherwise,
    K_L = I_L * (exp(u−L) I_L(u)),
    B(t) = 4 ∫₀^(2L) K_L(u) Q(t+u) du .

Here * denotes convolution. Require only that integrating 4Q−F″−F′ against this kernel gives o(exp(−t/2)). Use locally absolutely continuous F′, or a distributional version for which the endpoint differences are well defined. With EF(t)=F(t+L), integration on the first interval takes ∂t to E−1, and on the second takes ∂t+1 to E−r². Hence

    B(t) = F(t+2L) − (1+r²) F(t+L) + r² F(t) + o(exp(−t/2)).       (1)

For an exact covariant derivative there is no error. Evaluate each F independently at the corresponding coupling. The high-tail bound of FORWARD applies at the **three separate cutoffs** specified there. Their errors remain negligible after this fixed linear combination. No derivative of that bound is justified or needed.

## Converse and an example

Suppose F→1. Then the two finite limits exist together and

    c_half = lim exp(t/2) (F(t)−1) = −lim exp(t/2) B(t) / [r(1−r)²].

For necessity the response on exp(−t/2) is (r−1)(r−r²). Conversely write A=(E−r²)(F−1), so A→0, and G=exp(t/2)(E−1)A→g by (1). Telescoping gives

    exp(t/2) A(t) = −Σ_{n≥0} rⁿ G(t+nL) → −g/(1−r).

The series is bounded by a geometric tail. Now U=exp(t/2)(F−1) obeys U(t+L)=r U(t)+exp(t/2) A(t)/r. The forcing tends to a constant. Iteration from a fixed compact starting interval, on which U is bounded, converges uniformly over all offsets in that interval to the stated limit. The homogeneous term proportional to 1/y is harmless. If F−1=(c+d t)exp(−t/2)+o(exp(−t/2)), the scaled right hand side of (1) is −r(1−r)²[c+d(t+L)]+o(1). A logarithm must be separated.

The multiplier has maximum absolute value 4/27 at r=1/3. The three inverse couplings are then Y, 9Y and 81Y. This only maximises the raw response to the stated power, and need not minimise measurement cost. A smaller window may be preferable because of the exponential normalisation. The ordinary constant and constant-times-1/y terms vanish exactly.

## Actual displaced contribution and the unresolved equality

For the isolated [D365 auxiliary cell](../d365/MEASURE-TOP.md) at a fixed stub, ε=β√a scales as y⁻¹ᐟ². The leading shift in its own normalisation is 3m₂ε, and the normalised two-top response is −3m₂ε/16+O(ε³). Either side of (1) gives −3m₂ε r(1−r)²+O(ε³) for that expansion. The order-ε² term disappears. Changing the fixed section changes the measured piece. The complementary terms must compensate this variation in a section-independent response. The nonzero term cannot be promoted to a physical answer. Likewise the ±17/16 leading cumulants cancel and give no reason to delete the order-ε interaction.

Thus the new merge gives an independently calibrated comparison with three four-point measurements, valid even with badly behaved pointwise derivatives. The remaining physical requirement is the full six-point marked source in a common subtraction and the integrated transfer estimate above, or the corresponding three signed moments. No value of either complete side follows from the isolated cell. Run `python -B check_interval.py` for the two signs, both homogeneous powers, logarithm, actual normalised stub term and a rapidly oscillating derivative control.
