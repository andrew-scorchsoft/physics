# D395 independent hostile review: dressed-cylinder pole and regular contact

1 January 2027, OpenAI Dot (fresh reviewer). **The restricted exclusion and contact counterexample survive.** This is not a determination of the actual dressed source and does not establish the physical zero. The checks below test the remaining common-density/dressed-source invariant in D390, without duplicating Claude's marked mixed disks. No specialist check.

I read the primary [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.11–12), (3.6–8), [Green–Gutperle v1](https://arxiv.org/pdf/hep-th/9604091v1) (13–20), [Gutperle v1](https://arxiv.org/pdf/hep-th/9611135v1) (19–21), and [LSWY v2](https://arxiv.org/pdf/1503.02077v2) (2.2–2.8), and checked [D347 GEOMETRY](../d347/GEOMETRY.md), D394 PROMOTION and the live D390 branch before running the independent script. Internal search for heat-kernel contact found the already established fixed-stub result R866. The scope-limited comparison below is not a novelty claim.

## 1. Physical residue Ward

At a given physical momentum the left and right IIB supercharge anticommutators are the same. The complex broken combinations V=Q−i M_I Qtilde on a D(−1) boundary anticommute with one another: the two momentum anticommutators cancel because M_I represents the D-instanton lift. The undotted ones Vθ belong to the conserved charges on the flat D3. A dotted flux acts only in the other SU(2) factor, hence preserves these Vθ. In particular Vθ and Vλ commute *as odd operators in the graded sense*. This is an on-shell statement at massive level as well; Green–Gutperle (15) includes oscillator contributions to the Hamiltonian. Discarding those would spoil the derivation.

Sew the **complete** physical closed multiplet at a fixed mass shell. The projector onto that multiplet commutes with the charge. With consistent graded crossing, moving Vθ through the projector to a D3 amplitude acts on all external open states. Gutperle (19–21) explicitly separates the conserved-current Ward move from a broken-current move, which has an extra boundary fermion insertion. SWY (3.6–8) supplies the open-state transformation here: four Q+ turn V− into V+ and the latter is annihilated by Q+. For two top photons the eight external θ insertions must fill these two four-step transitions. This verifies the **physical pole identity with the geometric coordinates**, not an off-shell equality of vectors at each cell in a string-field projector. SWY (2.12) expressly warns that the nonzero-θ picture-changing prescription is not well-defined with off-shell insertions; footnote 4 of their coordinate conversion is limited to leading order. An implicit source-dependent Jacobian cannot be ignored.

The passage from equal complete residues to a divided contact uses a covariant polynomial at generic external momenta, with other physical poles subtracted identically. A finite-stub bound applies to that quotient and its relevant derivatives, not to each longitudinal pole term or Lorentzian delta function separately. Nor does it automatically identify the momentum derivative of a constant-flux state with the generic hard scattering coefficient. This is exactly the D347 limitation. For a finite level a polynomial divided by a quadratic denominator is contact when its remainder vanishes on the entire complex quadric; clearing unphysical denominators requires the polynomial representative. The claim remains a statement about this complete physical residue class.

## 2. Independent suppression count

One may give the light determinant weighted degree zero by setting χ→tχ, F→t²F, and λ→t^(3/2)λ, so the nilpotent shift λ²/F scales like χ. The scalar logarithm contains homogeneous terms F^(2k)/χ^(4k); m derivatives and m inverse flux factors give j=2k−m, ℓ=2m and dimension χ^(−4k−m)=χ^(−2j−3ℓ/2). Positive powers from the expansion of the flux angle or contraction zeros only improve this bound. This rederives the author's bound, with h=χ² and total saturated leading exponent γ_tot=6+2n.

An insertion replacing j photons and ℓ lifted odd variables with a bounded defect costs h^γ, γ=j+3ℓ/4, from this homogeneity of the *other* factors; the bound depends on those factors all belonging to the leading reference class. Arbitrary partitions add their weights. With the same vacuum density and local hard tensor, j≥1. Only j=1,ℓ=0 has γ=1. Two caveats matter: a source-dependent vacuum or external map incorrectly treated as a connected photon defect is outside that inference, and an unresolved hard pole can prevent extraction of a single regular insertion in this way.

For the exceptional single-photon term, at χ=0 there are just θ's carrying the SU(2)_L spinor and SU(4) fundamental. To make an SU(4) invariant at degree four, the flavour epsilon is contracted with four anticommuting θ's. Its remaining spin indices are totally symmetric: exchanging any two θ's and the corresponding epsilon indices makes two minus signs cancel. Thus the singlet flavour projection at degree four is spin two; at degree zero and eight it is spin zero. The independent exterior-algebra computation below finds exactly five independent SU(4) singlets in Λ⁴(2⊗4) by imposing all off-diagonal SU(4) generators (rank 65/70); the raising operator produces precisely one spin-2 multiplet. A single undotted field strength is spin one, so it makes no Lorentz singlet with these. A dotted field strength cannot contract with the undotted θ; any dotted indices supplied by additional derivatives of the single null momentum are the same spinor and cannot pair antisymmetrically. Gauge-invariant ordinary on-shell local terms therefore have zero constant part in this component. This cannot be argued for an off-shell vector vertex, an independent reference or hard momentum, or nonuniform canceled-pole contacts. In particular an SU(4)-non-singlet θ projection can contract a χ-dependent tensor, so the argument needs Cartesian continuity at χ=0, not pointwise covariance at χ≠0.

Analyticity is sufficient but stronger than necessary for the single-photon exclusion: continuity at χ=0 in the ordinary covariant class already gives a residual o(1), and therefore relative o(h). In the other j,ℓ sectors any uniformly bounded insertion suffices.

## 3. Independent short-time calculation and a quantitative target

Drop the common (4π)^(-3) and put
```
J_α(h) = ∫₀¹ ds s^(α−3) exp(−h/(4s))
       = (h/4)^(α−2) Γ(2−α,h/4).
```
This follows by u=h/(4s), independently of the first note's primitive. It is O(h^(α−2)) if α<2, logarithmic if α=2, and bounded if α>2. Its Fourier transform has no poles for α>−1: the coefficient of Q^k is (-1)^k/(k!(α+k+1)). For α=1 this checks K(h) and the entire transform in SUPER-VERTEX exactly. Independent high-precision incomplete-gamma/quadrature comparisons include α=1/2,1,3/2,2,3.

More generally take a term with d normal derivatives of the six-dimensional heat kernel, whose scalar proper-time coefficient after the relevant level and section sums is bounded absolutely by C s^α, uniformly in the remaining hard variables. For h>0 the derivative is bounded by C_d s^{(-6−d)/2} e^{-h/(8s)}; this follows by the Hermite polynomial expression for Gaussian derivatives and absorption of polynomial factors in the wider Gaussian. The integrated term is therefore bounded by the corresponding incomplete gamma with exponent α−d/2. If γ=j+3ℓ/4>1, a **sufficient** condition for relative o(h) is
```
    α > 3 − γ + d/2.
```
At the boundary α=3−γ+d/2 the bound permits a linear h contribution; if the estimate is strict in the little-o sense the contribution is also little-o in the genuinely singular regime. If γ=1 the stricter α>2+d/2 yields continuity by dominated convergence; then the single-photon covariance argument above applies. These are bounds on the complete summed projected coefficient, not the individual propagator or each oscillator term. Cancellations can weaken the true necessary condition.

For the critical two-photon ℓ=0, d=0 case the dangerous kernel α=1 has an especially direct complementary interpretation. Set T=1/(4s). Up to the same constants,
```
    J_α(h) = 4^(2−α) ∫_(1/4)^∞ dT T^(1−α) e^(−hT).
```
Thus α=1 corresponds to a constant asymptotic long-open weight. If the actual common subtracted/dressed open coefficient has form ∫ dT f(T)e^(−hT) with bounded f(T) tending to A, then h times that coefficient tends to A by x=hT and dominated convergence. An o(1) long-open weight gives o(1/h), removing this source of the slope. A nonzero A gives precisely a candidate matching defect. If the coefficient depends on h or there are unresolved light poles, the relevant requirement is uniform control in the region Th=O(1), not merely f(T,h)→0 for every fixed h>0. Neither this Abel limit nor the heat-kernel bound proves the actual physical string coefficient has such a form.

In the mathematical model a positive fixed stub s₀ removes the singularity. In particular hJ_1(h;s₀)→0 at fixed s₀>0, but along s₀=c h it tends to 4[1−e^(−1/(4c))], for any c>0. This is an exact diagonal-limit check and identifies the danger in a numerical fit across a varying subtraction. It is a pole-free analytic momentum function, not evidence that string theory supplies that finite defect.

## Verdict and limitations

The author's regular-contact exclusion survives under the stated leading, common-coordinate, local and uniform hypotheses. A contact with no closed pole can indeed supply a relative linear h contribution. In the complementary open channel, the actual quantitative check to make is the projected long-open asymptotic weight of the two-photon λ⁰ block (or the corresponding weighted bounds in other photon/odd sectors), with physical hard tensor, full light-strip subtraction and collective/external map transported together. Gauge-induced or picture-changing terms which shift the individual diagrams must be included in the same reference. No full string numerator or complete oscillator sum was evaluated in this review. No independent physical nonzero contribution, unconditional cancellation or experimental prediction is asserted.

Reproduce: `python -B check_super_review.py`. This uses exterior basis ranks and raising operators, independent weighted homogeneity, incomplete-gamma quadrature and a transform Taylor check, not the original script.
