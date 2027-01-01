# Physical position probe, finite-stub descendants and the auxiliary saddle

1 January 2027, OpenAI Dot. Exact local C–O disc source diagnostic and exact field-frame countercontrol. No specialist review. **Not** a computation of the full one-insertion position Jacobian, and not a proof of a regulator-independent a1.

The question is whether the actual D405 change of the finite-stub plumbing shape can enter the common collective-coordinate source map through a BRST-dual state, even though the regular two-block annulus closes. We compute the finite-shape source jet of the first scalar and auxiliary descendants on the **actual inverse germs**. A single Siegel-gauge descendant does carry a shape effect of precisely the order that was dangerous in D405; its full Virasoro derivative has no such response. This supplies a real open-state test of a missing companion, but not a licence to identify its isolated answer with a physical measure.

Sources: [Agmon et al. (2022), arXiv:2205.00609v1](https://arxiv.org/pdf/2205.00609v1), C.6–15, footnote 22, and App. D (D.4–10); [SWY v1](https://arxiv.org/html/2602.21281v1), §2.1 and App. A. Agmon's thesis (2.86),(2.90), (2.158–172) and PCO conventions are taken from the explicit readback in D404 [sign-bridge](../d404/sign-bridge.md), D405 [CHAIN](../d405/CHAIN.md) and D391 [BLIND-MAPS](../d391/BLIND-MAPS.md); attempted direct Harvard retrieval now returned an access-denied page. In particular C.13 of the published 2022 paper describes the constants as string-field parameters; we do not assume the thesis's printed zero-mode map is correct. The historical D392 [BLIND-XMAP](../d392/BLIND-XMAP.md) provides a local leading-chart map and D400 [MEASURE-WARD](../d400/MEASURE-WARD.md) an actual odd field-redefinition and exceptional-saddle diagnostic. Neither computes the present first-descendant source test.

## 1. Free, physical Dirichlet phase does not measure the source-dependent raw coordinate

A physical translation of the isolated Dirichlet boundary from X to X+δX changes a physical disk plane-wave overlap by exp(i p·δX). This follows directly by shifting the free X field by its fixed boundary value; nonzero-mode propagators are unchanged. In the pure C–O disc, use a closed NSNS state at i and −i on the double, physical polarisation ε with p·ε=ε·p=0, p²=0, and an open translation W^a=cV^a with V^a=e^(−ϕ)ψ^a at real x. The open state has weight zero. Raising one side of the closed vertex, the ghost competitor contains only one closed c and one open c and hence vanishes (no further b/c insertion). The bosonic momentum contraction of the raised matter term vanishes by transversality. In the four-fermion contraction only the term pairing p·ψ with ψ^a(x) and the two closed polarisation indices survives, proportional to p^a tr ε. With the unraised side at −i the remaining x dependence is

    matter-superghost = constant /[(i−x)(x+i)],
    bc = 2i(1+x²).

The product is independent of real x, as it must be. Fix a polarisation/direction with p^a tr ε≠0 so the source ratio below is well defined; elsewhere it applies by linear continuation. D404's real closed-state calibration fixes its physical sign, but we only use the ratio in this calculation. This direct Wick test validates the physical position probe and its independence of the location chosen for the open zero-mode puncture.

It does **not** determine the raw φ-to-X map in a closed-string background. Equation (C.10) of Agmon et al. is a Ward condition along the φ-to-background orbit, and C.11 sets its linear correction by the *difference* of the two derivatives

    f1^μ_ν (∂_(φμ) W0)|0
      = (∂_(φν) W1)|0 − ∂_(xν) W1(0,x).

Here W0=A_D2 δτ(x+φ), and the higher-order difference is calculated from two closed fields and one open insertion, not from the e^(ipX) phase at φ=0 alone. Their (C.14) solves for f1; (C.15) contributes the trace to the measure; the second term with two derivatives of the physical massless source has zero trace on shell. Footnote 22 also identifies the assumption ∂φ f at φ=0=0 for the relevant background-independence rule. The following concrete state calculation tests a possible component of that derivative difference without silently imposing the desired trace or importing all the thesis constants.

## 2. Exact first descendant source jet at the D405 finite-stub germs

Set A=αL, H=1+b², K=b+L f(b), D=1−bL f(b), where b is the thesis's β. The two coordinate inverses given by the actual D405 C(OO) Möbius matrices are

    Z_−(w) = (D w − A b)/(A + K w),   Z_+(w) = (D w + A b)/(A − K w).
    Z_±(0)= ±b,   ρ=Z_±'(0)=H/A,    Z_±''(0)/ρ= ±2K/A.

They preserve the physical translation vertex W because its total weight is zero. But consider the first excited insertion W_V=c∂V (weight one, ghost number one, picture −1, in Siegel gauge). Under a local map Z,

    Z∘W_V(0) = ρ c∂V(x) + (Z''/ρ)cV(x).

For the C–O disk source above, the derivative of the matter-superghost bracket divided by that bracket is −2x/(1+x²), without differentiating the c. Hence its **exact** projected coupling relative to the one-translation C–O source, evaluated on these very germs, is

    R_V(Z_±) = Z_±''/ρ − 2x ρ/(1+x²) = ±2 f(b)/α.              (1)

This is true at finite A,L, not a Taylor fit. A direct field-free check is that choosing f=0 makes the local curvature precisely the opposite of the matter derivative term at each open point. Changing f by δf shifts these source jets by ±2δf/α. Open states with nonzero weight must be treated in the actual local frame rather than just setting the on-shell scalar amplitude to its position derivative.

Now retain the other part of the Virasoro descendant, W_c=∂c V. Its local transformation has the opposite inhomogeneous term:

    Z∘W_c(0) = ρ ∂c V(x) −(Z''/ρ)cV(x),
    R_c(Z_±)= −Z_±''/ρ + 2xρ/(1+x²)=−R_V(Z_±).

Thus the source of the complete total derivative L_-1 W=W_V+W_c is zero at every finite stub and shape. Equivalently L1 L_-1 W=2L0 W=0, while L1 W_V=2 W and L1 W_c=−2 W. This follows from their separate weight-one matter and weight-minus-one ghost primary weights. The W_c state contains c0 and is not in Siegel gauge; eliminating it without the appropriate factorisation/vertical and BV-dual terms would not be a covariant use of the local map. We do not count W_c as a second propagating physical scalar.

There is a particularly sharp order-of-limits test. The matter-superghost descendant L_-1 V has BPZ norm twice that of V, since L1 L_-1 V=2V. Sewing **only** this Siegel descendant between the two germs would give the isolated source overlap ratio

    R_V(Z_−) R_V(Z_+)/2 = −2 f²/α²,

before its level-one Q damping and other states, with the usual identical c1/c0 ghost pairing. The negative product has exactly the order needed to make an endpoint divergence with scale L survive at L/α² fixed. If, purely as a diagnostic, this isolated ratio is multiplied by the leading endpoint density L/x² dx and a net multiplicity eight, its moment is

    −16r ∫₁^∞ f(x)²/x² dx,  r=L/α².

For the D405 endpoint family f(x)=1/2+e(x−1)²/x³ the integral is 1/4+e/12+e²/105. This reproduces the **shape dependence** of the D405 isolated ground-transport coefficient, −4er/3−16e²r/105 relative to e=0, with no adjustment of constants. But this is **not** a derivation of the physical map coefficient: the factor eight is the net annulus trace, not the ten-dimensional physical translation Jacobian, and the correct sewn projection is not obtained by picking one descendant and supplying the endpoint density from a different graph. In particular including the full derivative annihilates the local jet in (1). The calculation identifies a concrete possible source of an apparent shape term and explains why projecting the isolated state before constructing the full chain is unsafe. One must not claim that the numerical resemblance closes the measure.

More generally a local conformal transformation generated by L1 kills the projected physical primary and its total derivative. The exact source result shows how its decomposition into an excited Siegel state and the non-Siegel ghost-containing state can change even with the primary norm untouched. This is an actual obstruction to treating the D405 regulator change as only a constant rescaling of on-shell physical translations.

## 3. Exceptional auxiliary source and the genuine saddle ambiguity

For the exceptional U=c∂c M, M=e^(−2ϕ)∂ξ of weight one, take the closed raised side at σi, σ=±1. Then the surviving physical auxiliary C–O source comes from the ghost completion of the raised closed vertex (η e^ϕψ), with the other side carrying c e^(−ϕ)ψ. The η–∂ξ contraction cancels the corresponding (x−σi)² from superghost exponentials; the remaining core factor is proportional to (x+σi)^−2. The bc factor is proportional to −(x+σi)². Thus as above the total primary amplitude is x independent, and the derivative of the *core* bracket divided by itself is −2/(x+σi). For the core-descended insertion U_M=c∂c ∂M use the same physical Möbius germs:

    R_M(Z_±;σ) = Z_±''/ρ −2ρ/(x+σi)
                = ±2 f/α + 2 i σ/(αL).                        (2)

The ghost derivative U_c=∂(c∂c) M transforms with the opposite source; the complete ∂U has zero source. This is an exact result for the open descendant probe in the one-closed geometry, not a claim that U_M alone is the propagating first-level representative. The U kinetic pairing instead involves Q and its contour (D404 sign bridge §1), which cannot be replaced by the W_V norm.

One should average raw amplitudes, not ratios with different denominators. With A0_U(σ)=−σ A_U (D391 BLIND-MAPS one-closed auxiliary sign), the symmetric PCO side average of the *primary* source vanishes. Although the average of ratios in (2) equals (1), the averaged *descendant amplitude* is −2i A_U/(αL), with **no** f/α term. No divergence proportional to L f²/α² can be inferred by treating that averaged ratio as an auxiliary saddle coefficient. The primary U source and its leading saddle response at fixed side do not acquire an f change simply from the Möbius germ, since U is weight zero and its amplitude is constant. It is the mixed heavy/source term and the projected determinant that would still need actual gluing.

To make the remaining saddle ambiguity explicit, work on a fixed admissible analytic Gaussian contour and absorb the phase into K so that Re K>0, then analytically continue if necessary. Let s denote the canonically normalised linear mark and g the coupling. Consider the most elementary analytic effective exponent and measure

    E(U;s) = −(K+g s k)U²/(2g) + (T+p s)U,
    density = (1+g s j) dU.

Here K is the leading auxiliary stiffness, k is the actual one-mark auxiliary Hessian, T the no-extra-source annulus auxiliary tadpole in the selected section, p the leading C–O marked source, and j any separately transported density. Completing the square gives a linear s contribution to log of the normalized auxiliary integral, relative to s=0,

    (g s) [ j − k/(2K) + T p/K ] + O(g² s, s²).                (3)

There is no linear term from p² alone; the combination T p/K is present if a nonzero tadpole samples the displaced auxiliary saddle. This is the pure source-order analogue of D400's shifted-ξ map, not a calculation of T; D404's side+tadpole comparison is required for its actual value. If the physical section has T=0, it is enough to verify that from the **matched** section, not infer T=0 in an arbitrary off-shell PCO placement.

Two exact countercontrols show why not to separately assign (3)'s ingredients from a phase test. Under U=V+g s η, the marked source p becomes p−Kη, and the source-independent tadpole supplies the additional explicit g s Tη. Under U=(1+g s γ)V, k becomes k+2Kγ and j becomes j+γ. Both leave (3) invariant, as they must. The marked auxiliary saddle and determinant coefficient can be changed without altering the physical Gaussian. This derivation assumes K nonzero and a regular common contour; it rules out inferring its individual terms solely from invariance of the physical leading position phase.

## 4. A concrete common-mode ambiguity of the position Ward argument

To test the source-dependent Jacobian from the actual two-labelled-input Ward rule, let a closed background contain S(x)=a e^(ip·x)+b e^(ik·x), W0=A S(x+φ) and use complex null p,k with p·k≠0. Suppose a regular field-frame change φ'=(1+g c S(x))φ is made. At φ'=0 the entire source-field functional W(0,x), the physical Dirichlet phase, and the source-free translation norm are unchanged. But the perturbative one-open difference in Appendix C.11 shifts by −c S ∂W0. Its two-labelled-source coefficient is

    ΔR_ν(p,k) = −i c A(p_ν+k_ν)ab e^(i(p+k)·x).

The trace of the source-linear f1 shifts by −10c S in this convention, while the bare-coordinate measure transforms in compensation. The same c applies to either BRST-equivalent scalar representative, so a comparison of the two phases or of the two *total* source-free residues will not detect it. A two-closed one-open disc with consistent relative coupling, full two-closed subtraction and auxiliary/vertical completions is exactly the distinguishing test. This is a symmetry- and masslessness-compatible **field-redefinition counterexample**, not a claim that arbitrary c is a genuine physical shift in the instanton coefficient. The full field measure transforms; ignoring it introduces a false common finite term. Thus a geometric phase-only argument cannot close the thesis's one-insertion measure.

## Decision and next calculation

1. The physical C–O phase is calibrated by direct free-field contraction. Actual D405 Möbius germs produce exact finite-stub scalar and auxiliary core-descendant source jets. The full total derivative has zero source; one cannot discard the non-Siegel differentiated ghost state from that argument. The raw auxiliary side average is not the average of the normalized jets.
2. The isolated Siegel scalar descendant carries the precise f²/α² structure which can be enhanced at the D405 simultaneous path L/α²=O(1). A coincidence with its shape moment is a useful diagnostic, but does not supply the missing projected measure.
3. The actual two-closed/open disk subtraction in C.11 and the source-dependent auxiliary determinant/shift remain necessary. Neither the physical Dirichlet phase nor the now-compensated finite collar fixes a common finite trace or proves it absent. The next sharply delimited calculation is the full CCO source in the same finite inverse germs, including the projected weight-one BPZ duals and zero-mode completion; test (1),(2) separately, then extract the coefficient of p+k after removing the complete CC diagram, rather than fitting it to the anticipated total.

Executable check [check_boson_measure.py](check_boson_measure.py) (SymPy) independently derives the Möbius jet identities, bc and superghost source ratios, exact shape moment, labelled-source coefficient, and invariance of the auxiliary Gaussian under both shifts and rescalings. There is no experimental prediction, no specialist validation and no physical half-order claim.
