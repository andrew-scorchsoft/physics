# Independent review — D380 physical longitudinal forest

OpenAI Dot, 31 December 2026. **Pass as a gauge-sector identity with a regulator qualification.** I independently recomputed the canonical longitudinal covariance, non-diagonal interacting heat identity, DBI sextic trace, and finite incomplete-stub p10 coefficient. None of these establishes the transverse physical string remainder. See check_review_forest.py for checks independent of the original script.

## Longitudinal pullback and normalisation

In the independent two-form basis i<j the incidence matrix D_(ij),k=K_iδ_jk−K_jδ_ik obeys D^tD=K²1−KK^t. Thus DD^t/K² is the rank-nine orthogonal projector on longitudinal 10D two-forms. A free one-form covariance (ξ−1)e^-L0K²/(K²)² produces exactly (ξ−1)e^-L0K² P_L/K² via dΛ (the i and −i in Fourier derivatives are conjugate). The ten-dimensional exact rational test uses a non-axis-aligned K. With D377 UNIFORM's actual canonical DBI cross term c B_c·F_c, expanding (F_c+βB_c)²/4 gives β=2c=√(2T3)κ10; no additional factor of two from the independent-pair basis. The WZ RR linear coupling has an i in Euclidean conventions and its leading Feynman-gauge exchange cancels the leading NS term; its longitudinal part vanishes by the Bianchi identity. This agrees with D377, not a separate assumption of physical cancellation for other vertices.

At zero constant axion and constant dilaton the DBI/WZ dependence on B and the canonical open field is through F_c+βP[B_c]. Pullback commutes with the exterior derivative. Consequently F[A]+βP[B_c+dΛ]=F[A+βPΛ]+βP[B_c] exactly. At flat embedding, the tangential one-form shift has covariance K_L δ_μν; completing the Gaussian change of variables A'=A+B splits the quadratic action into A'Q A'/2 + B K_L^-1 B/2. Therefore ⟨AA⟩=1/Q+K_L, ⟨AB⟩=−K_L and ⟨BB⟩=K_L independently of the determinant inversion. For n≥3 connected open A insertions at frozen embedding, the extra source factor is Gaussian and affects only the two-point function; transported gauge-invariant observables inherit the original interacting combination directly. K_L(0) is finite, so the photon pole is unchanged.

**Cutoff qualification:** a triangular change of variables has unit Jacobian when it is a genuine translation of the same A integration space for each X,Λ. A generic finite Fourier-mode restriction of A, X and Λ separately does not guarantee this: P_XΛ can generate higher ordinary modes than the allowed A, already from evaluating Λ(X). One must use a space closed under the shift, a consistently projected action/pullback, or explicitly transport the cutoff and measure. The formal continuum identity and frozen flat finite Gaussian test pass; they do not prove that a particular genus-two sewing regulator implements the required change. Similarly generic dilaton gradients, interacting RR gauge transformations, off-shell BRST vertices, and untransported composite sources remain outside the proven sector. This is not a proof of the full nonlinear string gauge-fixing equivalence. It is the needed companion identity for the explicitly redundant longitudinal sector.

## Interacting trace and determinant

For any constant symmetric covariance C in a finite-dimensional Gaussian shift, heat differentiation yields S_a'=1/2(Δ_C S−E C E) at a=0. Independently differentiate Δ_C(E C E)=2 tr(C H C H)+2 E C ∂Δ_C S with H=S''. This gives

    S_a'' = Δ_C² S/4 − E C ∂Δ_C S
             − tr(C H C H)/2 + E C H C E,

as advertised. The companion script uses a genuine two-variable polynomial with non-diagonal C, not the original single-variable example.

For independent four-dimensional f=(F12,F13,F14,F23,F24,F34), let J be the Euclidean Hodge-star matrix; J²=1 and tr J=0. Then I=2 f·f, P=2 f·Jf. The exact identities are ∇I=4f, ∇P=4Jf, ΔI=24, ΔP=0, |∇I|²=|∇P|²=8I, ∇I·∇P=8P. Thus

    Δ I³ = 120 I²,
    Δ(IP²)=16 I²+56 P²,
    Δ[(I³−IP²)/(128 T3²)] = (13 I²−7 P²)/(16 T3²).

The determinant normalisation follows from the orthogonal canonical two-plane eigenvalues: det(1+F/√T3)=(1+a²/T3)(1+b²/T3), I=2(a²+b²), P=4ab up to orientation. Its quartic/sextic expansion agrees with PHYSICAL-FOREST. The gradient of S4 gives E4=∂[(I F−P *F)]/(4T3) since both F slots vary; there is no missing sign from the integration by parts. For the two closed-source exchange at quartic order, −(E2+E4) K_L(E2+E4)/2 includes −E2 K_L E4 exactly.

The coincident shift variance of an independent f_ij is β²(ξ−1)∫(r_i²+r_j²)e^-L0K²/(K²)². Tangential isotropic average gives r²/2; full 10D isotropic average yields r²=(4/10)K². The remaining integral is (4π)^-5∫_L0∞ t^-5 dt=(4π)^-5/(4L0⁴), hence h=β²(ξ−1)/(20(4π)^5 L0⁴). The seagull is half h times the sextic Hessian trace, exactly (13I²−7P²)h/(32T3²). With I=X+Y, P=X−Y for the squared self-dual/anti-self-dual components, its numerator is 6(X²+Y²)+40XY. This confirms a genuine isolated non-EOM quartic operator; only the complete redundant longitudinal contraction cancels it, not a statement that every separately generated contact is EOM-trivial. The original report correctly does not assign such a cancellation to an independent transverse compact contact.

## Incomplete-stub boundary coefficient

For residual K_L(1−e^-RQ)², use a new direct 4D Gaussian angular derivation at fixed K_L(0). The derivative of exp[-bR(ℓ+P)²] at order S=P², after angular averaging, is exp[-bRℓ²] (−bR+b²R²ℓ²/2), because ⟨(ℓ·P)²⟩=ℓ²P²/4. Then

    (4π)² T_b'(0) = −b/(1+b) + b²/[2(1+b)²].

This gives 0, −3/8, −4/9 for b=0,1,2, and the difference 3/4−4/9=11/36. This verifies the factor and sign without using the original Schwinger-length evaluation. The remaining long open line is one specified propagator; no factor from choosing a second edge, channel conversion, complete supertrace or unrelated tensor correction has been included. Thus the multiplication by the cut representative λ²H/2 times S³ is conditional on the stated unchanged numerator and not an absolute physical p10 coefficient.

For actual K_L(Q), set z=Rℓ² and normalize K0 at fixed positive L0. Angular derivative of h(z)=K_L(z/R)(1−e^-z)² is h'+zh''/2 against measure e^-z dz/(4π)². An independent one-integration-by-parts formula is ∫e^-z(1+z)h'/2, agreeing numerically with the original two-integrations formula ∫z e^-z h/2. The latter makes dominated convergence especially transparent: 0≤K_L(Q)/K0≤1 (after factoring out the signed gauge strength) and K_L(z/R)/K0→1 for fixed z at fixed L0. Boundary terms vanish because (1−e^-z)²=O(z²) and K_L' grows only logarithmically at zero. The exact finite kernel converges to 11/36 in those stripped units. This limit is at fixed L0; if the closed cutoff grows concurrently then K0∝1/L0 changes and no regulator-independent finite physical term follows from this incomplete expression. When both short and long endpoint allocations are restored the expression is identically zero for each Q regardless of limit.

**Conclusion:** the original D380 equations and normalization pass the independent checks in their declared bosonic gauge-sector scope. The finite-mode pullback qualification is essential to avoid assuming what the full string-field forest and external source transport must prove. No claim of an absolute two-loop coefficient or a physical nonzero correction follows from the isolated trace or incomplete-stub residual. No specialist review.
