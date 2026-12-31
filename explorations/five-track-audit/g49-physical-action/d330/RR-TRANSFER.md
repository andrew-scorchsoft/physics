# D330 — unequal-rank RR superconnection: half-core localization, exterior charge and coalesced interpolation

31 December 2026. **PROVED for the specified finite-dimensional RR Chern-character representative of the AMO profile**, not a string-field BV measure, NSNS tension formula, additional instanton thimble, or physical four-photon amplitude. D308 established that the one-D3 commutative rectangular tachyon has rank defects with total signed winding −k. D330 distinguishes this winding from the localized RR four-form integral. This addresses the defect-retaining leading-charge transfer independently of the live D315 subleading calculation.

## 1. Primary-source scope and units

Asakawa–Matsuura–Ohta (AMO), [hep-th/0604104v3](https://arxiv.org/pdf/hep-th/0604104), §2.1 (2.17–2.20), specify the disk RR coupling as the graded Chan–Paton supercurvature exponential. Their §2.2 (2.26–2.29) fixes k units of D(-1) charge for k square ABS blocks plus the surviving D3; §4 (4.3) specifies T=uΔ with Δ=[H; (Φμ−xμ Iₖ)⊗σμ], σ₀=I, σᵢ=−iτᵢ. The ADHM moment-map constraints are distinct from RR charge. Hashimoto–Terashima [hep-th/0511297v2](https://arxiv.org/pdf/hep-th/0511297), §3.1 (3.10), identifies the surviving gauge connection V†dV on the full-rank locus, assuming nondegeneracy. Its §3.3 boundary-state argument is not a quantum contour result.

Takayanagi–Terashima–Uesugi [hep-th/0012210v3](https://arxiv.org/pdf/hep-th/0012210), §4.2 (4.11–4.21, 4.28–4.30), explains the Quillen grading, characteristic-form normalization and conversion to physical BSFT conventions. Jones–Leblond–Tye [hep-th/0307086v2](https://arxiv.org/pdf/hep-th/0307086), §3.5 (3.13–3.14), explicitly treats the unequal-rank 2+1 RR superconnection and expands its two-form, not its four-form localization; (2.10) footnote 1 qualifies corrections for nonconstant RR probes. Their §3.2 and §5 warn that mixed tachyon NSNS non-Gaussian terms invalidate the approximate codimension-four tension; the RR result below does not follow from the approximate τ₅/2 in Table 1. The transgression formula also appears e.g. in Kanno–Sugimoto [Anomaly and superconnection, PTEP 2022 013B02](https://scoap3-prod-backend.s3.cern.ch/media/files/67917/10.1093/ptep/ptab131.pdf), eq (2.7). The mechanism is established superconnection and Hopf/Chern–Simons geometry. Targeted searches for the precise rectangular half-core and coalesced Bloch-vector split found the above related works; not an exhaustive novelty search.

Use the mathematical heat superconnection 𝒜ᵤ=∇+uQ, Q=[[0, Δ],[Δ†,0]], graded E⁺⊕E⁻ ranks 2k+1,2k, initial ordinary connection d. Define

    jᵤ=[Str exp(−𝒜ᵤ²)]₄/(2πi)².

This is the conventional ch₂ normalization in dimensionless tachyon units, calibrated to +1 for a square Δ=−x·σ ABS profile. Positive rescaling of u to restore 2π, α' does not alter normalized integrated charges or large-u current limits. A surviving antihermitian connection A=V†dV, curvature F=dA for the line, contributes F∧F/[2(2πi)²]. The factor 1/2 comes from the exponential: the second Chern character is not a unit second Chern class. We calibrate the sign/unit using ABS, consistent with AMO, rather than inferring an i phase from bare physical RR polarization notation.

## 2. Exact isolated 2×1 core

Generic simple defect reduces to the local rank-two brane/rank-one antibrane tachyon column z=(z₁,z₂)^t∈C². With flat connection and orientation (Re z₁, Im z₁, Re z₂, Im z₂),

    j₁(z) = −(1/(2π²)) ∫₀¹ s² exp(−s|z|²) ds d⁴z.          (1)

Its total integral is −1/2, since ∫ℝ⁴ exp(−s|z|²)d⁴z=π²/s². Thus jᵤ for the column uz has signed mass −1/2 distributed on scale u⁻¹, density u⁴j₁(uz)/d⁴z. Large-|z| decay O(|z|⁻⁶) is absolutely integrable. For real invertible linear z=By the signed determinant cancels the inverse magnitude from changing variables, leaving −sgn(det B)/2. Contrast positive NS heat core ∝|det B|⁻¹ with no signed determinant insertion.

**Coefficient derivation.** Expand the graded heat exponential by Duhamel; the four-form contains four dQ's with graded product sign (−1)^[4(4−1)/2]=+1. By U(2) equivariance evaluate at z=(r,0)^t. Q²=diag(r²,0,r²). Four dQ's involve both brane components and one antibrane. Each allowed cyclic path gives +4d⁴z including supertrace sign. Three paths have four heavy heat intervals and one light; one has three heavy and two light. Define

    J_{h,l}(R) = ∫₀¹ s^(h−1)(1−s)^(l−1) exp(−Rs) ds /[(h−1)!(l−1)!], h+l=5.

The trace coefficient equals 4(3J₄,₁+J₃,₂)=2∫₀¹s²exp(−Rs)ds. Multiplying by (2πi)⁻² gives (1). The companion script enumerates matrix paths and alternating permutations exactly, recovering weights {4:12,3:4}. For square ABS using AMO Pauli matrices, it computes Str(dQ)^4=−96 d⁴x, giving +π⁻²exp(−|x|²)d⁴x, integral +1. Nested radial quadrature agrees with (1).

## 3. Weak limit for generic simple AMO defects

Assume finitely many isolated simple defects with invertible real normal derivative. Let dᵢ=±1 be local degree of zᵢ in the above complex column orientation. On the full-rank complement the unique surviving line K=ker Δ† has induced connection A=V†dV. As currents,

    jᵤ ⇀ −(1/2) Σᵢ dᵢ δ_{xᵢ} + ch₂(∇ᴷ)|_{ℝ⁴∖{xᵢ}}.     (2)

The second term extends by local integrability, not as an undefined product of distributions.

**Constant-rank heat projection.** Away from defects split E=K⊕E_H in smooth unitary frames, with Q_H invertible self-adjoint. Write the connection in blocks (∇_K,a;b,∇_H), off-diagonal one-forms. The even formal resolvent of λ−𝒜ᵤ² in the finite exterior algebra has K Schur complement tending to λ−F_K. The apparent a b term in curvature cancels against u aQ_H(u²Q_H²)⁻¹uQ_H b=a b (graded multiplication). Offdiagonal resolvent is O(u⁻¹) and heavy-to-heavy O(u⁻²) on a fixed contour about zero. Remaining positive heavy body spectrum has contours with Re λ≥c u² on each compact constant-rank patch. Degree-four nilpotent resolvent series have finite length and polynomial bounds; their exp(−λ) integrals decay exponentially. Thus the heat form tends to the embedded line heat form exp(−F_K). This also proves convergence with a bounded ordinary connection variation inserted into the supertrace.

**Near simple defect.** Smooth spectral projections for the small eigenline of Δ†Δ and for the orthogonal complement of the heavy image in E⁺ extend through the defect because the other singular values are positive. Their frames give Δ=diag(Δ_H,zᵢ), Δ_H invertible, and the projected normal derivative of zᵢ invertible at the point. The actual connection in these frames is smooth, not flat block connection. First replace it with a flat reference in the frames. Heavy block decays exponentially through degree four on a fixed small ball. The light column is the exact pullback of (1), and change of variables with its absolutely integrable scaling density gives weak limit −dᵢδ/2.

**Connection transfer and no additional delta.** Interpolate the flat reference to actual smooth connection keeping Q fixed. Quillen transgression gives jᵤ¹−jᵤ⁰=dβᵤ, with

    βᵤ = −(2πi)⁻² ∫₀¹ [Str((∂ₜ∇ₜ) exp(−𝒜ᵤ,ₜ²))]₃ dt.

This follows by differentiating the exponential inside graded trace and using Bianchi. Near defect ∂ₜ∇ₜ is bounded; smallest positive eigenvalue of Q² is ≳r² (r distance to defect). Degree-two heat form has either bounded curvature insertion or two uD∇Q factors. In any nonzero path with the latter factors at least one heat interval is positive: the kernel is solely even and odd factors flip parity. Integration over that interval bounds the term by C u² min(1,(u²r²)⁻¹), because other intervals cannot grow and DQ is bounded. Thus |βᵤ|≤C(1+r⁻²) uniformly u≥1, integrable, with small-sphere flux O(r). Away heat projection gives pointwise limit β∞ as ordinary line transgression. Dominated convergence yields local L¹ convergence βᵤ→β∞, hence dβᵤ→dβ∞ as currents. Its limiting flux at the point vanishes; no extra point delta or intermediate layer can arise from this exact connection change.

**Exterior integrability.** In flat reference the line Berry curvature is pulled back from CP¹, so its square vanishes on punctured neighborhood. Smooth frame corrections add a bounded one-form with derivative O(r⁻¹); normalized nondegenerate column derivatives O(r⁻¹), leading Berry curvature O(r⁻²). Squaring leaves O(r⁻³), integrable in four dimensions. In particular the ordinary transgression derivative has no hidden point term. This establishes (2).

## 4. Global charge and orientation

**Total finite-u charge k.** Homotope H,Φ to zero, fixed affine principal tail −Iₖ⊗x·σ. Uniformly on sufficiently large spheres, all positive singular values ≳R and surviving unit line V=(1,O(R⁻¹))/sqrt(1+O(R⁻²)). Since the top row of Δ is constant, dQ acting on kernel is O(R⁻¹). In degree-four flat-connection Duhamel paths there are four u dQ's and at least two positive antibrane heat intervals. A path meeting the kernel has two adjacent DQ factors O(R⁻¹), yielding bound C u⁴R⁻²(u²R²)⁻²=CR⁻⁶. Paths never meeting kernel decay exponentially. Uniform absolute four-form tail O(R⁻⁶) holds for u≥1 and is integrable for every fixed u>0. For homotopy transgression one u∂ₜQ and three u dQ's are bounded before their factors u; two antibrane positive intervals among the four cyclic heat positions still give O(R⁻⁴). Its sphere flux vanishes. Stokes shows ∫jᵤ invariant. At H=Φ=0, k ABS blocks plus one flat line give exactly k. Tail bound prevents unobserved escaping spatial mass in the u→∞ limit.

**Signs and global partition.** D308 winding convention (24π²)⁻¹∫tr(U⁻¹dU)^3=−k. For the simple column z take U=(v,z/|z|), v=(conj z₂,−conj z₁)/|z|. This map has winding +1 in the complex column orientation, so Σdᵢ=−k. For w=z/|z| and A_w=w†dw, at w=(1,0) on the oriented sphere, A_w=i d(Im z₁), dA_w=2i d(Re z₂)∧d(Im z₂). Thus ∫A_w∧dA_w=−4π²; A_v=−A_w has the same CS integral. Normalized CS ∫A∧dA/[2(2πi)²]=+dᵢ/2 through the outward-from-defect sphere, smooth frame correction vanishing as sphere shrinks. A global residual line section exists on ℝ⁴∖{xᵢ} since H²=0; large-sphere flux vanishes by exterior asymptotic. Stokes on the punctured region gives

    exterior ∫ch₂(K) = −Σdᵢ/2 = k/2,
    total localized core = −Σdᵢ/2 = k/2.

A simple core contributes half its signed degree under the chosen orientation, not independently quantized D(-1) brane charge. Opposite-degree defects can occur. Total protected charge remains k.

## 5. Exact coalesced charge split, arbitrary k

Take all Φμ=0, H≠0, a=||H||, h=H†/a, q=Iₖ⊗(x·σ), r=|x|, qhat=q/r. Then Δ†Δ=r²I+H†H, exactly 2k−1 light singular values r and one heavy n=√(a²+r²). Surviving line on exterior:

    V=(r,qhat H†)^t/√(r²+a²), A=f(r)α, f=a²/(a²+r²),
    α=h† qhat†d qhat h.

Let ρ=(I+p·τ)/2 be the reduced spin density of normalized h∈Cᵏ⊗C². Write qhat†dqhat=σᵢωᵢ (identity on Cᵏ suppressed), giving α=−i pᵢωᵢ. From dω₃=−2ω₁∧ω₂ and cyclic permutations, ∫S³ α∧dα=+4π²|p|². Normalized small-sphere CS is −|p|²/2; large sphere zero. Exterior ∫ch₂(K)=+|p|²/2. Directly F²=2f f' dr∧α∧dα, because dα∧dα=0 on S³; this verifies local integrability and radial integral.

The full weak current has mass k−|p|²/2 at origin. To establish not merely iterated cutoffs: set b=−q h, smooth unitary

    U=[[a/n,−b†/n],[b/n,I−bb†/(n(n+a))]].

It maps first basis vector to heavy normalized image (a,b)^t/n and fixes (0,w)^t when b†w=0. For P onto ker H, b†qP=0, so rotation gives **exactly homogeneous** light block −qP, not just linearization. The flat block reference has one invertible heavy scalar and a homogeneous 2k×(2k−1) light profile with paired singular values r. Its degree-four heat density at u=1 is absolutely integrable. At x=rθ the finite Duhamel expansion contains polynomial simplex J_{h,l}(r²) weights, bounded angular coefficients, and at least two positive intervals. Their asymptotics have integer inverse r² powers and exponential terms, so leading possible order r⁻⁴. Homogeneity gives jᵤ(θ)=u⁴j₁(uθ); the constant-rank projection limit at unit θ is zero in degree four since the kernel connection depends only on three angular coordinates. Thus the r⁻⁴ coefficient vanishes identically and the density is O(r⁻⁶), uniformly in angle. Absolute integrability and scaling imply the flat reference contributes a signed point mass. The ordinary-connection transgression bound §3 also applies (min positive singular value r, kernel only even); it gives no additional delta. Combining with the exact finite-u total and exterior integral proves

    jᵤ ⇀ (k−|p|²/2) δ₀ + F∧F/[2(2πi)²],
    ∫_{x≠0} F∧F/[2(2πi)²]=|p|²/2.                         (3)

For k=1 spin reduced state pure: |p|=1, core 1/2. For k≥2 a maximally entangled H† gives p=0, exterior curvature identically zero and core k; product H gives |p|=1 and core k−1/2. Different profiles with equal topological charge can have different localized/exterior partitions. Generic separated simple defects give k/2+k/2, unlike these coalesced profiles. Collision and infinite-slope limits therefore need not commute as charge partitions; total protected charge remains k. No extrapolation to arbitrary noncommuting multi-defect profiles.

## 6. Significance and limitations

The signed clutching degree is not the localized RR density of the rectangular tachyon chart: it combines defect and surviving-line curvature. Dropping the exterior connection can give the wrong representative even for the protected constant RR C₀ WZ coupling, independently of the positive D308 heat-core weight. These are finite-dimensional, primary-source-supported topological coupling diagnostics, not evidence of a fractional standalone D(-1) brane, exact NSNS cancellation, or changed semiclassical sector weight. Exact-form changes can move charge between regions while preserving total; nonconstant RR probes have derivative corrections beyond the protected coupling. Thus we do not claim partition pieces are separately measurable charges or universal quantum predictions, nor infer the physical steepest-descent contour or D315 subleading coefficient.

Reproduction: run check_d330_rr.py, exact matrix path enumeration, ABS sign check, independent radial quadrature of the 2×1 kernel, coalesced Berry integral for multiple H and p. All checks pass; proofs of convergence are analytical. Independent agent cross-checks from this round agree with the core half-charge and coalesced exterior formulas; no human specialist review.
