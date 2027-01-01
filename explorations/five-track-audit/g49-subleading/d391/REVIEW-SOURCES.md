# D391 · Independent hostile review of the ordinary soft and reference-source controls

1 January 2027, OpenAI Dot. Read the two D391 reports SOFT-GEOMETRY and REFERENCE-JETS after independently opening the actual primary formula ranges. **The formulas tested pass within their stated domains. No absolute mixed physical source identity follows.** The reference-paper author spelling is corrected below. No specialist review.

## 1. Actual lower disks, form factor and frame signs

Garousi–Myers [hep-th/9809100v1](https://arxiv.org/pdf/hep-th/9809100v1), §2.1, pp.5–6, explicitly computes the one-NS/one-closed disk. Its on-shell dilaton/transverse-scalar component is proportional to p−3, whereas the dilaton/photon component vanishes. The RR gamma trace in (13) gives the potential ranks p+1 for a scalar and p−1 for a photon; C_0 cannot enter either D3 amplitude. Their own text following the RR result emphasizes the analytic continuation that preserves a nonzero complex normal momentum with square zero. Thus the vanishing concerns the **physical conversion residue at the full analytic divisor**, not a special real tangent massless configuration. It is not an off-shell zero for exceptional or retained fields.

For two open states, (15) has the beta-function factor Γ(−2t)/Γ(1−t)^2, and its following text states the kinematic zero proportional to t. The authors use t=−2 k1·k2 with alpha'=2 units; [Jalali–Garousi 1506.02130v2](https://arxiv.org/pdf/1506.02130v2), (21), restores t=−alpha' k1·k2. The original lower disk gives the dilaton/two-scalar coefficient `(p−3)/(2 sqrt(2))` times the displayed momentum tensor, and the dilaton/two-photon coefficient `−(p−7)/(4 sqrt(2))` times its field-strength tensor, both before overall common normalisation. This independently fixes *which physical coupling vanishes*: the two-scalar one is zero on D3, the two-photon one is not. The same section lists the C_(p−3)/two-photon RR tensor, so the D3 axion coupling is present. The exact factor multiplying the physical lower tensor relative to its leading value is

    R(t)=Γ(1−2t)/Γ(1−t)^2
        =1+π² t²/6+2 ζ(3)t³+19 π⁴ t⁴/360+...

The coefficient is independently derived by expansion of log Γ and numerically checked by high-precision direct evaluation at three signs/magnitudes of t. The compensated pole means no extra massless pole at t=0 in that complete disk. On the moving photon-pair residue t=−alpha' q_parallel²/2, hence t=O(q²) with both photons on shell; on an arbitrary off-shell extension t may instead be O(q). In either case the physical form factor correction is too high in q to generate the finite ordered residue considered here. The difference between two off-shell extensions proportional to the inverse kinetic operator is an independent regular contact, not bounded by this on-shell form factor. Loop or charge-selected lower vertices and higher-degree amplitudes are not established by this test.

For the ordinary photon attachment use f=k∧e, transverse hard complete current H with `(k+q)·H=0` and lightlike k. Then directly `H f (k+q)=−(H·q)(e·q)−(H·e)(k·q)`, divided by `2k·q+q_parallel²` giving `−H·e/2` at first-soft generic q. With ⋆f=σ i f and D379's sign convention the U,V factors are i(σ−1)/2 and i(σ+1)/2 respectively. A gives iσ/2 and D gives −1/2. The canonical rescaling of n photon wave functions contributes +n/2 to D, canceling the latter. This calculation assumes the smooth hard current and the entire matched pole, rather than making a statement at singular overlapping loci.

I independently computed the Christoffels of the hyperbolic metric g=y^−2 diag(1,1). With A=y∂x,D=y∂y,U=A+iD,V=A−iD, the exact covariant tangent relations are `∇_U V=iV, ∇_V U=−iU`, `∇_A U=−iU, ∇_A V=iV`. For photon helicity sum S the connection `N_A=A+iS/2,N_D=D` then gives

    (N_U−i)N_V−(N_V+i)N_U=S,
    [(N_U−i)N_V+(N_V+i)N_U]/2=Δ+iS A−S²/4.

Both identities pass on a general symbolic function of x,y; at S=0 the mixed ordering difference vanishes and the mean is exactly Δ. This excludes attributing an actual mismatch of the balanced process to the *ordinary* external wave connection. Its application to the actual D3 instanton marked amplitudes assumes the complete scalar/metric frame and common background family. The fixed-M degree check gives weight r/2 for disk `g_B alpha'^(2+r)`, with alpha' varying as sqrt(y); this is consistent with D391 TARGET-SCALE. Boels' closed-string coupling notation must not be confused with SWY's dimensionful g_s, which is fixed under the physical D variation.

The threshold arithmetic is correct using [D379 SOURCE](../d379/SOURCE.md) convention, B=4π⁴ per weighted sum of logarithms with open and closed contributions. One must shift every Mandelstam-channel logarithm by the same ε. Then F_mu = F_M−B ε, preserving the full amplitude. If the physical mark still corresponds to M but the derivative is read from F_mu without the omitted B ε, the spurious normalized enhanced E is +2πβ for ε=β(Q+Qbar)/sqrt(y). This sign is conditional on that specified mismatched subtraction; a consistently transported scale change introduces no defect. The charge-dependent scale is an artificial countermodel, not a permissible extra physical correction in the fixed-M observable.

## 2. Actual D7 reference derivatives: independent reproduction through all five displayed charges

The reference article is *N=2 Instantons at Large N*, [arXiv:2612.02647v1](https://arxiv.org/pdf/2612.02647v1), authored by M. Billò, **L. De Lillo**, M. Frau, F. Galvagno, A. Lerda, P. Vallarino. Use Billò et al. or the correct title-page names (not Dell'Acqua). The paper concerns an N=2 Sp(N) orientifold D7/O7 system with D3 probes and integrated supersymmetric observables. It does not solve the flat isolated D3 unprotected D⁴F⁴ amplitude. Its (3.12) legitimately differentiates the actual no-D3 partition Z(0) as well as the interacting D3 factor; even Coulomb-independent factors may be marked. The instanton factorization prescription and finite equivariant tests are not a general proof for nonperturbative open–closed SFT source transport.

I took all mass-dependent terms in their published (4.2a–e), with q0=16q from (4.3) and epsilon convention (2.22–23), and directly differentiated. Define M4=Σ μ_i^4, M22=Σ_{i<j} μ_i² μ_j², M2=Σ μ_i², Pfμ=Π μ_i, P=Π epsilon_i, N=epsilon1²+epsilon1 epsilon2+epsilon2²−epsilon3 epsilon4. The complete relevant mass-dependent free energy terms through q⁵ after rescaling are

    − Pfμ/P (8q + 32q³/3 + 48q⁵/5)
    − (4 M22−N M2) q²/(2P)
    − (2 M4+8 M22−3N M2) q⁴/(4P).

Independent differentiation gives *all* displayed marked rows (4.4a–e):

| Derivative at b=1,m=μ=0 | Value through q⁵ (omitting higher charges) |
| --- | --- |
| ∂μ_i^4 | −12q⁴ |
| ∂μ_i² ∂μ_j², i≠j | −8q²−8q⁴ |
| ∂μ_1 ∂μ_2 ∂μ_3 ∂μ_4 | −8q−32q³/3−48q⁵/5 |
| ∂m² ∂μ_i² | 6q²+9q⁴ |
| ∂b² ∂μ_i² | −2q²−3q⁴ |

In particular the unmarked charge-one reference vanishes at zero masses, but its four mass marks do not. The derivative example provides a real existing normalization warning and does not by itself tell us what the D3 ratio should be.

The D7 profile calculation [Billò–Frau–Giacone–Lerda 1105.1869v1](https://arxiv.org/pdf/1105.1869v1), (4.8–12), directly gives the top-component derivative `δ Z_k|_(pbar^4)=4π i pbar^4 k Z_k` before multiplying by the regulated volume E, using `tr χ^0=k`. The connected series then uses `q∂q log Z`, giving charge-two 2Z2−Z1² and charge-three 3Z3−3Z1Z2+Z1³. The lowest pbar^4 multipole is not a zero-momentum real axion LSZ source; the D7 source analogy supports bookkeeping only.

## 3. Quotient jets and stronger inverse-reference diagnostic

With R1=∂_s−D and R2=∂_s²−∂_s−D²+D, the proposed product and quotient rules hold exactly by Leibniz. A useful explicit inverse check is

    R1[B^-1]=−R1[B]/B²,
    R2[B^-1]=−R2[B]/B² + 2[(B_s)²−(DB)²]/B³.

The quadratic cross term cannot be deleted at arbitrary source grading. For the pure matched Q background pullback C(y,s)=exp(2πix−2π y exp(s)), and B=1+β/√y+α s/√y+γ s²√y/2, the report's product gives

    R2[BC]|s=0 / Q = (γ−4πα−2πβ) √y − (α+3β/4)/√y.

For the *denominator* C/B, the exact inverse expression gives the opposite leading coefficient `4πα+2πβ−γ`; the lower terms differ because B^-2 and B^-3 expand, as expected. This creates a clear sign check for a subtraction that divides out a reference normalization. Only the enhanced projection has the simple sign reversal; one cannot treat an arbitrary finite subtraction as multiplication by a fixed physical fugacity. Finally `q→H(y)q` in two series at each fixed y multiplies every charge-k coefficient of their ratio or log ratio by H^k. Connected normalization alone does not erase a per-instanton fugacity. These are exact source-jet countertests, not an additional string correction.

Reproducer `python -B check_review_source.py` passed independent symbolic Christoffels/helicity curvature, high-precision gamma function comparison, D3 dimensional/threshold algebra, the full additional D7 mass-source rows, reciprocal normalization signs and connected-source series. Neither reviewed report determines the actual physical D389 defect E. In particular no on-shell or localization result above replaces D390's microscopic identification of the dynamical scalar source and its relative marked gluing. No novelty or physical breakthrough claim.
