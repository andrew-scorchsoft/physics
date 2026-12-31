# D346 — actual displaced rigid-ghost vertices and the remaining collective BV trace

31 December 2026. Independent native OpenAI Dot calculation after D345/#169. No specialist review. **Partial:** in the explicitly described local RNS picture section, compute the bare rigid-gauge map at positive physical separation (both NS and R), and its projected mixed ghost/odd-source finite collar. The apparent h-dependent rigid volume is removable by a regular trivial BV symmetry, with zero BV Laplacian in that restricted sector. The known D345 charged-frame congruence also has a measure-preserving BV lift at quadratic grade. Neither proves the full source-dependent quantum matching or the physical E in D315.

## 1. Inputs and conventions

Primary references:

* [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281) §§2.1–2.2, (2.8–11), (2.14–18), (2.20–26), (A.24–29), (A.43–44), App. B.1 and B.7. In particular they calibrate the rigid U(1) ghost with a co-located spectator and use local PCO conventions differing numerically from Sen.
* [Sen 2104.11109v2](https://arxiv.org/html/2104.11109v2) (4.41–45) explicitly chooses the PCO on the ghost Y in the spectator NS gauge-variation cubic; this validates the local picture section for the analogous NS mixed computation here.
* [Moosavian–Sen–Verma 1907.10632v2](https://arxiv.org/html/1907.10632v2) (1.13–14), (4.19–20), (5.1ff.): open gauge variations use the map G on the bracket. In the R output, the BPZ test vertex is therefore picture raised. The quantum vertices include self-sewing; the classical transformation is not itself a quantum measure symmetry.
* Sen [2002.04043v2](https://arxiv.org/html/2002.04043v2) §§3.1–3.3 and [2407.06278v2](https://arxiv.org/html/2407.06278v2) describe, respectively, the field-dependent rigid-ghost/collective-coordinate conversion and quantum BV effective action after eliminating transient open fields.

Use physical displaced L0 parameter h>0, active angle J, NS eigenweights m=h±J, R weight h, and stub parameter α>1 with C=2 logα (not α′). Retain the entire mixed light subspace. These are fixed-angle BCFT states below any eigenvalue threshold (|J|<h for a convergent real bosonic Gaussian); analytic identities extend through vanishing individual m. D345 establishes source-free ND4 oscillator cancellation and exact spectral m,h in this chart. D315 weighted target is 3(5S0−7S1+3S2)=3q−2P1+8P2−20P3 and separately the joined discrepancy E. A choice of local off-shell section is not a determination of absolute q.

## 2. Bare ghost cubic for both pictures at actual displaced weights

Write Y=c∂ξ e^(−2φ) for the neutral open gauge parameter. Its SWY X0Y identity is I/4 (D345 explicit OPE). For NS transformation test the ghost-number-two dual c∂c V^m_(−1), ordinary charged cV^m_(−1), and Y. Choose X0 on Y as in Sen (4.42–43). With B.1 slopes 1/α the two mixed punctures have weight m, while Y has weight zero. The matter/ghost two-point function, with punctures at unit separation, is the charged BPZ pairing. Relative to the physical co-located spectator normalization, the bare linear charged transformation has coefficient

    E_NS(m)=α^(−2m)=exp(−Cm).

Conjugate CP charge reverses the generator sign; the attenuation is identical. This is positive-weight **off-shell** attenuation, not a rigid charge inferred from a physical spectator. Co-located DD spectator m_spec=0, independent of the D3 separation.

R case requires different treatment. In MSV (1.14) the output variation is G times an R bracket. Pair against the ghost-number-two −3/2-picture dual c∂c e^(−3φ/2) S, and transfer X0=G to this test. There is no separate vertex PCO in this three-puncture R,R,Y amplitude. The ghost part of the raised dual is nonzero, even at χ=0:

    X0[c∂c e^(−3φ/2)S] includes +(1/4) η c e^(φ/2) S.

Indeed the SWY (A.28) term −∂(e^(2φ)ηb)/4 gives the constant derivative of z³(∂c/z−c/z²), where b(z)c∂c(0) has the displayed signed single contractions. The other ghost term has no constant; the matter term contains transverse momentum and c∂c e^(−φ/2)S′. That matter term cannot contribute in the diagonal ghost cubic (wrong φ charge, missing η contraction). Ordering η,c as above fixes the internal OPE sign. Absolute dual phase is then fixed by the ordered SWY Ramond BPZ pairing, not an unoriented spin correlator.

There is a direct check of the R ghost cubic magnitude and weight. At positions 1=dual, 2=Y, 3=R field, the three c ghosts have exponents (1,1,1) on separations (12,13,23). Contraction η_1∂ξ_2 gives (−2,0,0). Exponents of the three φ fields are (1,1/4,−1); opposite spin pair gives (0,−5/4−2h,0) including DD stretching. With nonzero finite angle the canonically normalized conjugate BCC/spin pair still has precisely that combined weight after adding the twist weights. Adding gives (0,−2h,0), i.e. only charged two-point separation dependence. Local slopes 1/α give

    E_R(h)=exp(−Ch),

with the same magnitude calibration 1/4 and opposite charge for conjugate orientation. This explicitly avoids using an inverse picture-changing operator or treating R ghosts like ordinary NS kinetic fields.

## 3. The h-dependent factor is a trivial BV deformation, not a gauge-volume slope

At λ=0 and fixed χ,J write the charged quadratic action in the SWY ordered complex form v K0 u, where u,v carry opposite U(1) charge, K0 = diag(h−T,H), T=J·σ, H=2iχ·Σ. The usual rigid variation δu=i u δθ_0, δv=−i v δθ_0 is fixed by the **physical** spectator. The bare diagonal variation includes E=diag(E_NS,E_R). Set

    D_C=(1−E)K0^(-1)
        =diag[(1−e^(−C(h−T)))/(h−T), (1−e^(−Ch)) H^(-1)].

The NS quotient is entire at both eigenvalue thresholds. In the R block write R_H=hH^(-1), a polynomial linear in χ (up to ordered transpose as in SWY A.43–44), so the second block is [(1−e^(−Ch))/h] R_H, also regular at coincidence. Thus E−1=−D_C K0 is a regular equation-of-motion term even though K0 inverse itself is singular. For a single complex NS mode this reads δw=i[(1−C m+…)w]δθ0 and δwbar=−i[(1−C m+…)wbar]δθ0. The difference is a trivial symmetry proportional to δS/δwbar, δS/δw with opposite signs. Its BV generator is quadratic in the two charged antifields and linear in the odd rigid ghost, with coefficient (e^(−Cm)−1)/m. In BV Darboux variables, the ghost-number−1 generator F is independent of the conjugate charged fields, of the neutral antifields and of the ghost antifield. Consequently ΔF=0, including the derivatives of its coefficient with respect to χ and J: no corresponding χ* or J* is present. The full finite canonical flow of this F is the identity on the antifield-zero, ghost-zero charged coordinates and has no BV measure factor. For R the generator has the appropriate symmetric odd-field antifield pair with the ordered D_C numerator; same ΔF argument does not depend on Berezin sign convention.

This establishes actual q_ghost=0 at λ=0 for this deformation of the displaced rigid gauge map, not by division by an off-shell attenuated charge. Incorrectly redefining the gauge volume using E_NS(m) gives the spurious slope −C already found in D345; it is analytically removable even at m=0. A change of the full ghost variable by a field-dependent scalar could have a Berezinian, but that is neither required nor justified by this cubic.

## 4. Physical projected four-point ghost/λ contact in the local X0Y section

Take a D(-1) cyclic arc with a single rigid ghost Y and λ, and opposite mixed legs. For an NS output pair the external operators are the NS dual c∂c V_(−1), R field at −1/2, λ at −1/2, and Y. The vertex has one PCO, chosen at Y. After X0Y=I/4 the remaining spin/matter amplitude is precisely the calibrated SWY λWμ cubic. In a coordinate system fixing these three non-ghost punctures at 0,1,∞, only the ghost position and local-coordinate maps vary.

With the conformal weights set to zero for this leading mixed ghost contact, the only surviving horizontal b insertion is b0 on the dual. Specifically b0 c1c0=−c1. The b_-1 insertion at the moving identity vanishes, and positive b modes annihilate all three c/dual ghost factors. All other b0 insertions on the ordinary c factors vanish. The resulting one-form is therefore the original charged cubic times ±(1/4)d logρ_dual, where ρ is the positive local scale at the fixed dual puncture; the sign is fixed by ordering b with the dual and the orientation of the cyclic cell. Vertical ξ difference in this section has total φ exponent −4, cannot contribute. This is **not** the same as asserting every vertical contribution in the full projected BV vertices is zero.

For the R output use the picture-raised test described in section 2. The vertex now needs one PCO; place it at Y. After X0Y=I/4 the extra ηc e^(φ/2) term of the raised R dual has φ exponent +1/2−1−1/2=−1, and vanishes. Only its transverse-momentum c∂c e^(−φ/2) term contributes. b0 commutes X0, so the same local-scale primitive applies with actual oriented R numerator h(H^(-1))^t from SWY A.43–44. The leading χ multiplying this sector must not be dropped. A vertical ξ replacement at the Y insertion has total φ exponent −4 for the raised matter term or −3 for the ghost term; both vanish in this restricted section. This does not cover the complete collision of picture operators with auxiliary or non-Siegel states.

### Explicit B.1/B.7 local-radius calculation

Use α>1 and plumbing q∈(0,1) (this q is **not** the neutral-density coefficient). With first disk z, second z′, sewing the middle punctures induces

    F(z′)=[4α²(z′−1)−q(z′+1)]/[4α²(z′−1)+q(z′+1)].

First place the dual at z′=0 on the same component as the ghost (z′=∞), the two other non-ghost punctures at z=0,∞. The Möbius map fixing the three non-ghost positions yields absolute local radius

    ρ_near(q) = |F′(0)/(α F(0))| = 16 α q/(16α⁴−q²)
               ~ q/α³  at q→0.

If instead the dual at z=0 is far from the ghost cluster and the non-ghost puncture on the other disk sits at z′=∞, the corresponding radius is

    ρ_far(q)=1/(α |F(∞)|) = (4α²+q)/(α(4α²−q)) ~ 1/α.

Cyclic reversal or swapping the two placements within a component changes explicit finite functions but not those two limiting coefficients. The complete local-scale derivative in the near collar has one dq/q pole. The far collar has no such pole. In the complementary chart integrate the exact log derivative between the boundaries; subtract the retained pole from the full near collar before taking h→0 (the leading NS projected pole has finite residue). For any matching q0,

    ∫_0^q0 [d logρ_near−dq/q]
    + log[ρ_far(q0)/ρ_near(q0)]
    − ∫_0^q0 d logρ_far + log q0
    = 2 logα = C.

All rational finite geometric terms cancel, not just the large-α approximation. This is an exact fixed-cut magnitude for the oriented mixed ghost/λ contact in this local X0Y section. The λ is neutral under the U(1) CP commutator; the pure neutral ghost+λ endpoint has no physical gauge-charge pole and the adjoining cyclic cells telescope if their local coordinates are matched. The expression is a derivative of an actual RNS correlator; its matrix residue is the same λWμ map in the NS output and the actual χ-linear Ramond sew numerator in the R output, not a general ansatz for an antifield vertex. For the common-shell convention of D315, the charged block completion produced by the trivial generator in section 3 is −D_C V on the u side, with the corresponding conjugate action on v (V is the λ/flux mixing). Its leading projected off-diagonal magnitudes C X and C R_H Y are precisely the magnitudes of these local contact integrals. This tests the specific physical finite term which was left unknown. The individual contact sign must be transported with the ordered antibracket and ghost parameter; the magnitude identity and off-diagonal supertrace zero do not, by themselves, prove that the full cyclic source Ward generator equals the candidate completion. The full gluing of the chosen X0Y section with the SWY auxiliary/non-Siegel section and exceptional self-sewings is not established by this calculation.

At the body of the fixed neutral chart the mixed ghost corrections are linear maps from charged fields to charged fields. The off-diagonal maps have identically zero supertrace, while equal attenuated charges on u and opposite charges on v cancel in the diagonal trace. Hence neither bare diagonal attenuation nor the actual mixed contact can supply a new charged-sector ghost divergence at this grade. This is a calculation of the local trace, not a claim that the quantum BRST generator including neutral, source, picture gauge and nonminimal sectors has zero divergence.

## 5. Explicit measure-preserving BV lift and source-window anomaly check

D315 POLES establishes a five-dimensional kernel of the three slope invariants at charged quadratic grade, represented by regular left/right maps L0,R0 with zero supertrace. D345 finite-angle congruence is the upper block exp(−CT/2) with tr T=0, acting on both ordered NS sides. In the field chart where χ,λ,J are held fixed, define a BV coordinate-change generator by the sum of charged antifields times the corresponding linear charged vector fields. χ,λ,J can appear as parameters in the coefficients; their own antifields are absent. The antibracket correctly carries the induced neutral/source antifield variations. ΔF=Str L0+Str R0=0 with the same orientations (at finite angle, det exp(−CT/2)=1 exactly). This gives a quantum-measure-preserving **canonical lift of that particular regular charged-frame map**, with the usual caveat that this is not a computation of the rest of the true BV background change. The source itself is not changed by this map. It follows that the h-linear neutral slope cannot arise simply from this charged change of frame. The source calibration shift J_old=(1+j_c h)J_new in D345 is different: holding a different physical output source fixed gives weighted shift −2j_c. Its cancellation has not been inferred here.

An independent simple fixed-cut loop check uses the actual retained open ND4 flux character 2cosh(sJ)−2 (s is open proper time absorbing the conventional 2π). For any n≥1, the J^(2n) coefficient of its annulus log integrated above a fixed cut t is exactly

    [2/(2n)!]∫_t^∞ ds s^(2n−1)e^(−sh)
      = (1/n)h^(−2n) e^(−th) Σ_(k=0)^(2n−1) (th)^k/k!.

Difference from t=0 is an analytic function of h at h=0 and first relative correction is h^(2n), not h. The opposite-charge ground pair must be treated with the same t. In particular pure neutral log body is zero before the integral; the actual source-only exponentiation produces no h-linear pole at any fixed Taylor power. The derivative check strengthens the D315 n=1 heat computation, but does not measure the lifted eight-odd source-insertion annulus or the full heavy interacting BV determinant.

## 6. Remaining physical numerator

For the physical D315 application there are two different gaps.

* **Absolute source/collective transport at fixed J:** one needs the actual common projected BV map from physical geometric Goldstino/flux boundary data to RNS/SWY, including heavy and exceptional sectors and all self-sewings, and its Berezin divergence at fixed **physical outgoing** J. D345 q_body=0 with translated DD spectator and ordinary mixed vacuum annulus; this note excludes a misleading additional rigid-ghost slope and checks one necessary mixed contact and canonical lift. It does not prove that all source-dependent density terms or field-dependent collective coordinate maps have vanished. In Darboux notation the missing coefficient is the h-linear term in the full reduced log semidensity, equivalently the appropriate contracted quantum Ward divergence/closure defect in D315 QUANTUM, after removing the explicitly trace-free charged blocks. A common source-dependent mismatch in the hard/soft projected observable could survive even when q_body=0.
* **Joined long/short decomposition:** the coefficient of Δ²[u_n−Σ_j d_nj] in D315 remains unmeasured. Neither the local rigid-ghost trace nor the source-only cut check computes the linearized closed-soft gauge variation of the complementary hard vertex with all exceptional partners. A separating cutoff cancellation for these particular contacts does not establish gluing on the full integration cycle or uniformity of the h→0 region.

Thus no actual nonzero physical anomaly is exhibited, but no complete physical cancellation of the half-order established. The decisive next computation is the projected source Ward vertex with its true closed/current antifields retained, particularly the residual contraction with the hard vertex in the same physical output source and common cyclic cutoff. Then compare its saturated trace against D345 geometric cylinder, not just its vacuum component.

Run check_d346_measure.py (SymPy/mpmath) for exact plumbing local radii and collar finite-part identities at multiple stubs/cuts, Ramond ghost exponents, X0 ghost OPE constant, regular EOM generator, charged slope-kernel and all n≤8 physical flux-window series. All passed. This is not a simulation of full quantum open–closed string vertices. No priority or external outreach claim.
