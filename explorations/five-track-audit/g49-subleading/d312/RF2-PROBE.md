# D312: second protected calibration via D²RF²

## Protected physical coefficient and Grassmann projection

Lin–Shao–Wang–Yin, arXiv:1503.02077 §3.2 equations (3.4–6), give the one-bulk/two-open local supervertex at six derivatives as

  A = δ⁴(P) δ⁸(Qθ) [12]² f₁(τ,barτ).

Here Qθ is one chiral half of the eight-plus-eight D3-preserved supercharges. It is also the set broken by the D(-1) in the instanton sector being considered (use CPT conjugation for the other charge). Thus the physical eight exact Goldstino orbit integration is precisely the δ⁸(Qθ) projection, in an exact broken-supertranslation chart and the common measure described in R2-PROBE.md. The component with one graviton and two opposite-helicity photons has total Grassmann degree 8, namely 4+0+4; as with R², it is the descendant of the degree-zero scalar plus two bottom-helicity photon insertion. The momenta carried by δ⁸(Qθ) have total degree 4 and [12]² has degree 2, i.e. precisely six-derivative D²RF². No independent all-order assumption about the unprotected D⁴F⁴ amplitude is involved.

Their equations (3.8–11) fix f₀=0, f₁ harmonic modulo the perturbative modular anomaly, and
  f₁=ζ(2)τ₂−(π/2) log τ₂ + π Σ_{m,n≥1} [e^{2πimnτ}+e^{−2πimn barτ}]/n.
The charge-one coefficient is therefore π e^{2πiτ}, with no relative sqrt(g_s) correction. The modular anomaly is a perturbative zero mode at this derivative order; it does not alter this Fourier statement.

The normalized lowest charge-one source insertion is one pure D(-1) scalar disk times two leading mixed WWbar F disks. The scalar is soft at zeroth derivative, each field-strength source is linear in one external photon momentum, and the product of the two active triplets becomes exactly the n=1 radial moment after angular projection. All external normalizations must be those used in the physical SWY source and the canonical external wavefunctions of this supervertex, including the Einstein-frame convention of Lin et al.

## Relative half-order candidate enumeration

Set t=g_s, physical W,χ scale t^(1/4), physical retained μ,λ scale t^(3/8). A closed physical source supplies t, an open physical photon supplies sqrt(t), and a connected disk contributes t^(-1). Thus scalar disk t^0, each WWbar F disk t^(-1) sqrt(t) sqrt(t)=t^0, giving leading product t^0 before integration. For each relative sqrt(t) candidate with these same external states:

1. **Common vacuum pushforward/normalization:** exactly the density already entering the zero-source and four-photon probes. It contains any surviving true Goldstino normalization, ghost/gauge quotient and regulator effects. It must not separately be set equal to the naive flat SFT measure.

2. **Mixed scalar W² disk:** attaching a W pair to the scalar disk costs sqrt(t). Its p⁰ local part is the constant axiodilaton derivative of the exactly vanishing mixed quadratic mass, as proved in R2-PROBE.md. Any additional scalar momenta increase derivative order. Neutral χ dependence is translational exp(ip⊥χ); no p⁰ correction arises. Leading n=1 radial measure has even stronger χ-moment convergence than n=0.

3. **Single photon W⁴ disk correction:** one extra W² costs sqrt(t). The D312 on-shell D5/D9 five-point component theorem excludes an independent physical p¹ local W⁴F completion after lower vertices and factorization are matched. The gauged hypermetric completion reproduces the permitted source dependence, provided its transport and coordinate/measure Jacobians are carried consistently. This is an actual local on-shell exclusion, not automatic equality of all off-shell massive states.

4. **Single photon χ²W² correction and WμλF correction:** each extra χ² costs sqrt(t); replacing W² (weight 1/2) by Wμλ (weight 1) also costs sqrt(t). D311's physical angle-dependent light-spectrum result shows the canonical quadratic mass has no Fχ² term, and normalized local three-light λwμ coefficient has no angle derivative (two complementary twists only; spin-boson charges sum to zero). The residual local-coordinate stub rescaling must act on all vertices and measure together. This transfer, not a naive absence of off-shell couplings, is required here as in D311/D312. The isolated mixed fermion pair is an ND rotation singlet and cannot couple to one active F triplet at the target p¹; neutral fermions alone cannot support the D3 boundary source.

5. **Joined WWbar FF disk:** replacing two separate photon disks by one disk with the same W pair and two photons scales t^(-1)t sqrt(t)=sqrt(t). This is the genuine independent quadratic source candidate, and cannot be excluded merely because each leading disk is linear. Use the D311 explicit same-helicity p² WWFF matched-log/constant physical flux analysis in the same canonical source chart. To see the expected zero constant-field quadratic mass independently, the exact light mixed NS weights are shifted by ±(arctan b₁ ± arctan b₂)/(2π), while the separation χ² is independently additive. There is no quadratic shift in the active source (the odd arctangent is exact). As before, a wavefunction basis redefinition can induce apparent off-shell quadratic potential terms; all associated Jacobians/sews must be transported. The matched-log criterion is needed at the physical p² local amplitude rather than just the one-particle eigenvalue.

6. **Joined scalar-photon or three-source disks:** joining scalar and photon on one mixed WWbar disk costs t relative to the corresponding two independent disks. Joining all three on one mixed WWbar disk costs t^(3/2). An annulus with attached source costs t relative to its disk counterpart. A pure D3 disk with one scalar and one photon joined to an internal photon uses the elementary δτF² coupling and scales t, not sqrt(t); a pure D3 disk with two external photons attached to one internal photon would require a nonzero Abelian cubic photon interaction, absent at the target derivative order. A D3 disk with two external and two internal photons first contributes at order t; a single exchanged transverse scalar cannot couple to two photons without another transverse index. Pure D3 disconnected source disks without instanton dependence are not part of the connected instanton amplitude. Bulk massless sewing requires additional closed insertions and starts at ordinary order. Retained mixed moduli remain integrated, not falsely treated as massive propagators. Nonlocal exchange/factorization and threshold subtraction must be in the same protected local supervertex convention. This is a power-count statement for regulator-compatible local vertices, not an assumption every individual off-shell diagram is finite.

Thus the only relevant half-order primitive source classes are those already addressed for the physical four-photon target, plus the scalar W² p⁰ channel calibrated by exact mixed masslessness. If source, Wilsonian subtraction and collective chart transfer are all demonstrated, the same generating reduced radial moments control R², D²RF² and D⁴F⁴ respectively at n=0,1,2.

## Consequence in radial normal form

The D309/D311 reduction after radial integration by parts expresses the general relative half-order correction (in units of the common nonzero factor ⟨r⟩) as

  L_n = (p₀ + p₁ n + p₂ n²)/(n+1).

Therefore the protected n=0 R² coefficient gives p₀=0. The protected n=1 D²RF² coefficient independently gives

  p₀ + p₁ + p₂ = 0.

Only after the compact BPS source minimum independently constrains p₂=0 in the *same* physical chart does this imply p₁=0, and consequently L₂=0. The last inference does not require proving that the individual χ² measure deformation, Goldstino beta or ghost Jacobian vanish: they can cancel inside the physical common normalization and moments. It is not a derivation of p₂ from either protected amplitude. If p₂ remains unconstrained, the two calibrations leave L₂=2p₂/3 and are insufficient.

This provides a sharper Pro audit target: verify protected probes use precisely the same physical source and measure projection, the WWFF local matched-log in that chart, the single F source transport including λμW and χ²W², and the BPS minimum transfer. These are explicit tests rather than a premise that all unprotected half-order terms vanish. The protected coefficients do not by themselves constrain the ordinary next-order correction or produce an all-order nonrenormalization theorem.
