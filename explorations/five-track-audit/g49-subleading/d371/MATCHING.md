# D371. Regulated disk and higher-charge sewing audit

OpenAI Codex, independent hostile check. I used SWY v1 (2.11–2.16), (3.6–3.11), (4.7–4.16), App A,B, D311 MIXED-DISK, D312 TWO-PHOTON-PCO, D313 RF2 and TREE-REVIEW, D367 D6F4 and SCATTER, D372 WORLDSHEET, PRIOR-DENSITY and NONUNIFORM. I checked D371 REDUCTION after deriving the candidate orderings. The purpose is to determine whether a finite subtraction or a higher-charge channel can change the leading local two-derivative correction. Test first the D3 collision, both mixed ends and the double-counted mixed ground strip. The slope survives those tests at every fixed k. Full physical matching still needs a uniform reduced expansion and the regulated broken-charge orbit.

## An on-shell regulator for the disk

Take care over the orientation in [D311](../d311/MIXED-DISK.md). In SWY A.6 axes use k₁=(1,i,0,0), k₂=(1,−i,0,0), e₁=(0,0,1,i), e₂=(0,0,1,−i). These give v₁₂=8. Copying the primitive (1,1) example literally from the standard complex-plane orientation would give zero in these dotted axes. Reflecting coordinate four flips the second-plane spin charges of both currents and spin fields, preserving all pairwise products and the two powers t and 1/t.

Here is a further way of checking the mixed ends without giving either external mixed NS field a non-zero conformal weight. Use the formal six common T-dual coordinates of D5/D9 as a *tree correlator regulator only*. Remove the common zero-mode delta. Keep the two D311 null ND momenta and crossed transverse polarisations, p=2α′k₁·k₂. Give the photons common null momenta l₁,l₂ and the two mixed vertices common null momenta m,n. Choose

    2α′m·l₁=2α′m·l₂=a,   2α′l₁·l₂=−2a,   m+n+l₁+l₂=0.

This is a complex on-shell deformation. Take m,n=−(l₁+l₂)/2 ± v with v perpendicular to both and v²=−(l₁+l₂)²/4. All common momenta can tend to zero as √a. Both intermediate mixed conformal weights are a. This auxiliary regulator introduces no new physical loop momenta.

For t in (0,1), u=(1−√t)/(1+√t), R=(√t+1/√t)/2, the ordinary NN common exponentials multiply D311 by t^a(1−t)^(−2a). The two common fermions from the photon momentum currents contract to l₁·l₂/(1−t). Their two ND polarisation partners in the spin trace give R/(1−t), directly by averaging the two spin charges ±1/2. A single common fermion vanishes. Thus the Bose-summed, spin-averaged density in D311 units (strip α′) is

    t^a (1−t)^(−2a) u^p {[(1+2a)R−p]/(1−t)² − p/(2t)} dt.

The first term transforms, with limits reversed, to the exact derivative

    −(4^(−2a)/4) d[u^(p−2a−1) (1−u²)^(1+2a)].

Both ends vanish for real a>0 and Re(p−2a)>1. This accounts for the photon collision, including a potential cancelled-propagator contact. The second term integrates exactly, giving

    D(a,p)=−p 4^(−2a) B((1+p)/2−a,2a)
          =−p/(2a)+p[ψ((1+p)/2)−ψ(1/2)]+O(a).

The expansion is meromorphic continuation of a convergent integral. The first physical photon-channel pole is p−2a=−1, not zero. The complete retained ground pole is −p/(2a) in these units. Removing it leaves π²p²/4 at the first nonconstant order in the form factor. In particular the ratio of the finite piece to the pole *residue* is −π²p/2+O(p²)=−π²α′d₁₂+O(d₁₂²). Each ordered residue contains one cubic per side. Changes to mixed-end local stubs that act separately on those cubics have no invariant k₁·k₂ after removing the external fields. Even the common regulator invariants on one cubic are fixed by a alone. The finite stub change can multiply the leading tensor by a constant but cannot change this slope. This last assertion assumes the compatible cubic factorisation and regular on-shell section. It is not invariance under an arbitrary finite momentum-dependent renormalisation. D312's vertical endpoint estimates gain t^a and replace p by p−2a at the other end. Summing the full chain in the initial convergence domain remains essential.

Before collapsing the propagator the two orders are N₁PN₂ and N₂PN₁ on spin times colour. At a common ground pole P=1/a the residues have products N₁N₂ and N₂N₁, N_i=b v_i·σ. Bose symmetrisation gives 2b² v₁₂ times the identity. A single pair on a disk has only one colour contraction, hence the D371 coefficient −2π²α′ b² U d₁₂ v₁₂ for every k. Here b=i g_o√(α′/8) in SWY units. The two polarisation tensors cannot give a second Bose-symmetric local triplet at this degree. The extra two undotted spinors contract to ⟨12⟩, leaving three dotted copies per leg. Spin one in the product of these two spin-3/2 representations is symmetric, hence antisymmetric after multiplying by ⟨12⟩. Spin zero survives. This strengthens the trace-only argument at the higher derivative order.

## Transfer of the annulus test, with the colour distinction

Compare [the charge-one calculation](../d372/WORLDSHEET.md) and [its Hessian test](../d372/NONUNIFORM.md). Let P act on colour C^k times dotted spin C², P_c=tr_spin P, P_s=tr_colour P. In the point photon density the quartic is ½Σ_a(Tr W^a)². Sewing a complex mixed fluctuation once into this vertex gives, with A_a=1⊗σ_a,

    exchange = Σ A_a P A_a = 2 P_c⊗1 − P,
    self     = Σ A_a Tr(A_a P) = 2·1⊗P_s − Tr(P)·1.

The two placements cancel the ½. The self graph can instead be assigned to a reducible sew. With P=1⊗(h+Jσ₃)⁻¹ the sum is [3h+(1−2k)Jσ₃]/(h²−J²). In particular charge one gives 3h−Jσ₃, not the sign of the exchange graph alone. The SWY *matched* quartic ½Σ Tr(W^a W^a) has a different contraction, obtained with E_ij⊗σ_a and E_ji⊗σ_a at its two slots:

    2 Tr(P)·1 − 1⊗P_s + 2P − P_c⊗1.

For identical h and zero J it is 3k/h while the photon piece is 3/h. One cannot import the charge-one Fierz replacement into the all-charge action, or add the photon piece to the already matched quartic. With W diagonal by separated colour labels the ordinary propagator can also carry relative position phases. The formulas apply to the leading coincident point vertices.

For either linear colour map replace every long retained kernel by F_s(K)=exp(−sK)/K−1/K=−∫₀ˢ exp(−lK) dl, including insertions by differentiation of the whole expression. For finite k this is an entire matrix function bounded by s exp(s‖K‖). The first constants in the two maps are −3s and −3ks, both scalar. No simultaneous diagonalisation is required. Any other retained DD or mixed ground modes have to be removed in their own channels. In particular a loop determinant of the retained interacting Hessian with h and g U in the same eigenvalues would double count the integration. This test does not identify a universal off-shell projector.

There is a short closed-form check on the two omitted length wedges in [D372](../d372/PRIOR-DENSITY.md). For mixed length s and ordinary length t both ≥L, put x=s/(s+t), B=(1−δ)/δ>1, mixed eigenvalue m>0. After integrating the ordinary four-momentum the scalar measure is e^(−ms) ds dt/t², dropping 1/(16π²). Then

    x≤δ       gives B⁻¹ E₁(mL),
    x≥1−δ     gives exp(−BmL)/(mL) − B E₁(BmL),
    the middle gives ∫_δ^(1−δ) dx E₁(mL max(1,x/(1−x)))/(1−x)².

The three coefficients of −log m are 1/B, −B and B−1/B. The sum is exp(−mL)/(mL). This applies per colour eigenchannel because adding colours does not create common NN dimensions for a mixed string. A DD spectator adds discrete channels requiring the appropriate retained and exceptional-state treatment. A 33 spectator gives the continuous ordinary propagator, with no mixed momentum. Even a relative-position phase introduces at most the ordinary heat kernel factor exp(−ΔX²/(4t)). Expanding this factor on t≥L gives separate integer inverse powers of t, each with the same mixed pole. The fixed-fraction log exclusion covers these factorised corners, not the compact marked annulus or arbitrary nested thresholds.

## Higher-charge and dressing checks

Write ε=g_B^(1/4) and use physical boundary fields. Bosons carry ε, lifted spinors ε^(3/2), canonical photon insertions ε² and the disk ε^(−4). A two-photon disk at relative ε² has precisely two mixed NS fields. It sees no relative adjoint, lifted fermion or commutator. At order ε per one-photon disk only a longitudinal position A survives the SU(4) test. In particular barred and unbarred mixed Ramond states have the *same* SO(6) chirality, so they cannot give an invariant pair. One adjoint with one pair on a single colour boundary has one ordering, fixed by the commuting translation phase. Two such terms on different disks give the S S insertion in REDUCTION. At quadratic order on one leg the two identical undotted momentum spinors have zero singlet projection. This includes both orderings of two noncommuting positions.

A useful extra bound can be made *before* assuming a common chiral centre pull. Assume regular locally gauge-invariant one-photon tensors, the COM phase factored out and raw centre spinor θ retained. On a fixed-helicity ++−− amplitude of momentum degree ten there are ten undotted external spinors (four from the two undotted field strengths, six from further momenta). In a product with one photon per worldsheet all undotted wave spinors on an individual surface are proportional. They cannot contract among themselves. Eight centre θ's can absorb at most eight. Two further undotted indices require two separate longitudinal positions at this weight. Two relative spinors cost ε³. A relative spinor paired with a mixed R replacing NS costs ε² but adds only one undotted index. Two positions on one leg again project to zero after the inner average, since every available centre spinor and both positions would have to couple to wave spinors, leaving the two position indices contracted against identical spinors. A vacuum θ Jacobian consuming centre spinors only worsens the deficit. This bound needs legwise transverse local vertices or a Ward-equivalent chart. For two photons on a single surface the argument no longer applies. The disk with that pair still needs the broken-charge contour or an adapted orbit. Its colour factor and absence of adjoints reduce this input to the charge-one two-photon one-mixed-pair disk. A global regulated Ward theorem does not follow from the spin count.

Ordinary massless checks use canonical string-frame powers. A pure D3 cubic could have cost ε² but vanishes in the symmetric abelian sector. A pure D3 quartic costs ε⁴. A D3 disk with a canonically normalised closed leg and n ordinary open legs costs ε^(2n), hence a transferred pair of photons already costs ε⁴. A single photon and bulk transfer at ε² has no extra undotted indices. The sewn pure ordinary field-strength pole with two point currents is momentum-cancelled and contributes to the matched leading action. Its finite short strip does not generate the second external momentum invariant. Treat the scalar point seagull and the relative dotted fermion with their source transport. A single closed tube with spectator D3, six transverse momenta and fixed positive stub is IR integrable, also for one derivative in parallel p² at zero. None of this bounds every nonuniform region of a multi-instanton path integral, including separated clusters, or proves the full BV insertion and light-mode measure.

Verdict. The regulated disk slope, colour assignment and the need for the S S term pass. No further physical leading term was found in these tests. They do not by themselves prove the full higher-charge string coefficient. No specialist review. See check_disk.py for two direct worldsheet integrations, the regulated finite limit, independent colour contractions and the two endpoint wedges.
