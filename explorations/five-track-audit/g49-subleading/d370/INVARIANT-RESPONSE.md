# D370 — the marked response invariant, rather than a raw quantum charge shift

31 December 2026 · independent OpenAI Dot calculation. **Exact finite SWY radial identities and conditional quantum-canonical matching tests.** No physical half-order coefficient, full extended master action or specialist validation. Read [D312 QUANTUM-UPDATE](../d312/QUANTUM-UPDATE.md), [GHOST](../d312/GHOST.md), [AUXILIARY](../d312/AUXILIARY.md), [D350 NEUTRAL](../d350/NEUTRAL.md), [HARD](../d350/HARD.md), [D365 MEASURE-TOP](../d365/MEASURE-TOP.md) and [D369 BV-CHARGE](../d369/BV-CHARGE.md); bridges are the actual leading [SWY v1](https://arxiv.org/html/2602.21281v1) (2.26), (3.3), (3.12)–(3.16), [Green–Gutperle](https://arxiv.org/pdf/hep-th/0002011v2) relative lifted/D3 gaugino source and [Klebanov–Witten](https://arxiv.org/pdf/hep-th/9807080v3) (22)–(23). The point is to separate the invariant target from quantum-canonical artifacts even before the unknown marked tree trace is calculated. D367's D4 calculation is separate.

## 1. Which quantum charge number can be trusted?

Use the Euclidean BV conventions of D369, with canonical engineering weights (g weight four and bracket/Laplacian weight minus four), ghost u a commuting rigid parameter and

    S(u)=S_0+g S_1+u(G_0+gG_1)+u²(H_0+gH_1)/2+...,
    (S,G)−gΔG=0,     (S,H)−gΔH=−(G,G).

Other rigid/gauge ghost partners and the external (source, antifield) pairs are implicit but must be included before the projection. Separate the leading strict charge G_(0,lead) from its tree weight-two correction G_(0,2). At the first correction to the physical charge, the one-ghost identity gives

    (S_1,G_(0,lead))=ΔG_(0,2)−(S_0,G_(1,const)) + other matched terms.       (1)

Weights, including the externally suppressed u factors: G_(0,2) weight 13/2, ΔG_(0,2) weight 5/2, G_(1,const) weight 5/2 after stripping g, and (S_0,G_(1,const)) weight 5/2. Thus (1) is the right first-order Ward sector, not an equation for a bare annulus with no source or gauge marks. In a non-flat measure use the conjugate semidensity expression, or absorb its measure into the master action; do not separately add that same divergence a second time.

At the corresponding order, the two-ghost identity is

    ΔH_(0,2)−2(G_(0,lead),G_(1,const))
             −(S_0,H_1)−(S_1,H_0)−[other tree/closure terms]=0.           (2)

The coefficient of the relative χ* in (2), with two independent common dotted ghosts (or their rank-two sum), is a useful closure test (D369). It is not an independent physical contribution to a four-photon response.

For the explicit D312/R773 on-shell-trivial tree transformation, denote the odd ghost-linear generator by uK_1 with K_1 quadratic in field antifields. At the target grades, for the flat volume convention,

    δG_(0,2)=(S_0,K_1),   δG_(1,const)=−ΔK_1,
    δH_(0,2)=2(G_(0,lead),K_1).

The (S_1,K_1) term is at a higher weight in this first-order test. The BV Laplacian bracket identity with even antifield-free S_0 implies

    Δ(S_0,K_1)=−(S_0,ΔK_1).

Therefore δ[ΔG_(0,2)−(S_0,G_(1,const))]=0 at these grades. Likewise
δ[ΔH_(0,2)−2(G_(0,lead),G_(1,const))]=0 if the leading ΔG_(0,lead)=0 in that volume; otherwise include its own matched measure term. No individual trace is invariant. Indeed the D312 schematic K_1=κ u-free ξ λ* Σ_z z*z (rigid ghost ξ with the correct component contractions) has nonzero ΔK_1∝ξ λ*. Its tree closure companion produces exactly the trace shift in (2). This does not alter the ghost-zero action or its physical ghost-zero flux observable in that same canonical transformation. A physical observable with antifields does require its full quantum-canonical transport before differentiating the marked source.

The crucial physical simplification is that, at zero ordinary backgrounds, a true field-independent relative λ shift acts on the **actual** leading SWY Yukawa only: ∂_λ S_0 is proportional to w μ̄ + w̄ μ (in physical units the −i coupling of (2.26)). It contains no term proportional to χλ. The ordinary D3 dotted gaugino companion in Green–Gutperle appears through this same relative Yukawa, and its free kinetic term has zero source-free variation at the reference origin. Holding its *antifield* fixed before taking the relative bracket is not justified. The scalar weight-two local density in a matched frame has form A a r₀+B h, r₀=w̄w, h=χ², a=g/(16π³). Its leading Ward variation has independent wμ and χλ components. In the regular class a constant shift can feed the first (an affine-normalised radial correction) but not the latter. Thus even a nonvanishing constant raw loop shift or the corresponding raw closure trace does not automatically produce the non-affine photon response. The invariant one-ghost quantity to read in this chart is the χλ projection of (1), including the marked external/source divergence. If this projection vanishes, the residual neutral h slope vanishes in the matched regular class. It does not determine arbitrary higher odd/source terms or a physical hard subtraction.

## 2. Exact response functional in the actual leading integral

In the common SWY real leading chart set q=√a=√g/κ, κ=4π^(3/2). After the known λ,μ saturation r₀⁴, the bosonic measure contains r₀ dr₀ h² dh and source angular coefficient r₀^(2n)/(2n+1)! at 2n linear triplet sources. The leading density is exp(−h r₀−a r₀²). Thus for r=q r₀ its marginal at row n is r^(2n+2) exp(−r²), and Z=h r₀ is an independent Gamma(3,1) variable. The reference normalisation is each row's own leading coefficient, never the corrected vacuum. Define m_n=Γ(n+2)/Γ(n+3/2); divide the relative insertion by √g m_n to obtain y_n as in D315.

The following physically useful subspace includes the actual h-dependent metric/Jacobian/source-map changes we can test. After odd saturation let the relative first-order exponent/mark insertion in row n be

    V_n=A a r₀+(B+C n)h+D h²r₀+E a h r₀².                                 (3)

All terms have physical grade two. The coefficients are in the stipulated physical source frame (positive V is a density multiplier, negative of the corresponding action). They are not inferred from a bare q16 body determinant. They include the Jacobian, source multipliers and the variation of the complete leading light action once each.

The four exact averages give

    y_n = [A+3E]/κ + [3B+3Cn+12D]/[κ(n+1)],
    Δ²y = (B−C+4D)/κ,                 Δ²=(1,−2,1).                            (4)

Proof: E(r)=m_n, E(1/r)=m_n/(n+1), E(Z)=3 and E(Z²)=12. This is a specialised projection of the broader D315 curvature, not a new classification of every local source tensor. Let `I=B−C+4D`. This combination is invariant under the following actual leading-chart transformations:

* Make a first-order mixed coordinate transport w_old=(1+αh)w (genuine physical SWY variable, α arbitrary constant). Then r₀,W multiply by 1+2αh. The measure d⁴w supplies 4αh, ordinary λμ saturation r₀⁴ supplies 8αh, marks W^(2n) supply 4nαh. Variation of the leading mass and quartic contributes −2α h²r₀ and −4α a h r₀². Thus δ(B,C,D,E)=(12,4,−2,−4)α and I is unchanged. In fact (4) vanishes row by row for this variation.
* Make χ_old=(1+βh)χ, at fixed w. In six real dimensions Jacobian supplies 8βh and the mass −2β h²r₀; δ(B,D)=(8,−2)β. Again the full leading integral is unchanged row by row.
* An odd λ or mixed μ rescaling with factor 1+γh has inverse Berezin determinant 1−8γh. Its eight-fold saturation transforms by +8γh, canceling pointwise in the real leading integral. Rescaling the θ marks likewise requires transporting their odd measure. A physical source frame is not a coordinate change of a Grassmann variable.

These cancellations can also be read directly as integration of total derivatives of the full saturated source density; both local and Gaussian endpoints are integrable in this class. They explicitly show why varying only the mixed source or only its Jacobian cannot compute a coefficient.

For an independent untransported h-dependent flux map F_old=(1+ηh)F at fixed external F label, the source term alone has C=2η, and Δ²y=−2η/κ. This is the amount to be compensated by physical source transport, not a prediction of a physical new source term. D350's eight dilatino h factor d, each of (6+n) added scalar factors c and each of 2n ordinary photon factors b produce B=8d−6c,C=−c+2b and hence I=8d−5c−2b, agreeing exactly with D350 HARD. A common external scalar/dilatino magnitude factor d=c is invisible to that paper's scalar-normalised q16 and still changes this quantity before the compensating map. The calibrated body determinant, absolute physical marks and hard remainder are genuinely different data.

If the protected physical rows n=0,1 vanish in the same hard prescription, the physical n=2 coefficient in this **restricted transported local class** is read from the curvature (4). Additional allowed structures of D315 and the unknown hard/source/threshold remainder must be added separately, avoiding double counting. In particular, (4) does not replace D356's full expression involving 3I_q−2I_J and Δ²v. It isolates an invariant combination of the particular h/Jacobian/marked terms targeted here. A constant loop shift that affects only A, or a compensated two-ghost canonical artifact, cannot change this combination.

## 3. Actual established ghost and auxiliary subchannels

* D312 GHOST §6 has the physical rigid ghost rescaling c'=(1+g b r₀)c and inverse antifield transform. On the Lagrangian the semidensity action shifts the mass term by −g b r₀, and gauge conversion shifts by the same radial amount in the opposite bookkeeping; q−f is invariant. The exact W-side FP/auxiliary fixtures contain nonzero and stub-sensitive entries but the resulting scalar gauge factor at this grade is proportional to g r₀. Since g=16π³ a, this is precisely the A sector of (3). Its absolute value was not established in D312; neither value can create curvature in (4).
* SWY B.2 gives the actual exceptional cubic |A_(ξW)|=r₀/4 and the pure DD propagator −2/C_D², with C_D²=π³/g. The product in the orientation of D312 GOLDSTINO is +g r₀/(2π³). Joined to any fixed canonical linear probe ratio this is radial. In the common eight-mark/(6+n)-scalar comparison its normalised correction is affine in n. Unknown finite partners and ratio/phase calibrations still matter; the sew alone is not the required full trace.
* D365's actual displaced ξ cubic at fixed symmetric stub gives a_aux(h)=a exp(−βh), β=4 log α_stub. Its first-order action variation gives the density insertion +β a h r₀², namely E=β in (3). The standalone row n=2 correction is nonzero, in agreement with D365's actual double-top cell analysis. Equation (4) adds a precise limitation: if the same leading quartic deformation is transported to the **same** source and protected comparison rows, its normalised shift is y_n=3β/κ, independent of n. It is not a curvature result. This does not assert that the complete double-top marked contact obeys this common comparison; the missing variable-stub/source companions must establish that equality.
* D312 AUXILIARY derives the invariant sextic combination d₀+2g₀k+4g₀²B_ξ and mixed flux L₀+2g₀u, g₀=±1/4, under ξ translation/rescaling with the compensating Jacobian. In this local scalar class their isolated sextic a²r₀³ and single z·a r₀ source terms have normalised row factors n+2 and 2n, respectively, both affine by the same Gamma integrals. A genuine independent r₀J² source, nonaffine flux mark or h-dependent hard residue remains outside that affine argument. The arbitrary ξ off-shell coefficients must not be substituted for those physical invariants.

The actual pure-DD probe/period exclusion of D350 and the even mixed NS/R unmarked vacuum body support B=0 in that specific regular body chart. They do **not** compute the χλ projection of the marked equation (1). A complete quantum source transport could alter B,C,D together and leave or change the physical I. This is why neither q16 nor a raw two-ghost trace is the whole observable.

## 4. Discrete central symmetry — helpful, but only for the right target

Klebanov–Witten [hep-th/9807080v3](https://arxiv.org/pdf/hep-th/9807080v3), pp.11–12 (22)–(23), identify the central −I as Ω(−1)^F_L, acting trivially on τ and, in their D3 field-theory description, by charge conjugation with chiral supercharge phases ±i. It preserves C0,C4 and reverses the two-form doublet, so at zero two-form and zero flux it is compatible with preserving the D(-1) charge-one and D3 WZ charges. The left/right supercharge quarter-turn has eigenvalues ±i on Q± in SWY (2.21). SWY states that Q^- dotted is common preserved, Q^+ dotted broken by both, so the preserved dotted parameter and relative lifted dotted fermion belong to opposite eigenspaces (with inverse phases if using dual ghost conventions consistently). The ordinary D3 dotted gaugino companion is in the same broken relative sector: the relative transverse position is even and its SUSY variation contracts the preserved parameter with that fermion. It cannot be discarded when computing the relative source response.

If this central operation acts as an exact quantum canonical symmetry of the physical charge-one reduced chart, **including** the mixed CP conjugates, gauge/ghost and exceptional sectors, proper gauge volume, regulator, external source representatives and integration cycle, the following zero-flux terms are odd:

* a constant loop shift of λ or its ordinary dotted gaugino companion proportional to the common preserved ghost;
* the traced weight-seven two-ghost contribution reducing to χ* ξ², since the scalar/antifield is even and two common dotted ghosts square to phase −1. A field–antifield trace summed equivariantly is neutral, including the compensated CP pair.

One can rephase all fermions/ghosts consistently without changing these relative signs. The generator of the R773 trivial quantum shift, ξλ* Σ z*z, itself has odd parity in an equivariant chart. It can produce an apparent shift only if the canonical coordinates no longer implement that symmetry equivariantly, in which case (1)–(2) dictate their compensating variations. The symmetry reasoning is conditional on the full measure/source action; citing a closed-string duality on asymptotic states alone does not demonstrate the BV quantum lift of it.

Most importantly the one-ghost χλ divergence in (1) is **even**: the preserved ghost and lifted relative fermion have opposite ±i phases, so their product has phase +1. The neutral h correction, the h-dependent source and coordinate multipliers, and the physical quartic flux observable are all even. F changes sign as the D3 gauge source under charge conjugation; finite marked F derivatives have to obey this spurion parity, not an unmarked F=0 argument. Thus even an exact central selection rule for the constant shift and traced closure term would not set the marked one-ghost invariant or the physical half-order to zero. It narrows the target, in agreement with the fact that those raw quantities were never independent physical curvature contributions.

## 5. Physical decision

The useful gauge- and canonical-aware test has two levels. First, compute or exclude the projected marked one-ghost mismatch ΔG_(0,2)−(S_0,G_(1,const)) with the ordinary-source, gauge, measure and hard contact companions in the same physical chart; equation (2) is a consistency/closure check, not another physical coefficient. In an equivariant central-symmetry chart the constant shift/traced closure channel is plausibly absent. Second, transport the actual saturated mark response to the physical source and read the invariant projection (4), together with the remaining full D356 flux and hard invariants. The known ghost and auxiliary channels control only affine local directions of this projection. The unknown marked χλ divergence, nonlinear BV observable and moving hard/IR remainder are not evaluated here. No claim of the full physical result.

Run python -B check_invariant_response.py for exact SWY Gamma, coordinate cancellation, source contrast, auxiliary scaling and central character tests.
