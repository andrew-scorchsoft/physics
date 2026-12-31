# D378 — actual mixed lower disk EFT (B_{2,2}(gamma^-,gamma^-,h^+,arphi))

31 December 2026 · OpenAI Dot. **Complete leading local-action/factorization benchmark on parallel-null kinematics; nonzero, with a simple rational formula.** This supplies a physical lower amplitude/normalization for the relaxed D377 nonlinear Ward source test, not a computation of the higher mixed contact or the D375 instanton coefficient. No specialist review.

## 1. State map and canonical couplings

Use Lin–Shao–Wang–Yin [1503.02077v3](https://arxiv.org/pdf/1503.02077v3), (2.1–8),(2.48–49),(3.9–10). Their bulk eta degree-four sector contains graviton and self-dual RR4. In the parallel-null reduction ζ=(λ e,tildeλ f) with dual null isotropic four-planes e,f, active variables have 4D weight t^-1, spectator variables t^+1. All four spectators on bulk leg 3 with no active variable have weight t^4; amplitude coefficient thus has weight t^-4, i.e. ordinary helicity +2 (LSWY labels ordinary helicities oppositely). They form an SU4 singlet. Only the tangent graviton can carry that helicity: an antisymmetric transverse four-form has maximum absolute tangent-plane rotation charge one. Leg 4 all-bottom is the chosen chiral complex axiodilaton. Both brane photon legs θ^4 have ordinary helicity −1 (coefficient weight t^2). This is the specified source component. A different degree-four state, the SO6-singlet helicity-zero breathing graviton, is tested separately below, and is not this component.

D358 OPEN-THRESHOLD fixes the ordinary canonical same-helicity sources using [Klebanov hep-th/9702076v2](https://arxiv.org/pdf/hep-th/9702076v2), (12–14), and [Gubser–Klebanov–Tseytlin hep-th/9703040](https://arxiv.org/pdf/hep-th/9703040), (3.5–6),(3.15): real scalar couplings are (sqrt(2)κ10/4)(φ_c F²+a_c F*F), with the axion sign fixed by chiral choice. In Einstein frame the D3 background tension is independent of dilaton, the gauge kinetic density is proportional to y=Im τ, and the WZ theta term to x=Re τ. Since one external photon is self-dual, the axionic vertex equals the dilatonic one times its duality eigenphase even when the other photon is internal. Thus after selecting the chiral complex scalar the same calculation applies with effective coupling gφ chosen for that state. The linearized Einstein-frame scalar kinetic is canonical; hφφ is the minimal stress coupling. I strip gφ and the graviton metric perturbation coefficient κ in the calculation, with g_μν=η_μν+κ h_μν. For physically normalized perturbations one ordinarily chooses κ=2κ10. No modular function is used.

Use all-incoming complex momenta and metric (−,+,+,+). Four-point parallel-null momenta are exactly conserved in all ten directions. The external bulk h is tangent. Ordinary photon and scalar disk vertices may be computed from

    S = ∫_D3 (1/4)(1−gφ φ)√g F² + ∫_bulk (1/2)√g (∂φ)²

for real dilaton (Euclidean effective-action sign continued to complex null kinematics). For chiral scalar the WZ contribution gives the corresponding effective gφ as above; the scalar-metric kinetic contraction pairs conjugate components when complex fields are used, equivalent to the real basis. Common S-matrix phase remains stripped. All diagrams here are disk-order tree-source EFT.

## 2. Complete tensor exchange calculation

Set f_i=k_i∧e_i (F_i=if_i on a Fourier leg), and write h(v,w)=h_{μν}v^μw^ν. With couplings stripped the three elementary tensors differentiated from the action are

    Vφ(f_i,f_j)= f_i:f_j/2,
    Vh(f_i,f_j) = (1/2)h^{μν}(f_{i μρ} f_{j ν}{}^ρ+f_{j μρ}f_{i ν}{}^ρ)
                  −(tr_4 h) f_i:f_j/4,
    Vhφφ(p,q)=h(p,q)−(tr_10 h) p·q/2.

The local four-field contact is −Vh(f_1,f_2) for the dilaton; WZ has no metric dependence. For two same-chirality photons the cross Maxwell stress tensor vanishes identically in four dimensions, so this contact is zero for arbitrary h. The residue diagrams are:

* two open exchanges: Vφ(f_i,f(q,e_int)) Q^-1 Vh(f_j,f(−q,e_int)) with q=−k_i−k_4 and i,j=1,2 in both orders;
* one closed scalar exchange Vhφφ(k_4,q) Q^-1 Vφ(f_1,f_2) with q=−k_3−k_4.

All have the same minus sign in the tree effective-action expansion after elimination of an internal linear field. These are the complete two-derivative exchange diagrams in this external sector. At this Euler order there is only a tree of brane vertices through ordinary open propagation or one bulk cubic attached to the brane; extra closed self-sews change the order. A single ordinary photon linear source B1,1 couples to B2/C2 rather than to h or axiodilaton. Single ordinary scalar source from h is a tangential trace normal derivative or metric mixed-index pullback; for h tangent, transverse to parallel p and tangent-traceless both are zero, even in a smooth near-parallel chart. One can choose an exactly tangent complex null polarization perpendicular to the slightly massive parallel component near p_perp=0; then this assertion holds identically before the limit, not a 0/0. The D3 Einstein tension gives no axiodilaton–single-open-scalar linear source; the axion WZ coupling starts at F². Thus no individual external bulk-to-open conversion pole was silently dropped. Any extra nonlinear contact involving a scalar photon or fermion linear vertex would require the wrong external tensor or charges; no odd-photon vertex made only of metric and scalars occurs in DBI/WZ. Bulk cubic hφφ exists, but hφh does not in this canonical Einstein coordinate; no unresolved extra bulk exchange is needed at leading order for these states.

The executable script constructs every channel tensor and contracts the internal photon in covariant Feynman gauge (both vertices satisfy the internal photon Ward identity). It also contracts the scalar channel and the direct four-field action term. For two distinct exact Gaussian-rational four-momentum fixtures, it obtains the following couplings-stripped values (unnormalized polarizations as in §3):

| fixture | local contact | open 1 | open 2 | bulk scalar | total |
|---|---:|---:|---:|---:|---:|
| A | 0 | −5/784 | 2/147 | −169/784 | −5/24 |
| B | 0 | −117/4928 | −14625/8624 | 3159/23716 | −12285/7744 |

Changing h reference spinor or either photon by a longitudinal gauge vector leaves these totals unchanged. Explicit longitudinal h=q_h ξ+ξ q_h yields exactly zero at both fixtures, with arbitrary ξ choices. Retaining only the open exchanges in a generic h reference would not pass these checks.

## 3. Exact analytic four-point result

Use spinor matrix vectors k_i=λ_i tildeλ_i with (k(a,b)·k(c,d)=-⟨ac⟩[bd]/2) and s_ij=−2 k_i·k_j. Then s12=s34, s13=s24, s23=s14, sum zero. Use unnormalized photon polarization vectors

    e_i=k(λ_i,tildeλ_3)/[i3], i=1,2,
    e_3=k(λ_4,tildeλ_3)/⟨43⟩,  h=e_3 e_3.

All e_i·e_j and e_i·e_3 vanish, and e_3·k_4=0 in this reference. The scalar exchange zero in this gauge is an actual tensor identity, not omitted from the generic calculation. Vφ(1,2)=⟨12⟩²/4. Each open exchange simplifies to P/(k_i+k_4)², with

    P=(e_3·k_1)(e_3·k_2)(e_1·k_4)(e_2·k_4).

For example the φ current is a=−(k_i·k_4)e_i+(e_i·k_4)k_i, and the h current is b=(e_3·k_j)[(e_3·k_i)e_j−((k_i+k_4)·e_j)e_3]. Their contraction a·b=−P, giving the claimed sign and numerator. Summing the two denominators gives P s12/(s13 s23). The momentum-conservation identities

    ⟨14⟩[34]=⟨12⟩[23],
    ⟨24⟩[34]=−⟨12⟩[13],       ⟨43⟩[34]=−s12

reduce P to ⟨12⟩⁴[13]²[23]²/(16 s12²). Therefore

    A_B2,2 = (gφ κ/16) ⟨12⟩⁴[13]²[23]²/(s12 s13 s23)        (unnormalized e).

The symbolic argument verifies the entire rational function, including all channels rather than fixing only an isolated residue and guessing the others. In the reference gauge the graviton soft consistency is stronger than just its scaling: e_3·k_1=−e_3·k_2 and (e_1·k_4)(e_2·k_4)=−Vφ(1,2), so P=Vφ(1,2)(e_3·k_1)^2. Exactly

    A_B2,2/(gφ Vφ) = −κ [ (e_3·k_1)^2/s13 + (e_3·k_2)^2/s23 ],

the leading Einstein soft graviton emission factor when the scalar's contribution is zero by reference choice. It is an exact four-point relation in this chart, with no missing scalar-channel pole inferred from the reference gauge.

For unit conventional vector polarizations each e is multiplied by sqrt(2); h as a product of two such vectors is multiplied by 2. Hence A_unit = (gφ κ/4) N/(s12 s13 s23). The real normalized φ_c coupling is gφ=sqrt(2)κ10 and B1,2 magnitude κ10⟨12⟩²/sqrt(2), consistent with D358's independent physical cut. For a normalized complex linear combination of φ_c and a_c with the matching chirality the effective gφ=2κ10; the opposite complex scalar decouples from this photon helicity. With κ=2κ10 the nonzero chiral result is κ10² N/(s12 s13 s23), up to the common scattering phase and scalar-state phase. The corresponding absolute sign in a supervertex convention must be fixed by matching that convention's B1,2 and h state; this is not a freely adjustable new parameter.

## 4. No lower local ambiguity in this projection, and what remains

The three-point massive-string corrections to the two-open/one-bulk superamplitude have extra powers of its invariant t, see LSWY (3.9–10). All three adjacent momenta in each parallel-null massless residue have t=0. Hence the displayed low-energy exchanges fix the entire p² rational result; their higher-derivative residue corrections vanish on this parallel slice (the ten-dimensional IIB three-supergraviton tree also has its usual two-derivative normalization). The finite analytic subtraction of those complete leading exchange diagrams leaves **zero local p²** term for this component. More generally the target LG weights (+2,+2,−4,0) force at least four square brackets incident on leg 3 and equally many angle brackets; a local polynomial has degree at least eight. This is independent of the D377 relaxed basis computation. Thus there is no hidden local degree-two, four, or six polynomial in this component on this slice. It does not determine the first p8 local string term: the fully normalized two-closed/two-open disk, e.g. via Stieberger [1510.01774](https://arxiv.org/abs/1510.01774) monodromy with six-open orderings and the actual left/right state map, remains to be evaluated for that. Taking a scalar soft limit alone does not fix it. It also does not compute the alternative 3/1 spectator fermionic components or the full inhomogeneous broken-charge completion; the lower-state map and physical derivative/propagation orders must be applied to those separately.

As an independent distinction, for helicity-zero SO6-singlet breathing graviton h_T=a P_tangent-transverse, h_N=b I6 with 2a+6b=0, the gauge-equivalent h'=aη_4⊕b I6 has tr10 h'=2a. Maxwell metric variation then vanishes by four-dimensional Weyl invariance, and Vhφφ proportional to a p·q−a p·q vanishes identically for parallel momenta. The script tests both this gauge representative and the physical transverse trace compensating representative; the full leading amplitude is zero in each. Confusing this η4 component with the spectator-top graviton would wrongly produce a zero benchmark.

Reproduce with python -B check_tree.py. It checks exact rational tensor contractions on two generic momentum configurations, both photon and graviton longitudinal Ward identities, gauge-dependent redistribution of pole terms, the analytic rational result, the reference-gauge soft identity and independent breathing-polarization zero. No specialist validation or claim that a new modular equation follows.
