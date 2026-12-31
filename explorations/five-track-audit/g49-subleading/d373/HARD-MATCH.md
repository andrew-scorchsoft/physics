# D373 — compact two-BCC mass cancellation is not a Wilsonian off-shell matching theorem

31 December 2026 · OpenAI Dot. **Hostile primary-source check and finite compact-slope test**, distinct from D372's long-strip logarithm. Read [Coudarchet–Partouche arXiv:2011.13725](https://arxiv.org/pdf/2011.13725) (CP), §§3.2,5.2, PDF (5.8)–(5.11), (5.23) (HTML (5.100)–(5.103),(5.115)); [SWY v1](https://arxiv.org/html/2602.21281v1) (2.14)–(2.18), (2.20)–(2.26), App. A; see [D372 PRIOR-DENSITY](../d372/PRIOR-DENSITY.md). There is a genuine nonzero compact derivative in CP's analytic momentum continuation even while its supersymmetric internal mass term vanishes identically. There is also an exact BRST obstruction to treating the SWY off-shell counterpart as a physical on-shell vertex for picture-changing. Neither provides a nonzero physical half-order.

## 1. The actual annulus cancellation, and what remains at first order off shell

CP has a compact D5/D9 orientifold (or its T-dual) with four ND directions. Picture-zero ND/DN scalar vertices split into the supercurrent acting on the common-direction momentum exponential (their external term) and on the ND spin/twist fields (internal term including *excited* BCCs). Their correlators have an overall α′k² in the external term, whereas the internal term carries the excited twist correlators. Both contain the same common-coordinate Koba–Nielsen factor, equal to one on the massless shell. See CP §3.2 and PDF (5.8),(5.11). In (5.9) their theta convention has θ₁′(0)=−2π η³.

The physical supersymmetric limit restores zero Scherk–Schwarz wrapping l₅=0. CP (5.23) uses two explicit spin combinations at u=z₁₂/2:

    S_N = θ₃(0)² θ₃(u)² − θ₄(0)² θ₄(u)² − θ₂(0)² θ₂(u)² = 0,
    S_D = θ₃(0)² θ₂(u)² + θ₄(0)² θ₁(u)² − θ₂(0)² θ₃(u)² = 0.

These are pointwise Jacobi identities at any nondegenerate compact modulus and insertion point, independent of the excited-twist period matrix and lattice factor. CP fixes the relative sign ρ=+1 of the odd internal spin term by requiring supersymmetric on-shell mass cancellation. Thus the pointwise zero is a valuable explicit representation **once this sign and global sector are supplied**, not an independent derivation of the sign for a different boundary/GSO/ghost sewing.

For the external two-fermion momentum contraction the odd internal spin structure carries the extra minus sign. This is the CP §5.2 observation following (5.24). S_N still vanishes but

    S_D^ext = S_D − 2 θ₄(0)² θ₁(z₁₂/2)² = −2 θ₄(0)² θ₁(z₁₂/2)².

The corresponding sector normalisation in (5.23) includes 1/θ₄(0)², so that factor cancels. Stripping the common CP normalisation, Chan–Paton coefficient and lattice/instanton weight, the actual derivative of this external annulus integrand with respect to v=α′k² at v=0 is

    K(z,τ) = [4π/(τ₂² det W)] [θ₁(z/2)/θ₁(z)]²
                        Σ_(ν=2,3,4) θν(z)/θν(0).               (1)

Here W is CP's period matrix (not SWY's mixed triplet). The sign follows CP θ₁′(0)=−2π η³; changing the global amplitude orientation changes the overall stripped sign but not the nonvanishing. Equation (1) is a differentiation of the quoted correlator **in its CP analytic continuation**: the external Koba–Nielsen exponent has derivative multiplying v and so does not enter the first derivative at v=0. The internal spin zero is unchanged by a common momentum exponential. CP explicitly points out that the supersymmetric external amplitude does not vanish and encodes a Kähler/kinetic correction, and discusses choosing additional common KK momenta to extract that information on shell.

The stripped theta factor in (1) is generically nonzero. As a local check, as z→0,

    [θ₁(z/2)/θ₁(z)]² Σ θν(z)/θν(0) → 3/4.

Its first analytic z² correction is −θ₁‴(0)/(16 θ₁′(0)) (use theta heat equation and θ₂(0)θ₃(0)θ₄(0)=2η³). The ratio limit follows just from odd θ₁ and even θ₂,₃,₄; this is not a limit of the full period-matrix/lattice integral at the degeneration. At compact imaginary z away from a collision, the script tests both cancellation identities and explicitly nonzero (1) stripped of det W and the overall sector coefficient. This shows why supersymmetric two-point **mass** cancellation does not imply zero off-shell derivative, even in the exact primary calculation.

## 2. Matching to the separated D(-1)/D3 field

In SWY, r₀=w̄w and h=χ²=|x_perp|²/(4π²α′). The mixed stretched NS ground state has L₀=h and no continuous D3 tangent momentum. Its unintegrated picture −1 vertex is c e^(-ϕ) Δ S^dotα in the BCC sector, with the relative transverse displacement carried by the common DD sector. The total local conformal weight is h including c. T-duality along the six common DD directions makes the separation a relative Wilson-line momentum, so the oscillator vertex and its α′k² dependence explain why CP's distinction is relevant. Nevertheless their compact orbifold projectors, orientifold spectator boundaries, common-direction zero modes and winding sums are not automatically SWY's noncompact flat labels. A finite boundary piece of CP (1) cannot simply be assigned their normalisation in SWY.

There is an elementary **compact-region grading** consequence in a regular chart. A two-BCC annulus insertion at leading normalized mixed fields has coefficient g r₀ (relative √g on the weak-coupling saddle). If its zero-h value is actually the above supersymmetric mass cancellation in the matched local annulus section, an analytic derivative h×(regular coefficient) contributes g r₀ h=O(g), not the half-order. Thus CP gives a plausible compact leading-body target: the only coefficient needed there is the matched h=0 one. The nonzero h derivative does not itself obstruct that zero at the target grade. This requires a uniform compact continuation in the **actual** physical variables, with no inverse h from projecting or restoring a light ground propagator. A derivative that gets multiplied by 1/h at an omitted collar is precisely why the subtraction is part of the calculation. D372 establishes controlled elementary long residues, not all vertical corners.

## 3. Exact SWY BRST/PCO obstruction to the naive off-shell transfer

An on-shell BCC is BRST closed at h=0; the separated w is a retained off-shell mode in this problem. From the exact relation {Q_B,b₀}=L₀ and the SWY L₀=h with b₀|w⟩=0,

    b₀ Q_B |w⟩=h|w⟩.                                      (2)

In particular there is a nonzero h c₀|w⟩ component (up to b₀-closed pieces); pairing with the dual gives the actual nonzero SWY kinetic h. This is independent of a chosen torus normalization. In the local primary BRST representation the same defect appears as (1−Δ)c∂c U=−h c∂c U for strip matter-superghost primary U=e^(−ϕ)ΔS times the common-DD displacement factor, of dimension 1+h; the precise coefficient in the c₀ state is fixed by (2). The BRST argument only needs (2), not an assertion excluding all other ghost components.

On the annulus two-modulus SFT horizontal form with two unintegrated vertices and two b insertions, moving one PCO from P to P′ uses the exact X(P)−X(P′)={Q_B,ξ(P)−ξ(P′)}. Moving Q_B across both moduli b insertions gives moduli total derivatives via {Q_B,b}=T; moving it across the external BCC gives the h c₀ defect (2) and its other possible off-shell components. The differentiated off-shell transfer at h=0 therefore includes a finite marked bulk term from the derivative of this defect, in addition to the vertical/moduli boundary piece. The two terms are interrelated in the QME; omitting either cannot be justified by the physical on-shell Ward identity.

There is a more limited positive local observation. In a compact PCO-at-punctures chart, the simple matter-supercurrent OPE on the BCC cancels the (z−w) factor of e^ϕ(z)e^(−ϕ)(w) and gives the matter picture-zero vertex of CP. The unintegrated picture-changed vertex also has the familiar superghost γ times picture-independent matter primary term, arising from the b-c contraction in the ghost part of X; its absolute coefficient is immaterial here. With exactly two ordinary b insertions on an annulus (bc anomaly zero) and no additional bc source, a term replacing either cV₀ by γ matter has the wrong bc ghost number and vanishes in that particular *horizontal* two-point correlator. This explains why CP's picture-zero matter expression is a useful compact horizontal check. It does not apply to a vertical cell with a moving ξ insertion and one fewer b insertion, a collision with a retained exceptional field, or the doubled BRST/antifield source complex. In particular the picture-at-punctures section must still be sewn to the actual SFT local disks; moving it to an allowed inherited PCO section generates the boundary terms above.

At h=0 the off-shell defect vanishes but the moduli exact form need not integrate to zero on a compact subchain with collars removed. Thus even for the mass (not only its derivative), a physical on-shell total cancellation is not automatically the vanishing of the **Wilsonian projected compact integral**. The subtraction has to use the same retained light/closed sectors, orientations, local coordinates and vertical partners. Conversely if the actual flat compact h=0 integrand is shown to have the CP spin zero in one valid compact section, and its seam/vertical differences with the matched physical section cancel or give only the already controlled radial-affine terms, the regular compact body cannot supply the missing half-order. These are explicit physical matching requirements; no numeric contact has been evaluated here.

## 4. Other primary precedents

Searches on supersymmetric ND annulus two-point, D5/D9 and D0/D4 mixed hypermultiplet self energy, intersecting-brane one-loop propagator found no primary full noncompact flat D(-1)/D3 **off-shell retained-BV** marked finite coefficient. Besides CP, [Abel–Goodsell hep-th/0512072](https://arxiv.org/abs/hep-th/0512072) explicitly computes one-loop intersection-state propagators in D6 orientifolds (including tadpole finiteness and wavefunction renormalisation), supporting the distinction between mass protection and kinetic corrections. [Di Vecchia et al. 1101.0120](https://arxiv.org/abs/1101.0120) constructs the six-dimensional D5/D9 twisted hypermultiplet Lagrangian and checks it by disk amplitudes; it does not supply this higher-genus source. Neither fixes the mixed SWY Wilsonian compact contact in the joint physical subtraction. No priority claim.

**Decision.** CP's actual pointwise mass spin identity and its nonzero kinetic derivative narrow the compact task; they do not themselves decide the off-shell retained coefficient. The exact BRST action (2) identifies the missing source/PCO companions in the h continuation. If they and the hard row transfer were uniformly regular and complete, the compact h derivative is too high in g to spoil the proposed half-order zero. The needed flat BCC spin signs and projected vertical/contact match remain physical calculations. No physical nonzero or physical zero has been established.

Reproduce the stripped theta slope and compact grading checks with python -B check_hard_match.py.
