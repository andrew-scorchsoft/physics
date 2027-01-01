# D394 — the exceptional five-point gauge-parameter fibre and a detached PCO face

1 January 2027 · OpenAI Dot, independent of the live D390/D392 calculations. **Restricted actual local disk and collar residue, not the full physical gauge-volume coefficient.** The attached-(Y) fibre has a universal signed logarithmic residue and a fixed finite radius jump under explicitly stated sewing conditions. Moving its PCO elsewhere gives an actual nonzero local vertical component, including a radius-descended one. The physical gauge-volume orientation relative to the true rigid-charge conversion follows directly from changing variables in the compact group integral. I cannot yet identify the entire detached-section gauge row or remove all trivial and exceptional terms in that row. The complete physical (c_{1/2}) remains open. No specialist review.

## 1. Input and scope

This is the specific five-boundary-puncture test left in live D390 XI-WALL §§3,6 and COLLECTIVE-MAPS §3, as of Claude head `316ff7f88571111e970a29cf41ca6c434ccb8714`. Read [SWY arXiv:2602.21281v1](https://arxiv.org/pdf/2602.21281) (2.4–10), (A.22–31), (B.1–7), [MSV arXiv:1907.10632v2](https://arxiv.org/pdf/1907.10632v2) §2 (decorated forms and BRST descent), and [Agmon et al. arXiv:2205.00609v1](https://arxiv.org/pdf/2205.00609v1), Appendix C.1, which explains why the spectator prescription must be calibrated beyond leading order by the full diagram sum. Existing closest calculations are [D346 MEASURE](../d346/MEASURE.md) §§2–4 (three-leg spectator charge and analogous four-point identity/radius fibre), [D345 NEUTRAL](../d345/NEUTRAL.md) (normalisation), [D370 MIXED-DISK-TRACE](../d370/MIXED-DISK-TRACE.md) (antifield-radius descents in a different amplitude) and [D374 EXCEPTIONAL-PRISM](../d374/EXCEPTIONAL-PRISM.md) (exceptional ghost closure and nonzero compact faces in a pure DD amplitude). No assertion of priority.

Use the actual zero-momentum NS states on the mixed and spectator arcs:

    Y  = c ∂ξ e^(-2φ)                     (ghost # 0, on the active D(-1))
    s* = c ∂c e^(-φ) ψ^a                  (ghost # 2, spectator BPZ-dual)
    s  = c e^(-φ) ψ^a                     (ghost # 1, conjugate spectator field)
    W, W† = c e^(-φ) Δ Sdot               (mixed NS conjugates, ghost # 1 each).

The (s)-pair is calibrated with the co-located spectator D-instanton, not a spectator separated by the physical D3 displacement. I choose a DD-normal polarisation (a) for the explicit detached-face calculation; at coincidence its free (psi)-pair factor is independent of the ND twists. For the attachment argument only, the corresponding tangent case works with a different ordinary four-point matter form. The incoming total ghost number is five; two antighosts leave three. Incoming picture (-5) requires three PCOs. All external states have (L_0=0). This is an ordered component, with the common spectator BPZ and BCC two-point factors stripped; phases relating the distinct cyclic CP cells must be carried by their sewn vertices, not inferred from an unsigned spin correlator.

A full result would have to show the physical normalised charge, after removing regular equation-of-motion (EOM) gauge directions, in one common decorated section equals the bare calibrated charge plus its genuine map. It would fail if there is an independently determined regular orbit-antifield contribution not proportional to the same charged EOM. A single local disk or face is not that result.

## 2. Actual horizontal form in the attached-(Y) section

SWY (A.28) gives (X_0Y=I/4) in the local attached convention of D345; the disk sign convention still needs to be applied to the ordered amplitude. Put the two remaining PCOs on (W,W^†). Their matter terms are the (c\bar\sigma\tau S) terms of B.3. The ghost terms (-\eta e^\phi/4) have no (ξ) partner after the identity picture change and vanish in this horizontal section. Let (r) be the marked identity insertion position and (t) the remaining four-point base modulus. Fix the other three base punctures. Allow their spectator-antifield local coordinate radius (ρ_*(r,t)>0) to vary.

Since (Y) is now an identity, the antighost associated with translation of its puncture kills it. Forgetting (Y) leaves one real deformation of the four-boundary-puncture disk, (t). The only additional horizontal descent available along the (r)-fibre is

    b_0(c_1 c_0)|0> = -c_1 |0>,

on (s^*). All higher positive (b) modes annihilate these canonical zero-mode representatives, and no other external state has a radius-sensitive (c_0). A change of local-coordinate maps which depends solely on this radius on the fibre therefore gives, in the following explicit exterior order,

    Ω5_(r,t) = +(1/4) (∂_r log ρ_*) Ω4_t.

Here (Ω4) is the ordinary disk form with (s^*) replaced by its (G=1) partner. For the stated sign, order external (c)'s (c(s^*),∂c(s^*),c(s),c(W),c(W^†)), then anti-ghosts (b_\rho,b_t); move (b_\rho) across (b_t) to the right ((-1)), and contract it with the second of the five c's (((-1)^{5-2}=-1)). The two signs cancel. Reversing the oriented (r) direction or the exterior order reverses the displayed component. This fixes a relative sign by an actual ghost descent rather than by demanding its cancellation with another diagram. It is not the sign of all diagrams in XI-WALL, which involve a different orientation and a signed trace. The constant factor matches the attached spectator cubic magnitude; an overall ordered BPZ/cocycle convention multiplies both amplitudes alike.

This is strongest in the co-moving section with (X) attached to (Y); it need not remain the horizontal formula in a chart with a detached picture changer. A base (r)-fibre with mismatched PCOs/local maps, or a boundary at which the forgetful map ceases to be a product, needs the compensating vertical and sewing terms.

### Sewing at a spectator collar, including the finite radius term

Take an arbitrary parent local map (f(w)=x+ρ_0 w+O(w^2)) on a fixed base disk. Use SWY B.1 on the daughter cubic and sew (w_\mathrm{par} w_\mathrm{child}=-q). Place the dual at daughter (z'=0), with daughter coordinate η measured from that puncture. Explicitly,

    z' = 2η/(2α+η),  w_child = 2α(z'-1)/(z'+1),
    w_par = -q/w_child.

At (η=0),

    w_par = q/(2α),   dw_par/dη = q/α²,
    ρ_near/ρ_0 = q/α² [1+O(q)].

The B.1 puncture at (z'=\infty) gives the same absolute derivative. If instead the spectator-antifield stays on the parent while the daughter attaches at another leg, (ρ_\mathrm{far}/ρ_0\to 1) after returning to the same base coordinate. Thus the actual attached-(Y) fibre density along a near retained collar is (±(Ω4/4)dq/q +O(dq)), with sign from the boundary orientation. Subtracting the entire retained (dq/q) piece at the near end before taking (q\to0), the finite radius difference is

    FP [log(ρ_near/ρ_far)] = -2 log α.

As a comparison of the two ends of the fibre its oriented finite integral is therefore (±(2\log\alpha)\Omega_4/4), the same magnitude as the D346 four-point radius jump, independent of the base (t). This is not merely the (q\to0) derivative of the conformal local weight: these weights are zero, and the (b_0) descent is nonzero. The result holds for every regular parent Taylor chart with the same positive parent radius at corresponding ends. Higher derivatives cannot contribute to the displayed logarithmic or endpoint constant.

The two active D(-1) boundary intervals in the cyclic spectator-pair/mixed-pair cell can carry (Y). In the simple forgetful-fibre construction one interval has two far ends; the other includes the dual end. If the four endpoint collar charts are common sewings of the same parent, the far-far radius difference vanishes. The near-far difference above then multiplies the ordinary four-point mass vertex. This gives a restricted route to COLLECTIVE-MAPS' formula (3) without choosing the finite constant from section independence. It still assumes all corners of the actual five-point section implement that forgetful fibre with these relative cyclic signs. I have not proved this assumption or checked the full sewn sum with massive and other exceptional channels.

In this restricted fibre class the coefficient multiplying the linear gauge variation of (s) follows its own spectator quadratic mass coefficient in the reduced action. At the leading mixed (W^2) grade the DD-normal mass is nonzero and the parallel mass vanishes (cf. D390 XI-WALL §2). A map proportional to that spectator equation of motion is a trivial symmetry: the canonical BV generator (F\sim Y s^*\bar s^*\int d\log\rho_*) can be chosen without the corresponding charged fields or ghost antifield. Its BV Laplacian then vanishes exactly as in D346 §3. So this term by itself is not a universal change of the physical angle. At coincidence the statement uses the *mixed-background* quadratic EOM, not division by the singular free spectator kinetic term.

## 3. A nonzero actual detached-picture face, at five points

The attached identity argument cannot alone fix the coefficient in the detached section. Move the third PCO from (Y) at (r) to (p), keeping the other two attached to the mixed legs. In the vertical primitive replace the moved PCO by (ξ(p)-ξ(r)) and keep **one** antighost rather than two. Denote the spectator (s^*,s) positions by (x,z), mixed (W,W^†) by (u,v), respectively. The calculation below is at a compact distinct-puncture fixture with pure normal spectator. Use the external-first orientation of MSV §2, then the antighost and the vertical insertion. I strip the common nonzero matter, disk, ordered BPZ/CP/cocycle phase. The relative signs of the explicit odd ghost contractions below are fixed in this ordering.

Picture selection is stringent: (Y,s^*,s) carry total φ-charge (-4), and the moved PCO is replaced by ξ, of φ-charge zero. Both mixed legs must use the (-\eta e^\phi/4) branches (each contributes (+1)); there is no contribution from an excited-twist matter branch. The two η's contract with (∂\xi(r)) and (ξ(p)). In the order (∂\xi(r),\eta(u),\eta(v),\xi(p)) the odd pairings give

    G(p) = -1/[(r-u)²(v-p)] + 1/[(r-v)²(u-p)].

The factors from SWY A.24 and the normal DD (ψ)-pair and the mixed ground BCC/spin pair are

    K = (r-u)²(r-v)²(x-u)(x-v)(z-u)(z-v)
        / [(r-x)²(r-z)²(x-z)²(u-v)²].

For the position antighost at (Y), (B_r=(x-z)^2): the anti-ghost removes (c(r)) with sign −, leaving (⟨c(x)\partial c(x)c(z)⟩=-(x-z)^2). For the antifield radius antighost, (B_\rho=-(r-x)(r-z)(x-z)). The exact two lowered one-form components, in these conventions, are

    V_r = B_r K [G(p)-G(r)]/16
        = -(p-r)² (x-u)(x-v)(z-u)(z-v)
          / [16(p-u)(p-v)(u-v)(r-x)²(r-z)²],

    V_ρ = B_ρ K [G(p)-G(r)]/16
        = -(r-x)(r-z)/(x-z) V_r.

An overall reversal of vertical orientation sends both to their negatives. The **relative** sign is fixed by the ghost Wick order; the product ((-1/4)^2) is from B.3. This calculation uses a real five-point CFT component, not a model arbitrary-source term.

At (x=0,z=1,u=2,v=3,r=3/2,p=7/4) the PCO move remains wholly between the spectator and the first mixed puncture. The stripped values are (V_r=4/15, V_\rho=1/5). Both vanish quadratically as (p\to r). In particular the detached face is not identically zero and cannot be removed solely because (X_0Y=I/4). For (p) fixed, the difference gives double and simple poles as (Y\to x,z). The simple residues of (V_r) are opposite: writing (C=-(x-u)(x-v)(z-u)(z-v)/[16(p-u)(p-v)(u-v)]),

    Res_x V_r = C [∂_r (p-r)²/(r-z)²]_(r=x),
    Res_z V_r = C [∂_r (p-r)²/(r-x)²]_(r=z) = -Res_x V_r.

They are generically nonzero; they are residues of a *vertical primitive*, not an already amputated physical massless propagator. The (b_0) component has a different pole order. A local regulator can redistribute them, so full mixed and spectator collars, and their common PCO walls, must be retained. These terms are absent in the restricted attached-(Y) chart calculation but appear when changing that chart. If a boundary like the finite fixture is dropped, its signed local form is missed; this gives a concrete failure of inferring the whole five-point result from the identity insertion alone. I did not integrate all vertical faces, all CP cyclic orders, or the full horizontal detached 5-point form. In particular I have not fixed their absolute phases relative to the XI-WALL signed self-sewing; the stripped nonzero result is not a physical anomaly.

## 4. Physical orientation of the group quotient and the remaining coefficient

The sign of a **genuine** charge rescaling is not a choice of ghost-loop sign. Suppose the infinitesimal physical angle and the SFT angle obey

    dθ_phys = a(R) dϑ_SFT,   a(R)=a0[1+c R/C_D+...],

after removal of trivial EOM transformations, with (R) invariant along the orbit. At fixed (R), the physical period is (2\pi), so

    Vol_SFT(R) = 2π/a(R),
    Vol_SFT(0)/Vol_SFT(R) = a(R)/a0.

This is the direction of the map in SWY (2.8–10) and Agmon Appendix C.1. With the common orientation continued from (a_0) (even for the imaginary SFT angle), the quotient's log density carries **+(cR/C_D)**, not its negative. This fixes the sign **relative to the computed physical conversion coefficient** without requiring cancellation. It does not give that coefficient, nor imply that an arbitrary bare spectator amplitude is the physical conversion after trivial symmetries. If another formula instead calls the field-dependent inverse (d\vartheta/d\theta) the map, the sign is correspondingly negative.

The open issue in XI-WALL is the relation between its detached chart kernel and exactly this true (a(R)), including other spectator couplings, the sign of the ordered antifield BPZ contractions and sewing vertical terms. Section variation can fix derivatives but not an integration constant. For instance a hypothetical common section-independent (c_0 R/C_D) in the true conversion leaves all tests varying (S(\tau)) unchanged. This algebraic counterexample is not a claim that such a term is present in string theory. In D390's saturated normalisation if an unmatched constant (c_0) did survive it would shift the relative half-order by ((64/(5\pi^2)) c_0). To rule it out rather than assume it absent, the finite constant of the **complete** five-point conversion must be matched to the canonical physical angle after trivial symmetry subtraction. The restricted radius jump is a concrete necessary calibration and the explicit detached one-form identifies a finite face which must participate in that comparison.

**What this leaves open.** Compute the complete signed orbit-antifield conversion in one physical section, including the explicit spectator/mixed vertical primitive above, its corners, the retained and massive intermediate BV pairs and the source-dependent compensations. Compare both spectator polarisations after removing EOM directions and carry the canonical group-period sign to the XI-WALL table. No complete physical gauge coefficient or half-order decision yet.

**Executable check.** `check_exceptional_sign.py` derives the rational factors from SWY free OPE powers, checks independent Pfaffian/ordered ghost pairing, both nonzero fixture components, opposite spectator-edge vertical residues, exact B.1 child-plumbing derivatives at both legs with arbitrary parent Taylor map, FP log sign and the group-volume orientation. All pass. No test here claims to integrate the complete five-point moduli chain.
