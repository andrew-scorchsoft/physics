# D388 — exact constant auxiliary-potential translation versus the nonuniform ordinary hole

1 January 2027. **Restricted microscopic action identity and actual directional pole-cancelled bridge.** The purpose is to separate an exact constant RR-potential shift from an ordinary positive-momentum field-strength insertion, not to identify them by inverse picture change. No specialist review.

Primary source [Moosavian–Sen–Verma 1907.10632v2](https://arxiv.org/pdf/1907.10632v2), (1.13), (1.18–23), comments 2,6,9 to §1, (2.1–3), App. A (A.15–16); [Agmon et al. 2205.00609v1](https://arxiv.org/pdf/2205.00609v1), (2.39–42); [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), App A–B. Repository D383 RR-ORDERED, D386 CLOSED-RR-SEAM and D348 RR-DISK.

## 1. Exact background translation in the microscopic MSV field coordinates

Distinguish the closed ordinary field `Ψ` (symmetric RR field-strength picture) from its extra field `tilde Ψ` (double lower RR picture). Suppressing constants and the open kinetic terms, MSV (1.13) is

    S = −(1/(2g_s²)) <tildeΨ|c0− Q G|tildeΨ>
        +(1/g_s²) <tildeΨ|c0− Q|Ψ>
        +{tildeΨ}_D + S_int(Ψ,Ψ_open).

Neither a two-W stable disk nor any other stable vertex in their classical or quantum form depends on tildeΨ. The sole special source `{tildeΨ}_D` is linear and carries the RR-potential disk charge (MSV §1 comment 2). Let η be a BRST-closed constant RR potential representative (momentum zero) in the extra field alone. The actual double-lower zero-level complex has such states: D386 CLOSED-RR-SEAM gives c0+β, c0+βbar, with Q=-b0+(∂β²+∂βbar²) at this level, so Qη=0. A single-sided Ghat on an appropriate c0-lower component has a nonzero potential map at k=0; G on both halves annihilates it. The potential overlap phase and physical linear combination of these components must be fixed by the pure charge normalization, not by an inverse G. 

For the finite translation `tildeΨ → tildeΨ+η`, Qη=0, [Q,G]=0 and BRST adjointness imply **all variations of the kinetic terms vanish identically**, including the quadratic η term. Consequently at fixed field coordinates and unchanged prescription,

    S[Ψ,tildeΨ+η,Ψ_open]−S[Ψ,tildeΨ,Ψ_open] = {η}_D.          (1)

This is a constant functional of the remaining microscopic integration variables. Taking derivatives with respect to any W, ordinary Ψ or hard photon gives zero, to all perturbative orders in this action coordinate. In a fixed D(-1) Page-charge sector, normalize η via the physical constant C0 disk charge, Agmon (2.39–42), as in D383 RR-ORDERED. The sector weight then acquires the constant phase exp(2πi δC0) at charge one. Its logarithm has no second axion derivative; the two derivatives of the unnormalized sector weight factor into its charge factors. In particular there is **no independent connected mixed W² potential source arising from differentiating (1)**. This statement is exact in this representative, not a speculative superposition of moment tests. A path integral using this fixed microscopic translation must also keep its cycle/source normalization consistent; the equation by itself does not show that a finite-wavelength external physical wave approaches this same representative.

MSV comment 6 expressly uses inverse-picture BRST cohomology only at nonzero noncompact momentum. Their separate zero-momentum argument concerns solvability in an enlarged x0 cohomology (footnote 4 allows polynomial coordinate states), not a uniform inverse on momentum eigenstates or a proof of the finite physical wave limit with a prescribed boundary/charge normalization. Their comment 9 also leaves complete open/closed field-coordinate and background independence as future work. It would therefore be unjustified to identify all physical ordered soft insertions with (1) using that paper alone.

## 2. Genuine ordinary positive-momentum neutral bridge and loss of uniformity

The special disk source state itself is `[ ]_D=g_s^-1 P Ghat exp(-β L0+) |B>` (MSV 2.3), not an ordinary vertex with a second full G. When it is joined to an ordinary stable vertex the kinetic inverse is the **mixed** Ψ–tildeΨ block; actual App. A (A.15–16) inserts

    b0+ (L0+)^-1 [ ]_D,

with no additional G. D386 CLOSED-RR-SEAM computed the lowest-level pure flat D(-1) RR part of this source: b0+ removes c0+ from the boundary state, and the projected one-sided X0 gives a nonzero term proportional to √α′ slash q (all β-tower excited terms vanish at this level). Thus, for real Euclidean nonzero q, the ordinary RR one-form internal polarization transported by this hole is proportional to

    F_hole(q) = const × slash q / q² × exp(−β α′ q²/2),       (2)

where L0+=α′q²/2, and all overall D-brane, chiral reflection and disk factors are common. This *mixed* propagator is different from the bounded full-G ordinary Ψ–Ψ ground quotient of D386; it has one inverse momentum. Flat D3 without flux instead yields a rank-five RR source orthogonal to the rank-one scalar polarization. D(-1) can emit q in any direction, including tangent to D3, since the pure instanton boundary is pointlike.

There is an actual W² sink for (2) at fixed h=0, in the ordinary RR spin/φ chart of D348 RR-DISK. The D348 derivation uses one RR **vector** polarization F in its spin-pair charge sum and one tangent momentum from the raised τ insertion at W0. Treat F independently of q, as an off-shell ordinary string field in the same fixed local-coordinate chart. The result before restoring the overall normalization is still

    K_mixed(F,q;θ) = α′ F_N·q_N × E_q(θ),

where N denotes the ND/tangent directions. The normal component is excluded by the actual charge-neutrality and absence of a normal displacement current at h=0. This is obtained by replacing the RR vector factor (one of the two momentum factors in D348's integrand α′ p_m²) with F_m; the τ contraction and spin coefficients are unchanged. At nonzero Euclidean q this is an off-shell chart, not an BRST invariant scattering amplitude. On any fixed compact angular interval, E_q→1 when q→0, including the fixed local-coordinate multipliers, since they are analytic in q². The leading coefficient of F_N·q_N is nonzero. Indeed, on the full ordinary on-shell slice D348 found H(Q), with H(0)=1, as an independent normalization check; that on-shell calculation alone is not an off-shell complete global coefficient.

Inserting the actual pure hole (2) in this compact W² vertex gives, up to nonzero common overall normalization and the sign of momentum entering the second vertex,

    (q_N²/q²) × exp(−β α′q²/2) × [1+O(q²)]                  (3)

for the displayed leading mixed ground channel. For a family q=t n with n a fixed real ND unit direction, (3) tends to the nonzero coefficient; for q=t d with d a fixed real DD unit direction it vanishes identically. For a general real unit ray it tends to its tangent fraction. This difference is not a new independently selectable counterterm: it is the canonical mixed propagator multiplied by the actual compact one-RR field-strength sink. No inverse zero eigenvalue has been used. It shows precisely why a finite-momentum ordinary neutral bridge cannot be identified uniformly with the constant BRST-closed translation (1) by the microscopic action argument. At exact q=0 the ordinary hole numerator is zero on this ground, and the retained zero mode must be assigned by the actual projector, not by a directional 0/0 limit.

Equation (3) is a **restricted actual finite virtual bridge**, not a physical nonzero E or evidence against the axion shift symmetry. The phase and absolute normalization of this component, massive and short-cell complements, and the retained/exceptional source transport must be combined to decide its net physical soft contribution. In particular a physical complex null external RR wave is not obtained by assigning the Euclidean virtual direction n the role of an external scalar; ordinary on-shell factorization and analytic continuation have to be performed in the same hard prescription. A pure tilde-disk bridge that is independent of the external constant η cancels in the derivative of normalized correlators under (1), even though the ordinary finite-q exchange (3) is nonzero. We found no proof that these two ways of varying the physical source agree uniformly at q=0.

Reproduce: python -B check_potential_final.py, a finite matrix check of the closed-shift algebra and exact directional quotient. The physical inputs are the source and vertex calculations above, not the finite matrix model.

### Orientation and relative coefficient check

The nonzero sink coefficient follows directly from the independent terms in D348 §3. The τ ratio is −α′ q_m(z^-1/2+v^-1/2)/2; the RR spin factor in this tangent direction is 2 F_m(z^-1/2−v^-1/2)(z−v)^−3/4. Multiplying the φ factor (z−v)^−1/4 gives

    −α′ q_m F_m (1/z−1/v)/(z−v) = +α′ q_m F_m/(zv).

At unit radius this has the **same sign** as the tangent one-RR coefficient of D348, and the normal coefficient vanishes at h=0 by the open spin charge/derivative calculation. There is no minus sign that makes the contracted tangent component vanish. Restoring D348's common pure one-point calibration, in its per-unscaled-W-pair and RR polarization convention the leading compact angular interval I has coefficient

    −πα′/(8 C_D) (F_N·q_N) ∫_I E_q(θ) dθ,

so for physical polarization F=q and the full convergent on-shell angle this reproduces −π²α′q_N² H(Q)/(8C_D), as in D348 (4). Off shell the displayed compact formula uses the same ordinary local vertex normalization but not the on-shell translation identity as an independent definition of a potential.

For one asymmetric source component, D386's one-half ordinary picture raise has magnitude √α′/4 times slash q with projected Ghat weight 1/2. Before the overall source reflection/BRST-pair normalization, b0+ (L0+)^-1 [ ]_D therefore has magnitude 1/(4√α′) times slash q/q² for this component. Define q to label the momentum of that *ket* approaching the stable mixed vertex, so both its F-vector and the τ/exponential charge refer to the same q. Their scalar product then gives +q_N²/q² in the stripped matter expression. If instead q labels flux out of the second vertex, reverse the incoming momentum consistently with BPZ; the overall Feynman-rule source sign is not fixed by this stripped calculation. Let N_D denote all remaining common source coefficients and consistently use the same one-RR normalization at the sink; the per-component compact bridge magnitude relative to D348's reference is

    |N_D| π√α′/(32 C_D) · |I| · q_N²/q² + o(1).

The two asymmetric boundary components, source phases, chiral completeness and any other retained companion must be assembled before claiming an absolute sign or normalized whole finite coefficient. In particular this is not the physical on-shell axion amplitude evaluated on a real Euclidean q=t n; that family is a virtual comparison proving the absence of the proposed uniform operator limit. The exact constant identity (1) is logically independent of this off-shell counterexample to the uniform-inference shortcut.
