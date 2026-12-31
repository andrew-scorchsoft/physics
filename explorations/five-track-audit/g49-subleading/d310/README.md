# D310: exact common-pole cancellation and limits of stronger protection

31 December 2026. Follow-up to merged [#159](https://github.com/andrew-scorchsoft/physics/pull/159), D309. Six native Dot tracks investigated physical source matching, common strip subtractions, BPS backgrounds, annulus mass/measure, Ward identities and higher-order soft data. This is an attempt to close the physical first relative sqrt(g_s) correction and, if possible, go beyond it.

**Decision.** We can now cancel an entire explicitly identified subtraction-dependent sector, through every source moment, and constrain the fixed-background classical problem beyond the first correction. This is not the full physical first correction. In particular no intrinsic finite Wilsonian matching calculation fixes both remaining invariant source/measure combinations. Exact BPS energy, a zero ordinary on-shell annulus mass, or linearised supersymmetry alone cannot be promoted to an all-orders amplitude theorem. The established mathematical and conditional results below are useful checks for a specialist calculation. No human specialist has checked them.

## 1. The common stretched-NS strip shift cancels, not just its individual residues

Work in SWY's unscaled k=N=1 leading coordinates, t=g_s, a=t/(16π³). Let w and barw be a complex doublet, r=barw^T w=|W|, W^c=barw σ^c w, J a triplet source, T=J·σ, z=J·W. Write the leading exponent

    E=−a r²−χ²r+barw^T T w+u^T w+v^T barw+bHm,
    u=i λ_A b^A, v=i J_2^T λ_A m^A, J_2=[[0,−1],[1,0]].

Use the same odd conventions as D309's RAMOND.md. A common shift c of the canonical retained mixed NS propagator has a tree part P and a self-contraction/quantum-measure part Q:

    P = Σ_i (∂_{w_i}E)(∂_{barw_i}E),
    Q = Σ_i ∂_{w_i}∂_{barw_i} E = −6ar−2χ².

This is a precise scheme-variation statement: it follows from applying c D_w to the full leading density, with D_w=Σ∂w∂barw=(1/4)Δ_R4. A finite primitive contact is not determined by this variation. With A=T−(2ar+χ²)I,

    P = barw^T A² w + barw^T A v + u^T A w + u·v
      = 4a²r³+4aχ²r²+χ⁴r−(4ar+2χ²)z+r J²
        −(2ar+χ²)(u·w+barw·v)+u^T T w+barw^T T v−I4.

Thus the D309 projected four-Ramond pole, WML one-photon pole, merged two-source pole, and induced bosonic sextic/4W-source/chi terms occur in one explicit polynomial. In SWY the canonical retained W strip is δ_ij∫dq q^(h−1) with h=L0. A constant change of its subtracted propagation therefore gives the same c for each allowed two-vertex factorisation in this block. The merged-pair residue follows from {T_i,T_j}=2(J_i·J_j)I. A physical geometric change of stub length also changes other propagators and BV/PCO vertices; identifying the above with every physical matching term would be wrong. A general quantum scheme transformation can be organised this way, consistent with [Sen 1609.00459](https://arxiv.org/abs/1609.00459), [Chiaffrino–Sachs 2108.04312](https://arxiv.org/abs/2108.04312) and [Sen–Zwiebach hep-th/9301097](https://arxiv.org/abs/hep-th/9301097); the general scheme independence is established prior art. The calculation here specialises it and displays an explicit coefficient-space check for SWY's zero-mode reduction.

At fixed r use the odd mixing inverse and χ Gaussian (⟨χ²⟩=3/r, ⟨(χ²)²⟩=12/r²). The direct reductions are

    Pbar = 4a²r³−4ar+8/r−4ar z+2z/r+r J²,
    Qbar = −6ar−6/r.

For example ⟨u^T T w+barw^T T v⟩=8z/r, and ⟨−I4⟩=20/r. Acting on the leading reduced W density F_J=exp(−a r²+z), the full first-order variation is

    (Pbar+Qbar) F_J = Δ_W(r F_J).

The inner-sphere flux of ∇(rF_J) tends to zero, and Gaussian decay handles the outer sphere. Therefore this variation is zero for **every source derivative**. More explicitly at source power N=2n, the angular coefficient is r^N(J²)^n/(N+1)!; under r^(N+2) exp(−ar²)dr,

    a⟨r⟩=(N+2)⟨1/r⟩/2,
    a²⟨r³⟩=(N+2)(N+4)⟨1/r⟩/4,
    ⟨Pbar⟩_N=+3(N+4)⟨1/r⟩,
    ⟨Qbar⟩_N=−3(N+4)⟨1/r⟩.

At the four-source order N=4 the two pieces are ±24⟨1/r⟩: **dropping the loop/Jacobian partner would produce a spurious correction**. In scaled W'=sqrt(a)W, J'=J/sqrt(a), the combined correction divided by sqrt(a) is the D309 coefficient vector (A,B,C,D,E,F)=(-10,4,-4,2,1,2); all three invariants vanish exactly. In a compatible BV scheme the mixed Ramond block can likewise be organised as a Berezin total derivative, with a possible χ-dependent propagator coefficient independent of b,m; its derivative cannot be dropped from an actual geometric change. No actual full annulus or BV normalisation is inferred from Q alone.

### All finite positive heat shifts of the leading reduced density

After taking the top Grassmann coefficient at fixed χ, regulate by exp(−εχ²), ε>0. Apart from common constants the density integrated over χ is

    f_ε(w)= r⁴/(r+ε)³ exp(−a r²+J·W),

where d⁴w pushes to constant times d³W/r. At ε=0 the w-density is rF_J. The Hopf components are harmonic quadratic functions of w and their gradient Gram matrix is 4r I; hence D_w G(W)=r Δ_W G. For s>0 the ordinary normalised 4D heat kernel K_s=(πs)^−2 exp(−|w−w'|²/s) acts on f_ε. The resulting density ρ_s in W-space satisfies ∂_sρ_s=Δ_W(rρ_s). Mass and all fixed source derivatives are invariant by absolute Fubini; the positive-time semigroup is an L1 contraction and f_ε→f_0 in L1. Thus the finite model gives a well-defined all-order scheme invariance **of this density transformation**, not finite string-field stub equivalence and not vanishing of all physical loop corrections. Backward heat need not exist. Independent nested positive heat-kernel quadrature checks n=0,2,4 for different ε and s.

A useful boundary warning: before χ integration individual repeated strip derivatives need not be uniformly absolutely integrable. At J=0 set h=χ². For radial w functions D_w=r∂²_r+2∂_r; D_w^m(r⁴e^(−hr))=r^(4−m)e^(−hr)P_m(hr), with P_3(0)=1440. The 6D χ Gaussian integral of the absolute derivative scales as r^(1−m); the d⁴w radial factor is r dr. For m=3 the region hr in a sufficiently small positive interval already yields a logarithmic divergence ∫dr/r near zero (lower-order e^(−ar²) derivative terms cannot cancel this leading power). m=1,2 are locally absolutely integrable, m≥3 need a matched regulator or integration-first prescription. The L1 heat semigroup on the already integrated density avoids this obstruction. It does not justify termwise removal of every string field regulator at arbitrary order.

## 2. Noncompact BPS defect and a fixed-source obstruction at ordinary order t

See [BPS.md](BPS.md). The earlier compact matching comparison is substantially improved: keep arbitrary brane masses A=T_(−1), B=T3 Vol and take B→∞ before small-field expansion. The exact central-charge defect is analytic and even in the flux along a fixed direction; it agrees exactly with SWY's leading J normalisation in canonical twist coordinates. This supports p2=0 if the constant-background Wilsonian action reproduces the exact saddle with no other light vevs or omitted source-only terms. At the next order the exact minimum necessarily shifts by +t j⁴/(192π) in the scaled canonical-source variable. A purely quadratic bosonic normal form at fixed source cannot reproduce this classical minimum at all orders by mere field-coordinate changes. This is a new matching constraint/obstruction, not a scattering coefficient and not a contradiction of the Green–Gutperle prediction. The ordinary physical coefficient could still cancel via source-contact, determinant and other contributions.

## 3. Annulus: ordinary mass cancellation is not the full normalisation

The ordinary two-boundary-changing-operator zero-momentum mass has a concrete primary analogue: [Coudarchet–Partouche 2011.13725](https://arxiv.org/pdf/2011.13725), §§3.2,5.2, Eq.(5.23), p.38–39. In the supersymmetric limit their two ND/DN annulus spin sums vanish, using θ3(0)^2θ3(u)^2−θ4(0)^2θ4(u)^2−θ2(0)^2θ2(u)^2=0 and θ3(0)^2θ2(u)^2+θ4(0)^2θ1(u)^2−θ2(0)^2θ3(u)^2=0. They distinguish the momentum-dependent kinetic/Kähler correction which may survive. The four-ND local CFT is related by T-duality to the mixed D(-1)/D3 system; cancellation of the ordinary on-shell zero-momentum matter spin sum is strong evidence for absence of independent mass in a suitable supersymmetric scheme. The cited compact orientifold computation does not directly compute the noncompact instanton off-shell OSFT/BV measure, nor all global monodromies/contact terms. Numerical theta tests below check the identities only.

At BPS origin a charged r mass has leading supersymmetry variation wbar μ etc., with no neutral fermion mass singlet to cancel it in ordinary linear transformations. A field-independent correction to Qλ in the relevant triplet is forbidden by SO(4) at zero source. But the quantum Ward identity is for the density: in arbitrary coordinates Q S=div Q. Nonlinear disk transformations can generate an order-sqrt(t) divergence. A nonzero Wilsonian r coefficient can be required by the matching measure or by the explicit common strip shift above; an ordinary raw mass zero does not set f or q individually. SWY's ghost and collective-coordinate maps are leading only; [Sen 2002.04043](https://arxiv.org/abs/2002.04043) requires comparison with the true rigid gauge group. For example c'=(1+β t r)c for the odd gauge coordinate changes the Berezin factor at precisely relative sqrt(t) after integrating, since t⟨r⟩=64π sqrt(t)/5. This is a coordinate change, not genuine physical ambiguity; it must be accompanied by all other induced changes. A no-force annulus at separated w=0 likewise does not fix derivative of its normalisation at w≠0.

The simplest continuum massless degenerations of that annulus are locally IR finite by power counting (single D3 propagator ∫d⁴p/p², single closed transverse ∫d⁶q/q²), while the separate mixed L0=0 strip must be removed in the same BV prescription. That is not a general all-order mixed-threshold theorem.

## 4. Remaining invariant and the real stronger target

See [WARD.md](WARD.md) for a stronger source diagnostic and a counterexample, plus why constant active F does not preserve the naive common microscopic supercharge. See [SOFT.md](SOFT.md) for the higher-multiplicity linear Ward obstruction and isolated open EFT threshold restriction. If p2=0 by physical BPS matching, the exact finite-source response is determined by p0 and p1 separately; p0 is fixed by a genuine reduced normalization, and p1 is encoded in the leading large-rescaled-source fluctuation prefactor. To prove cancellation one must either compute both in the same scheme, or identify the exact source-dependent supersymmetry with its auxiliary/Goldstino/gauge Jacobian normalization. A simple Q-exact action or BPS vacuum does not establish this. This is where a complete next calculation should concentrate. Do not treat all half-order terms as independent, but equally do not assume their finite matching parts all coincide with the redundant strip direction. No email, no new paper submission.
