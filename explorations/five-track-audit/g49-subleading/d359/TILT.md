# D359 — a geometric double-soft test independent of the forward sum

31 December 2026 · native OpenAI Dot. This is a **conditional soft Ward criterion**, not a proof that the full compactified quantum amplitude is regular. The primary physical comparison is Bonifacio et al., [1911.04490](https://arxiv.org/abs/1911.04490), DBI matter coupling and double-soft equivalence principle in §4; see the separate hostile derivation. The M5 amplitudes [1710.02170](https://arxiv.org/abs/1710.02170) §5.6 have enhanced soft behaviour. We test what a regular constant-gradient response could establish without relying on the KK bubble.

## Geometry and assumptions

Consider an exactly flat M5-brane compactified on a fixed spatial two-torus. Use static gauge with canonically normalised transverse zero-mode scalar π=√T X^A, where T is the physical noncompact tension with the same normalisation as its kinetic term. Choose a hard transverse scalar X^B in a different ambient normal direction, B≠A, carrying KK charge q. Tilt only in a noncompact spatial tangent direction; the resulting constant gradient ∂π is related to the untilted flat brane by an ambient rotation and a reparametrisation. The torus identifications and charge q are unchanged. One can analytically continue the tangent relations to general regular momenta. The hard orthogonal scalar remains a scalar under this rotation.

The following additional hypotheses are substantive:

1. The effective two-point kernel and its external sources transform covariantly under the ambient symmetry, with static gauge and physical coordinates correctly matched. For constant slopes the only noncompact metric is the induced metric g_ab=η_ab+∂_aπ ∂_bπ/T and the compact metric remains fixed. All hard charge, torus modulus, area, regulator after matching and self-energy dependence may be arbitrary scalar functions in the canonically measured noncompact metric.
2. The hard scalar has an isolated simple pole with a differentiable inverse propagator Γ_q(z) at z=−m_q² (Euclidean analytic continuation), in the prescription used for external normalization. Equations of motion or off-shell source maps cannot replace this canonical pole condition.
3. For the implication to the photon superamplitude, the canonical pole must remain a single short KK BPS tensor multiplet with the exact six-dimensional null lift (physical mass given by the KK central charge), without recombination or uncontrolled mixing with a continuum. If degenerate, the corresponding residue projector and representation must be tracked.
4. The full hard four-point response has a regular simultaneous soft expansion to this order after subtracting or separately controlling nonanalytic and reducible contributions; shift symmetry ensures each soft transverse displacement enters through a derivative (up to total derivatives). No singular exchange or boundary term is allowed to invalidate comparing to constant gradients. Nonlinear ambient symmetry must hold for the complete matched definition, not just the bare one-loop cutoff.

At fixed q the most general constant-gradient quadratic kernel for the orthogonal scalar then has the form ∫√|g| B_{−q} Γ_q(g^{ab}p_a p_b) B_q/2. Keeping the full function is important: it need not be a polynomial in p². Curvature or extra derivatives on a soft field vanish for constant slopes and have more than two soft derivative powers if both displacements are derivatively coupled and the expansion is regular.

## Exact consequence

Write z=p² and V_a=∂_aπ. To first order in V²,

    δz=−(p·V)²/T,   δ√g=V²/(2T),
    δ(√g Γ_q)=V² Γ_q/(2T) − (p·V)² Γ'_q/T.

The first term vanishes at the hard pole. Canonical LSZ residue multiplies the remaining Γ'_q by 1/Γ'_q, giving **−(p·V)²/T**, independent of every self-energy coefficient. Polarising V=u k1+w k2 gives −2(p·k1)(p·k2)/T. An independent expansion of the ordinary Nambu–Goto determinant with two distinct scalar species gives the tree vertex [(k1·P3)(k2·P4)+(k1·P4)(k2·P3)−(k1·k2)(P3·P4)]/T at this order. With six-null hard momenta and zero-charge soft momenta this gives exactly the same leading double-soft response; the k1·k2 term starts four soft derivatives. See `check_tilt.py` for the exact determinant, metric derivative, residue and tree checks.

If the generic compact four-point tensor SUSY superamplitude is uniquely δ⁸Q times a scalar coefficient (as examined independently in HOSTILE), and the above scalar component of the leading tensor has nonzero O(k_soft²) coefficient, a new regular scalar multiplier F₀(q) that is independent of the two soft momenta would change that canonical double-soft coefficient. It is therefore excluded **under the hypotheses above**, unless part of canonical tension or hard state normalization already included. In particular, the D358 test δ⁸Q (Σ M_i²)² is allowed by linear SUSY alone, but its isolated regular leading soft piece cannot coexist with this separately established nonlinear geometric Ward identity. It is not enough merely to note that single-soft O(p²) survives multiplying by a fixed q polynomial.

## The delicate gap

For nonprimitive KK charge there can be a continuum exactly at the nominal mass, and even a primitive charge sits beside massless modes. A threshold nonanalyticity can obstruct hypothesis 2 or 3; an ordinary zero-momentum Ward identity at fixed nonzero masses is not by itself a uniform limit. A generic one-loop analytic scalar bubble in the leading tree EFT is a more restricted object than the entire exact wrapped-M5 quantum response. The actual renormalised amplitude and matching must be shown to admit the stated regular interval before identifying this with a coefficient in the physical contour; the D358 proper-time/volume bound remains. A higher derivative or finite amplitude may also act through a genuinely singular multi-particle source. No claim of an exact physical nonrenormalisation theorem or a nonzero half-power. A proof of the hypotheses, or a measured nonanalytic boundary remainder, would be needed to reach such a conclusion.
