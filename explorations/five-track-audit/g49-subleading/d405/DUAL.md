# D405 — A source-level matching test for the wrapped-M5 cutoff, not a Ramond-to-M5 sign transfer

1 January 2027 · OpenAI Dot. **Exact, within the D360 leading reconstructed tensor-EFT scalar lattice representative and finite positive determinant bands.** No specialist review. The goal is to identify what the D404 boundary repair could actually buy in a different physical description. The useful consequence is a falsifiable all-charge source equation and double-scale benchmark for any proposed matching. It is not a determination of either complete physical coefficient.

## 1. Which comparison is legitimate?

D404 [sign bridge](../d404/sign-bridge.md), [residues](../d404/RESIDUES.md), and [second vertex](../d404/second-vertex.md) show that the ordered superstring-field-theory Ramond boundary term is positive *relative to its properly normalised NS companion*. Changing the local PCO section or taking a nonuniform large-stub path changes individual chart contributions. Neither `+8J` nor the isolated extra `272/3` on a simultaneous limit is an invariant of the entire calculation. In particular the string calculation is in the **pure ten-dimensional D(-1)** two-closed-state insertion, not the mixed D3/open-photon observable. There is no derived dictionary mapping its regulator variables or internal BRST projector onto a Schwinger graph edge of the M5 four-photon amplitude.

A valid analogue is D400 [PHYSICAL-M5](../d400/PHYSICAL-M5.md): a common cutoff on the actual leading D360 degree-eight representative fails unless the numerator derivative is transported to act on the regulated lattice kernel. An exact compensating term exists for this representative. This is a test of the *same structural mistake* (moving the boundary without transporting the integrand/measure), not the same string wall. D399 [MACRO-M5](../d399/MACRO-M5.md) gives the auxiliary-shape Laplace transfer and D400 [UV-MATCH](../d400/UV-MATCH.md) the nonuniform radial limits. Below: (i) the exact all-mode source equation for the real band artifact, (ii) the density targeted by an arbitrary-cutoff companion, and (iii) the all-charge joint-limit edge criterion. A numerical match to the leading artefact alone, or an overall sign from D404, is insufficient for the stronger equation.

Sources re-opened on 1 January: [Green–Vanhove hep-th/0510027v3](https://arxiv.org/pdf/hep-th/0510027v3) derive an auxiliary-torus/target-Laplacian source equation for the **bulk** two-loop graviton amplitude, especially §§2.1, 5.2; their weight is not this brane weight. [Compagnin–Kim–Schachner–Schreyer 2612.27028v1](https://arxiv.org/html/2612.27028v1), §§2.4, 3.1, (2.66), App. C, determine protected bulk-state couplings on a D3 from a one-loop wrapped-M5 Schwinger kernel and disk calibration. Their §6 explicitly proposes the higher-loop worldvolume analogue. This route was already identified in D400 [PRIMARY-SOURCES](../d400/PRIMARY-SOURCES.md); the primary-source recheck supplies neither the unprotected four-open numerator nor a dictionary to vertical integration. [SWY 2602.21281v1](https://arxiv.org/abs/2602.21281v1) §5 leaves the four-open modular completion unprotected by the usual six-point argument. A targeted arXiv search combining auxiliary-torus Laplacian, M5 four-photon and Ramond sewing returned these related methods, not the specific diagnostic below. No priority claim; no comprehensive independent search of all literature in this lane.

## 2. Exact finite-scale modular-source comparison

Notation follows D399 and D400. The physical area is `A`, the Schwinger determinant square root `V`, dimensionless radial scale `t=4πV/A`, target complex structure `τ=x+iy`, and `z=X+iY` the auxiliary graph shape. In the ideal triangle of positive Schwinger edges set

    a=(1-X)/Y, b=(X²+Y²-X)/Y, e=X/Y,
    P=a+b+e, R=abe,
    I_W,k=∫_T dμ(z) W(z) Θ_k(t,z,y),
    J_k(t,y)=∫_0^∞ (dY/Y) Θ_k(t,iY,y),
    Δ_k=y²(∂_y²-(2πk)²).

Restrict to k>0; negative by charge reversal. For compact positive t and fixed y, the charged cusp estimates in D399 justify all derivatives/integrations used here. The shape normal derivatives are +1 for P and -1 for R, with three equivalent edges. Thus the exact D400 equations are

    (Δ_k-2) I_P,k = -3 J_k,
    (Δ_k-12) I_R,k = -2 I_P,k +3 J_k.

Apply the finite Casimir polynomial Π=(Δ_k-2)(Δ_k-12). This yields

    Π I_P,k = -3(Δ_k-12) J_k,
    Π I_R,k = 3 Δ_k J_k.                                      (1)

For a smooth compact determinant band F(V) independent of x,y, at fixed physical A the untransported p8 band artefact is D400 (2):

    [D_F]_k = 2(4π)^(-4) ∫ dV/V² [(7F'+VF'') I_P,k/12
                                   + (-3F'+3VF'') I_R,k/12].

Directly substituting (1) gives the source equation

    Π[D_F]_k = 2(4π)^(-4) ∫ dV/V² [ (VF''-5F') Δ_k J_k/2
                                    + 3(7F'+VF'') J_k ].    (2)

This goes beyond checking just the enhanced half-order term D400 (3). It fixes **two** different modular structures. In particular a prescription that compensates the source by an overall numerical multiple of `J_k` alone, with coupling-independent weights and no ∆ or derivatives, cannot do so on every compact determinant band: at generic compact t and large y, `J_k~4 d(k)/(t√k) √y exp(-2πky)` but `Δ_k J_k` has leading `-2πk y J_k`. Their ratio is not a constant; the `(VF''-5F')` term has nonzero integral against the leading density for every nonzero nonnegative compact band. This refutes only that simple **source** ansatz, not the existence of a more complicated physical matching. Resonant non-axis saddles at k≥2 require radial integration as in D400 RADIAL-SADDLES.

For every compact test F, integrate by parts in V; all derivatives act at fixed A,y. Let `D_V=V∂_V=t∂_t`. The distributional form is particularly useful:

    Π[D_F]_k = (4π)^(-4)∫ dV F(V)/V³
      [(D_V+4)(D_V-2) Δ_k J_k +6(D_V-2)(D_V-8) J_k].        (3)

The right side is an exact test density for a proposed completion of **the same regulated local representative**: its regulator companion must have the opposite response (3) whenever a physical common construction removes this artificial band. If an additional UV sector has an independently determined physical modular source, it must be kept separately. Equation (3) does not assert that this source is zero in the full theory. The source polynomial has a homogeneous kernel, so checking it alone does not fix the remaining integer-power pieces or their normalisations. A matched physical amplitude requires additional conditions.

Two normalization checks: at fixed A on compact bands the axis leading `D_V J_k=-J_k`; `(D_V+4)(D_V-2)` therefore gives `-9`, and `Δ_k J_k` supplies `-2πk y`. Equation (3) gives the positive enhanced source `18 A (4π)^(-4) d(k)√k y^(3/2) exp(-2πky) ∫F/V⁴`; applying Π to D400's negative half-coefficient gives the same sign and value because `Π[e^-ay y^-1/2]` begins `-a² e^-ay y^3/2`, a=2πk. This check concerns the radially integrated axis leading term; the finite discrete resonances must not be counted as additional `√y` source terms. In the opposite ordered t→∞ limit below, `J_k→4σ_-1(k) e^-ay`, `Δ_k J_k` vanishes at that order. Equation (3) then gives `384 (4π)^(-4) σ_-1(k) e^-ay ∫F/V³`: precisely Π acting on the known ordered D400 artefact `16 (4π)^(-4)σ_-1(k)e^-ay∫F/V³` (Π on the harmonic mode gives 24). The exact companion `2F_u G_u+F_uu G` with correct collapsed endpoint from D400 cancels the artifact itself, so also this source, before either limit. No free parameter is fitted.

## 3. Joint-scale limit for the actual normal source J_k

The source `J_k` is not the quadratic q diagnostic in D399. It occurs in the leading p8 graph P/R derivative companions. On `z=iY`, set

    L=t n₂²+w₁²/t; M=t n₁²+w₂²/t; ρ=√(LM) ≥ k, n·w=k,
    J_k=(2y/t)Σ K₀(2πyρ).

For the finite operator source one can evaluate Δ analytically:

    Δ_k J_k=(2/t) Σ [ -(2πρ)y² K₁(2πyρ)
                         +4π²(ρ²-k²)y³ K₀(2πyρ) ].          (4)

It follows from the Bessel equation on `y K₀(By)`; no numerical derivatives of exponentially small modes are necessary.

Consider t→∞, at fixed y or in the correlated weak-coupling limit. When n has both entries nonzero, L,M≥t, and `ρ≥sqrt(t(L+M)/2)≥(t|n|+|w|)/2`, so those labels are exponentially suppressed for t large (the same bound as D400 UV-MATCH, now with K₀). If n has one nonzero entry d, the aligned w entry is b=k/d and the other w entry j is arbitrary. Count simultaneous signs and the exchanged axes (four). For this entire axis family, without dropping neutral j,

    J_axis,k = (8y/t) Σ_{b|k} Σ_{j∈Z} K₀(2π y √(k²+b² j²/t²)).   (5)

A single Poisson transform in j uses

    FT_u K₀(a √(k²+u²))(p) = π exp(-k√(a²+p²))/√(a²+p²),

obtained from the ordinary Schwinger integral of K₀ by a Gaussian integral. Thus (5) is identically

    J_axis,k = 4 Σ_{b|k} (1/b) Σ_{m∈Z}
        exp[-2πk √(y²+(tm/b)²)] / √(1+(tm/(by))²).             (6)

The reciprocal zero mode gives `4σ_-1(k)e^-2πky` for the ordered limit; other m and non-axis n are suppressed at each fixed y. Compare the actual joint limit t/√y→λ finite >0 at y→∞:

    exp(2πky) J_k → (4/(λ√k)) Σ_{b|k} Σ_j exp[-π b² j²/(k λ²)]. (7)

The Bessel asymptotic and dominated convergence on j (for λ in a compact positive interval) justify this; non-axis n are negligible in this limit. For λ≫1, Poisson on the Gaussian recovers the ordered divisor sum. For λ≪1, the leading joint-limit expression is `4d(k)/(λ√k)`, i.e. the isolated saddles on the high t, weak-coupling scale. It is not the full fixed-t resonant k≥2 formula. D400 UV-MATCH derived a charge-one crossover for the diagnostic K₁ source `B`; (5–7) extend this to the actual derivative-band K₀ source and to arbitrary charge. This is a sharper diagnostic of different scale-removal prescriptions, not a prediction for a physical UV-completed coefficient.

For a numerical or analytic proposal of a local matching rule that is supposed to work in all admissible limits, one needs the entire charge/divisor-dependent function (5–7), or an equivalent source-canceling representation, rather than the fixed-scale leading value. In particular a D404 number calculated in one prescribed stub path and independent of KK charge cannot by itself serve as the uniform M5 compensator. One may use (3) with (4) for arbitrary compact radial shapes without assuming the expansion uniform down to V=O(A). Taking t/√y≈λ means V=A λ√y/(4π), so this regime indeed crosses the moving scale. One should not apply (2–3) to a coupling-dependent F itself without the extra target derivatives of F.

## 4. Reproduction, limits and recommendation

`check_dual.py` tests the polynomial source and local radial integration-by-parts identities symbolically. It independently integrates the full positive-edge scalar theta in a symmetric fundamental patch at finite y,t, applying Π directly to each Fourier-projected lattice Gaussian; compares it to a separately enumerated Bessel edge sum (1,4), including non-axis modes and both k=1,2, and uses different action cutoff and quadrature refinements. Each truncation keeps every lattice label below the indicated action threshold. The independent axis-lattice sum and reciprocal Poisson sum test (5–6) across finite and ordered-scale fixtures for k=1,2,6. Joint-limit fixtures at y=10,000 check (7). The checks concern the leading scalar graph representative and conditional normalisations already specified by D360/D400, not an exact physical string/M5 duality map.

**Recommendation:** no low-effort direct extra physical result can presently be extracted from the D404 local sign for M5/M2, and no sequence of larger branes is warranted. The useful parallel opportunity is to require any candidate two-loop M5 higher-derivative completion (in the direction explicitly suggested in Compagnin et al.) to pass (3–7) with its actual weighted kernel and actual cutoff companion, and then apply to genuinely physical bulk/open amplitudes. A source that only cancels an isolated half-order while failing (3) is not that common matching. The missing UV-weighted M5 short cycle is unavoidable even at large determinant by D400 (2); no string PCO coefficient fixes it. General moduli-space/Stokes reasoning is shared physics methodology, not evidence the two individual chart contributions are dual. The most actionable near-term specialist issue remains the D404 physical adjoining-chain repair and the genuine D3 analogues, not a claim of a new M5 prediction.
