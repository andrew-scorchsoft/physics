# Spin and the sign of a medium's metric: blind derivation

D259 · 29 December 2026 · Claude Code agent, blind derivation (question only)

Script: `blind_spin.py` (5 s, 18 checks). No novelty search was done. No specialist has checked this.

## Setup

For a point particle, L = −m√(−g_μν ẋ^μ ẋ^ν) gives L_int = +½h_μν T^μν. For prescribed matter and no time derivatives of h in the coupling, H_int = −L_int, so the sign in the question is right:

H = H0 − ∫(½h_00 T^00 + h_0i T^0i + ½h_ij T^ij), T^0i ≈ ρv^i.

Write H = H0 − J·O, with O Hermitian and J real numbers. The ground-state energy, or the free energy at fixed temperature, is concave in J. Hence, for any two sources and at any coupling strength,

**(⟨O⟩₁ − ⟨O⟩₂)·(J₁ − J₂) ≥ 0.** (1)

In linear response the static susceptibility χ is positive semidefinite. PROVED (variational principle; Peierls–Bogoliubov at finite temperature).

## (a) At rest

Subtract the empty-medium value and neglect T^ij. Translation and rotation invariance give h_00(k) = ½χ(k)ρ(k), with χ(k) ≥ 0. If χ ~ 1/k² as k → 0, its residue is non-negative. So h_00 = 2U with U ≥ 0 at long range: **bodies attract and clocks near them run slow**. At finite distance, (1) fixes only the body average. A finite-range tail plus a contact term can have either sign.

## (b) Rotating

A steadily rotating axisymmetric body is a static source. Compare spin +Ω with −Ω: T^00 and T^ij are identical and only T^0i flips. Then (1) gives, without perturbation theory and without assuming time-reversal symmetry,

**∫(h_0i[Ω] − h_0i[−Ω]) T^0i ≥ 0.** (2)

If the medium has time-reversal symmetry, or mirror symmetry with a mirror-symmetric body, then ∫h_0i T^0i ≥ 0.

Outside the body, for a conserved current in an isotropic, parity-even medium with linear response, h_0i(k) = χ_T(k)T^0i(k), χ_T ≥ 0. A 1/k² pole gives

h_0i = +C V_i, **C ≥ 0**, V_i = G∫ρv_i/|x−x′| = G(J×x)_i/2r³ (J: angular momentum; G is defined by U).

General relativity has C = −4. The precession is

Ω_gyro = −½∇×h_0 = −(C/4) × G[3n(n·J) − J]/r³.

**It is opposite to general relativity, or zero.** Positivity does not fix the size of C.

PPN: Will ([1403.7377](https://arxiv.org/abs/1403.7377), eqs 68–69) has g_0i = −½(4γ+4+α₁)V_i, and precession factor μ = ½(1+γ+α₁/4) relative to GR. In the medium's rest frame:

**μ = −C/4 ≤ 0, or α₁ = −4(1+γ) − 2C ≤ −4(1+γ)**, which is ≤ −8 for γ = 1.

Corollary: Lorentz invariance of the long-range field needs C = −2(1+γ). With C ≥ 0 this forces γ ≤ −1: no light bending, or the wrong sign. The conformal scalar (γ = −1, C = 0) saturates it.

## (c) What is essential

| Assumption | If dropped |
|---|---|
| Exact 1/r | The sign can reverse. A local, positive, gapped medium gives χ_T = Z/m² − Z/(k²+m²): GR-sign tail, positive contact term. Positivity needs contact ≥ Zλ² for range λ, so it diverges as λ → ∞. |
| No large contact term | Finite contact terms cannot change a 1/k² residue. With GR strength (Z = 16πG), the contact makes the transverse kinetic energy of matter negative once λ > c/√(16πGρ): about 0.5 AU for Earth's density, 11 km for 2.3×10¹⁷ kg/m³. ESTIMATE. |
| H linear in T | A T² term adds an arbitrary response. If local, it is contact only. If it is 1/r, gravity has been put in by hand. |
| Terms nonlinear in h | At fixed T, (1) survives. Terms quadratic in T do not. |
| Equilibrium under H | Driven or inverted states allow either sign. So does a medium dragged round by the body, H − ωL. Viscous Stokes flow even has the V_i shape, but costs a steady torque. |
| Matter external; h an ordinary operator | **This is the real escape.** In GR, h_0i is a constraint variable. Eliminating it leaves a non-local T² term. Emergent gauge media can do likewise if matter is an excitation carrying the constraint. A Gauss law alone, with matter external, does not help (check B). |
| Positive norm, H0 bounded | A ghost h_0i gives the GR sign. In GR gauge symmetry removes the ghost. |
| Parity, isotropy | Extra curl-type or directional terms appear. Inequality (2) stands. |
| Slow sources | Corrections of order (v/c_mode)²; signs can flip above resonance. |

## Numerical checks

- **A.** 128³ harmonic lattice: 1/r residue 1.005 of expected; on-axis curl 0.997 of the dipole value; precession opposite to GR. A small-lattice quantum sum over states agrees at zero and finite temperature.
- **B.** Lattice Maxwell medium: same sign.
- **C.** Strongly anharmonic medium breaking T and P: (2) holds with response down to 0.34 of linear. This is the classical ground state only, and (2) is guaranteed there, so it tests the setup rather than the theorem.
- **D.** Gapped counterexample confirmed.
- **E.** Solving the linearised Einstein equations gives C = −4.000000. Kerr's far field agrees.

## (d) Measurements

- Gravity Probe B ([1105.3456](https://arxiv.org/abs/1105.3456)): −37.2 ± 7.2 mas/yr against −39.2 in GR. So μ = 0.95 ± 0.18; μ ≤ 0 is excluded at 5.2σ.
- LARES/LAGEOS ([1910.09908](https://arxiv.org/abs/1910.09908)): μ = 0.991 ± 0.02 to 0.04, systematic. Zero is 25–50 quoted errors away.
- Preferred frame, PSR J1738+0333 ([1209.4503](https://arxiv.org/abs/1209.4503)): α̂₁ = −0.4 (+3.7/−3.1) × 10⁻⁵ (95%), against ≤ −8. This assumes the medium is at rest in the microwave-background frame, and concerns strong fields.

So a medium meeting every assumption cannot be all of gravity. Frame dragging alone shows this, whatever the medium's rest frame.

## Weakest point

"Matter is an external probe" does most of the work. Real matter may be part of the medium and carry its constraints, as in GR. The result excludes media coupled to external matter, not emergent gravity in general.

## Left open

Can a local, bounded lattice model whose matter is its own excitations give C = −4 with a true 1/r tail?
