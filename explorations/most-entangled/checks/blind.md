# Blind calculation: second-order area change of a ball against the graviton modular Hamiltonian

Done without opening the exploration's own files or `screen-2/`. Everything above the line "Comparison" was frozen before they were opened. Nobody has refereed this file. Scripts are the `blind-*.py` files beside it. Labels: PROVED (derivation here, usually with computer algebra), NUMERICAL, ARGUMENT, KNOWN.

## Answers (frozen)

Notation: ball r < R, N = (R² − r²)/2R, L = l(l+1), λ = (l−1)(l+2), l ≥ 2. φ and P are the canonical radial fields of Benedetti and Casini. Mode I is magnetic parity and mode II is electric parity. In mode I the field φ_I is a *momentum* (extrinsic curvature) variable and P_I is a metric one. In mode II, φ_II is metric and P_II is momentum.

    K = 2π Σ ∫₀ᴿ N ½ [P² + φ'² + L φ²/r²] dr                                  (both modes)
    Q = K + (π/R) Σ ∫₀ᴿ φ_I² dr + (π/R) Σ ∫₀ᴿ P_II (−∂² + L/r²)⁻¹ P_II dr        (stationary edge)

The inverse has Dirichlet conditions: zero at r = R, regular at 0.

| data | parity | Q − K |
|---|---|---|
| metric only | magnetic (P_I) | 0, for every l |
| metric only | electric (φ_II) | 0, for every l |
| momentum only | magnetic (φ_I) | (π/R) ∫ φ_I² dr > 0 |
| momentum only | electric (P_II) | (π/R) ∫ P_II (−∂²+L/r²)⁻¹ P_II dr > 0 |

1. **Q is not K.** They agree on all metric data and differ on all momentum data. There are no cross terms, by time reversal and parity.
2. **Sign.** Classically Q − K ≥ 0, and it is zero only if the momentum data are pure gauge. So with this edge rule every classical gravitational wave (coherent state) lowers the total entropy. PROVED at this order.
3. **After subtracting the vacuum, Q − K has no definite sign**, because squeezed states have less ⟨φ²⟩ than the vacuum.
4. **So yes, some states of the gravitons have a larger total entropy than the vacuum** at fixed volume, at leading order (order G⁰). The gain is first order in the state change, so the vacuum is not even stationary. ARGUMENT, with an explicit example checked numerically. The assumptions are listed below.
5. The mode I mismatch does not depend on the rule for the edge or slice, among covariant local rules. The other entries do.

## Method 1: Hamiltonian constraint

Write the metric on the slice as δ + εh + ε²j and the extrinsic curvature as εK_ij. Take F = ∫ N √γ R(γ) d³x with N a fixed function. Since ∂_i∂_jN = −δ_ij/R, N = 0 and ∂_rN = −1 at the edge, the part linear in any metric change k is

    ∫ N R₁[k] = (2/R) ∫ tr k − ∮ (tr k − k_rr) = −2 (A₁[k] − (2/R) V₁[k]).

At second order the constraint gives F₁[j] + F₂[h] = ∫ N (K_ijK_ij − K²). So the second-order part of A − (2/R)V needs no solution for j:

    −4G Q = ½F₂[h] + A₂[h] − (2/R)V₂[h] − ½ ∫ N (K_ijK_ij − K²).                       (1)

First-order changes vanish by the same identity, so at fixed V the area change is the change of A − (2/R)V.

**Edge and slice rule.** Take V to be the volume of the maximal slice spanning the edge, and make A − (2/R)V stationary under moving the edge.

- *Moves in space, by s.* The rule is that the edge has constant mean curvature 2/R. Moving off the stationary place adds ½(L−2)|s_l|² to A − (2/R)V, so Q is a maximum over s.
- *Moves in time, by τ (harmonic inside).* K_ij → K_ij − ∂_i∂_jτ. Using ∫ N K_ij ∂_i∂_jτ = ∮ K_rr τ, the rule is K_rr = 0 at the edge. Q is a minimum over τ. Moving off adds (1/8G) l(l−1)|τ_l|².
- The l = 1 moves are translations and boosts and change nothing. PROVED.

**Momentum data.** Q = (1/8G) ∫ N K'_ijK'_ij, with K' transverse, traceless, and K'_rr(R) = 0.

- *Magnetic.* K = k₁T¹ᵐ + k₂T²ᵐ, u = r²k₁, k₂ = (rk₁' + 3k₁)/√λ. No displacement is possible because there is no scalar of this parity. Integrating by parts gives Q = (1/8Gλ) [∫N(u'² + Lu²/r²) + (1/R)∫u²]. The first term is K with φ_I = 2u/√(32πGλ).
- *Electric.* K'_rr = w/r³ with w(R) = 0. All the components follow from w, and P_II = 2√2 (w'' − Lw/r²)/√(32πG Lλ). Integrating by parts, Q − K = (1/4GLλR) ∫(w'² + Lw²/r²) dr, which is the expression in the table. If the edge is left at t = 0 instead, there is an extra + w(R)²/(8GR²λ).

Both PROVED for symbolic l (`blind-momentum.py`).

**Metric data.** In the gauge h²ᵐ = 0, and for mode II the gauge h⁰ᵗ = 0, γ = −β√λ, h⁰ˡ = √(L/2) β hᵗᵉ, equation (1) gives, with no edge terms left over,

    Q_I = (λ/32G) ∫ N f² (h = f T¹ᵐ),      Q_II = (1/32G) ∫ N (φ'² + Lφ²/r²).

These equal K. This electric gauge automatically has mean curvature 2/R at first order on *every* sphere, so it already sits at the stationary edge, which is why the answer is local. Checked by computer algebra with arbitrary radial functions for l = 2 to 7 (`blind-modes.py`). ARGUMENT for all l: the coefficients are polynomials in L of degree at most about 4 over fixed factors, so six values of l fix them. I have not written that degree count out as a proof.

**Gauge test.** Adding a random gauge change to the data changes A − (2/R)V by exactly ½(L−2)ξ_r(R)² and nothing else, for l = 2 and 3 in exact arithmetic, and by zero for magnetic parity (`blind-gauge.py`). Fixing the stationary edge removes the ξ_r(R)² as well.

**Explicit solution.** `blind-explicit.py` uses none of the algebra above. It takes random polynomial data mixing l and m, gets the curvature from the full nonlinear formula, solves for j, places the edge by solving the mean-curvature condition, and does the area and volume integrals by quadrature. K comes from the multipoles of x^ix^jE_ij and x^ix^jB_ij, with φ = 2√2 r x^ix^jE_ij/√(32πG Lλ), and the same for B. NUMERICAL, G = R = 1:

| data | Q | K | Q − K | formula |
|---|---|---|---|---|
| metric | 0.002919427 | 0.002919427 | 2e-11 | 0 |
| same + gauge change | 0.002919427 | 0.002919427 | 4e-12 | 0 |
| momentum | 0.013298225 | 0.010063745 | 0.003234480 | 0.003234480 |
| same + slice moved in time | 0.013298225 | 0.010063745 | 0.003234480 | 0.003234480 |

Without the edge rule the first two rows give −0.0369 and −0.0635, so Q means nothing until the edge is fixed, and its sign can flip.

## Method 2: covariant phase space

ζ = N∂_t + ... is only a conformal Killing vector, so Q is not just the canonical energy. Working the Noether identity to second order in transverse-traceless gauge, with the edge at r = R, t = 0, and W = 16πG ∫ ω(h, £_ζh) (ω is the Hollands-Wald/Wald current), I get

    4 δ²(A − (2/R)V) = −W + (1/R) ∫ h_ij h_ij d³x − ½ ∮ h_rr² .

W is computed from the four-dimensional current with the four-dimensional Lie derivative (`blind-covariant.py`), and the left side from the explicit second-order metric. The ratio of the two is 1 to eight digits for metric data, momentum data and both together. NUMERICAL.

The bulk term is there because h_ij is dragged with conformal weight 0, while a free field with a conformally invariant vacuum needs weight 1. That is the origin of the mismatch. It is the opposite sign to the minimally coupled scalar, where ∫N T₀₀ gives K − (π/R)∫u².

## Check against Jacobson, Senovilla and Speranza

From their δV and δA in d = 4 (vacuum, geodesic radius fixed), δA − (2/ℓ)δV = −(5/7)(4πℓ⁶/225)(B² + E²/6). Allowing their shape change Y = γℓ³E adds (4πℓ⁶/15)E²(4γ² − 2γ/3), stationary at γ = 1/12, which is their constant-mean-curvature value 1/3d. Then

    Q = (πℓ⁶/15G) [E²/28 + B²/21],     K = (πℓ⁶/15G) (E² + B²)/28 ∝ Bel-Robinson.

My formulas give the same: for φ ∝ r³, K ∝ 3/7 and the extra term 1/7, so Q/K = 4/3 for B (momentum data) and 1 for E (metric data). Both coefficients agree. PROVED given their expansion.

Two consequences:

- Their geodesic ball (γ = 0) and light-cone ball (γ = 1/6) both give E²/126 instead of E²/28, less than K. So for metric data the sign of Q − K depends on the edge rule. For magnetic-parity momentum data it does not.
- The mismatch cannot be moved into a local cosmological constant: 4B² + 3E² = (7/2)(E² + B²) − ½(E² − B²). After removing the Lorentz scalar E² − B², what is left is 7/6 of K.

## The modular Hamiltonian

- KNOWN (their eqs. for modes I and II) and re-derived here for the normalisation: each graviton mode with l ≥ 2 has Hamiltonian ½[P² + φ'² + Lφ²/r²], the same as a scalar's mode, and l = 0, 1 are absent. So K follows from the scalar's, mode by mode.
- *Known case.* For a conformally coupled scalar 2π∫N T₀₀(improved) equals the K above apart from an edge term −(π/3)u(R)², which does not act inside the ball. A lattice computation of the exact modular Hamiltonian at 110 digits gives 0.998 of K on smooth profiles at 16 sites (l = 2), going to 1, against 0.93 of the form Q (`blind-quantum.py`). NUMERICAL.
- *Slips in 1908.01800.* With α = 0 their own eq. (alphafix) gives γ = −β√λ, not −β/√λ, and then h⁰ˡ = √(L/2) β hᵗᵉ, not √(λ/2). As printed, the linear constraint fails. The mode Hamiltonians are unaffected.

## Does some state beat the vacuum?

Let ρ be a graviton state and S_tot = S_out + ⟨A⟩/4G at fixed ⟨V⟩. ARGUMENT, in steps.

1. ⟨h⟩ = 0 for the states used, so the area change starts at second order: Δ⟨A⟩/4G = −Δ⟨Q⟩. This is of order G⁰, the same order as ΔS_out.
2. ΔS_out = Δ⟨K⟩ − S_rel(ρ‖vac), so ΔS_tot = −S_rel − Δ⟨Q − K⟩, with Δ meaning minus the vacuum value.
3. S_rel is second order in the state change and Δ⟨Q − K⟩ is first order. Q − K is not a multiple of the identity, so some small change makes −Δ⟨Q − K⟩ positive and larger than S_rel.
4. *Example that avoids K altogether.* Act with U = exp(iεO), O = φ_I(f)P_I(f) + h.c., for one mode, with f smooth and supported well inside the ball. U is built from gauge-invariant operators inside the ball, so S_out is exactly unchanged. In the vacuum d⟨K⟩/dε = 0 (checked, 2e-5 on a lattice), but d⟨Q⟩/dε = (π/R)·4⟨φ(f)²⟩ > 0. Take ε < 0 and the total entropy rises. For one l = 2 mode, with S_tot = −⟨Q⟩ evaluated exactly in ε, the gain is 0.0070 nats at ε = −0.025 for a bump centred at 0.75R (the same at 80 and 160 sites). NUMERICAL. Opposite ε lowers it.
5. *Best gain.* Over all states of a single magnetic mode it is log(Tr e^−Q/Tr e^−K) + ⟨Q−K⟩_vac: about 0.033, 0.020, 0.014, 0.0051 and 0.0017 nats for l = 2, 3, 4, 8 and 16. It falls no faster than about 1/l² up to l = 24, so the sum over (2l+1) copies seems to diverge at least logarithmically. If so, no state is best and the total entropy has no maximum short of the cutoff. NUMERICAL trend, not proved.

What could undo it, and why I think it doesn't:

- *Vacuum renormalisation.* ⟨Q⟩ and S_out both diverge in the vacuum. The divergences do not depend on the state (for states that look like the vacuum at short distance), so they shift G, Λ and the reference value and cancel in Δ. Higher-curvature counterterms add changes suppressed by G/R². Operator ordering in the quadratic form Q only adds a constant.
- *Edge modes and algebra choice.* The example acts away from the edge, so S_out is unchanged for any choice of edge algebra or centre. The mismatch is a bulk integral, so an edge term cannot cancel it.
- *Constraints.* U commutes with the linear constraints. The second-order ones are solved explicitly with a regular centre, and that is what (1) uses. In asymptotically flat space there is no extra condition on second-order data. The state is an ordinary squeezed graviton state with small positive energy.
- *Edge rule as a quantum statement.* For magnetic modes the edge does not move, so nothing is needed.
- *What is assumed.* The semiclassical area is ⟨A⟩ from the second-order constraint. "Volume" means the volume of the maximal slice, with no extra curvature-squared correction. G is weak, so gravitational dressing is higher order.

So the strong form of the hypothesis (vacuum has maximal or even stationary entropy at fixed volume, gravitons included) fails at order G⁰ under these rules. It survives for classical waves with the stationary-edge rule. To rescue it one would have to hold something other than volume fixed, or put a graviton correction into the entropy that is a bulk integral.

## Weak points

- No specialist has checked this.
- Metric data for l > 7 rests on the degree count, not a written proof.
- The mode II quantum version has a displaced edge that depends on the field. I used mode I for the existence argument for that reason.

---

# Comparison (written after opening the exploration's README, `screen-2/A.md` and `A-graviton-*.py`)

The answers above were not changed. At the moment of freezing, the file up to the line above had SHA-256 `110bc1ac042f7f9ddb25aae5362a605ed91135b863ed3958f8ae684cd834c492`.

**One number of the scout's is wrong.** `A-graviton-gap.py` gives the relative entropy between empty space and the state built from Q. It uses log Tr e^−Q = −Σ log(1 − e^{−2πω}), which leaves out the zero-point energy of Q. That energy is not linear in the change to Q, so it doesn't cancel. The right expression is −Σ log(2 sinh πω). For one oscillator, where the answer can be written down directly, their formula gives 0.0041 and the true value is 0.274. For the graviton modes (`blind-gap.py`, written after the comparison, agrees with my frozen lattice numbers):

| l | scout | corrected |
|---|---|---|
| 2 | 0.0120 | 0.0327 |
| 4 | 0.00456 | 0.0140 |
| 16 | 0.000420 | 0.00169 |
| 128 | 0.0000075 | 0.0000440 |

- The scout says the gap falls as 1/(8l²) per mode, so the total grows like ¼ log(l_max). Corrected, l² × gap itself keeps growing, with slope tending to about 1/8 against log l. So the total grows like about ⅛ (log l_max)². NUMERICAL up to l = 256.
- "About 1 unit of entropy up to l = 200" becomes about 4.5 (interpolated).
- The scout's conclusion that the total has no limit is unaffected, and is stronger. Their two methods agreed because both left out the same term. The overlap script is a separate calculation and doesn't have this slip. I ran it but did not check it independently.

**Where we agree**

| Claim in `A.md` | This check |
|---|---|
| Metric data: Q = K for both parities, l = 2 and 3 | Same. Generic radial functions, l = 2 to 7 |
| Odd momentum data: excess ∝ (1/R)∫φ² | Same, for every l, with the factor: (π/R)∫φ_I² |
| Even momentum data: "a similar positive term" | Closed form found, for every l: (π/R)∫P(−∂²+L/r²)⁻¹P with Dirichlet conditions. My formulas give the ratios in the scout's l = 2 tables that I tried: 1/3 (odd) and 1/7 (even) |
| Small ball: 4πR⁶/420 × (E² + 4/3 B²) | Same, both halves |
| Q non-negative for classical waves | Same, with a proof: Q − K ≥ 0 and K ≥ 0 |
| Odd parity can't be fixed by moving the edge or slice | Same argument |
| A small change of quantum state raises the entropy | Same, plus an explicit squeezed state that needs no knowledge of K |

**Against the README's kill tests** (my view, for the parent to judge)

- M1, mismatch: survives. Q ≠ K, and it does not depend on coordinates.
- M2, definition of the ball: survives for changes of edge and slice. The odd sector can't be fixed that way. The metric-data match, though, depends on using the stationary edge. I did not test replacing volume by another quantity, beyond noting that a Lorentz-scalar shift can't do it for a small ball.
- M3, logic: survives, as an ARGUMENT with the assumptions listed above.
- M4, every l: momentum data PROVED for all l; metric data by algebra to l = 7.
- M5, prior work: not my task, not searched.

The README says empty space "can only be a maximum if Q = K". That is right for a stationary point at first order, up to a constant. It is necessary, and also sufficient for a maximum at this order, because then ΔS_tot = −S_rel ≤ 0.
