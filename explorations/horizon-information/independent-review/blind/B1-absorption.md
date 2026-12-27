# Blind test B1: least absorption of a scalar pulse

Solved from the question alone. No repository file or literature was read. Code was scratch only.

## Answers

1. J free at v=d: inf M/I = **π² (r_h/d)² (1+o(1))**.
2. J compactly supported strictly inside (0,d), M read at v=d: inf M/I = **4x₁² (r_h/d)² ≈ 80.76 (r_h/d)²**, where tan x₁ = x₁ and x₁ = 4.4934. It is *not* 16π². The constant 16π² ≈ 157.9 applies if the pulse must end a fixed time s>0 before d, or if M is read at late times.
3. For every d and every amplitude: **M/I ≥ cos²θ ≥ (1+d/(πr_h))⁻²**, where θ tan θ = d/(2r_h) and 0<θ<π/2. The nonlinear terms help.
4. Yes: |T(ω)|² → 4ω²r_h², i.e. absorption cross-section = horizon area.

## Equations

Put F=1−2m/r, a=A/D=DF, L=∂_v+(a/2)∂_r, X=rLφ, q=−rφ_r. The field equations give

- ∂_r ln D = rφ_r²/2, m_r = r²Fφ_r²/4, ∂_r(ra)=D;
- X_r = (a/2r)q, Lq = −(a_r/2)q + X/r. (∗)

At infinity X→J′. At a marginal sphere r=R we have F=0, so X_H=Rφ_v and **M′ = X_H²/(2D_H)**, while I′=J′²/2.

*No jumps.* F=0 implies m_r=0, so F_r=1/R>0. Each cone therefore has exactly one marginal sphere. R(v) is smooth and non-decreasing.

*Sign.* ra=∫_R^r D ≤ D(r−R), hence a_r=(D−a)/r>0, and a runs from 0 to 1. So a_r dr is a probability measure. Integrating X_r by parts:

**J′ = X_H + ½∫_R^∞ a_r φ dr.** (1)

## Lower bound (PROVED, given regularity up to the marginal sphere)

Treat (∗) as evolving *outwards* from the horizon, with the actual a held fixed. Outgoing rays in r>R trace back to v=0, where q=0. All source terms in (∗) are non-negative, so the system is order-preserving. Let hats denote the solution with horizon data |X_H| (use smooth f_ε↓|X_H| to avoid corners). Then |X|≤X̂, |q|≤q̂, |φ|≤φ̂, and φ̂_r≤0. So φ̂≤φ̂_H, and since R′≥0, dφ̂_H/dv ≤ |X_H|/R. With (1):

**|J′(v)| ≤ |X_H(v)| + (1/2r_h)∫₀^v |X_H|.** (2)

Since D_H≤1, ∫X_H² ≤ 2M. The integration operator on L²(0,d) has norm 2d/π, so I ≤ (1+d/(πr_h))² M. Maximising the right side of (2) exactly (f=u′, u=sin kv, tan kd = 1/(2r_hk)) improves this to cos²θ with θ=kd. No ceiling on E is needed.

The nonlinear terms have the favourable sign in each step: D_H≤1 raises M′, R≥r_h lowers the memory term, R′≥0 lowers φ̂_H, and a_r stays positive. Numerically M/I rose with amplitude in every family tried. I have not proved that the exact infimum at each d is the linear one.

## Upper bound, question 1 (PROVED, granting standard small-data continuity)

At fixed d, let the amplitude tend to zero. M/I tends to the Schwarzschild quadratic ratio, so inf ≤ linear inf. There (1) reads J′=f+k∗f, with f=X_H and k(t)=½∫(r_h/r²)φ_step dr, φ_step being the response to φ_H=1/r_h switched on at t=0.

- φ_step,v solves (∗) with non-negative data, so φ_step increases in time and is ≤1/r_h.
- Its limit is static and bounded, hence constant. Damping by a_r keeps q bounded near the horizon, so the constant is 1/r_h.
- Therefore **k increases from 1/(4r_h) to 1/(2r_h)**.

Take f=cos(πv/2d), smoothed near v=0. The error ∫₀^d(1/(2r_h)−k) is o(d), so ‖J′‖²=(d/πr_h)²‖f‖²(1+o(1)). This matches the lower bound.

In effect f≈2r_hJ″. With g=J′, **M/I≈4r_h²∫g′²/∫g²**, with g(0)=0 and g free at d, whose minimum is (π/2d)². The start condition is real: a jump g₀ at v=0 costs of order g₀²r_h.

## Question 2

Compact support gives ∫g=0. It looks as though g(d)=0 is also imposed, giving clamped buckling, k=2π/d and 16π². But M is read at d. If g is cut off within a time s before d, the horizon response is bounded, |f|≲|g|, and costs only O(g²s)→0 as s→0. So g(d) is effectively free. Minimise with g(0)=0, g′(d)=0, ∫g=0:

g = 1−cos kv−tan(kd) sin kv, with tan kd = kd.

*Upper bound* (PROVED, same proviso): use this g smoothly cut off; f→2r_hg′ in L² by Plancherel, using |T|≤1 and the low-frequency limit.

*Lower bound* (PROVED here in outline; needs a referee): suppose M/I≤C(r_h/d)² along d→∞. Put η=√(2Md)/r_h=O(√(E/d))→0.

- Mass ≤ r_h/2+E controls D for r≥ρ′(E). Inside, a_r-damping and a bootstrap give q̂=O(η). So D→1, R→r_h uniformly. This is where the ceiling E enters.
- Multiplying (∗) by X and q and integrating in v gives a Gronwall estimate in r: ∫∫_{r<ρ} a_rq² ≤ C_ρ∫X_H² (the a_r term absorbs the degeneracy at the horizon).
- With (1): ‖J′−½φ_H‖ ≤ C_ρ√M + (1−a(ρ))‖φ̂_H‖, and ‖φ̂_H‖≤(2d/πr_h)√(2M). Send d→∞, then ρ→∞.
- Rescaled, J′ converges strongly in L²(0,1) to G with G(0)=0, ∫G=0 and 4∫G′²≤lim(d/r_h)²M/I. Hence ≥4x₁².

If J′=0 on a final window of fixed length s, applying the same estimate there forces G(1)=0. This gives 16π² (outline).

## Numerics (r_h=1)

Chebyshev collocation in r_h/r. Linear infima from a Gram-matrix eigenproblem:

| d | inf₁ | bound cos²θ | inf₁·d²/π² | inf₂·d²/(4x₁²) |
|---|---|---|---|---|
| 1 | 0.779 | 0.631 | – | – |
| 10 | 0.1136 | 0.0646 | 1.151 | 0.863 |
| 50 | 0.00452 | 0.00364 | 1.145 | 1.330 |
| 100 | 0.001072 | 0.000948 | 1.086 | 1.174 |
| 200 | 0.0002588 | 0.0002418 | 1.049 | 1.089 |
| 400 | 0.0000634 | 0.0000611 | 1.028 | 1.047 |

For question 2 the values against 16π² are 0.60, 0.56, 0.54 at d=100, 200, 400. They approach x₁²/4π²=0.511, not 1. (That solver imposed ∫g=0 only, so it tests the free-end value, not the cutoff argument.) Computed k: k(0)=0.25; k(20)=0.4705; k(100)=0.4948.

Full nonlinear runs (one code; two time steps agreed to 9 digits): for J′∝sin(πv/2d) with d=20, M/I = 0.0346, 0.0351, 0.0395, 0.073, 0.517 at I = 0.0045, 0.05, 0.45, 1.8, 5. Bound: 0.0200. In 40 random pulses the smallest (M/I)/bound was 1.75.

## Scattering check

k→1/(2r_h) gives 1/T(ω)=1+∫k e^{iωt} ~ i/(2ωr_h), so |T|²≈4ω²r_h² and σ=π|T|²/ω²=4πr_h², the known low-frequency s-wave result (recalled, not looked up). A separate frequency-domain integration gave |T|²/(4ω²r_h²)=1.0097, 1.034 at ωr_h=0.003, 0.01. The Coulomb correction 1+πωr_h predicts 1.0094, 1.031. Inserting ω=π/2d gives π²r_h²/d². This checks the 4r_h² factor; the numbers π/2 and x₁ come from the end conditions.

The Coulomb logarithm implies k≈1/(2r_h)−1/(2t), so corrections should be O((r_h/d) log(d/r_h)) (HEURISTIC; consistent with the table).

## Status

| Claim | Status |
|---|---|
| Bound for all d and amplitudes | PROVED |
| π² | PROVED, granting small-data continuity |
| 4x₁², upper half | PROVED, same proviso |
| 4x₁² lower half; 16π² variant | Proof outline |
| Correction size | HEURISTIC |
| Exact nonlinear infimum equals the linear one at fixed d | Open; numerics suggest it |

No one else has checked these proofs.
