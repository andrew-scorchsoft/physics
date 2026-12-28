# Blind check: the round diamond's edge in curved space

Question: in vacuum gravity with a cosmological constant Λ of either sign, what is the second-order value of E = A − c·V4 for a gravitational wave in a round causal diamond, once the edge has been moved to where E is stationary? This was worked out without opening the project's own answer. Everything above "After unblinding" was fixed first.

Notation: D = 4, edge of areal radius R, f = 1 − ΛR²/3, L = l(l+1), Y is a real spherical harmonic normalised to ∫Y² = 1.

## Answers

| Question | Answer | Label |
|---|---|---|
| 1. Stationary round edge | c = 3f/R² = 3/R² − Λ | PROVED (short derivation below) |
| 2. Background edge Hessian | second-order part of E = [(l−1)(l+2)/f] X². No τ² term, no Xτ term, for every l ≥ 0 and either sign of Λ | PROVED (short derivation below), and NUMERICAL for l = 0 to 3 |
| 3. Does a stationary edge exist? | Yes for l ≥ 2. X is fixed, τ is completely free, and E2 doesn't depend on τ | PROVED at first order in the wave (argument below), and NUMERICAL |
| 3, 4. E2 at that edge | E2 = −4G·K, with ratio 1 in every case tried: de Sitter, flat, anti-de Sitter, l = 2 and 3, both parities | NUMERICAL, to about 1e−13 |

"PROVED" here means there's a written derivation in this file. Nobody else has checked it.

In conformally flat coordinates, ds² = Ω⁻²(−dT² + dρ² + ρ²dO²) with Ω = 1 + Λ(ρ² − T²)/12 and the edge at T = 0, ρ = a, the form is

K = 2π ∫₀ᵃ dρ (a² − ρ²)/(2a) · ½[Φ_T² + Φ_ρ² + L Φ²/ρ²].

Φ is the canonically normalised master scalar, Φ = Ψ·√[(l+2)!/(l−2)!/(64πG)]. Ψ is the Zerilli–Moncrief (even) or Cunningham–Price–Moncrief (odd) function. It obeys −Φ_TT + Φ_ρρ − LΦ/ρ² = 0 for every Λ. The vector is [(a² − T² − ρ²)∂_T − 2Tρ∂_ρ]/(2a), which vanishes on the edge with unit surface gravity.

## Derivations

**c.** With static coordinates and dr\* = dr/f, the round diamond has V4 = 2∫4πr²(R\* − r\*)dr. So dV4/dR = 8πR³/(3f), and dA/dR = 8πR.

**Hessian.** Write x = δr\* and s = δt for the edge displacement. On the future cone the null coordinate v is shifted by v1 = (x+s)Y. The eikonal equation at next order gives v2 = −½(∂v1)²(1/r − 1/R). The future cone then contributes R²(f/4 − L/12)(x+s)² to V4, the past cone the same with (x−s)², and the displaced corner adds ½fR²(x²−s²). The sum is R²[(f − L/6)x² − (L/6)s²]. Use s = τ/√f and x = X/f − f′X²/(2f²): the second-order part of x feeds the first variation. The area gives X² + ½L(X²/f − τ²). With c = 3f/R² the τ² terms cancel exactly, and the X² terms add up to (L−2)/f. So E falls for l = 0 (−2X²/f), is flat for l = 1, and rises for l ≥ 2.

**Existence.** Take any edge near the round one in a linearised vacuum wave. R_ab k^a k^b = Λ k·k = 0 along null rays, and shear enters Raychaudhuri's equation only squared. So to first order the square root of the area element is linear in affine distance, and the four-volume swept per unit area by the cone along ℓ is −2/(3θ_ℓ) for k·ℓ = −1. Moving the edge along k changes E at the rate θ_k + 2c/(3θ_ℓ). Setting it to zero gives θ_kθ_ℓ = −2c/3. This is symmetric in k and ℓ, so the two normal directions give one and the same equation, not two. It fixes X, because (l−1)(l+2) isn't zero for l ≥ 2, and leaves τ free. In words, the stationary edges are the ones with constant θ_kθ_ℓ. Since the τ source and τ Hessian both vanish, E2 is the same for all of them.

## Method for E2

This is a direct second-order calculation, not an appeal to a first law or canonical energy.

1. Build the exact linear wave in Regge–Wheeler gauge from Ψ. Its linearised Einstein residual is about 1e−15.
2. Displace the edge by (δT, δρ) = (s, q)Y. Expand its area to second order, including the shear of the induced metric and all displacement terms.
3. Solve the eikonal equation for both cones to second order, starting from the displaced edge, including the first-order shift of the cone, its angular gradient and every quadratic term in h. V4 is then the bulk second-order volume element, the cone strips and the corner term.
4. Compute the exact quadratic part of the Ricci tensor and average it over the sphere. Solve for the l = 0 part of the second-order metric using a mass function and a lapse, regular at the centre. Holding the edge's areal radius fixed, it changes V4 but not A. The other angular parts of the second-order metric average to zero, and any l = 0 homogeneous solution regular at the centre is pure gauge, so neither changes E at second order.
5. Fix q by stationarity.

Scripts: `blind-curved-second-order.py` (the calculation), `blind-curved-checks.py` (checks), `blind-curved-forms.py` (the full quadratic form).

## Checks

- **Background Hessian** (NUMERICAL): the code reproduces the formula above for l = 0 to 3 at ΛR² = 1.19, 0 and −1.96, to about 1e−15, with no τ² or Xτ term.
- **Second-order source**: it obeys the conservation law ∂_t m = ½r²S_{tr\*} (S is the sphere-averaged source) for every sign of Λ, l and parity tried.
- **Gauge**: add L_ξ g0 for an arbitrary vector field ξ of the same parity that moves the edge. E2 changes by less than 1e−11. For ξ alone E2 is zero to about 1e−13, although the direct and second-order-metric pieces are separately as large as 16.6. Even-parity ξ shifts the stationary edge by exactly the amount it should. Done at ΛR² = 1.19 and −1.96.
- **Normalisation of Φ**: for a wave packet in a shell, the mass outside, from the same second-order source, equals the canonical energy of Φ. The ratio is 1 to 4e−12 in flat space (l = 2, 3) and 5e−12 in de Sitter space (l = 2), both parities. The anti-de Sitter run hadn't finished when this was frozen.
- **Weyl tensor**: r³ times the radial electric (even) or magnetic (odd) Weyl component is ±¼(l+2)!/(l−2)!·ΨY, for all three signs of Λ. So Ψ is the gauge-invariant Weyl scalar.
- **Schwarzschild–(anti-)de Sitter**: the first-order change of V4 with mass matches the exact metric to 9 digits.

A first version of the normalisation check failed, with ratios from 0.99 to 1.31. The packet was centred on the origin and the integral left out the centre, so boundary terms spoiled it. Moving the packet to a shell fixed it. Nothing in the main calculation was changed.

## Results: E2/(−4GK)

Each row compares whole 5×5 matrices, for five independent profiles with leading terms Tⁿρ^{l+1}, n = 0 to 4. They mix time-even and time-odd initial data. "Error" is the largest entry of E2 + 4GK divided by the largest entry of 4GK. The ratio is 1 in every case, for the whole form and not only its diagonal.

| Space | ΛR² | f | l=2 even | l=2 odd | l=3 even | l=3 odd |
|---|---|---|---|---|---|---|
| de Sitter | 0.544 | 0.819 | 1.4e−13 | 1.1e−14 | 8.8e−14 | 1.1e−14 |
| de Sitter | 1.185 | 0.605 | 1.2e−13 | 1.5e−14 | 8.6e−14 | 1.3e−14 |
| de Sitter | 2.250 | 0.250 | 3.1e−13 | 6.4e−14 | 5.4e−13 | 1.2e−13 |
| flat | 0 | 1 | 1.5e−13 | 1.0e−14 | 9.2e−14 | 9.7e−15 |
| anti-de Sitter | −1.959 | 1.653 | 1.9e−13 | 1.7e−15 | 1.1e−13 | 3.1e−15 |
| anti-de Sitter | −9.000 | 4.000 | 4.0e−13 | 2.0e−14 | 2.1e−13 | 7.3e−15 |

At ΛR² = −0.544 only l = 2 even had finished when this was frozen: error 1.6e−13.

Two examples in the conformal chart, with a = 1 and G = 1: for l = 2, n = 0, E2 = −9/14, and for l = 2, n = 1, E2 = −1/42, in either parity (decimals matched, not derived).

So E2 is negative for every wave tried, since K is positive.

## Confidence and limits

- c, the Hessian and the existence argument: very high.
- Ratio 1 for l = 2 and 3, either parity and either sign of Λ: very high as a numerical statement. It isn't a proof for all l, nor for every profile.
- Only axisymmetric (m = 0) harmonics were run. Rotational symmetry carries the result to every m, and forbids cross terms between different l. Parity forbids cross terms between even and odd.
- E2 is taken at a fixed c, with Λ and G held fixed. The diamond must fit inside the static patch in de Sitter space.
- The conformal Killing charge is the plain one, with the canonical 1+1 stress tensor and no added boundary term.
- All pieces share one code. The gauge, mass and Weyl checks test its parts, but there wasn't a second independent program.

---

## After unblinding

Nothing above this line was changed after opening [referee-4.md](referee-4.md). The frozen version's SHA-256 is `29f570d7bf0dc430a022b79ebfd4641d78fbe1e97b125854242e13f34bbdd622`, taken over the file up to and including "a second independent program." and its newline.

**No disagreement found.** Anti-de Sitter space agrees with the theorem E2 = −4GK.

| Item | Here | referee-4.md | Same? |
|---|---|---|---|
| Multiplier | c = 3f/R² | c = 3/R² − Λ | yes |
| Edge Hessian | (l−1)(l+2)X²/f in E | rate −μX along k, and a Hessian of 2μ/f | yes: it's twice the coefficient |
| Time shifts | cost nothing, and have no source | Lemmas 2 and 3 | yes, by a different argument |
| Normalisation of the field | √[(l+2)!/(l−2)!/(64πG)]·Ψ | φ/√(32πG) from r³C_rtrt | yes: φ = √(λμ/2)·Ψ, up to sign |
| E2 | −4GK, numerically | −4GK, by hand proof | yes |
| Closed form −π∫(u − u²/R)⟨φ′²⟩du | not derived here | after step 6 | yes: evaluated exactly, it gives −9/14, −1/42 and −75/22, the same as the direct calculation gave, for ΛR² = −9, −1.96, 0 and 1.19 |

**What this adds to it.**

- Referee 4 tested the theorem on exact waves only in flat and de Sitter space, and only an electric l = 2 wave in de Sitter. This covers anti-de Sitter space, both parities, l = 3, and whole quadratic forms, all by direct calculation.
- Referee 4 named one weak spot: their numerical checks used their own formula for the edge Hessian. Here the Hessian used in E2 was measured by the code, from the area and four-volume of a displaced edge.
- The method doesn't use the slide or Raychaudhuri's equation to get E2, so it doesn't share those steps with their proof.

**What this doesn't test.**

- Which quantum state K belongs to. Referee 4 says that for Λ < 0, K isn't the modular Hamiltonian of the global anti-de Sitter vacuum. The agreement here is only between the two classical quadratic forms.
- Their point that a stationary edge need not exist at the next order in the wave. The existence claim here is also first order only.
- Matter, D > 4, or their proof for general l.

**Runs that finished after the freeze.** The outside mass over canonical energy in anti-de Sitter space (l = 2, ΛR² = −1.96) is 1 to 2e−12 for even waves and 1e−14 for odd. At ΛR² = −0.544 the errors are 1.0e−14 (l = 2 odd), 1.0e−13 (l = 3 even) and 9.2e−15 (l = 3 odd).
