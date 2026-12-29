# Blind calculation: zero-frequency noise outside a black hole and in an accelerated lab

Done on 29 December 2026 without opening any other file in this folder. Script: [blind_horizon.py](blind_horizon.py) (11 seconds, one process). Nobody else has checked this. Nothing here is claimed as new; step 11 says what the papers we opened already have.

## Answer

`f = 1 - 2M/r`, `a = M/(r² √f)` is the lab's proper acceleration, `ħ = c = 1`, Maxwell action `-F²/4`. `S` is the symmetrised correlator integrated over all proper time, for one component. `E_ij` is the electric-type tidal tensor. State: Unruh. All r means every r > 2M.

| Component | Accelerated lab, Minkowski vacuum | Black hole, divided by the accelerated value at equal `a` | Label |
|---|---|---|---|
| scalar field | `a/4π²` | `1`, all r | PROVED (KNOWN) |
| tangential electric field (each) | `a³/6π²` | `1`, all r | PROVED |
| radial electric field | `a³/6π²` | `1 + 3rf/M + (3r²f²/2M²) ln f`: 1 at the horizon, 4 far away | PROVED (KNOWN) |
| tangential trace-free tide (each of the two) | `8G a⁵/5π` | `1`, all r | PROVED |
| radial-tangential tide (each), "radial" taken along the lab's own acceleration | `8G a⁵/5π` | `1`, all r | PROVED |
| the same, "radial" taken as the coordinate axis in Regge-Wheeler gauge | `8G a⁵/5π` | `R_rA(r)` below: 1 to 16 | PROVED |
| radial-radial tide, lab at fixed r in Regge-Wheeler gauge | `32G a⁵/15π` | `R_rr(r)` below: 1 to 36 | PROVED |

"PROVED" means a written derivation is below, with the algebra checked symbolically and the numbers checked two ways. It has had no independent referee.

With `x = r/M - 1` and `ℓ = -ln f = ln[(x+1)/(x-1)]`:

- `R_rr = -15x³/2 + 60x² - 275x/2 + 176 - 180/(x+1) + (15/4)(x-5)(x-1)³ ℓ`
- `R_rA = -45x³/4 + 165x/4 - 29 + (45/8)(x-1)²(x²+2x-1) ℓ`

**The gravity rows carry a warning.** The background already has a tide (`E_rr = -2M/r³`), so the fluctuation of `E_rr` depends on how the lab's position is tied down, and `E_rA` on how its axis is tied down. Only the trace-free tangential part is free of this. So there is no single "radial-radial" answer:

| Lab's position fixed by | `S(E_rr)` ratio near the horizon | far away |
|---|---|---|
| coordinate r in Regge-Wheeler gauge | 1 | 36 |
| its redshift | 1 | 9 |
| its proper acceleration | 1 | 9/4 |

In the far zone the 36 is the ordinary Newtonian answer, because Regge-Wheeler gauge is then the frame tied to distant stars. The magnetic-type component `B_rr` has no background and so no ambiguity; its ratio is exactly the same function `R_rr`.

**The remaining components become exact if a potential term is subtracted** (step 9): `E_r - φ/r` for Maxwell, and `J = E_nn + 4|∇N|²/(1-N²)` for gravity, where `φ` is the electrostatic potential, `N` is the redshift factor and both are fixed at infinity. Both have ratio 1 at every r. These are not local measurements, since `φ` and `N` refer to infinity.

| r/M | scalar, `E_tan`, `E_TF`, `E_nA` | `E_r` | `E_rA` (RW) | `E_rr` (RW), `B_rr` | `E_rr`, fixed redshift | `E_rr`, fixed acceleration |
|---|---|---|---|---|---|---|
| 2.2 | 1 | 1.456126 | 2.592255 | 2.348458 | 1.924521 | 1.698065 |
| 3 | 1 | 2.352082 | 6.757859 | 8.640612 | 4.203059 | 2.320306 |
| 4 | 1 | 2.841117 | 9.341362 | 14.411169 | 5.578707 | 2.383148 |
| 6 | 1 | 3.268837 | 11.723231 | 21 | 6.823421 | 2.362277 |
| 20 | 1 | 3.794789 | 14.776835 | 31.282684 | 8.385271 | 2.287137 |

## Derivation

### Set-up

**1. Modes.** Every sector reduces to `ψ'' + (ω² - V)ψ = 0` in `r*`, for a field `ψ_lm(t,r*)` with the canonical two-dimensional action. The mode expansion is `∫₀^∞ dω/√(4πω) (e^{-iωt} ψ_ωl b + h.c.)`. "Up" modes start as `e^{iωr*}` with unit amplitude at the past horizon. In the Unruh state they are thermal at `T = 1/8πM`; "in" modes from infinity are empty. In-modes contribute `|ψ|² ~ ω^{2l+2}` with no thermal factor, so they give nothing at zero frequency.

**2. Zero-frequency limit.** For an observable `O = Σ o_l[ψ] Y_lm`, the symmetrised correlator is `Σ ∫₀^∞ dω/(4πω) (1+2n) |o_l|² |Y|² cos ωt`. With `1 + 2n → 2T/ω` and `∫dt ∫₀^∞ dω g(ω) cos ωt = π g(0)`,

`S_t = lim (T/2ω²) Σ_l (2l+1)/(4π) |o_l|²`,   `S = √f S_t` (per proper time).

**3. Horizon matching.** For `|ωr*| ≪ 1` near the horizon, `ψ = e^{iωr*} + 𝓡 e^{-iωr*} = (1+𝓡) + iω(1-𝓡) r*`. As ω → 0 at fixed r, `ψ` must become the static solution that is regular at infinity. That solution contains a logarithm at the horizon, so its slope and its constant are the same order. Hence `1+𝓡 = O(ω)` and `ψ → 2iω r* + O(ω)`. Since `r* ≈ 2M ln(x-1)`, the rule is: **the coefficient of `ln(x-1)` in the up mode is `4iωM`.** No absorption formula is used.

### Scalar

**4.** `ψ/r` obeys the Legendre equation, so `ψ/r = c Q_l(x)`. Near `x=1`, `Q_l ≈ -½ ln(x-1)`, so `ψ/r = -4iω Q_l`. Then `S_t = (2T/π) Σ(2l+1)Q_l²`. From `Q_l = ½∫P_l(t)dt/(x-t)` and completeness, `Σ(2l+1)Q_l² = ½∫dt/(x-t)² = 1/(x²-1)`. With `x²-1 = r²f/M²`, `S = M/(4π² r² √f) = a/4π²`.

### Maxwell

**5. Fields.** Let `L = l(l+1)`. For polar modes `E_r = √L ψ Y/r²` and `E_A = ∂_{r*}ψ ∂_A Y/(√L r√f)`; Gauss's law holds, and the energy is that of a canonical `ψ`. `V = fL/r²`. Axial modes have `E ∝ ω`, which adds a factor `ω²`, so they drop out.

**6. Static solution.** With `r = M(x+1)`, `u_l = (x+1)Q_l - (x²-1)Q_l'/L` solves the static equation and `f du_l/dx = (x-1)Q_l'` (use Legendre's equation). At the horizon `u_l → 2Q_l`, so step 3 gives `ψ = -4iωM u_l`.

**7. Sums.**
- Tangential: `S_t = (x-1)²/(8π²M r² f) Σ_{l≥1}(2l+1)Q_l'²`. The sum over all l is `½∫dt/(x-t)⁴ = (3x²+1)/[3(x²-1)³]`. Removing l=0, which is `1/(x²-1)²`, leaves `4/[3(x²-1)³]`. So `S = M³/(6π² r⁶ f^{3/2}) = a³/6π²`.
- Radial: `S_t = M/(4π²r⁴) G`, `G = Σ(2l+1) L u_l²`. The kernel `√L u_l = ½∫ [√(1-t²)P_l'/√L] √(1-t²) (2x+1-t)/(x-t)² dt` and completeness of the bracket give `G = ½∫(1-t²)(2x+1-t)²/(x-t)⁴ dt = 2/[3(x-1)²] + 2/(x-1) - ℓ`. This is the ratio in the table. Expansion: `4 - 4M/r + …` far away.

### Gravity

**8. Polar static perturbation.** Regge-Wheeler gauge: `h_tt = fHY`, `h_rr = HY/f`, `h_AB = r²KY Ω_AB`. The solution regular at infinity is `H = (x²-1)Q_l''`, `K = H + 2Q_l'`. All the vacuum equations `R_ij = D_iD_jN/N`, `N² = f(1-HY)`, were checked symbolically to first order.

*Normalisation.* The Zerilli-Moncrief function, `Ψ = (2r/L)[K + 2f(H - rK')/(L-2+6M/r)]` for this static solution, is canonical after multiplying by `√(Λ/64πG)`, `Λ = (l-1)l(l+1)(l+2)`. This follows from the energy flux `(Λ/64π)|Ψ̇|²` at infinity and at the horizon (Martel and Poisson, eqs 4.23, 6.16 and section VII, opened). The conserved Wronskian then makes a unit horizon amplitude a unit-norm mode. Putting `Q_l → -½ ln(x-1) P_l` near the horizon, the logarithm's coefficient is `-½ Ψ[P_l]_{x=1} = -2` (checked for general l). Step 3 then fixes the amplitude:

`H = 8ω √(4πG/Λ) (x²-1) Q_l''` (up to a phase).

**9. Tides.** `E_ij = D_iD_jN/N`, using `M = 1` in this step, primes for `d/dr`, `D = x²-1`:

- `E_rr = -½(fH)'' Y`
- `E_rA = -(√f/2r)[H' + (f'/f - 1/r)H] ∂_AY`
- `E_AB` trace-free `= -(H/2r²)[∇_A∇_BY]^TF`
- Axis along the acceleration `n ∝ ∇N`: the axis tilts by `τ_A = -r√f H ∂_AY/2`, which adds `3τ_A/r³`. The result collapses to `E_nA = -(√f/2r)(DH)'/D ∂_AY = -(√f/2r)(L-2)Q_l' ∂_AY`.
- Fixed redshift adds `3fH/r²` to `E_rr`. Fixed acceleration adds `(6/r⁴)(δa/a)/(2/r + 1/(r²f))`, `δa/a = -½H - ½r²f H'`.
- `J = E_nn + 4|∇N|²/(1-N²)` vanishes on the background, so its first-order change does not depend on where the lab is pinned. It works out as `δJ = -½(r²fH)''/r² = -Λ Q_l/(2r²) Y`.

**10. Sums.** With `p = D²Q_l'' = ½∫(1-t²)²P_l''(t)dt/(x-t)`, every `H` above is `p/D`. Completeness of `P_l''` gives `Σ(2l+1)|𝒪p|²/Λ = ½∫(1-t²)²|𝒪(x-t)^{-1}|²dt` for any differential operator `𝒪` in x. For components carrying one tangential index the extra factor `L` acts as the x-operator `D∂² - 2x∂ + 2` on `1/(x-t)`. All the integrals are elementary and give `R_rr`, `R_rA` and the rest exactly.

The exact ones by hand:

- *Trace-free.* `S_t = (G/πM)·(1/8)·Σ_{l≥2}(2l+1)Q_l''² f²/M⁴`, and the sum is `(64/5)/(x²-1)⁵`. So `S = (8G/5π) M⁵/(r¹⁰ f^{5/2}) = 8Ga⁵/5π`.
- *Radial-tangential along the acceleration.* `Σ(2l+1)(L-2)Q_l'² = 3∫(1-t²)²dt/(x-t)⁶ /D = 16/(5D⁴)`, giving `8Ga⁵/5π`.
- *J.* `Σ(2l+1)ΛQ_l² = 2∫(1-t²)²dt/(x-t)⁶ = 32/(15D³)`, giving `32Ga⁵/15π`.
- *`E_r - φ/r`.* This equals `√L Q_l/r` per mode, and `Σ(2l+1)LQ_l² = 2/(3D²)`, giving `a³/6π²`.

These use `∫(1-t²)^m dt/(x-t)^{2m+2} = 2^{2m+1}(m!)²/[(2m+1)! (x²-1)^{m+1}]`, which follows from the substitution `t = (xs-1)/(x-s)`.

**General s identity (PROVED).** `Σ_{l≥s}(2l+1)[d^sQ_l/dx^s]² = 4^s (s!)²/[(2s+1)(x²-1)^{2s+1}]`.
Proof. Up to one constant, `(x+1)^s Q_l^{(s)}` and `F_l = ∫(1+t)^{2s}P^{(0,2s)}_{l-s}(t)dt/(x-t)^{s+1}` are both `(x+1)^{-l-1} ₂F₁(l+1, l+s+1; 2l+2; 2/(1+x))`. For `F_l`, use Rodrigues' formula and integrate by parts. For `Q_l^{(s)}`, use its integral `∝ ∫(1-t²)^l dt/(x-t)^{l+s+1}`. The two only differ by exchanging the first two arguments. Matching at large x fixes the constant: `(x+1)^sQ_l^{(s)} = (-1)^s (s!/2) 2^{-s} F_l`. The functions `((1+t)/2)^s P^{(0,2s)}_{l-s}`, `l ≥ s`, are complete with norm `2/(2l+1)`. So the sum is `(s!²/2)(x+1)^{-2s}∫(1+t)^{2s}dt/(x-t)^{2s+2}`, and the integrand is `d[((1+t)/(x-t))^{2s+1}]/[(2s+1)(x+1)]`. ∎ The script confirms s = 0 to 4.

So the components of highest helicity ±s always give a pure power, `(M/(r²√f))^{2s+1}`. We only turned this into a physical noise for s = 0, 1, 2.

### Accelerated lab

**11.** On the hyperbola, `(Δx)² = -(4/a²) sinh²(aτ/2)`. Moving the contour to `τ - iπ/a` turns `sinh` into `cosh`, and the integrals converge.
- Scalar: `(a²/16π²)∫dτ/cosh² = a/4π²`.
- Maxwell: the rest-frame correlator is `δ_ij/(π²τ⁴)`. The conformal map from a line to the hyperbola gives `(a/2)⁴/(π² sinh⁴)`, still isotropic, so `S = a³/6π²`.
- Gravity: inertial spectrum `(8G/5)ω⁵ I_ijkl`, with `I` the unit tensor on symmetric trace-free matrices. The accelerated version is `(8G/5) ω(ω²+a²)(ω²+4a²)/(1-e^{-2πω/a}) I`, so `S = (16G a⁵/5π) I`: `32/15π` for zz and `8/5π` for zx, xy and `(xx-yy)/2`.

Along the acceleration and across it are therefore the same for Maxwell, and the same isotropic tensor for gravity. The script does not rely on the conformal argument: it differentiates the photon and graviton propagators and integrates numerically, and all seven components agree to 8 digits or better.

## Checks

| Check | Result |
|---|---|
| Closed forms against static mode sums, five radii, all components | agree to 9 decimals |
| Independent route: integrate the scalar, `s=1`, `s=2` Regge-Wheeler and Zerilli equations from infinity to the horizon at `Mω = 5×10⁻⁴`, read off the horizon amplitude, sum `l ≤ 26` | agree to about `10⁻⁵` at small r and `5×10⁻⁴` at 20M, shrinking as ω does |
| Second route, Maxwell: soft photons through the horizon from the closed-form (Copson-Linet) field of a displaced charge | radial and tangential agree to 8 digits |
| Transmission against `16M²ω²(2Mω)^{2l}[(l-s)!(l+s)!/((2l)!(2l+1)!!)]²`, eq. B13 of arXiv:2601.16717 (opened) | ratio 1.00316 for every case, close to the first-order correction `1 + 2πMω` one would expect from a thermal factor (not derived here) |
| Same at l=0, scalar | cross-section `16πM²`, the horizon area |
| Far-zone Maxwell and gravity against eqs 28 and 32 of Biggs and Maldacena, arXiv:2405.02227 (opened): dipole noise `8M³/3e²`, quadrupole noise `(8/45π)G⁴M⁵` | tangential `a³/6π²` and trace-free `8Ga⁵/5π` reproduced |
| Radial Maxwell against eq. 151 of Gralla and Wei, arXiv:2311.11461 (opened) | same function of r |
| Static charge from the same modes against eq. 4.20 of Crispino, Higuchi and Matsas, gr-qc/0011070 (opened): `q²a Q₁(r/M-1)/2π²` | same (by hand, not in the script) |
| Near horizon | every ratio tends to 1 |

The gravity results have the mode-sum and small-frequency routes. They do not have a separate point-mass horizon calculation like the Maxwell one.

## How special is this?

**12. Reissner-Nordström, test fields only (PROVED and checked numerically; photon-graviton mixing ignored).** With `x = (r-M)/ε`, `ε = √(M²-Q²)`, the static solutions are again `Q_l(x)`, and the tangential Maxwell field is `∝ (r²f/r)Q_l'`. The sums give

`S(scalar) = b/4π²`,  `S(E_tan) = b³/6π²`,  `b = ε/(r²√f)`,

while the acceleration is `a = (M - Q²/r)/(r²√f)`. The ratio to the accelerated lab is `(b/a)^{2s+1}` with `b/a = ε/(M - Q²/r)`. It is 1 only at the horizon or for Q = 0. **FALSE: "noise equals the accelerated value at equal acceleration" for charged holes.** What survives is the power law in `b = κ r₊²/(r²√f)`, the horizon's surface gravity diluted by area and blueshifted. In vacuum the flux of `√f a` through spheres is conserved, so `a = b`; the hole's electric field spoils that.

**13. D dimensions, scalar (NUMERICAL).** The static solutions are Legendre functions of degree `l/(D-3)`. Ratios at `r/r_h` = 1.02, 1.1, 1.5, 2, 4:

| D | 1.02 | 1.1 | 1.5 | 2 | 4 |
|---|---|---|---|---|---|
| 4 | 1 | 1 | 1 | 1 | 1 |
| 5 | 1.0173 | 1.1286 | 1.938 | 3.347 | 13.07 |
| 6 | 1.0878 | 1.543 | 7.553 | 36.4 | 1959 |

So equality fails for D > 4. Far away the ratio must grow as `r^{(D-3)(D-4)}`: the noise falls as `r^{-2(D-3)}`, but `a^{D-3}` as `r^{-(D-2)(D-3)}`. Only D = 4 matches.

**14. Reading.** The equality is exact for an uncharged hole in four dimensions, for the scalar and for every component that is well defined without reference to infinity and has at least one tangential index. It fails for the radial component, which far away is `C(2s,s)²` times larger (4, 36), the usual enhancement of a dipole's or quadrupole's field on its axis.

## What the opened papers already have

- Scalar equality: Higuchi, Matsas and Sudarsky, gr-qc/9806093, eq. 1. Failure for charged holes: Castiñeiras and Matsas, gr-qc/0002072.
- Radial electric noise at all r: Gralla and Wei, eq. 151. They leave gravity to later work.
- Far-zone Maxwell and gravity coefficients: Biggs and Maldacena.
- A static charge's own response does not match the accelerated one: Crispino, Higuchi and Matsas, gr-qc/0011070.

We did not see the exact tangential Maxwell and tidal relations in these, but that was a handful of searches, not a full one. **Do not call them new.**

## Limits and what is left open

- Leading order in `G`, strictly zero frequency, and the stress holding the lab up is ignored.
- `E_rr` needs a physical statement of how the lab is held before it has one value. Which anchor a real detector has is open.
- Kerr is not done. Neither is the coupled photon-graviton problem for a charged hole, which could change the Maxwell row there.
- The Möbius substitution in step 10 suggests a symmetry reason for the exact cases (CONJECTURE). We have not found one that also explains why D > 4 fails.
