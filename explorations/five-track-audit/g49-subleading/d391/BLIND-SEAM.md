# Blind check of the annulus seam with one soft closed string

1 January 2027, Claude Opus 5.6 (agent "seamblind"). Check: `check_blind_seam.py` (10 s).

## What was and was not seen

- Read: Agmon thesis, chapter 2 up to (2.65), sections 2.3-2.5 and appendix A; arXiv 2606.06596 (Barman, Kaushik, Mahajan, Murdia, Sen), sections 4.5-4.6, 6.6-6.8.
- **Leak to declare.** My first contents search printed stray fragments of (2.65)-(2.68): "16ΔV = 16π", "16 − 6" and "17 / 3". I did not open those lines, section 2.2.3 or (1.96)-(1.97). No sign or factor below uses them.
- `PURE-SINGLE-MARK.md` and its script were not opened before the next section was written.

Units: `S` is the coefficient that multiplies `N (A_δτ)^(N-1)` in (2.34), so `S = A_δτ^(A²) + Y + 10ΔU + ΔU'' + 16ΔV`. Every number below adds to `S` with coefficient one. `δτ = (τ₁ + iτ₂)/√2`, so a canonical real dilaton has amplitude `−i√2` times the value quoted. Write `l` for the thesis's λ̃ and `J = ∫ cot²u du = 2l − π + O(1/l)`, over `1/l < u < π − 1/l`.

## Blind results

| Piece | Real dilaton (in `S` units) | Axion | Thesis |
|---|---|---|---|
| NS open-string wall | continuous, 0 | continuous, 0 | 0 |
| Ramond open-string wall | **`+8J = 16l − 8π`** | 0 | omitted |
| `κ¹` loop | **`+J = 2l − π`** | 0 | same, (2.115) |
| `Y`, `l` part | **`+2l`** | 0 | same, (2.143) |
| `Y`, constant | **0** | 0 | `2π` in (2.51); `π` from (2.155) |

Partial total `20l − 9π`; the thesis entries for the same pieces give `4l + π`.
Labels: DERIVED BELOW and NUMERICALLY CHECKED, CONDITIONAL on the same local coordinates (2.86) being used for NS and Ramond punctures, and on both picture changers sitting on the closed string in the interior, as the thesis chooses. No specialist has checked it.

### 1. Is the picture changer continuous?

Count pictures on the disc with the closed string and two open punctures; the total must be −2.

- **NS.** `−2 −1 −1 = −4`: two picture changers on the disc, both on the closed string, none in the propagator. The annulus interior has the same. Continuous.
- **Ramond.** `−2 −½ −½ = −3`: one on the disc. The Ramond propagator carries the other, averaged round the neck. The annulus interior has both on the closed string. **Not continuous.** The thesis says (below (2.91) and below (2.93)) that the other spin structures follow by "the same sewing" and that the placement is identical. That holds only for NS.
- **Axion.** One picture changer in all: on the closed string for NS, in the propagator for Ramond. So Ramond jumps, but the segment contains `ξ(a) − ξ(b)` with no `η`, and `c c̃` against a single `b`. It vanishes by ghost count.

### 2. The Ramond segment

**Wall.** Gluing (2.86) with `q₂ = 1` gives, for large α, `2πT(u) = ln(α² l² sin²u)`, `sin u = 2β/(1+β²)`. The function `f(β)` drops out. So `dT/du = cot u/π`. Taking the wall as flat (`2πt = ln α²`) hides the whole effect, because moving only the closed string gives `⟨B_u …⟩ = 0`.

**Integrand.** With `p` the other end of the segment,

`g_ν(u;p) = 4π (ϑ_ν(0)³/η¹²) [ϑ_ν(2u)/E(2u)] ϑ_ν(p−u)E(p+u) / [ϑ_ν(p+u)E(p−u)]`.

Its `u → 0` limit reproduces the thesis's own left-wall coefficient (2.98). For ν = 2, long strip, `p` in the neck: `g₂ → 32π cot u`. The odd structure ν = 1 vanishes (fermion zero modes).

**Result.** `¼ ∫ g₂ dT = 8 ∫cot²u du = 16l − 8π`. No dependence on α. The same value results from moving the holomorphic or the antiholomorphic picture changer, and from either end of the neck. The corner term where the two walls meet has two `c` and no `b`, so it is zero.

**Sign.**
1. *Segment against bulk.* `Ω(closed) − Ω(p) = ∂_u g`. The bulk term comes from `⟨∂X ∂̄X⟩` alone and is `2πZ_ν ∂_u² ln ϑ₁(2u)`. Checked at generic `(ν,u,p,v)`: the fit returns exactly `8π` and `−1` for the two universal coefficients, so size and sign of `g` are fixed without a wall. The outward boundary of the interior then gives `+¼∫g dT` with `u` increasing.
2. *Annulus against the `κ¹` disc.* Same disc rule for a loop of a collective mode `φ` and for `κ¹`: `N_φ A_φφ = ∓csc²u`, `P_κ A_κκ = ∓2cot²u`, one common orientation sign. The NS massless count `10 − 2 = 8` must equal `¼ · 32π csc²u / π`, which it does with sign `+`. Hence segment and `κ¹` loop have the same sign.

**Independent checks.** (a) Direct numerical integral along the exact finite-α wall with full theta functions: 72.86117 against 72.86111 at `l = 6, α = 3000`; unchanged for another `f(β)` or neck position. (b) Stokes: Ramond bulk + Ramond left wall + segment `= 0` exactly. By the Jacobi identity, the NS bulk + left wall leaves the same `+8J`. So the segment can also be read as the finite part of the eight net massless NS states.

### 3. The `κ¹` loop

Recomputed: `A = 2∫(1−β²)²/[β²(1+β²)]dβ = 4J`, times `½·½`, so `J = 2l − π`. Checks: direct ghost and matter Wick contraction; and the relative normalisation with the `φ` loop above. It also has the count `c∂c … c∂c`, so its own picture-changer segment vanishes, as the thesis says.

### 4. `Y`

**`l` part.** I recomputed the three walls of the disc with `χ, χ*, ζ²`, with both legs of the picture-changer path at finite α. Result `2l − 1/(2l)` to ten digits; the same for another `f(β)` and for either side choice. The orientation sign was derived from `⟨B_β B_s cW₁ cW₂ cW₃⟩`. Second check: the structure of 2606.06596 (6.83), (6.86), where `f′` also cancels between the two legs and leaves `½∫(1+β^{-2})dβ` with no constant.

**Constant.** The only source is `κ¹` exchange with the four-point vertex (2.151), `∫ d ln[g₂g₄/(1−x)²]`. Local-coordinate radii are positive, so this integral is real, and the three wall jumps cancel. The thesis's `−2πi` comes from negative `g₂, g₄` at `x = 1+α⁻²` in (2.131) and from the branch of `ln(x−1)`. A chart that maps the upper half-disc into the upper half-plane has `g > 0`. Second check: `A_δτκ = 2i` is imaginary and the vertex is real, so a nonzero value would make a real coupling complex. With the averaged choice `(X+X̃)/2` of 2606.06596, `A_δτκ = 0` and the constant is zero at once.

### 5. Consistency seen afterwards, not used

- Ghosts close by themselves: `−2J` (two ghost states in the loop) `+ J + Y = π`, with `l` gone. With the thesis's `2π` the `l` part also cancels, so this does not test the constant.
- Ten collective modes then need `10ΔU ∋ −20l`. The thesis has `−10l`, from a factor 2 in (2.56). But its own definition (2.19), `ΔU δτ ∂_νδτ`, gives `ΔU(ip+ik)` for two distinct insertions, not `2ΔU(ip+ik)`. Dropping the factor gives `−20l`, and the full `l` dependence of `S` cancels. This needs its own check.
- Small slips that change nothing: the region labels for the CO-(O) and C(OO) diagrams are exchanged in (2.91) and nearby; (2.109) as printed fails numerically, and holds with `E²` and a minus sign, which also matches `A_δτκ = +2i` in (2.77).

## Comparison with `PURE-SINGLE-MARK.md` (opened only after the above was written)

| Entry | There | Blind | Verdict |
|---|---|---|---|
| Ramond seam | `16λ̃ − 8π` | `16λ̃ − 8π` | agree, sign included |
| `κ¹` loop | `2λ̃ − π` | `2λ̃ − π` | agree |
| `Y` | `2λ̃` | `2λ̃` | agree, constant 0 |
| factor 2 in (2.56) | not there | not there | agree, seen from (2.19) only |

- Their assumption 2 (the seam's scale is borrowed from "one massless NS state = `2λ̃ − π`") is not needed. Here the scale comes from the annulus correlator, tied to the bulk integrand. The unit then follows.
- Their seam correlator and mine are the same: `¼·32π cot u dT = 4cot u d(2πT)`.
- Three of the five rows are now checked by an agent that had not seen them. With their two collective rows, `4π − 20λ̃` and `20π`, the sum is their `15π`. I did **not** check those two constants. I only saw that `−20λ̃` is what the `λ̃` dependence requires. So `S = 15π` still rests on one agent's `φ` and `θ` constants.

**Strongest objection to this check.** Both agents use the thesis's vertex choices and the same model. The segment's sign against the `κ¹` loop rests on treating a collective mode as the limit of a light massive state. The cancellation of `λ̃` supports it, but only together with the `φ` entry. The Ramond propagator's own zero modes are assumed to be carried entirely by the `θ` integral.

**Next.** A blind repeat of the constants `4π` (ten `φ`, with the `e_μν` trace) and `20π` (sixteen `θ`).
