# Blind calculation: one soft dilaton on the D(-1)/D3 annulus

1 January 2027. Claude Opus 5.6. Written without opening any sibling report or script. Sources: SWY (arXiv:2602.21281v1) and the Agmon thesis (Harvard 2023), both opened. Script: `check_blind_mu.py` (nine checks, all pass). No specialist has checked this.

## Answer

**(a) Diagram by diagram the insertion is not the y-derivative. There is a remainder W. It is the Jacobian of a rescaling of w, and it cancels against that rescaling.**

- The unmarked mixed annulus is zero and its measure factor N_str = 2^-6 π^-2 (SWY section 2.2) does not depend on y. So its y-derivative is 0.
- NS loop: picture numbers match, so there is no vertical segment. The curved cut leaves **+W**.
- R loop: one picture changer (PCO) must move. The interior gives −W and the vertical segment gives **+W**. Total 0.
- Sum: **M_mixed = ∂_y(0) + W**, added to the exponent of the measure, with ω = ½ δln y and

 W = −(ω/2π) [ 8λ̃ + 4xλ̃' − (4+2x)π ].

Here λ̃ and λ̃' are the thesis parameter λ̃ at the D(-1) and D3 ends. x = k_∥·l_∥ is the gauge freedom in the dilaton polarisation (η − kl − lk)/√8.

- Dropping the powers of λ̃ leaves (2+x)ω = (1+x/2) δln y. **This constant has no invariant meaning.** It depends on x, moves if λ̃ shifts by a constant, and is zero for string vertices whose wall is flat.
- The same vertices change the quadratic action to h w̄w(1 + 2a_w), besides ∂_y h, with a_w = W/4. μ is not rescaled. Rescaling w back gives d⁴w a factor 1 − 4a_w, so **W − 4a_w = 0**. After this redefinition no remainder is left in (a).

**(b) Not finished.** Picture counting and the algebraic form are below. The number is not known.

Labels. The closed forms, given the setup, are derived here and checked NUMERICALLY. The final cancellation in (a) is derived at quadratic order in w and μ, at zero D3 separation, for large α and λ̃. It is not a full SFT proof. (b) is CONDITIONAL.

## Conventions

- Strip 0 < Re w < π, w ~ w + 2πit, with D(-1) at 0 and D3 at π. Closed string at w = u. F = ∫dt/t Σ_ν s_ν N(t), s_NS = +1, s_R = −1, N = 2/ϑ4(it)^4 in each channel. The retained part is N(∞) = 2: w in NS, μ in R.
- Odd-time-spin-structure terms (ν = 1, 4) vanish in (a): the DD or DN fermion zero modes are not soaked up.
- Soft momentum: k_∥ real and k_⊥² = −k_∥². Near the D3 the integrand carries ε^(α'k_∥²), so analytic continuation is allowed. Near the D(-1) the exponent is zero, so that end needs the auxiliary field ξ¹.
- Normalisation: the insertion must act on h = r²/(4π²α') as δh = −ωh, since α' ∝ y^½ at fixed Einstein scale. On the D(-1) disc it is −2πδy = −4πyω. One unit of π in the thesis annulus formulas is one ω here (relative sign and phase to its disc not settled, see below).

## Part (a)

**Interior.** With both PCOs on the closed string, each channel has a total u-derivative. Its zero-mode part is

 I_ν = −ω s_ν · 2 · [(4+2x) + (4−2x) cos u] / (4 sin²u).

NS and R cancel point by point at every t. At each t the DD and DN functions have no finite part at either end, only a power.

**Picture counting (PCOs needed).**

| Region | NS loop | R loop |
|---|---|---|
| interior | 2 on the closed string | 2 on the closed string |
| closed string + loop propagator | 2 on the closed string | 1 on the closed string, 1 on the propagator |
| closed-open disc + annulus tadpole | 1 on the closed string, 1 at p_o | same |

**The wall.** I sewed the thesis coordinates (2.86) exactly. The wall is at

 2πT(u) = 2 ln(α λ̃ sin u), u = 2 arccot β,

independent of f(β). It is not constant. The thesis treats it as 2πt = ln α², which holds only at the corners.

**Vertical segment.** With only B_u inserted, the bc zero modes are not saturated, so only T'(u) B_t contributes. The ghost correlator obeys I(closed) − I(moved) = ∂_u G at finite t, for DD and DN and for both spin structures (check 3). In the R zero-mode limit I(moved) = 0, and

 G = −(ω/2)[(4+2x) cot u + (4−2x)/sin u],

whichever of the two PCOs moves. So W = ∫du T'(u) G(u) with T' = cot u/π, which gives the formula above.

**D(-1) end.** Here the vertical segment and ξ¹ exchange cancel. The identity behind this holds for each spin structure up to a common term, so it carries over from D(-1)/D(-1) to the mixed annulus. I checked the identity. I fixed the relative sign by requiring p_o independence, not by an independent ghost calculation.

**Second route.** I computed the w loop with h > 0: ∫du∫_{T(u)} dt J e^(−2πht). It gives ∂(−2 ln h) − W, and no remainder at all for a flat wall. This uses the off-shell size of the w vertices, not the vertical segment. The μ loop has no finite correction.

## Validation on D(-1)/D(-1)

- Confirmed: the integral in (2.114), hence −π + 2λ̃ in (2.115), and the structure of (2.97).
- (2.109) fails as printed. It holds with E² in place of E and the opposite overall sign.
- (A.71) and (2.96) cannot both equal 2πiη². Since B_u cc̃ = ±2c, the first is twice as large. This is harmless there because the sum vanishes.
- In (2.97) the leading pole should be λ̃, or λ̃/2 with ξ̃ at its image point, not 2λ̃. Also harmless.
- **The thesis omits the R-loop wall term.** In its units this is −8(2λ̃ − π) = 8π − 16λ̃, to be added to (2.117).
- This does not repair the thesis total. (1.97) needs the bracket in (2.66) to be 15π, and the thesis has 16π − 6λ̃. Adding my term alone gives 24π − 22λ̃. By the argument above, the φ rescaling would also have to change, to 20λ̃ − 10π in place of −10λ̃ − π. I have not recomputed the ghost-volume or θ pieces. So **the full D(-1)/D(-1) constant is not a successful check of this work.**

## Part (b): one w and one w̄

**Picture counting.** The interior needs 4 PCOs.

| Cut | Discs need | On R propagators | Match? |
|---|---|---|---|
| one NS loop propagator | 4 | 0 | can be matched |
| one R loop propagator | 3 | 1 | never; vertical segment needed |
| two NS propagators (C \| ww̄) | 2+2 | 0 | count matches, places differ |
| two R propagators (C \| ww̄) | 1+1 | 2 | never |
| three R propagators (C \| w \| w̄) | 1+0+0 | 3 | never |

The moduli space is now three-dimensional, so codimension-two terms with two moved PCOs are no longer excluded by ghost counting. Loops now contain 3-3 strings with a momentum integral, and θ, λ, χ.

**Form of the answer.** Let the unmarked one-loop term be m w̄w/C_D² in the action. If the marked vertices amount to w → w(1 + a_w + b w̄w/C_D²), with similar w̄w-dependent rescalings c_i of the other retained fields, then the exponent receives

 ∂_y(unmarked) + [ −2a_w m + 6b + Σ_i (±n_i) c_i ] w̄w/C_D².

The signs are + for bosons and − for fermions; n_i counts real components. Of these I know only a_w. Whether anything survives after the redefinition is **undecided**. Nothing here shows it is zero.

## Sources of a constant I have not computed

1. Whether the marked tree couplings w⁴, χ²w̄w, χμ̄μ, μ̄wλ and the D3-photon–w–w̄ disc all carry the same a_w. If one does not, W does not cancel in the integrated amplitude. **This is the main gap for physics.**
2. For (b): m, b, the c_i, the vertical segments and the codimension-two corners.
3. The dilaton–D3-scalar pole k_⊥·r/k² when the D(-1) is off the D3. I only used r to normalise and to regulate.
4. ξ¹ loops, the gauge-volume factor and the spectator brane. These belong to the D(-1)/D(-1) part.
5. Backgrounds with θ, λ ≠ 0, where ν = 1, 4 can contribute.
6. The axion insertion.
7. The t → 0 end at small non-zero k: power counting gives no 1/k² pole, but I did not evaluate it.
8. SWY do not specify a closed–w–w̄ or closed–μ–μ̄ vertex. I used the thesis coordinates, with the single PCO of the R vertex on the closed string. Another choice changes W and the Jacobians together.
9. Corrections in powers of 1/α and 1/λ̃.

## How to read it

The criterion used: a remainder counts as physical only if it survives a change of string vertices and field redefinitions. I settled on this during the work, not before it. By it, (a) has no physical remainder at quadratic order, and (b) is undecided.

**Best next calculation:** the disc with one dilaton and w w̄ plus a D3 gauge boson, in these vertices. It shows directly whether the coupling carries the same a_w = W/4.
