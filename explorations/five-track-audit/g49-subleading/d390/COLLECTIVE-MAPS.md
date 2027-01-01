# D390: the collective-coordinate maps at relative order √g_B

> **Corrected after [XI-WALL](XI-WALL.md), 1 January 2027.** That calculation fixed its numbers before opening this report. The total agrees, zero with conditions. Three statements here do not stand:
>
> - The two missing units do **not** come from the wall where w and w† merge into ξ¹. Every vertical wall of {ξ¹,ξ¹,w,w†} is exactly zero. They come from a wall of the ghost pair at the mixed seam.
> - c_g=0 holds only in the chart with the picture changer on the gauge parameter.
> - ∫S′Ξ_θ is not absent in general. It cancels against x_∥, if both are in the chart with both w legs raised.
>
> Still inferred: the sign of the gauge-volume row. The disk {Y,s\*,s,w,w†} that would fix it, and could hide a constant, has not been done.

1 January 2027. Claude Opus 5.6. No specialist and no second agent has checked this. Script: `check_collective_maps.py` (1 s). Extends [DILATON-MARKS](DILATON-MARKS.md) and the strip lemma of
[RHO-PARTNERS](RHO-PARTNERS.md). Uses the jet form of [D391 REFERENCE-JETS](../d391/REFERENCE-JETS.md).

## Verdict

**The maps add 0 to F and 0 to E_avg, for one and two dilaton marks. CONDITIONAL on §6.** Each map alone is a section-dependent number of order one.

- x̃_∥ and θ̃_α have no partner in the action. They cancel against each other, at every strip position.
- x̃_⊥ and λ̃ cancel against their own tree partners, by integration by parts.
- The gauge volume gets no w†w correction at all.
- One piece is inferred, not integrated: a ghost wall at the auxiliary mode ξ¹ (§6, item 3).

This fills the "half-order corrections to x̃↔x, θ̃↔θ and the gauge angle" row of DILATON-MARKS, on those conditions. c_half stays undetermined.

Notation: R=w†w, C_D=π³y, a=1/(16C_D), ℓ₀=log α.

## 1. What can enter

With w, χ of weight 1 and μ, λ of weight 3/2, a disk correction to a map has size y^(−W/4). Half order needs W=2, so only w†w and χ² qualify. μ̄μ and wμλ are
smaller. χ² without w is absent: a pure D(-1) disk cannot know its own position. χ² with w is the hard-radius row already done in DILATON-MARKS.

So each map is N_phys = N(1 + c_N R/C_D). Four constants matter: c_∥ (four x), c_⊥ (six x), c_θ (eight θ_α and eight λ), c_g (the gauge volume).

**Weight in c_half (PROVED for the saturated row).** ⟨R⟩=64π√y/5 gives β = (64/5π²) c_tot, where c_tot is the coefficient of R/C_D in the log of the measure. In D309's
letters this is purely A, with A=16c_tot in units of a R.

## 2. The disks

Put the mode N at 0, its dual at ∞, w at 1 and w† at e^τ, with the D3 edge between w and w†. SWY (A.22), (A.26), (A.28) and the twist correlator give, per order on
the D(-1) edge, ¼∫I_N dτ with

    I_⊥ = 1/(4 sinh²(τ/2)),      I_∥ = cosh(τ/2)/(4 sinh²(τ/2)).                 (1)

The same integrands follow with the picture changers on the translation modes or on w and w†.

**Absolute check.** The finite parts are −½ and 0. With two orders this gives a mass term K_⊥=R/(4C_D), exactly SWY's hR with h=x²/(4π²α'), and K_∥=0, as exact translation requires.
So (1) has the right normalisation, derived independently of the Coulomb-branch argument.

**Map number.** Let S(τ) be the strip length at which vertex and propagator regions join. It is set by the local coordinates at the two ends. The strip lemma gives

    log f_N = −¼ (R/C_D) ∫ S(τ) I_N(τ) dτ.                                       (2)

Symmetry fixes only the response to a constant S: zero for x_∥, and ℓ₀/4 for x_⊥ at S=2ℓ₀. The τ-dependence of S is free. With S=2ℓ₀+log cosh(τ/2):

| Map | c_N | its share of β |
|---|---|---|
| four x_∥ | −π/16 each | −16/(5π) = −1.02 |
| eight θ_α | half of that each | +1.02 |
| six x_⊥ | ℓ₀/4 − (log 2)/8 each | cancelled by its tree partner |

Keeping only one of these would give a false c_half of about ±1.

## 3. The gauge volume

SWY's gauge parameter is Y=ce^(−2φ)∂ξ. Put its picture changer on it. The zero mode gives exactly X₀Y=±¼·(identity) (PROVED from SWY (A.28)). The ghost disk
ζ²χχ\*w†w then contains an identity operator, and its form is exact:

    {Y,χ,χ*,w,w†} = ¼ ∫ d log ρ_χ* ∧ I_χχ̄ww̄ = (2ℓ₀/4)·K_χ.                     (3)

ρ_χ\* is the local radius at the charged antifield leg. The jump 2ℓ₀ is [D346](../d346/MEASURE.md)'s number.

- So the raw number is not zero, but it follows K_χ: ¼ for a transverse spectator, 0 for a parallel one (traced over polarisation).
- A rescaled gauge parameter must act equally on **every** charged field. This does not. It is a trivial symmetry, proportional to the spectator's own equation of
  motion, with BV generator Y χ\*χ̄\*(…). That generator contains no w antifield, so ΔF=0. Hence **c_g=0**.
- Identity insertion does not care what else is on the disk. With a dilaton mark, (3) holds with K_χ replaced by the marked mass, which vanishes for a massless spectator at zero
  momentum. So in this chart Agmon's Y (2205.00609 (C.2)) is a stub artefact too. This does not contradict them: they say Y depends on string-field data.

## 4. Why the sum is zero

**Directions with an action.** The strip lemma pairs each loop term div V with a tree term V·∂S. For χ→χ(1+uR/C_D): 6u−2u⟨hR⟩=0, since ⟨hR⟩=3. For λ: −8u′+8u′=0
from eight Yukawa factors. PROVED for these rows.

**Exact directions.** x_∥ and θ_α do not appear in the action, so V·∂S=0 and the flux div V survives. Supersymmetry removes it. In the chart with both w legs raised they
carry SU(2)_L level-one spin fields, so a massless neutral state contributes according to its SU(2)_L spin:

| state | x_∥ | x_⊥ | ghosts | θ_α | λ |
|---|---|---|---|---|---|
| trace | 4cosh(τ/2) | 6 | −2 | −4cosh(τ/2) | −4 |

- x_∥ and θ_α cancel **pointwise in τ**, so for any S(τ). The superspace dilatation x→sx, θ→√s θ also has unit Berezinian (4−8/2=0), which is an independent reason.
- The sum also vanishes at every massive level, on both the D(-1)–D(-1) and D(-1)–D3 strips. That full spin sum was already in [D373](../d373/SPIN.md). New here is the split by
  neutral mode. The mixed strip vanishes only for the SWY chirality; the opposite one doubles the term.
- On a pure D(-1) the count is 10−2−8=0.

The BV point in [D391 TARGET-SCALE](../d391/TARGET-SCALE.md) is respected: each map enters once, as Ber A. The full field–antifield factor (Ber A)² is not used.

## 5. Dilaton marks

The real-dilaton mark is the ∂X∂̄X vertex. All neutral massless modes have the **same** X ground state. So one mark or two marks multiply every entry of the table by one common
function of positions, and the pointwise zero survives. Mark-dependent joins S(τ,p) do not matter either.

In the form B=1+β/√y+αs/√y+γs²√y/2, with shift of E equal to γ−4πα−2πβ:

| Map | β | α | γ | shift of E |
|---|---|---|---|---|
| one map N, n_N modes | (64/5π²)n_N c_N | (−½+s_N)β | 0 | −4π s_N β |
| gauge volume | 0 | 0 | 0 | 0 |
| x_∥ with θ_α | 0 | 0 | 0 | 0 |
| x_⊥, or λ, with its tree partner | 0 | 0 | 0 | 0 |

- −½ is the operator weight −1 of R/C_D plus +½ from ⟨R⟩. It comes from (3) of DILATON-MARKS: the disk with two DD legs and w†w has flux 1−n_w/2=0, and the leg kinetic term supplies −1.
- s_N is the **deficit** (mark minus weight). With mark-dependent joins it is an arbitrary section number. If one map were kept alone, δE=−(256/5π)s_N n_N c_N.
  So a single map **can** carry a mark that is not tied to its y-weight. Only the sum is fixed.
- γ=0 by counting. A joined two-mark map disk is φ²R/C_D, a factor y below what γ needs. Terms where the map moves the leading mark −2πyφ(x) carry k².

I did not use A_d=y∂_yF. I did use the finite-part flux rule and zero soft momentum in mutual screens.

## 6. Conditions

1. The strip lemma (D390 RHO-PARTNERS) for neutral strips, with projectors and local coordinates that treat all neutral modes alike.
2. **Ramond picture.** SFT puts one picture changer on the strip, as X₀, and one on w. The table has both on w. Moving it gives a total τ-derivative. Weighted by S(τ), that can leave
   ∫S′(τ)Ξ_θ(τ)dτ for the θ loop. The superspace argument says it is absent; I have not computed Ξ_θ.
3. **Ghost wall.** The −2 in the table is the Siegel ghost pair with both w legs raised. Sen's gauge replaces that pair by the gauge volume and ξ¹. With c_g=0, and
   the x_⊥ and λ tree partners included, the w-raised chart is left with −2 units (one unit is the x_⊥ number) for ξ¹ to cancel. The horizontal form of {ξ¹,ξ¹,w,w†} vanishes
   when S is constant, because the raised legs carry no c. So the two units must come from the wall where w and w† merge into ξ¹. I infer them from section independence: what is left
   is proportional to ℓ₀, or to a free function S(τ), and no physical coefficient can depend on those. I have not integrated the wall.

## 7. Does the axion fix the dilaton?

**No.** The axion shift acts on Q₁ alone. The family B=1+αs/√y satisfies it for every α, with the same U(1) weight, and gives E=−4πα.

- Axion marks see none of the three maps, each separately (D391 REVIEW-AXION).
- If Agmon's chiral formula held map by map, that would force every dilaton mark to vanish too. It does not hold that way: a lone x_∥ map has α=−β/2≠0.
- Supersymmetry does help, but by a different route: it relates maps to each other (§4), not dilaton to axion. What the axion Ward leaves open is the soft δτ̄ amplitude at relative order y^(−1/2),
  which is r+c/2.

## What this rules out

A half-order effect from collective coordinates alone, and any estimate that keeps one map without its partners. It points back to quantities that are not field redefinitions: interior
constants such as k in RHO-PARTNERS §4.

**Strongest objection.** Item 3 of §6. The ghost zero uses section independence, which is the thing a full calculation should show.

**Missing correlators.** First: the ξ¹ wall of {ξ¹,ξ¹,w,w†} with both w legs raised. It must supply +2 units at constant S. Any mismatch δc would add (64/5π²)δc to c_half.
Second: {θ̃_α,θ̃_α\*,w,w†} with one picture changer on w and one on the strip.

**Best next calculation.** The first of these.

## What it leaves open

Does the ξ¹ wall, integrated directly, give the two units that section independence demands? And do the exact broken supersymmetries force a pointwise zero for the neutral strips at the next order, g_B, where w†w pairs can sit on both edges?
