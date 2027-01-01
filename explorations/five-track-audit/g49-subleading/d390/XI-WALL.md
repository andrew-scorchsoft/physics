# D390: the ξ¹ wall

1 January 2027. Claude Opus 5.6. Script: `check_xi_wall.py` (40 s). No specialist and no second agent has checked this.
The sections down to "Comparison" were written before opening COLLECTIVE-MAPS or its script.

## Verdict

- **δ_c = 0 for the neutral massless D(-1) sector**, CONDITIONAL on the three inputs in §6. So no shift of c_half from here.
- For constant S the horizontal ξ¹ form is zero. For any S(τ) the ξ¹ loop gives **+(1/8)∫S′ coth(τ/2) dτ** times R/C_D when both legs are raised.
- The walls of {ξ¹,ξ¹,w,w†} are exactly zero, including the collision w,w†→ξ¹. The two picture charts really do differ, and no wall of this disk repairs that. The difference is a field redefinition, and it cancels against the ghost and gauge-volume terms.
- **COLLECTIVE-MAPS' total of zero agrees, but its route does not.** The two missing units do not come from w,w†→ξ¹. They come from a wall of the *ghost pair* at the mixed seam.
- One S-independent term is left: −τ_F/8 for equal legs, with τ_F the join length of the **mixed** strip. It is a retained w pole, not a neutral-mode term.

Conventions: SWY 2602.21281v1, App. A–B. C=C_D=π³y, R=w†w. The neutral strip has ξ legs at 0 and ∞, w at 1, w† at e^τ, with leg circles at −a and τ+a′, so S=a+τ+a′. G=coth(τ/2), I=1/(4 sinh²(τ/2)), so G′=−2I. FP is the finite part. τ_F is where the w-exchange region begins, and S_F=S(τ_F).

## 1. The disk {ξ¹, ξ¹, w, w†}

**Action.** SWY (2.6): S ∋ −(C/4)ξ², so ⟨ξξ⟩=−2/C. The cubic (B.2) is ¼ξR, and the two reproduce R²/16C. A quartic vξ²R adds **+2v R/C** to the log of the measure. Retained w exchange gives v=−1/16 per unit strip length.

**Cubic sign (PROVED by explicit correlator).** {ξ¹, raised w, w†}=−{ξ¹, w, raised w†}, each of size ¼. So the disk with *both external* legs raised factorises with sign −(¼)², opposite to the exchange graph, whose picture changers are on w† and on the internal leg.

**Horizontal form (PROVED).** φ charge allows only the −¼ηe^φ branch of each raised leg. It carries no c, so the position antighost gives zero. Only the ξ¹ coordinate antighosts act, and they combine exactly into dS:

    v dτ = +(1/16) G(τ) dS        (both raised),     G = coth(τ/2).                 (1)

Hence 2v = (1/8)∫₀^{τ_F} S′G dτ. It vanishes for constant S. SWY's maps have S=2ℓ₀ exactly throughout the collision region, so the 2/τ in G does no harm.

**Walls (PROVED zero).** A vertical segment carries one ξ and no matching picture changer. Two ξ¹ give φ charge −4, and the most the rest can add is +1, so −2 is unreachable. This holds at the collision and at the mixed seam. The channel w w†→ξ¹ needs {ξ¹,ξ¹,ξ¹}, which is zero for any PCO position.

## 2. In units of x_perp

Two legs of {x,x,w,w†} give ¼·I per ordering. ∫₀^∞ I = [−½coth(τ/2)], finite part −½. The wall for moving the picture changer is ½coth(τ/2)+½coth(u/2), with no constant part, so −½ stands. Two orderings give S₄=x̃²R/8, which is SWY's mass term hR with h=x̃²/8. That checks the normalisation and the finite-part rule.

One x_perp mode therefore adds U[S]=¼ FP∫S I dτ to the log measure, or −S/8 at constant S. By parts,

    ξ¹ loop = U[S] + (S_F/8) G(τ_F).                                                 (2)

So ξ¹ counts as **one real boson** with the same sign as x_perp, plus a boundary term at the mixed seam. At constant S the two cancel. The x_perp *collective map* is −U, so in map units (x_perp=+1) the pair "half the Siegel ghosts replaced by ξ¹" counts −1.

## 3. The other picture chart

Take w† raised and X(p) on the strip. With y=e^τ,

    V₁ = y/(y−1) + y/(p(p−y)),     V₂ = 1/(y−1) + p²/(p−y),
    16 v dτ = G dS − 2V₁ d(τ+a′) − 2V₂ da.                                           (3)

I computed the left side directly with the full ghost part of X(p), and V₁, V₂ separately from {cη, ce^(−2φ)∂ξ, ξ(p)−ξ(1), w, w†}. They agree exactly. For 1≪p≪y, V₁→1 and V₂→0, so (3) tends to −dτ: the integrand flips sign and matches the exchange graph.

**So the two charts do not agree as numbers.** ξ¹ is off shell: Qξ¹ is proportional to cη, not zero. The difference is that Ward term, not a wall. It is a redefinition ξ¹→ξ¹(1+εR). Agreement has to be tested on the sum with the ghosts and the gauge volume, as follows.

| per R/C | both raised | added by moving to X(p) |
|---|---|---|
| ghosts, with their walls | −¼∫G dS | +¼∫(V₁+V₂) dS |
| ξ¹ loop | +⅛∫G dS | −¼∫[V₁d(τ+a′)+V₂da] |
| gauge volume | +⅛∫G dS − ⅛∫(dτ+da′−da) | −¼∫[V₂d(τ+a′)+V₁da] |

The right column sums to zero for any S, a, a′, p. The last row's kernel was computed from a different disk, the gauge parameter with its dual, so this cancellation is a check, not an input. The script also integrates four unrelated sections and gets the same total.

**Ghost row.** With both legs raised the pair gives −2 units. But consistency with the cubic needs a wall at the mixed seam, +1 against −½−½. (Averaging X₀ round the internal leg gives V₁+V₂=G−e^(−τ), so this holds up to e^(−τ_F).) The classical vertex ξ₁ξ²R then vanishes, as gauge invariance of −(C/4)ξ²+¼ξR requires. Using −2 ghost units with no wall, next to SWY's fixed cubic, would be wrong.

**Gauge volume.** With the picture changer on the gauge parameter, X₀Y=¼ and the charge is exact up to trivial equation-of-motion terms. The table row is the change from that chart. Its size is computed. Its overall sign is fixed by the ghost trace, where both members of the pair count −1, and not by a separate five-point correlator.

## 4. Ramond sector

The level-zero trace of the D373 theta sum gives, in units of I:

    6 (x_perp) + 4cosh(τ/2) (x_par) − 2 (ghosts) − 4 (λ, dotted) − 4cosh(τ/2) (θ, undotted) = 0.     (4)

At zero momentum the chart with X₀ on the strip has **zero** integrand for both chiralities. The both-raised integrand is therefore Ξ′ itself. In positive units, per unit of weight in (4),

    Ξ_θ = −1/(2 sinh(τ/2)),       Ξ_λ = −½ coth(τ/2).                                 (5)

- **Not zero after the SU(2) trace.** ∫S′Ξ_θ dτ = −½∫S′/sinh(τ/2), times the weight −4. It vanishes for constant S only.
- **x_par does compensate.** Its both-raised integrand is +4cosh(τ/2) I, with the same potential, so the two cancel at every τ. Both finite parts are 0, as they should be: neither couples to R.
- If θ̃ is put in the X₀ chart and x_par is not, the leftover is real and must go into the x̃_par map. I have not computed that map separately.
- λ is different: Ξ_λ→−½ at the mixed seam, so it leaves a boundary term there, and it cancels against x_perp and the ghosts, not within its own multiplet.

## 5. Total

Hard annulus, all levels, both legs raised: (4) gives zero at every τ, so ∫S and ∫S′ of it vanish **for every S(τ)**. This is computed, not inferred.

Exceptional sector, from the table:

    ghosts + ξ¹ + gauge volume = −(1/8)∫₀^{τ_F}(dτ+da′−da) = −τ_F/8   (equal legs).    (6)

There is no S in (6), and no G: every coth cancels. What is left is 2×(−1/16)×τ_F, the retained w pole of ξ¹ξ¹→ξ¹ξ¹ times the join length of the mixed strip. By the strip lemma in [RHO-PARTNERS](RHO-PARTNERS.md) §2 it is the "2 from the loop through ξ". Its partner is the Jacobian of w→w(1−τ_F ξ/8), which belongs to the w sector. It is a stub length, so it cannot be a physical number. It must **not** be counted as δ_c.

    δ_c = 0,     shift of c_half = (64/(5π²)) δ_c = 0.                                 (7)

Counting −τ_F/8 by mistake would give a stub-dependent shift of −8τ_F/(5π²).

## 6. Computed, and inferred

**Computed:** (1)–(5), all walls of the ξ¹ξ¹ disk, V₁ and V₂, the gauge-parameter kernel, the x_perp normalisation, and the cancellation in §3.

**Inferred:**
1. The charge is exact in the chart with X on Y, up to trivial terms ([D346](../d346/MEASURE.md) §3). I did not do the five-point disk {Y, s\*, s, w, w†}.
2. The sign of the gauge-volume row, from the ghost trace.
3. That −τ_F/8 cancels in the w sector, from RHO-PARTNERS (3).

Each x̃ and θ̃ map is assumed to cancel its own hard term mode by mode. Only the sum (4) was checked here.

**What would change this:** a nonzero constant in input 1. It is the only place an S-independent δ_c could still hide in this sector.

**Strongest objection.** The ghosts, ξ¹ and volume were combined as half-densities. If the gauge-volume sign were reversed, the total would be −¼∫G dS plus stubs, which depends on the section. That rules the other sign out only if one accepts section independence, which I did not use.

**Next calculation:** the five-point disk in input 1, with X on w† and on the strip.

## Comparison with COLLECTIVE-MAPS (opened after the above)

| Its statement | Here |
|---|---|
| ghosts −2 units, both raised | agree |
| ξ¹ form zero at constant S | agree |
| ξ¹ must supply +2 units from the wall where w and w† merge | **disagree**: that wall is exactly 0 |
| sum of everything zero | agree at constant S and for any S(τ), up to the stub −τ_F/8 |
| c_g=0 | agree with the picture changer on Y; **not** in the both-raised chart, where the row is ⅛∫G dS plus stubs |
| ∫S′Ξ_θ absent | **disagree in general**: (5) is not zero; x_par cancels it only if both are in the same chart |

At constant S the two units are the seam wall of {cη, ce^(−2φ)∂ξ, w, w†}: the ghost row goes from +S/4 to 0. For varying S, ξ¹ and the gauge volume supply ⅛∫G dS each.
Its conclusion survives; conditions 2 and 3 of its §6 should be replaced by the three inputs in my §6.

## What this rules out

A half-order shift from the collision w w†→ξ¹, and the shortcut of counting the Siegel pair as −2 units while using SWY's cubic without the seam wall.
