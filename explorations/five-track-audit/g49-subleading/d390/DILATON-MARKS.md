# D390: the real-dilaton ledger

> **Second correction, from [REVIEW-JOINED](../d391/REVIEW-JOINED.md), 1 January 2027.**
>
> - "Ordinary part 0" for two joined dilatons is right for the circular cut and the local coefficient. It is **FALSE** as the small-momentum limit of the raw disk, which has a D3-scalar exchange pole and direction-dependent terms. Zero appears only after the external tree is subtracted.
> - The claim that C_d comes from one place only is too strong. Two one-mark vertices joined by χ contribute at the same order. The claim needs the completed square.
> - That referee's zero is NUMERICAL and on special rays only. Its first run failed its own tolerances, which were then loosened after longer runs. Treat it as provisional.

1 January 2027. Claude Opus 5.6. No specialist has checked this. Script: `check_dilaton_marks.py`.

**Verdict.** E_avg and c_half are still undetermined. New here: the physical soft dilaton's matter vertex, integrated over the worldsheet,
gives the explicit y-weight of every D(-1)/D3 vacuum vertex made of mixed legs, with its absolute normalisation. This uses no ghost-dilaton
theorem and not A_d = y dF/dy. In that sector there is no single-mark mismatch. What is left is one exceptional number (j₂ below)
and a list of sectors not covered.

Conventions: D = y∂_y at fixed M²=√y/α', so α'∝y^(1/2). R = w†w, h = χ², a = 1/(16π³y). n_w counts mixed legs (w or μ), C_D = π³y.

> **Correction, same day ([EXCEPTIONAL-J2](EXCEPTIONAL-J2.md)).** Equation (5) below is FALSE as a physical statement. It leaves out a picture-changing
> wall, and j₂ alone depends on the chart. Corrected: E_exc = (32π/5)(j₂ + wall)/C_S = 0. So "what is left is j₂" no longer holds.
> Item 2 of "What is missing" is settled for NS exchange on W² only. The ordinary joined-disk zero and the D3-edge wall still need an independent check.

## What raw marks can and cannot say

I rechecked the algebra in [D391 SOURCE-AUDIT](../d391/SOURCE-AUDIT.md). With f=1+c/√y, r=[Q₁/√y]R_d and C=[Q₁√y] (C_d−R_d),

    E_avg = −4πr − 2πc + C.                                                        (1)

D379's relation E=−2πc turns this into C=4πr, and c drops out. So raw r and C only test D379. This ledger does something
different: it finds **deficits**, mark minus D-weight, one ingredient at a time. These give r+c/2 without knowing c. Where every deficit
vanishes, r=−c/2 is *derived*, E_avg=C, and with D379 c=−C/(2π). That holds only for the covered sector, so it is not the full single-mark Ward.

## (a) Ledger

**Flux lemma (PROVED as free-field CFT, with the cutoffs stated).** Normal ordering gives :∂X∂̄X: = ½∂∂̄:X²:, so the integrated mark is a flux of
g=⟨:X²:⟩. Under a map g shifts by α' ln|f'|. Use (i) finite part at straight Dirichlet edges, (ii) analytic continuation at Neumann edges
(physical momentum supplies (Im p)^(−Q)), and (iii) angular cutoffs near mixed legs, as strip time translation requires. Each leg end has r∂_r g=α', for DD
*and* ND directions. For any field with at least one Dirichlet segment,

    ∫d²p ⟨:∂X∂̄X:⟩ = (α'/8)(2πχ − πn_w).                                            (2)

An independent four-leg check fixes the elliptic constant from "both D(-1) edges at one point" and integrates directly. It gives −π/4 for
three rectangle shapes.

D scales the string metric by −½. The worldsheet action and the eight-direction physical screen then give

    mark = (1/2πα')·8·(α'/8)(2πχ − πn_w) = χ − n_w/2 = −e.                         (3)

The empty D(-1) disk gives +1 = D log C_D. A Dp disk gives (3−p)/4, the DBI weight. In ten-trace plus ghost language the split is 5/4 and
−1/4 of the Euler number, so the zero-momentum trace is not just an α' rescaling.

With two linear-coordinate antighosts on the mark, b₋₁ removes its ηe^φ branch and leaves ∂X∂̄X. Hard picture changers add no flux.
So (3) multiplies the whole pulled-back hard chain, including vertical walls. This avoids the fixed-label obstruction of
[D389 GLUING](../d389/GLUING.md), **provided** the physical chain is that pullback.

| Ingredient | Explicit D-weight | Physical mark | Status |
|---|---|---|---|
| e^(2πiτ) | −2πy | −2πy | agree, KNOWN |
| −hR | −½ | −½ | agree; [D385](../d385/DISK-EXCEPTIONAL.md) had this slope |
| −aR² | −1 | −1 | agree, by (3); SWY's raised w̄ labels fit both channels |
| wμλ, χμμ | 0, −¼ (λ in string units) | same | (3) for matter; Ramond seams open |
| g_B²R³ | −2 | −2 | agree, by (3), pulled-back chain |
| g_B h R² | −3/2 | −1−½ | agree after the collar terms below |
| annulus g_B R | −1 | −1 | agree, by (3), regular even spin |
| annulus h | −½ | −½ | classical energy only |
| photon leg | −½ (g_o) + ½ (α'k) = 0 | trace −1/8, ghost +1/8 | agree, CONDITIONAL on the ghost Euler weight; photon pole not recomputed |
| κ¹ kinetic term, J_w | +1, 0 | +1, 0 | CONDITIONAL: value set by the picture chart |
| pure measure | −4 | −4 | derived below |
| mixed measure | 0 | 0 | derived below |
| half-order corrections to x̃↔x, θ̃↔θ and the gauge angle | −½ with coefficient | not computed | **open** |

**Measure.** The whole one-mark annulus vanishes (Agmon 2.71–77; D385 for the mixed case). Its vertex part is therefore minus the zero-mode
loop of marked kinetic terms. In SWY (2.6) the C_D factors give −5+1+8=+4 and the h factors cancel, so the vertex part is −4 = D log C_D⁻⁴.
Canonical modes give 0, and converting to x_E, θ_E and the gauge angle gives −4 again, matching (2.13). SWY's text prints g²=4h² after (2.4). Their own (2.3)
needs g²=4h.

**Hard radius, h d log a.** The marked kinetic disk has multiplier Z_h=e^(−2hℓ₀). The collar it omits belongs to the neighbouring vertices: +hℓ₀/2 per
mixed leg, and 2hℓ₀ from the short loop for w. With z=−2ℓ₀, in units of ⟨1/R⟩ in row n:

| kinetic | quartic | sources | Yukawa w | w annulus | μ legs | μ annulus |
|---|---|---|---|---|---|---|
| 6z | 3z(n+1) | −3zn | −6z | −3z | −6z_R | +6z_R |

They sum to zero in every row (PROVED for these retained strips at order h). Each is a genuine half-order term. Keeping only the kinetic
one would give the stub-dependent E=−32z/(5π).

The leading weights sum to zero, so [Q₁√y]R_d=0 in the covered sector.

## (b) R_d, C_d and the survivors

Use D309's half-order class A R+B R³+C Rz+D z/R+E RJ²+F/R (scaled; D309's letters). Let s_I be the deficit of each coefficient, and s₀ any leading
mismatch of zero mean. Then

    r + c/2 = (4/(5π²)) ΔL,
    ΔL = s_A A+4s_B B+4s_C C+(4s_D D+20s_E E+s_F F)/3 + (s₀ correlated with the class),
    E_avg = −(16/(5π)) ΔL + C.                                                     (4)

In the regular grade count (D386 SOURCE-CENSUS §2) C can only come from a joined two-mark disk ∝R, since ⟨R⟩=64π√y/5; a mark u_dd R gives C=(64π/5)u_dd.

A y-dependent change of w or χ moves separate s_I. It changes the sum by a total derivative only if sources, legs and Jacobian move
together. Under that rule the **total** in (4) is scheme independent (PROVED for the reduced class with decaying boundary terms). No
individual s_I is. D309's invariants p₀, p₁, p₂ cannot be used separately for the s_I unless all deficits are equal.

## (c) What can be evaluated

**Single mark.** s=0 for g_B²R³, g_B hR², the regular annulus g_BR, and all leading terms, in the scope of (3).

**Joined W² disk, ordinary part: 0.** With a circular cut round the second mark, the connected flux has no finite part, in any diagonal screen direction.
This agrees with [D388](../d388/README.md)'s circular result by another route. It also explains the soft-order ambiguity. The
finite closed-end jump is the fused state's one-point value, proportional to χ−n_w/2. That is nonzero on the pure disk, where D389 saw +N instead of −4N,
and **zero** on W². I did not use the compact soft-first value.

**Exceptional part: not zero by any argument here.** The κ¹ integral is exp(−J²/C_S), with J=−R/4+scalar sources. W² must stay
massless at first order. Since its ordinary part vanishes in this chart, the one-mark source j₁ must vanish too. Then only the pure D(-1) disk with two
dilatons and one ξ¹, j₂, can contribute:

    u_dd = j₂/(2C_S),      C = (32π/5) j₂/C_S.                                     (5)

So in the covered sector E_avg=(32π/5)j₂/C_S, and with D379 c=−(16/5)j₂/C_S. Here j₂ must be computed in the chart with j₁=0,
with the second-order field coordinate fixed. It involves no D3-brane. I have not computed it.

**References.** The pure pair is −4a_p−2a_pλ, a_p=πκ²y, λ=ℓ_p·k+ℓ_k·p. Everything here uses mutual screens, λ=0. Another choice
adds a term of order y to the pure pair, and longitudinal terms to the W² disk that (2) does not cover. j₂ must use λ=0 too.

## Circularity

A_d = y dF/dy is never assumed. The nearest step is "W² stays massless at first order", used to set j₁=0. It restates
[Q₁√y]R_d=0 for that disk, and a direct computation should replace it. The step from E_avg to c uses D379.

## What is missing

1. j₂ in (5).
2. The mark next to a Dirichlet edge: that bubble needs one picture changer, but the raised mark carries two. A Ramond-leg bubble has the same problem.
   The transfer terms are not in (3).
3. The photon-leg quotient, and the W⁴F and W²F² sources with their actual poles.
4. Half-order corrections to the collective-coordinate maps.

**Strongest objection to this result.** Equation (3) is a finite part. Its value −πα' per leg depends on rule (iii), angular cutoffs. A uniform cut Im p=δ gives a different
DD answer. Strip translation forces the angular rule for retained legs, but I have not derived the full collar with picture changers.

**Best next calculation:** j₁ and j₂ on the pure D(-1) disk (one and two real dilatons with ξ¹), λ=0, with the picture transfer explicit.
A nonzero j₂ in the j₁=0 chart would be the first real candidate for a nonzero E_avg.
