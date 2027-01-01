# D391: hostile review of the axion-shift Ward identity

1 January 2027. Claude Opus 5.6, task `axref`. Stages 1 and 2 were worked out from the papers before D390 AXION-WARD or D391 SOURCE-AUDIT was opened. D389 RR-LSZ was opened only afterwards. No specialist has checked this. Script: `check_review_axion.py`.

Sources opened: MSV [1907.10632v2](https://arxiv.org/abs/1907.10632v2), Agmon et al. [2205.00609v1](https://arxiv.org/abs/2205.00609v1), SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1).

## Verdict

**I did not break the Ward identity. It stays CONDITIONAL, on fewer conditions than AXION-WARD lists.**

- The shift formula is right as algebra, with one boundary term that must be stated.
- Agmon's factor 1+g_sYδτ(x) does **not** give the real axion a non-derivative coupling in the MSV action.
- The integrability half of H3 is PROVED for polynomial vertices. What remains is analyticity of the massive disks in (q,h) and a bound at h of order one.
- Nothing here gives E or c_half.

## Stage 1. The variation

**1. Kinetic terms (PROVED as algebra).** In MSV (5.1) the changes linear and quadratic in T are pairings with QT=0, using [Q,G]=0 and BPZ adjointness. So

    ΔS = {T}_D + V(Ψ+GT,Ψ°) − V(Ψ,Ψ°).

**2. A hidden boundary term.** Before integrating by parts, the cross term is g_s⁻²⟨T|c₀⁻|Q(Ψ−GΨ̃)⟩. On a solution of MSV (1.18) this is −{T}_D. It is the Gauss flux of the D(−1) charge, and for constant T it does not vanish at infinity. So "exactly {T}_D" holds for decaying fluctuations, or with the usual LSZ rule that amputates the external line before putting it on shell. It is false if T is paired with the full charged solution and the flux is kept: the two terms then cancel. This fixes what the amplitude means; it does not correct it.

**3. Is the constant a legal state?** Yes, in the sense of a zero-momentum plane wave; it is not normalisable. The representative is c₀⁺β₀ times a constant scalar P₋⁽⁰⁾. It obeys b₀^±=L₀^±=0 and QT=0, and GT=0.

MSV §1, comment 6, says zero-momentum cohomology in H̃ᶜ is trivial if polynomials in x are allowed. Read at ghost number two, that would force {T}_D=0 by (1.15). I built the level-zero complex with x-polynomials in 2, 3 and 4 dimensions (NUMERICAL, exact ranks, no chirality imposed):

- ghost number three is trivial, which is where MSV use the statement;
- at ghost number two, one constant rank-zero combination is exact. The other is **not**, and that is the axion.

**4. The direction-dependent companion is harmless.** The finite-q lift needs a rank-two state whose limit depends on direction. In the same complex every constant rank-two state is BRST exact, using a gauge parameter linear in x. So different directions give gauge-equivalent limits. They couple equally to any Q-closed source, apart from boundary terms for flux filling space. Also {T}_D for an unfluxed D(−1) sees only rank zero, and GT=iqC₀ does not depend on the direction.

**5. D(−1) and D3 together.** {·}_D is one fixed linear functional, with no open-string insertions. The empty D3 disk contributes only rank four, so {T}_D=2πik x. Every mixed disk sits in V.

**6. Jacobian and gauge.** The shift is a c-number in the field directions, leaves antifields alone and respects Siegel gauge. Its Jacobian is one.

**7. Integration cycle.** For the constant, GT=0, so only the free field Ψ̃ moves, and w, μ, χ and X are untouched. For a wave, one amputated leg is by definition the first derivative in T. No finite shift of any contour is needed. A common cycle is needed to define the amplitude at all, but the Ward adds no condition of its own.

## Stage 2. Agmon's non-derivative δτ

**What is in the paper.** Y comes from the disk with the ghost mode ζ² and a spectator pair χχ* ((C.1)–(C.2)), with one more closed string. Its value is **never computed**. The combination of δτ and δτ̄ is not computed either. It is fixed by an argument from nonlinearly realised super-Poincaré symmetry. In that formula the real axion does multiply Y. Related constants ΔU and ΔV come from φ and θ ((C.13)–(C.18)).

**Actual field content in the MSV action.** Every one of these surfaces carries open insertions, so the axion enters as GT, which is proportional to q̸. At fixed spectator separation its overlap is regular, so the non-derivative axion part of Y, ΔU and ΔV is **zero, separately for each** (PROVED given regular overlaps). No cancellation against κ¹, φ or θ is needed. Only the dilaton can have a constant part.

**The chiral formula cannot hold diagram by diagram.** Agmon's own κ¹ exchange shows this. Below (6.4) they say only δτ₂ couples to κ¹, yet (6.9) is written for δτδτ. Work in units a=g_c²C:

| real pair at zero momentum | disk | κ¹ | total | SL(2,R) Hessian |
|---|---|---|---|---|
| axion–axion | +4a | 0 | +4a | +4a |
| dilaton–dilaton | −8a | +4a | −4a | −4a |

Completing κ¹ to the chiral (δτ)² would add −4a to the first row and spoil it. Their amplitudes are unaffected, because they use only external δτ states.

**The sum.** Agmon (1.12) and (3.11) give A₀=−1/32, A₁=1/8 and A₂=−77/256. Hence A₁+4A₀=0: a soft δτ on the neutral four-point amplitude has no O(g_B) constant. For a weight-w form, one mark gives −2πy+w for both the real axion and the dilaton. The axion's w is pure U(1) connection. The dilaton's w comes from the power of y.

**Order.** On the pure D(−1) the factor is relative g_B. With charged modes present, a ghost disk that also carries w̄w can enter at relative √g_B, since w̄w is of order 1/√g_B. The same GT argument makes it blind to a constant axion. **The missing number is Y's dilaton part only.** It matters for the dilaton marks, not for this Ward.

## Stage 3. Hypothesis H3

**Convergence (PROVED for polynomial vertices).** Take a retained monomial with b fields w, d fields χ, l fields λ and m fields μ, and let W=b+d+3(l+m)/2. Rescale w→sw, χ→χ/s, μ→s^{1/2}μ, λ→s^{−3/2}λ. This leaves every term in the SWY action unchanged except the quartic one. With r=w̄w,

    I ∝ ∫dr r^E e^{−ar²},   E = 2 + (b+m) − W/2.        (A)

SWY's own integrand has E=6. A connected surface of Euler number X scales as y^{X−W/4}, and √α′ times a momentum as y^{1/4}. A hard component needs b+m≥2X, because a mixed disk needs two boundary-changing fields. At relative order g_B^{ρ/2}, with P momenta beyond the eight of D⁴F⁴, this gives

    **E ≥ 6 − ρ − P/2.**        (B)

Isolated scalar disks obey the same rule. Convergence at h→∞ needs E>−1. At h→0, r is large and the quartic Gaussian controls the integral.

| case | worst E |
|---|---|
| half-order, one soft momentum (ρ=1,P=1) | 9/2 |
| ρ=3,P=1, the order E actually needs | 5/2 |

The half-order O(q) term therefore converges for every retained polynomial vertex, with much room. The region h≳1, where the expansion fails, first enters at ρ+P/2=7 by the same count.

Explicit values at leading weight: M⟨|D|⟩=1.69696, √y⟨h⟩=0.08106, √y M⟨h|D|⟩=0.16824.

**Light modes as h→0.** Retained w and μ are integrated, not propagated, so no 1/h arises from them; the next stretched level is gapped. A useful test is ⟨1/χ²⟩=r/2 at fixed w. It turns the closed-channel 1/D² axion tail into the w̄w disk, so an apparent 1/h is just the same retained loop.

**One axion, one photon, w̄w at finite h.**

- *Pole part (PROVED).* The axion joins the photon leg through F∧F. The resulting field is −(iσ/2y)δx F plus O(q), with a limit independent of direction (checked for generic complex null momenta). It multiplies the same photon–w–w̄ vertex. At finite h that vertex keeps its W·F form: the extra picture-changing term has one unpaired SO(6) vector, so only a common local-coordinate factor c^{−2h} appears. The limit is a connection term that cancels for −−++.
- *Regular part.* On-shell photon identities leave α′q·k times W and F contracted, and q·D. Relative to the charge these carry g_Bα′q·k=√g_B q·k/M² and g_B q·D. Neither makes E worse than (B). I did **not** compute the finite coefficient. It multiplies q, so it does not affect the limit.

**Still CONDITIONAL:** after removing photon-leg poles and retained modes, each gapped surface must be analytic near q=0, h=0 and bounded at h≳1, and the massive sums must share that bound.

## Errors and corrections

**AXION-WARD**

1. Equation (1) omits the flux term of Stage 1, item 2. State the LSZ rule.
2. H1 is listed as a gap in the Ward. It is a condition for defining the amplitude, not an extra one.
3. H2's conflict with Agmon is resolved above.
4. H3 uses D383's κ=2 class. Measured against two bare charges that class sits at ρ=5, far beyond half-order. Bound (B) is stronger and simpler.
5. "J^M bounded" is false before photon-leg poles are removed. The text does treat them separately.

Its numbers −4/15, −8/5, the mean |D|, the dipole density and −Ŵ²/192 were all reproduced. I did not recheck its soft-region power counting or the D3 parity step.

**SOURCE-AUDIT**

1. Row 9 can be closed: no surviving axion coupling.
2. Stage 1 §3 says changing the reference is not a gauge change at p=0. With x-linear parameters it is.

I found no wrong sign or factor in either report.

## Strongest objection to this review

Equation (B) is power counting plus exact scaling. It does not show that the infinite massive sums are uniformly bounded, and the complete axion–photon disk has not been evaluated. Real E still needs the dilaton marks, where Y and κ¹ do contribute.

**Best next calculation.** The dilaton part of the ghost-measure disk with w̄w on the D(−1)/D3 boundary. By the count above it can enter at relative √g_B, and the axion Ward cannot see it.
