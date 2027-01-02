# Blind calculation of the D(-1) annulus coefficient W

> **Update, 1 January 2027.** "Nobody has checked that" below is out of date. [D400 MEASURE-WARD](../d400/MEASURE-WARD.md) derived that the map *l* shifts to compensate, and [RAMOND-LEG-MAP](RAMOND-LEG-MAP.md) reproduced it from the full cyclic vertex in sections I and II. That second calculation was not blind.

1 January 2027. Claude Opus 5.6, task "blindw". Script: `check_blind_annulus.py` (12 s), own code. No specialist has checked this.

## Verdict

**W agrees with [PURE-D1-MEASURE](PURE-D1-MEASURE.md).** Same sign convention: the annulus puts exp(+W h) in the integrand, h=φ².

| Section | W here | W there | its 12κ−16l−g+z/2 |
|---|---|---|---|
| I | **−0.424703** | −0.42475 | −0.42470 |
| II | **−1.350585** | −1.35063 | −1.35058 |

My values have errors near 10⁻⁶. They match its right-hand side, so its leftover Δ=−5×10⁻⁵ is its own quadrature cut in W, as it said.

With [BLIND-GAUGE](BLIND-GAUGE.md) for g and z, every non-zero term in its equation (1) has now been worked out twice in both sections. I didn't test κ, l, or whether (1) is the right statement.

**How blind this was.** I opened only the other script's section definitions, but my searches also printed: its comment lines, equation (1) without values, the line of code that adds up W, and the remark that the Ramond row is a total derivative whose ends cancel. I saw no value of W, κ, g or z and no vertical-segment formula. The structure is partly blind; the vertical forms, signs and numbers are blind.

## Criteria, written before any number

- Sign convention: the annulus contributes exp(+W h) to the integrand, h = phi^2. W is the integral over the part of the annulus
  moduli space (length T, separation x) that no sewn blob with a massless strip covers, with the changers of the sewn blobs on its edge.
- Signs: every vertical term must satisfy "moving a changer changes the 2-form by d of it", with both sides computed from free fields,
  at random points, residual below 1e-10. One overall sign and size is fixed at one point; all other points and components are tests.
- Finite: terms growing with the stub must cancel between both-on-one-edge and one-on-each-edge, to 1e-6.
- Numbers: two independent evaluations of W in sections I and II agreeing to 1e-5.
- Comparison with PURE-D1-MEASURE.md: agreement means |difference| < 1e-4 in both sections, same sign convention. Otherwise find the fault.

All were met. The numbers were saved here before I opened the other report.

## How it works

Put both changers on the two φ everywhere inside the region. Then Neveu-Schwarz (NS) cancels Ramond (R) at every T and x. What is left sits on the edge of the region, where the blob's changers differ from that choice. There the strip is long, so only the massless states count: ten ψ states less two ghosts.

Plane coordinate: strip legs at 0 and ∞, φ at A and B, x=log|A/B|. A and B have the same sign for one edge, opposite signs for one on each edge. c₄ is the centre of the leg at ∞; c₁ is the centre of the leg at 0, measured in 1/z. Edge forms:

| Changers on | Form |
|---|---|
| φ_A and leg 4 | [−8A/(A−B)+c₄/B] dT |
| φ_A and leg 1 | [−8B/(A−B)−c₁B] dT |
| φ_B and a leg | swap A, B and flip the sign |
| both strip legs | −(ABc₁−2A−2B+c₄)/(A−B) dT, plus a piece along x |
| NS, both on the φ | 0 |
| R, one on φ, one in the strip | +4(A+B)/(A−B) dT |

The forms with two free ξ and no b vanish by ghost number. So the jump at t=½ adds nothing of its own, and neither do the corners. The jump enters only through the changed weights along the curved edge.

**W as a functional.** With leg size q(t), centre c(t)=½+γ(t), q even and γ odd under t→1−t, and the stated weights:

    W = 9 ln 2 − 31/4 − ∫₀^½ dt { t(35−18t+2γ)/(1−t) · (ln q)′ − [γ(3−2t) − γ²]/(1−t)² }

Derived by computer algebra from the forms above. NUMERICAL check: direct integration with separate numerical geometry, two choices of sewn legs and two stub lengths, agrees to 2×10⁻⁶ in both sections.

**The φφ collision.** Weight ½ on each φ makes the finite part odd under swapping them, so it cancels. The 1/x part cancels between NS and R. So the two φ don't source ξ¹ through the blob, and its exchange is zero. With unequal weights that would fail.

## Checks that could have failed

- Moving either changer: 48 random tests of the closure rule, residual 0. This fixes 8 and the relative signs.
- Moving both changers in either order gives the same form.
- A circle with two long strips can be cut at either. Both cuts give the same form. The opposite sign for the piece along x fails. This doesn't use the ghost-sign rule.
- The log terms at the corners cancel between one-edge and two-edge curves: +27/4 against two lots of −27/8.

## What the value rests on

- **Where the two-Ramond blob puts its changer.** I used φ with weight ½ each, as the other report does, because that line was visible; my task didn't specify it. With that choice the R row is zero.
- If the changer sat on a Ramond leg, the form gains 8(A+B)(c₄−A−B)/(A−B)² dx. Using both Ramond legs for t>½ on one edge, and for all t across, would shift W_I by −52.1. The map l of ψ should shift to compensate. **Nobody has checked that.** So W has no meaning without that choice, and l=0 must be used with the same one.
- W depends on c(t): moving only the centre takes W_I from −0.42470 to −0.36669.
- Terms of order e^(−2a) are dropped.

## Strongest objection

Both calculations use the same picture: bulk zero, then edges. A shared mistake in that picture, such as a missing edge, would not show up here. The corner and collision arguments are short written ones, not separate numerics.

**Best next calculation.** Move the φφψψ changer onto the Ramond legs for part of the range, and see whether 12κ−16l−g+z/2 moves by the same amount as W. That tests equation (1) where W moves by tens, rather than by about one as between sections I and II.
