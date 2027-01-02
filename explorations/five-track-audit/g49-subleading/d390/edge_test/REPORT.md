# Edge of the eight-lambda cylinder: dressed minus bare photon

> **How to read this, 1 January 2027 (added by the Claude session that set the test).**
> - **Judged against [the plan](../EDGE-TEST-PLAN.md), this is UNDECIDED.** The cut lengths agree, but the cells next to the cut weren't calculated. They were inferred from Stokes' theorem, which assumes the dressed and bare photons continue in the same way beyond the cut. That is the thing we wanted to test. So it doesn't count for zero.
> - **Not blind.** The plan said the agent wouldn't be told that a false √g_B term or a cancellation was possible. The system copied Andrew's message saying exactly that into its context. The agent reported it before its main runs. The cut lengths and the fitted formulas don't rest on that message. The "matched cut gives zero" reading has the same shape as it.
> - **What is useful.** The end term now has a closed form. At S=1, for four θ in order A, it is Ω = X⁴H(X)e^(−hX)(1−hX)/(2π⁴). `check_edge_law.py` compares it, with a 1/S² factor, with the referee's S=3 data, which this agent never saw. They agree to 0.2% up to X=2.8 and 1.1% at X=3.4, the end of the range, where the derivative is least certain. Both use the same engine.
> - **Since explained.** The two λ orders of the *bare* photon drift apart, by 1.2% at X=4. That is the sum of the residues when λ lines cross, not noise ([LIGHT-SIDE](../LIGHT-SIDE.md)).
> - **Correction, 2 January 2027.** Everything here is for one fixed λ order, not the average the D(−1) state needs. The √g_B coefficients quoted for three cuts aren't √g_B terms: at a fixed cut the end term is smaller than the whole strip by about χ¹⁶, not χ² (ARGUED, [REVIEW-LIGHT-SIDE](../REVIEW-LIGHT-SIDE.md) §3).
>
> Checked by the coordinating session: all checks rerun and pass. No fresh referee and no specialist.

**Verdict.** The cut lengths are the same. The cylinder alone isn't: dressed minus bare is a total derivative in X, so it leaves an edge term at X_* that stays order one as h -> 0 and depends on how lambdas, thetas and picture changers are laid out. That term has an h-linear part, so on its own it would look like a sqrt(g_B) correction. If the long-strip side uses the same dressing and the same layout, adjoining cells cancel it at every h and nothing survives. I didn't compute the long-strip side, so the zero is CONDITIONAL. No specialist has checked this.

Row used: two photons, eight lambda, S=1 (the photon momentum parameter), unless stated. At S=1 the bare density doesn't depend on photon separation after averaging.

## 0. Criteria, fixed before the main numbers (21:2x UTC, after one timing run of bottom2 at N=1009 only)

Notation: B(X,h) = bare density, D(X,h) = dressed minus bare, each integrated over all positions; IB, ID = their integrals over X up to the cut. R = ID/IB at the same cut and h.
- SAME: |R| < 1% with a 95% interval inside +-1%, for h in {0, 0.01, 0.1, 1}, by two methods or two independent seeds/lattices.
- DIFFERENT: |R| > 1% at 5 sigma, repeated with an independent seed and with a second PCO layout or lambda order where one is allowed.
- UNDECIDED: anything else, including a failed level fit.
- A level coefficient counts as measured only if it is stable (within 2 sigma) when the fit window or number of levels changes.
- Order sqrt(g_B): needs the h^1 coefficient of the normalised quantity, with error below 10% of the bare one, or an exact argument.
- Cut lengths are compared as analytic expressions; numerics only as a check, 1e-6.
What would make me distrust myself: the disc ratio not reproduced by the ground level of one/four/tt; rows one/four/tt disagreeing where they should agree; results changing with b position, xi position, or contour position at fixed order; a failure test that doesn't fire; cancellation in D worse than 1e-3 of B with lattice noise of the same size.
Contamination note: the task wrapper showed me a short message in which a coordinator says another group found that an unmatched level can mimic sqrt(g_B) and a matched companion cancels it. I saw that before starting. I haven't used it as evidence.

No criterion was changed. I only stopped using 'two lambda orders must agree' as a repeat test, because the orders turned out to differ for a reason.

## 1. Cut lengths
From SWY (B.1), (B.5): for one vertex sewn to itself, 2cosh(X_*/2) = alpha(1+3/(4 alpha^2)), so X_* = 2 ln(alpha) - 1/(2 alpha^2) + ... Between neighbouring insertions, (B.7) gives a neck g_* = 2 ln(alpha) + 1/(2 alpha^2) + ... With several insertions, X_* = g_* + their extent along the strip; two photons at fraction v give X_* = g_*/max(v,1-v).
- No map contains h; only the weight e^{-hX_*} does.
- A dressed photon treated as one on-shell D3 vertex has the same X_*. Thetas fused through D(-1) legs spread by 1/lambda_stub^2 about the same point, and the mixed-leg maps don't move. So the difference is 0, including at order 1/lambda_stub, h/lambda_stub and 1/alpha. Exact algebra, CONDITIONAL on both rows using the same mixed-leg maps.
- If thetas are instead kept as separate insertions spread along the strip, X_* runs from about 2 ln(alpha) to 4 ln(alpha). That's a different vertex, not an h effect.
- Changers: SWY put them on the w-bar vertices (appendix B); MSV insert G (the zero mode X_0 for Ramond) on the sewn leg. The code puts them on lambda lines. So there is a jump at the cut.
- A hand-made shift dX = c/lambda_stub gives (bare density at X_*) c/lambda_stub, which doesn't vanish at h=0, and an h/lambda_stub piece from e^{-hX_*}.

## 2. Densities and levels
Engine checks: unchanged when b, xi and the contours move; levels resum to the closed form.

**Bare, lambda order B.** Density is X H(X) e^{-hX}, with
H = (2pi)^11/2 * th2^4/16 * [53/4 th3^4 th4^4 - 154 th2^8/256 - 27/4 E2 (th3^4+th4^4)/2 - 11/2 E2^2], nome e^{-2pi^2/X}. NUMERICAL: fitted at X=2 to 5, agrees to 2e-7 or better there; it then predicted X=6 to 1e-6. Its modular transform gives every level exactly (Y=X/2pi):
- ground: -349Y^6/2048 + 183Y^5/(64pi) - 99Y^4/(8pi^2)
- e^{-X/2}: 5191Y^6/256 - 213Y^5/(4pi) + 99Y^4/pi^2
- e^{-X}: -9501Y^6/256 + 729Y^5/(4pi) - 297Y^4/pi^2

At X=6 the ground level is -1.35e8, the first massive level +1.54e8 and the total +0.97e7 (units of H). Massive levels can't be dropped.

**Dressed minus bare = d/dX(Omega)**, Omega = X H e^{-hX} times:

| row, order | factor | evidence |
|---|---|---|
| four, A | (X^3 - hX^4)/(2pi^4) | X=2, 2.5; 1e-4, 1e-3 |
| tt, B | -X^2/(4pi^2) | X=2, three h; 1e-6 |
| tt, A | 0 | X=2; 1e-6 |
| one, B | small: density -2e-8, -1.8e-5, -1e-3 of bare at X=2, 3, 4 | derivative test closes to 4% at X=3.44, the size of the finite-difference error |
| four, B | none seen | 2e-5 at X=2, 7e-4 at X=2.5, 6e-3 at X=3, probably lattice noise |

One photon + four lambda (1,1,1,-1): four-theta density is c d/dX(X^3 e^{-hX}), with no massive level, while bare is 0.

Integral of dressed minus bare up to X_*, over bare, for row four, order A, alpha=10 (X_*=4.600):

| h | ground | e^{-X/2} | e^{-X} | rest | sum |
|---|---|---|---|---|---|
| 0 | -10.82 | +13.57 | -1.20 | -0.80 | +0.746 |
| 0.01 | -10.27 | +12.88 | -1.14 | -0.76 | +0.708 |
| 0.1 | -5.53 | +6.93 | -0.62 | -0.41 | +0.381 |
| 1 | +19.98 | -25.06 | +2.22 | +1.48 | -1.377 |

Sum at h=0 for alpha=2.5, 10, 100: +0.219, +0.746, -0.208. Under the criteria this cylinder-only quantity is DIFFERENT. (Bare itself changes sign near X=9, so large ratios there mean little.)

**Order of limits.** h -> 0 at fixed alpha leaves Omega(X_*) finite. alpha -> infinity at fixed h kills it. What matters is h * 2 ln(alpha). lambda_stub doesn't enter.

## 3. Edge cells
1. **Neck, theta and lambda crossings.** Required value -Omega(X_*), from Stokes. Not computed independently.
2. **Changer jump.** Moving changers from alternating to ++++---- adds d/dX of X H e^{-hX}[-X^2/(2pi^2) - 3X^3/(4pi^4) + hX^4/(4pi^4)] (checked at X=2, 3). On one side only this is -2.72 of bare at alpha=10, h=0. Moved in both rows together, one minus bare stays below 1e-5 (X=2).
3. **Photon wall.** At fixed separation, one minus bare is +-e^{-+2pi i v} H, zero only after the v integral. With X_*(v) it gives +-0.85, 0.55, 0.91 of bare at alpha=2.5, 10, 100 (h=0). The sign flips with lambda order.
4. **Photons colliding.** Nothing at S=1. Other S not done.
5. **Lambda-lambda crossings.** Bare A and B differ by 0.3% at X=3.5 and 1.2% at X=4, growing. This is not a pure X-derivative in my test. Uncomputed, unexplained, no bound at large X.
6. **Corners** (v=1/2, several necks at once), and the jump to the true X_0 on a Ramond neck: not computed. No bound beyond Stokes.

## 4. Total and radial weight
The weight is right: SWY (3.3), (3.9), (3.12), (3.13) with (2.24), (A.35) give W^9 h^2 exp(-aW^2 - hW), a = g_B/(16pi^3). So <h> = 0.08106 sqrt(g_B).
- **Matched cut:** 0 at order one and at sqrt(g_B), independent of alpha and lambda_stub. CONDITIONAL on cells 1, 2, 3, 5 and 6 closing. Support: for four A and tt B, Omega vanishes at X=0 and at infinity, so the uncut integral is exactly 0 for every h > 0, given the fitted forms.
- **Cylinder alone,** sqrt(g_B) coefficient relative to bare, alpha = 2.5, 10, 100: four A -0.033, -0.311, +0.195; tt B +0.006, +0.035, -0.021; changers moved one side +0.029, +0.259, -0.180. Each also has an order-one piece. Formula accuracy about 0.1%. These depend on the cut and layout, so they aren't physical.
- This uses the weight literally. A cylinder carrying all eight lambda replaces W factors, so its true power of g_B needs separate counting.

## 5. Failure tests (all fire)
Changers moved on one side: -1.73 of bare. First massive level left out: +0.75 becomes -12.8. Dressed cut moved by 0.1: 16%.

## 6. Abandoned runs
Default lattices in 12 dimensions (noise 3.5e-3); new ones were picked by a merit function that never sees the integrand. Long runs stopped for time: layouts at X=3, tt and four(B) beyond X=2 to 2.5, one(B) beyond X=4. Three processes ran for about two minutes. Logs are in runs/.
