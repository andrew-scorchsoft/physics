# Are the driven stars stable?

28 December 2026. One AI agent, two methods. [Later runs on finer grids](REPORT-FINER-GRIDS.md) say what this test can't rule out. [A referee](referee/REPORT.md) has since checked it, and lines marked "corrected" were changed because of that. No specialist has checked it.

**Corrected after refereeing: what was really covered before a turn or throat.** For Δ=2, m=0 only at 0.97 q_W, and m=0, 1, 2 at 0.985 q_W. At 0.98 q_W nothing was run before the turn. For Δ=8, m=0, 1, 2 at q_W, m=0 and 1 at 1.05 and 1.10 q_W, and at 1.02 q_W m=2 only up to a=9.354. The last point before the Δ=8 turn is a=7.2447. Some Δ=8 backgrounds there have errors up to about 1 in the innermost grid row.

**Verdict: I looked for an instability before the turning points and before the throats, and found none (NUMERICAL).** Real exponential growth starts slightly after the turn, on the second branch. The critical charges survive this test. "Stable" here means no growing linear mode was found. It doesn't mean a disturbance is shown to die away, and no fresh referee has checked any of this.

## What is held fixed (the argument)
- **Growth rates are real (ARGUED, close to a proof, not refereed).** The background is static with a real scalar of one sign, so the quadratic energy splits into kinetic and potential parts with no cross term. The kinetic part is positive. Modes can then only start growing through zero frequency, for any m. This extends the argument in Prabhu and Wald, arXiv:1501.02522, which I opened. Their theorem covers static vacuum.
- **The turn is not where growth starts (ARGUED, then confirmed below).** A growing mode keeps the total charge Q fixed. The zero mode at the turn changes Q and keeps the scalar's frequency omega fixed. So growth starts a little later, where dQ/domega at fixed edge field passes back through zero.
- **Between the two (ARGUED only),** charge can still leak slowly through the Poincaré horizon, and the energy favours that. So the turn is still the honest end of the stable branch.
- **Start of the family.** It begins stable and runs towards larger a. The lowest static eigenvalue rises from zero after the scalar switches on.

## Exact testbed: round stars in global AdS4 (NUMERICAL, passes)
Growth starts at the maximum of the charge, not at the turn in chemical potential.

| Case | Scalar at turn | Scalar at charge maximum | Scalar where growth starts |
|---|---|---|---|
| Delta=2, q_W | 0.7028 | 0.7546 | 0.7546 |
| Delta=2, 0.97 | 0.6697 | 0.7371 | 0.7371 |
| Delta=4, q_W | 0.5658 | 0.6183 | 0.6183 |

- Delta=8 at q_W is cruder (0.428, 0.473, 0.473; corrected, this said 0.467 for the charge maximum).
- No complex growth rates appeared among the low modes.
- The massless-scalar version is KNOWN: arXiv:1606.00830, opened, already in our bibliography.

## The real axisymmetric problem (NUMERICAL)
I linearised all the fields. I used two discretisations with solutions from both of our solvers, except where stated. "Clean" means no zero or negative static mode, judged by the determinant's sign relative to empty AdS (first-method Delta=2 runs: raw sign) plus the lowest eigenvalues.

| Family | Range checked | Result |
|---|---|---|
| Delta=2, 0.97 q_W (turn 8.826) | a=7.15 to 8.820, m=0 | Clean |
| Same, past the turn | a=8.818 | One growing mode, G=0.058 |
| Delta=2, 0.98 q_W (turn 9.325), past the turn | a=9.3239 | No growing mode, dQ/domega=-0.6 |
| Same | a=9.130 | G=0.175 |
| Delta=2, 0.985 q_W | 19 solutions, a=6.52 to 14.36, m=0,1,2 | Clean; no dip near a=9.8 to 12 |
| Same, second method | a=10 | m=0 to 4 clean; no growing mode for m=0,1,2 at G=0.003, 0.1, 3 |
| Delta=8, q_W, before the turn | a=7.03 to 7.2447, m=0,1 | Clean |
| Same, just past | a=7.244 (both methods) | No growing mode, dQ/domega negative |
| Same, further | a=7.222 and 7.172 | One growing mode each; G is about 0.10 at 7.222 |
| Delta=8, 1.02 q_W (throat at 9.677) | a=7.27 to 9.650 for m=0,1; to 9.354 for m=2 | Clean |
| Delta=8, 1.05 and 1.10 q_W | three and two solutions, m=0,1 | Clean (1.05 to a=10.66; 1.10 to a=10.74 only) |
| Delta=8, separate family at q_W | a=8.68 and 9.08, m=0,1 | Clean |

- G is in units of inverse edge time.
- **Same solution, both methods** (Delta=2, a=9, q=0.98246 q_W, second branch): G=0.2413 against 0.233 to 0.242. The mode breaks the gauge condition by only 0.3%, so it's physical.
- **Down the throat** at 1.02, the lowest m=0 number falls 0.35, 0.10, 0.03 as the lapse falls 1e-3, 1e-4, 1e-5. It stays positive and sits inside the throat. I read it as the throat depth becoming free at the very end (ARGUED).

## Sideways and vertical (m=1)
- No m=1 zero mode appeared on any solution before a turn or a throat.
- Treating the star as a small charged object, it's trapped in both directions at every a I tried (Delta=2 scalar-free field, a=2 to 7.75). The trap weakens as a grows, from frequencies of about 0.73 and 0.84 at a=6 to 0.043 and 0.049 at a=7.75, but never flips.

## Solutions without the scalar
- **Delta=2, q_W:** the lowest scalar eigenvalue is 0.35, 0.24, 0.072, -0.078, -0.286 at a=2, 5, 6, 6.5, 7. It crosses zero where the family with the scalar starts (6.263), and the bound-state frequency changes sign there too. No other zero mode appeared for m=0,1,2 up to 7.75.
- **Delta=8, q_W, a=7.25 and 7.625:** at least three negative scalar modes. This bears on the paper's line "We expect it to be unstable, but haven't tested it", though only at q_W.
- They're unstable because a negative-energy disturbance can't decay when the horizon only takes energy out (ARGUED). **I have no growth rate.** My attempt depended on the numerical contour, so I dropped it.

## False alarm worth knowing about
- The first method showed apparent m=1 and m=2 instabilities at 1.02 q_W, and an extra growing mode at q_W past the turn. For Delta=8 its grids were too coarse.
- At 1.02, a=7.74, the m=1 value went from -0.17 to +0.26 on refinement.
- The star-centred second method showed neither problem.
- **Don't trust** first-method Delta=8 results on grids below about 160x48 (`r8b_*`, `v8lo2_*`, `X9`, `sw102.log`).
- A few odd values for m=2 and m=4 in the second method sit in the outermost grid row. The one I examined was grid-scale noise.

## Against my written predictions
I wrote these before running anything. All held except one: I expected the scalar-free mode to have a simple real growth rate, and that's not how it switches on.

## Suggested wording for the paper
"We found no growing linear mode before the turning points or on the way to the throats, for the cases we checked. Past a turn there is one, starting slightly after it." The bullet "Stability is untested" and the question about Delta=8 at q_W can both be updated, once a fresh agent has refereed the argument and the code.

## Still untested
- Decay of disturbances, power-law tails, behaviour at the horizon, and anything nonlinear.
- The slow leak just past the turn, and the scalar-free growth rate.
- Complex growth rates in the planar problem, which are excluded by the argument only.
- m=3 and 4 beyond two solutions; m=2 past a=9.354 at 1.02 q_W and at 1.05 and 1.10.
- The last 0.03 in a before the 1.02 throat (that run ran out of memory); 1.005, 1.01 and 1.12 q_W; Delta=6 and 10; other edge profiles.
- Points between the solutions I sampled.

**Search (light):** five web searches on 28 December 2026 found no earlier stability test of this driven set-up with a charged scalar. arXiv:2407.00151, opened, does a related but partial test for static charged binaries. This isn't enough to claim it's ours.

The repository is untouched, and all my jobs are finished.
