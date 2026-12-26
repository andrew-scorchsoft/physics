# Are the published limits on gravity corrections strong enough to mean anything?

AI-assisted work, not checked by a physicist. December 2026. Ideas T15-25 and T15-48. An AI referee has checked the main result (`REFEREE.md`) and this page follows its fixes.

## Short answer

- **At the settings used by Nie et al. (gamma = 0.9, validity condition saturated), solving the mixing without expanding in alpha l(l+1) gives alpha < 6.6e-4 in place of 1.1e-5.** The number depends strongly on gamma: at gamma = 0.99 the same method gives 4.9e-6. So we do not claim that couplings between 1.1e-5 and 6.6e-4 are causal.
- **T15-25 is undecided.** No verdict on any LIGO event survives every reasonable gamma and both causality tests.
- **T15-48 is FALSE as worded.** At the light event's quartic limit, a 60-sun remnant still shifts by 0.013 to 0.028 per cent, not under 0.01 per cent.

> **FALSE, kept on the record.** Our first version said: "The published bound that would have settled it looks about 60 times too tight." That holds only when both numbers are taken at gamma = 0.9. As a plain statement it fails, because the corrected bound at gamma = 0.99 is tighter than the published number.

## What the paper does, and what goes wrong

The paper is Nie et al., arXiv:2410.10973. It asks that no wave passing a black hole gains more than 1/omega in arrival time, for any frequency omega up to the cut-off Lambda. That is about one sixth of a wave cycle. Their coupling is alpha = 1/(GM Lambda)^2. Gamma is the squared frequency divided by the height of the barrier around the hole.

The tightest bound comes from scalar waves mixing with gravitational waves. The paper expands the mixing to second order in alpha. That needs alpha J to be small, where J = l(l+1), because the two waves see almost the same potential. At the point that sets the bound, alpha J is 27/gamma: at least 27 at every gamma, and 30 at gamma = 0.9.

All rows are at gamma = 0.9. Numbers are omega times the delay.

| l | alpha J | Largest advance of any fixed scalar-graviton packet, relative to GR | Published formula | First-order mixing |
|---|---|---|---|---|
| 30 | 1 | -0.228 | -0.059 | -0.233 |
| 30 | 10 | -2.33 | -5.95 | -2.33 |
| 100 | 30 | -2.10 | -16.2 | -2.12 |

For alpha J up to about 1 the published formula is accurate for the eigenchannel delay it describes. The third column is a different quantity there, so the first row is not an error in the paper. By alpha J = 30 the two kinds of delay agree to about 6 per cent, and the published formula is about 8 times too large.

A purely scalar packet shows no resolvable advance. The bound applies to a coherent mixture.

## The bound against gamma

Each number is the largest alpha allowed when waves may go right up to Lambda.

| gamma | Published formula | Solved, fixed mixture | Solved, eigenchannel | l (published / solved) |
|---|---|---|---|---|
| 0.5 | 2.5e-3 | 0.084 | 0.096 | 145 / 25 |
| 0.6 | 8.9e-4 | 0.033 | 0.038 | 224 / 36 |
| 0.7 | 2.9e-4 | 0.012 | 0.014 | 363 / 56 |
| 0.8 | 7.7e-5 | 3.7e-3 | 4.2e-3 | 662 / 94 |
| **0.9 (paper's choice)** | **1.1e-5** | **6.6e-4** | **7.5e-4** | 1627 / 212 |
| 0.95 | 2.1e-6 | 1.4e-4 | 1.6e-4 | 3662 / 450 |
| 0.99 | 6.4e-8 | 4.9e-6 | 5.5e-6 | 20627 / 2365 |

- **Same gamma in both columns:** the solved bound is looser by 33 to 76 times.
- **Different gammas:** no such statement holds. Every column falls without limit as gamma nears 1.
- The solved columns use a high-l formula. It matches the referee's separate full solution at gamma 0.9, 0.95 and 0.99. The rows at 0.5 to 0.8 rest on the formula, plus one direct run at l = 100, gamma = 0.5.
- A looser margin than omega = Lambda, or a different threshold, also moves the number. The solved bound goes as the square of the threshold.

## Claims

| Claim | Status |
|---|---|
| The second-order expansion has failed where the published bound is set | NUMERICAL, two independent codes |
| Bound of 6.6e-4 (fixed mixture) or 7.5e-4 (eigenchannel), at gamma = 0.9 only | NUMERICAL, two independent codes |
| At equal gamma, 0.5 to 0.99, the solved bound is 33 to 76 times looser | NUMERICAL, three gammas checked independently |
| "The published bound is about 60 times too tight", without a gamma | FALSE |
| Scalar-graviton mixing gives a delay linear in the coupling | KNOWN, Serra et al. 2205.08551 |
| Any LIGO verdict, inside or outside | Undecided |
| T15-48 as worded | FALSE |

## The LIGO events

We hold the coupling at each published limit and ask where the advance first fails the test. The table divides that frequency by the one the event used. Above 2 counts as inside and below 0.5 as outside. The range covers gamma from 0.5 to 0.99, both kinds of delay and both tests: an advance under 1/omega, and an advance under the length of a packet narrow enough to stay below the barrier.

| Limit | Range | Verdict |
|---|---|---|
| GW230927 ringdown, sGB axial / polar | 0.009 to 4.5 / 0.02 to 11 | Undecided |
| GW230927 ringdown, dCS axial / polar | 0.02 to 13 / 0.02 to 8.3 | Undecided |
| GW250114 ringdown, dCS axial / polar | 0.02 to 10 / 0.01 to 6.7 | Undecided |
| GW250114 ringdown, sGB (our rescaling) | 0.02 to 21 | Undecided |
| GW230529 inspiral, sGB | 1.1 to 600 | Undecided |
| GW190814 inspiral, sGB | 0.7 to 390 | Undecided |
| GW230627 inspiral, sGB | 0.3 to 160 | Undecided |
| GW150914 and GW241127 inspirals, sGB | 0.06 to 35 | Undecided |

**A conditional result, not a verdict.** Drop the cases where over 1 per cent of the wave would leak through the barrier, where the delay formula fails anyway. All five inspirals then come out inside, by 8 times or more. That is safest for GW230529, with alpha of 0.02. The other four have alpha of 0.1 to 0.5, where the formula is only a guide. If waves must be allowed all the way to Lambda, these five are undecided again.

The dCS rows assume the same mixing strength as sGB (CONJECTURE). We found no published sGB ringdown limit from GW250114. Sources are in `results/scalar_limits.csv` and ranges in `results/event_verdicts.csv`.

**Fair to the LIGO authors.** The GWTC-5 paper (2607.19293) says its mapped values "should not be interpreted as statistical constraints or exclusions". It also drops inspiral mappings that break the small-coupling condition.

**Cubic and quartic terms.** Comparing these limits with causality is KNOWN: de Rham, Tolley and Zhang (2112.05054) and Melville (2401.05524). Our ratios in `results/higher_curvature_limits.csv` use their gamma = 0.9 caps, so they carry the same warning.

## T15-48

- We found no quartic limit from an event under 10 suns. The lightest is GW230627_015337 at 14.1 suns: 18.3 km (2610.36728).
- For a 60-sun, spin 0.7 remnant that gives 0.013 to 0.028 per cent in frequency, and up to 0.10 per cent in damping rate. The kill test fired.
- 18.3 km is 2.2 GM of the smaller black hole, so the expansion is doubtful there anyway.

## Earlier work

- **Serra et al., 2205.08551**, "Non-minimal scalar-tensor trilinear interactions": a delay linear in the coupling, from diagonalising the scalar-graviton phase matrix. This is the key physics.
- **Alviani, PhD thesis, Paris-Saclay, 2026**, chapter 4.3: writes the flat-space phase matrix for sGB and dCS and finds negative delays below some impact parameter. It cites Nie et al. once, in a footnote of further reading, and does not discuss their bound.
- **Marinellis, PhD thesis, Paris-Saclay, 2025**: cites Nie et al. twice, once for the claim that sGB can give detectable effects consistent with causality. It does no delay calculation for this.
- **2611.39472**, appendix "IR causality": says such bounds need "an analysis of the coupled propagation channels and their scattering time delays". It does not do one. It also notes that the mixing "must also remain perturbative", citing Serra et al., and that larger l needs "a separate validity check".
- We found no earlier correction of the bound. The referee's searches and ours are dated 26 December 2026.

## Limits

- Any bound of this kind needs a choice of gamma, threshold and margin. We have no derived way to pick them.
- Second-order terms in alpha are negligible where the bound is set: they move -2.102 to -2.106 at l = 100, and -0.9995 to -0.9999 at l = 212 (`REFEREE.md`).
- Black holes do not spin here. The delay formula is for high l and small alpha, while the ringdown limits have low l and alpha of 0.1 to 0.5.
- Our earlier table of the precision a future event needs also depended on gamma. The numbers stay in `results/precision_needed.csv` for gamma = 0.9 only, and we make no claim from them.

## Check it

`python3 scripts/verify.py` takes about 40 seconds and needs numpy and scipy. `scripts/gamma_scan.py` and `scripts/event_scan.py` take about a second each. The referee's own code is `scripts/referee_scatter.py`. A draft comment is in `COMMENT-DRAFT.md`.
