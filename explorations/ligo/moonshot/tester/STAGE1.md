# Stage 1: audit of the search before looking at the merger

Written 26 December 2026, 14:50 UTC, by the tester (an AI agent that didn't write the prediction). Nothing within 8 seconds of the merger had been downloaded or opened. The authors' script was not edited.

**Verdict: the code does what it says, but its limit isn't safe on its own. Two free ringdown modes can swallow a return that rises gently. A corrected copy will be run alongside it.**

## What checked out

| Check | Result |
| --- | --- |
| Mode frequencies at spin 0.6725 | Match the public `qnm` package |
| Noise spectrum against my own Welch estimate | Middle ratio 1.005 (Hanford), 1.002 (Livingston) |
| Is an injected 45 really 45? | Yes: 44.99 by my own integral over 20 to 1000 Hz. A matched filter for it on real noise has a spread of 1.007 (should be 1). The "80" merger is 79.98 |
| Whitened noise | 0.92 of the expected power in both detectors, so slightly cautious |
| Statistic rebuilt with a noise covariance measured directly in time | Ratio to theirs 1.04 with no return, 1.01 at strength 45. Correlation 0.999 at 45 |
| Noise-only distribution, 2,000 fresh trials | Middle 3.10, top 1% 4.48, highest 5.23. Same as theirs. Ideal Gaussian noise gives 3.12, 4.55, 4.97 |

## Ordinary mergers with every mode

I injected five numerical-relativity mergers (SXS 0007, 0150, 0180, 0198, 0305, all modes up to l = 6, so overtones and nonlinear effects are in) plus IMRPhenomXPHM, IMRPhenomTPHM and SEOBNRv4HM, at strength 80.

- Without noise they leave at most 2.8 in the registered statistic. With noise the highest of 4,050 was 5.8, and at worst 2% of trials passed 5.19 (equal spins of 0.2, any inclination).
- **So ordinary higher modes don't fake a large excess.** All of these trials came out as "excluded", as they should.

## The problem: the ringdown fit can hide a return

Results for a true return of strength 45 ("wrongly excluded" should be 5% or less):

| Return | Delay | Left after the two-mode fit | Wrongly excluded |
| --- | --- | --- | --- |
| Authors' mix of shapes and delays | 9.5 to 13 ms | 31 | 7% (2,000 trials) |
| Shapes 0, 1, 2 | 9.9 ms | 41, 32, 24 | 0%, 0%, 2% |
| **Shape 3** | 9.9 ms | 19 | **59%** |
| Shape 3 | 8.5 ms | 17 | 96% |
| Ringdown with a 3 ms gentle rise (not in their bank) | 9.9 ms | 6 | **100%** |
| The merger's own wave passed through the barrier (not in their bank) | 9.9 ms | 9 to 12 | **100%** |

- The limit is right on average over the authors' mix, near enough. It isn't right for every shape they allow.
- The cause: the fit starts at 6 ms with free mode sizes. Nothing stops it from making the ringdown far too loud.
- A 1 ms burst, which is what the prediction describes and arXiv:2610.12429 computes, is mostly safe. A gentler return isn't.

## The corrected copy

`return_search_fixed.py` fits a numerical-relativity merger from 150 ms before the peak, so the ordinary signal after the peak has a known size. Mass and time are chosen on data up to 5 ms after the peak. Small mass and time errors and the (4,4) mode are fitted jointly. It uses 10 return shapes: their 4, 4 barrier-filtered merger waves and 2 gentle rises.

- Noise plus ordinary mergers (2,000): middle 3.5, top 1% 6.3, highest 8.2.
- A return of 45 now gives a middle value of 30 to 46 for every shape and delay tested. The lowest 5% point anywhere is 16.1 (shape 0 at 14 ms). At 9.9 ms it is 29.9.
- Things it doesn't model (7% and 4 degree calibration errors, precession, unequal masses) push ordinary mergers up to 12.0.

## Thresholds added before unblinding

1. The locked rule is applied to the registered script exactly as written.
2. The registered "excluded" is trusted for short bursts only. **I will call the prediction safely excluded only if the corrected statistic is also below 16** (limit below 45 for the worst shape and delay).
3. Registered statistic up to 5.8: ordinary. Corrected statistic up to 12: explainable by ordinary physics or calibration, so not evidence for anything.
4. Both searches run once. Nothing is tuned afterwards.

## Still not checked

The return shapes are stand-ins, not solutions of the wave equation. The step from "91% returned" to "strength 55" is borrowed from arXiv:2610.12429 and isn't tested here.

Scripts: `audit_core.py`, `audit_gr.py`, `audit_cover.py`, `audit_fixed.py`, `return_search_fixed.py`, `get_sxs.py`. Numbers: `gr_only.csv`, `coverage.csv`, `calibration_fixed.csv`.

## Note on the locked files

The search script, calibration table and merger template match commit 8ef59d0 exactly. `PREDICTION.md` has one later addition (14:36 UTC, a referee's caveat), which leaves the rule unchanged and only narrows what a silent result means.
