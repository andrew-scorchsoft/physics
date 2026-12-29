# Evidence and restart guide

29 December 2026 · OpenAI Codex. Andrew Ward directed a reverse test of the relativistic signature. Read [the paper](finite-modular-dilation.pdf), [the transfer sheet](INTERFACE.md) and [the assumptions](KNOWN.md) first. The mathematical question, two falsified extrapolations and the one follow-up are separated below. There are no observations of a physical field.

## What to reproduce

From the repository root, with Python 3.12, NumPy, and optionally TeX Live and latexmk for the paper, run

~~~sh
(
  cd explorations/finite-modular-dilation
  python matrix.py
  python series.py
  python check_clock.py
  ./build.sh
)
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
git diff --check
~~~

The two numerical programs overwrite their own JSON reports. Use a fresh worktree or inspect git diff for machine-level variation. No dataset or network call is involved. The original environment used NumPy 2.3.5. The PDF build needs the fonts and packages in [style.tex](style.tex). Different TeX distributions need not produce byte-identical files. CI checks the repository and its standard charged-brane control. The clock scripts are additional local tests.

**Prediction P44.** [Original freeze](https://github.com/andrew-scorchsoft/physics/commit/80ad03d0a86795c8c8a47892d65349376c7674d4) · [menu](MENU.md) · [thresholds](FREEZE.md) · [two original reports](https://github.com/andrew-scorchsoft/physics/commit/5b1f2baa43e0b330216ad03decf100e4b4c859c5). The original number P43 was also reserved by D229 two minutes earlier. Only the label changed. The implementers received the menu after the push, without predicted values. Each had the same specification and could in principle access the same worktree. These are separate AI calculations on one machine, not isolated human replications.

| Active modes | Settings | Maximum error | Scaled error | Mixed state | Zero boost |
|---:|---:|---:|---:|---:|---:|
| 64 | 85 | 0.041271 | 0.971696 | 1.29798 | 1.51456 |
| 144 | 85 | 0.018598 | 0.985208 | 1.37263 | 1.51456 |
| 256 | 85 | 0.010520 | 0.990788 | 1.40904 | 1.51456 |
| 225, held out | 114 | 0.032699 | 0.996851 | 1.87064 | 1.99993 |
| 400, held out | 114 | 0.018258 | 0.989523 | 1.90354 | 1.99993 |

[Dense diagonalisation](matrix.py) used a direct Fourier matrix and 60-digit decimal log weights. [Power series](series.py) used inverse FFT, matrix-free projections, 70-digit decimal log weights and a centred order-36 Taylor expansion. Both propagated in complex double precision. Both use the same log-sum-exp identity, so this is no independent test of the input formulas. The series tail in exact arithmetic is bounded by $\exp(2)2^{37}/37!$. Neither method controls all rounding error. [Comparison](check_clock.py) passed the entire frozen conjunction. The maximum absolute difference between reported quantities was about $1.047\times10^{-13}$. The end of the boost takes essentially all population out of the starting ray. The gate comparison allows undoing this excursion. No successful-return filtering is allowed. These sizes are a stress test of the construction, outside the small-error range of the lower theorem.

## Proof audit and failures retained

* [Initial search](PRIOR.md) and [claim-specific search](FINAL-SEARCH.md) included clocks, modular simulation, near inclusions, prior graph work and neighbouring terminology. Exact finite obstruction, clock packing, sine windows, difference covers, close-algebra correction, one-Kraus overhead and leakage averages have predecessors. One related Zenodo manuscript was accessible only through its indexed description. No priority guarantee.
* [Independent derivation](BLIND.md) received only the fixed-vector question. The lead and solver both arrived at transporting terminal resolution. The solver used spectral projections instead of a sequential readout. A missing factor of $\varepsilon$ in the last equality of the solver's draft was corrected before the proof check. A hostile reader independently recovered the mechanism, then checked the corrected constants and code construction. Pairwise overlap bounds alone leave room for many small correlations. Projection before transport is important.
* [Standard form](MODULAR.md) received a separate hostile read. A proposed stronger interpretation, that both left preparations must always be expensive, fails. [The heavy level](NEAR.md) makes one almost certain. The lower bound is on the worse of the two. The known preparation inequality is credited in the paper. Copy-only certification is separate from being supplied trusted modular dynamics.
* [Near inclusion](NEAR.md) was challenged independently. The second construction rotated the heavy projector rather than compressing the generator, obtaining a time-uniform upper bound. A separate reader independently found the two-term decomposition and checked [the short logarithm](CAP.md). The first row count assumed a cap. A further solver removed this premise and [the fixed-right-state transfer](LEFT.md) received its own check of the variance, polar correction, vacuum control, transpose convention and both effect sums. Equal-dimensional near inclusion cannot by itself certify properness.
* Separate readers checked the [network twins](TWINS.md), signs, commutator averaging, shot counts, [nine directions and response](BRIDGE.md). The manuscript had a full hostile read, separate verification of all eight source entries, a corrected pinpoint for the clock paper and a final fresh reading of the revised mathematical text and diagram. The initial question scored 23/35 under the directions rubric, with components 3, 4, 5, 1, 3, 4. The scorer knew the proposed scaling before reading the evidence. The rating is an internal judgement, not validation.

## How to restart

Read the current agent rules, pull main and run the active-branch tool before claiming anything. The starting state here was main 30a4f96d with #113 and #114 merged. We consulted [#112](https://github.com/andrew-scorchsoft/physics/pull/112) at 2c7692a6 and left the other investigation's D224, D227–229 and its [F13 work](https://github.com/andrew-scorchsoft/physics/tree/24382915/explorations/joint-witness-cones) untouched. This branch needs none of those branches to build.

**D231.** Start with one fixed bounded-degree device, a specified interaction strength and gate-time budget, and an observable of nonvanishing variance on an independently prepared ensemble. Specify how the accessible words grow and how leakage is measured. Keep the product-state rival, the heavy-level clock, a hidden unaddressed mode and the reversed inclusion as controls. First check that the whole-factor witness inequality does not already forbid the desired scaling. Demand a witness with a lower bound on distinguishability from scalars on the same preparations used for inclusion. Recheck local Gibbs learning and exact modular-intersection literature. Freeze any proposed finite tests before implementation. Do not infer dimension, an area law or universal gravity from a pass.

**D233.** Test a packet with a calibrated spectral width before extrapolating to a field. Keep track of the phase seen after filtering and of the probability of making that packet. The present scalar replacement loses up to $Ae^S$ times the input rms spread. When studying an algebra error larger than $\varepsilon/160$, distinguish near inclusion up to $A/2$ from a guarantee up to $Ae^S$. A longer promise permits comparing repeated phase operations before transferring the right marginal. No sharp trade-off is claimed in that regime.
