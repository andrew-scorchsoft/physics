# D252 · Why an initially falling signed field can recover

**Decision, 29 December 2026.** Advance the signed-window result for specialist review. Keep Kaneko’s [Open Problem 4](https://doi.org/10.5281/zenodo.23091783) open. We have a conditional bridge, a lower bound on the time to regain a fixed level, and a successful prediction for a different measurable amplitude. We have no formula for the apparent noise threshold near 0.03–0.05.

[Six-page paper](paper.pdf) · [Shareable summary](SHARE.md) · [Reproduction guide](REPLAY.md) · [Prior work](PRIOR.md) · [Seed manifest](seeds.csv) · [Plot data](plots.csv)

## What follows mathematically

1. **Exact.** In time order write $W$ for the normalised edge matrix, $F=(I-W)^{-1}$, $B$ for points before time 1 and $D$ for later points. Clamping the layer to one gives $\phi_D=F_{DB}(I-W_{BB})\mathbf1$. The signed residual prevents double counting. Simply summing unit point responses is wrong. The [proof](BRIDGE.md) keeps the whole realisation and every open interval count. Boundary propagation itself has a precedent in Dable-Heath et al., §III B 4.
2. **Computer-assisted proof.** At a fixed duration at least 13, the two count rules and unrounded volume rules have the same respective [small-noise signed limits](FIXED.md). The [interval certificate](TURN.md) bounds third-window amplitude divided by first below 0.527 for six layers and 0.584 for eight. This uses the actual time bins and strict majorities over full tube volumes. The [paired field error](PAIRED.md) nevertheless has strictly positive leading mean square at every fixed timelike receiver at or after time 1.
3. **Conditional on Gravity 13 v11.** For a fixed number of independent Poisson clouds and a window within fixed distance of the upper tip, the signed count statistic has the point log rate $g$ in probability on live windows. Live means some qualifying cloud in some bin has a nonempty layer. The proof controls small values around **arbitrary shifts** before selecting the median ranks. It uses the uniform boundary comparisons in G13 F–H. The terminal RMS liminf and limsup and the typical rate have the same leading coefficients from Theorem 15, 1.259 and 1.040 times $\sqrt\epsilon$ per nonlocality length in successive limits. No ordering of the finite-noise rates at .03 follows. We checked the decisive steps and numerical enclosures [to the extent described here](AUDIT.md). The long analytic dependency remains unverified by specialists.
4. **Timing.** Take duration to infinity first at each fixed noise, then decrease noise. With probability tending to one the same experiment falls early and eventually exceeds any prescribed multiple of its initial measured level. Conversely, subject to G13 J.2–3, [DELAY](DELAY.md) excludes a return above any fixed positive amplitude after a sufficiently late fixed time through $A L\log L$, $L=1/\sqrt\epsilon$ and $0<A<1/(2c)$ for the relevant coefficient $c$. The [endpoint refinement](DELAY-REVIEW.md) extends this through $L(\log L+\kappa\log\log L)/(2c)$ for $\kappa<1/2$ with the stated extra input. Neither result locates a first upturn. At fixed duration and noise, [an exact counterexample](EXAMPLE.md) reverses the K slope by changing just four of 2280 assignments, preserving each bin’s pooled signed distribution and each cloud’s window distribution. These configurations have positive probability but can be exceedingly rare.
5. **Other limits.** For deterministic volume weights [the terminal second moment](VOLUME.md) shares the corresponding point RMS rate under G13 B4. The lower bound can use rare end events. Typical volume growth is open. [BATCHES](BATCHES.md) separates the squared conditional mean and a finite-sample variance term. Enlarging the number of clouds changes K. It is unsafe to read the average operator, an ensemble second moment, a typical field magnitude and an averaged signed median as the same stability test.

## Tests frozen before evaluation

The [first freeze](https://github.com/andrew-scorchsoft/physics/commit/f9b7c504aadefe6f6f3132631321cd0f599095b0) preceded the 45 new independent clouds. The [second freeze](https://github.com/andrew-scorchsoft/physics/commit/63d8e6a6e25c52f5e2e46b232a9c8db4adc9ed25) followed three .03 count runs and preceded generation of the six .05 holdouts. All are synthetic. No settings or seeds were replaced. [P52 scores](score.txt), [separate raw replay](PRIMARY-REVIEW.md), [P54 scores](forward.txt) and [window predictions](palm.csv) retain the numerical record.

| Test | Advance criterion | Outcome |
|---|---|---|
| P52 primary, six-layer counts, .03, 4200 | At least 14 of 18 element RMS series fall across W1–3 and rise faster than +0.05 across W5–7 | **18/18**, means −0.1259 and +0.1366. Exact one-sided lower 95% bound 0.847. |
| Secondary signed K | At least 4/6 disjoint trios fall early and rise over both W5–8 and W5–7 | **4/6**. All six passed with W8 included. The two failures without W8 gave −0.370 and −0.182. |
| Secondary cancellation | Mean A minus K slope over W1–7 at least 0.06 | +0.1682, all six positive |
| Secondary nested aperture | Mean log change in K/A at W7 from 3000 to 4200 below −0.20 | −0.5277, a geometric ratio of 0.590. Five of six changes negative. |
| P54 smooth volumes, .05, 6000 | All 16 W1–8 amplitudes within 20%. W9 separately. | Maximum 9.42% or less. W9 errors −11.17%, −9.21%. All 18 readings below forecast. |
| P54 shape | Minima W2–3 and W2–4, W8/W3 above 2 and 1.6 | W2 and W3, ratios 2.668 and 2.044. The deterministic mean alone gives 0.269 and 0.193. |

For independent success probability at most one half the primary tail is $2^{-18}$ and the signed tail is 0.34375. Only the first was confirmatory. Four of six is weak evidence. The exact signed readout can rise locally, yet choosing the last window or how many clouds to average materially affects the answer. The different W8/W3 cutoffs fail if transported to .03, where the descriptive ratios are 1.720 and 1.393. All .03 smooth amplitudes lay above their predictions. We did not adjust either forecast.

## Where cancellation acts

K takes the signed median within each qualifying cloud-bin, averages across clouds, then takes RMS over bins. H first takes the absolute value of each signed median. A instead takes the median of absolute fields. Hence $K\le H\le A$. G uses the geometric mean of absolute fields floored at $10^{-100}$, R their RMS. These two use actual element times. Slopes are unweighted log-linear fits per $\ell_k$ with intercept. Below, K,H,A are **mean slopes of disjoint trios**, R,G mean individual slopes, and pooled K changes the batch to all 18. Every row uses the original layer on matched .03 count clouds at 4200.

| Layers | Windows | K | H | A | G | R | Pooled K | K trio SD |
|---|---|---:|---:|---:|---:|---:|---:|---:|
|6|1–3|−.471|−.455|−.153|−.113|−.126|−.501|.088|
|6|1–7|−.126|−.061|+.042|+.050|+.046|−.169|.049|
|6|1–8|−.026|+.018|+.062|+.065|+.064|−.101|.044|
|6|5–7|+.028|+.253|+.145|+.145|+.137|−.107|.276|
|6|5–8|+.266|+.321|+.144|+.134|+.138|+.069|.140|
|8|1–3|−.501|−.480|−.217|−.162|−.174|−.480|.119|
|8|1–7|−.148|−.103|−.002|+.008|+.004|−.206|.034|
|8|1–8|−.068|−.026|+.018|+.025|+.022|−.148|.035|
|8|5–7|+.162|+.279|+.114|+.112|+.104|+.086|.090|
|8|5–8|+.242|+.304|+.104|+.102|+.096|+.106|.087|

For six layers over W1–7 the mean slope splits as $0.0425-0.1030-0.0652=-0.1257$, the A, H/A and K/H contributions. In the 18-cloud pool H/A fell from .562 to .268 and K/H from .869 to .329 between W1 and W7. Removing one whole cloud at a time gave pooled K slopes from −.197 to −.048 over W5–7 and +.024 to +.106 over W5–8. These are sensitivity ranges. They are not independent confidence intervals. Every primary W7 cloud-bin contained at least 41 elements, W8 at least six. R still rose at fixed radius 1 over W5–7 (+.129 and +.100), while the pooled K slopes there were −.140 and −.176.

Changing the upper tip from 3000 to 4200 increases W7 sample count from 2972 to 8816 on the same 18 clouds. The common events and their entire causal past are unchanged. The measured aperture effect does not identify a change of the evolution. Across the two full forecast settings there were no unavailable official cloud-bins in the fit. The other masks and settings had 13 unavailable cloud-bin entries including reused nested data. None of the raw fitted elements was exactly zero in binary64. See [coverage](coverage.csv), [all fits](slopes.csv), [trios](trios.csv) and [figure](signals.pdf).

## Source, noise and kernel controls

All entries give K / R log slopes. The primary comparison holds points, geometry and duration fixed. At .03 and 4200 across W1–8 it gives

| Source and edges | Six | Eight |
|---|---:|---:|
| Prescribed layer, counts | −.026 / +.064 | −.068 / +.022 |
| Shorter layer, counts | −.022 / +.082 | −.052 / +.044 |
| Unit point, counts | +.077 / +.140 | +.014 / +.105 |
| Prescribed layer, released grid | −.071 / +.041 | −.095 / +.009 |
| Prescribed layer, analytic volume | −.118 / +.036 | −.140 / +.002 |

The .7 cut changes support and mass. The point prescribes only the tip. Neither is an equal-energy approximation. At W7 the count-to-smooth ratios of pooled element RMS were 1.778 and 1.651, with normalised inner products .550 and .590. The grid-to-smooth ratios were 1.030 and 1.060. [Same-element products](paired.csv) isolate the weight change. The count field and the smooth field have correlated noise, so subtracting their variances does not isolate an independent noise source.

At matched volume 3000 the **six-layer K fit** gives the following. W7 is the terminal window. Some samples are exact restrictions of larger diamonds, not additional replicates.

| Noise | Clouds | W1–7 | W1–6 | R over W1–7 |
|---|---:|---:|---:|---:|
| .03 |18|−.060|−.137|+.046|
| .04 |6|+.044|−.067|+.104|
| .05 |6|+.104|−.025|+.137|
| .10 |6|+.443|+.329|+.308|

The apparent sign change moves when the observation stops one window earlier. At .05 and 6000 the nine-window K slopes were +.136 and +.082, falling to +.030 and −.004 without W9. There are only two trios in each nonprimary six-run control. At .025 and 1500 the five-window K slopes were −.222 and −.321, at .01 and 500 the single trio gave −.208 and −.112 across three windows. These different durations do not estimate a common noise law.

**Prediction error on later windows.** For six-layer counts train on W4–6. At .03 the mean absolute log errors over W7–8 for exponential, power and constant-last extrapolations were .049, .099 and .266 for R but .815, .818 and .872 for K. Without W8 the last-value K forecast wins (.569 against .652 for exponential). At .05 the corresponding W7–9 triples were .057, .199, .578 and .534, .651, .856. Again the last-value K forecast wins when dropping W9. See [all held-out errors](errors.csv). A short extrapolation does not establish an asymptotic law.

## A numerical control with its own growing mode

The published volume code rounds each volume to the midpoint of a cell of width .01 before evaluating the polynomial and cuts off at 60. The [interval calculation](TABLE.md) and [independent quadrature](mode_replay.py) give positive-real-part zeros near $.342855+.387406i$ and $.307839+.344833i$ in the averaged table problem. This breaks the intended infrared moment even when the input coefficients are exact. Kaneko already warned of coefficient sensitivity. The problem here is the subsequent lookup. These are not poles of the count average or the smooth law. There is no evidence that these particular poles dominate the observed duration. Evaluate the exponential times the polynomial by Horner at the actual volume, keep the same points and report both controls.

The [finite moment model](FINITE.md) explains why a decaying mean can coexist with increasing RMS in the smooth experiment. It includes repeated emission and a controlled initial-layer approximation. It does not assume two fitted exponentials. The older sampler, failed short spectral cutoff and coarse Bessel miss are documented in FINITE and AUDIT. The [benchmark replay](table8.txt) recovers all five Table 8 rows to printed precision with seed 18 for 1000 at .03. The alternate script using seed 14 instead gives −.128 and −.158 there. Only seed 16 was provided as raw data.

## Scope, cost and next decision

The 45 distinct seeds generated 4,377,137 events with 18 fields per event. One concurrent driver redundantly completed seed 1329016. The archive was byte-identical (SHA-256 db5833da7a2151163a7e33713aaab9f20ba341143129509770c39a7001ee4a31) and counted once. An independent dense inversion also checked the first 256 events in all 18 primary runs. Numbers of elements do not set the statistical sample size. At fixed noise the volume and expected event count grow as duration to the fourth power. The lower delay scale $L\log L$ would cost order $L^6\log^4 L$ events and bit storage quadratic in the event count in this implementation. In physical units $\epsilon=(\ell/\ell_k)^4$, one time unit is $\ell_k/c_{\rm light}$ and fields are relative to the specified input. No physical energy budget or observed length scale follows from this scalar recurrence.

**D256.** Compare the original and radius-one apertures on 40 new independent trios at each of .03 and .05, with paired 3000 and 6000 horizons. Specify the duration, signs and a minimum sustained rise before generation. For a single prespecified sign test, 26 of 40 successes give a one-sided tail below .05 against even odds. Power is about .946 if the true probability is .75. Multiple settings need a declared primary contrast or adjustment. A mathematical target is an upper recovery scale or a counterexample to a sharp time. The distinction between local rise and threshold crossing must survive both.

Andrew Ward set the question and requested the forward tests. OpenAI Codex agents conducted the derivations, literature comparison, programming, experiments and internal reviews. There is no external validation or claim of priority.
