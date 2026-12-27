# Our noise-growth theory against Kaneko's simulations

**Verdict: the theory passes, but the √ε law itself isn't tested.** We predicted their ten growth and decay rates from their setup alone, and eight fall inside our stated errors. The apparent threshold near ε = 0.03 to 0.05 comes from their window and their averaging. In our runs, single elements grow below it. But their rates do rise faster than √ε, and so do ours.

**Corrected on 27 December 2026.** Over the last four windows Kaneko's median signal rises too, with count weights. So the contrast drawn here compares different windows. See [kaneko-definitions](../final-checks/kaneko-definitions/README.md).

> **Corrected, 27 December 2026.** Kaneko's code turned out to be open after all, and three of our guesses about it were wrong: the tube, the time bin and the order of averaging. So the comparison below isn't like for like, and the paper doesn't use it. [The rerun with their definitions is here](../final-checks/kaneko-definitions/README.md). Claim 3 now also holds in their own published data.

Source: Kaneko, [zenodo.23091783](https://doi.org/10.5281/zenodo.23091783) (2 October 2026, not peer reviewed), section 6. Nobody but the author of this report has checked it, and no specialist has.

| # | Claim | Label |
| --- | --- | --- |
| 1 | A finite-time theory with nothing fitted reproduces our true-volume runs of their setup to about 15% in amplitude | NUMERICAL |
| 2 | With a noise boost measured earlier on a different kernel, it gives their count-weight rates | NUMERICAL, 8 of 10 inside the stated error |
| 3 | At ε = 0.03 the field of single elements grows inside their own window, for both of their stable kernels | NUMERICAL, 3 sprinklings, all three agree |
| 4 | "Onset near 0.05, lower for larger regions" is a window effect, not a threshold | NUMERICAL. In mean square, PROVED that no threshold exists for a point start (Theorem A) |
| 5 | The rate goes as √ε for the full operator | Still CONJECTURE. PROVED only as a lower bound as ε → 0. Their data can't test it |

## The comparison

Rates per nonlocality length ℓ_k. We wrote the prediction column before opening their table ([`PREDICTION.md`](PREDICTION.md)). We already knew the signs, the rough onset and their K=7 value at ε = 0.1, so those aren't blind.

| ε, n_k | Kernel | **Kaneko** | **Predicted** | Our own runs, same kind of signal | Theorem B rate as t → ∞ (volume-only) |
| --- | --- | --- | --- | --- | --- |
| 0.3, 3000 | K=5 | +0.91 | +0.88 ± 0.2 | +0.84 ± 0.02 | 0.52 |
| | K=7 | +0.78 | +0.74 ± 0.2 | +0.71 ± 0.02 | 0.45 |
| 0.1, 3000 | K=5 | +0.38 | +0.32 ± 0.1 | +0.30 ± 0.03 | 0.33 |
| | K=7 | +0.29 | +0.24 ± 0.1 | +0.24 ± 0.03 | 0.29 |
| 0.03, 3000 | K=5 | −0.08 | −0.09 ± 0.06 | −0.02 ± 0.05 | 0.20 |
| | K=7 | −0.12 | −0.12 ± 0.06 | −0.06 ± 0.05 | 0.17 |
| 0.03, 1000 | K=5 | −0.24 | −0.16 ± 0.06 (**miss**) | −0.05 ± 0.02 | 0.20 |
| | K=7 | −0.30 | −0.18 ± 0.06 (**miss**) | −0.10 ± 0.02 | 0.17 |
| 0.01, 1000 | K=5 | −0.20 | −0.24 ± 0.04 | −0.21 ± 0.01 | 0.12 |
| | K=7 | −0.22 | −0.25 ± 0.04 | −0.27 ± 0.01 | 0.10 |

- Errors on our runs are standard errors over 8, 6, 3, 6 and 2 sprinklings. They leave out the choice of tube and fit range, which matters more.
- **The two misses** are both at ε = 0.03 in the smaller region, where the fit has only five windows. Starting the fit one window earlier moves our runs to −0.17 and −0.24. So the definition could explain it, but we found that afterwards and can't confirm it.
- **True-volume weights:** they say the rates are at most 0.12 at ε = 0.1. Theory gives 0.14 (K=5) and 0.09 (K=7) at n_k = 3000. Our runs give 0.21 ± 0.03 and 0.14 ± 0.02, or 0.12 and 0.05 if the fit starts one window earlier. That's a mild tension, again within what the fit range can do.
- **Larger region:** at ε = 0.1 and n_k = 10⁴ they have 0.23 for K=7. We get 0.26 from one sprinkling.
- **Benincasa–Dowker:** their 0.40 is a late-window rate. A line through all of their own figure data gives 0.245. We get 0.22.

## Which law fits, √ε or linear with an onset?

Neither, taken at face value.

- **There's no onset.** Their signal is a median over a central tube. That cuts the noise by 2 to 8 but leaves the late mean almost alone, and the mean falls at about 0.25 per ℓ_k. The signal turns up only when the noise overtakes it.
- **Our prediction crosses zero in the right place.** Interpolating it for K=5 gives an onset at ε ≈ 0.05 for n_k = 1000 and ≈ 0.04 for 3000. They find ≈ 0.05 and 0.03 to 0.05. (We did this interpolation after looking, from numbers fixed before.)
- **Plain √ε fails between 0.1 and 0.3.** It predicts a ratio of 1.7. They find 2.4 (K=5) and 2.7 (K=7), and we find 2.8 and 3.0. Randomness in the counts adds noise that dies away faster than √ε. So "roughly linear" is a fair description of that range.
- **Late single-element rates** in our runs are 0.12, 0.37 and 0.86 at ε = 0.03, 0.1 and 0.3 (K=5). That's a power of about 0.8 to 0.9, with no threshold.
- √ε should only take over at much smaller ε, which nobody has simulated for the full operator.

## Is their window long enough at ε ≤ 0.03?

Long enough for single elements at ε = 0.03. Not for their median signal, and not at ε = 0.01. These come from the volume-only theory carried to t = 26 (`long.py`):

| | Noise passes mean, element / tube | Lowest point, element / tube | Region needed before the fitted slope turns positive, element / tube |
| --- | --- | --- | --- |
| K=5, ε = 0.03 | 4.2 / 8.7 | 5.6 / 9.4 | n_k ≈ 3,000 / 20,000 |
| K=7, ε = 0.03 | 4.4 / 8.7 | 6.9 / 9.4 | n_k ≈ 4,000 / 32,000 |
| K=5, ε = 0.01 | 6.7 / after 12.3 | 9.4 / 15.6 | n_k ≈ 25,000 / over 70,000 |
| K=7, ε = 0.01 | 6.4 / 12.3 | 10.6 / 15.6 | n_k ≈ 49,000 / over 70,000 |

Count noise shortens these times. Their regions end at t = 9.35 and 12.30.

**The definition matters a lot.** At ε = 0.03 and n_k = 3000, over the last four windows of our three sprinklings:

| | Single-element rms | Typical element (median of the size of φ) |
| --- | --- | --- |
| K=5 | **+0.12 ± 0.01** | +0.13 |
| K=7 | **+0.09 ± 0.02** | +0.10 |

- So growth isn't due to rare spikes. True-volume weights also grow there, at 0.09 and 0.07.
- They put the rise in their last window down to fewer elements per bin. That does make a median noisier, but it isn't the whole story. Single-element rms doesn't depend on how many elements share a bin, and it rises from t ≈ 6. The theory has no narrowing region in it and rises too.

## What they claim about the mechanism

All from section 6, "Retarded evolution on sprinkled causal sets", for regions up to n_k = 10⁴:

- The weaker growth with true-volume weights "points to the fluctuations of the interval counts as the main contributor".
- "The comparison does not identify the mechanism."
- "The growth may combine residual modes of the averaged operator, amplification by the random weights, and transients of the finite region and the initial layer; we have not separated these contributions."
- "Whether the decay persists over longer times and larger regions is not settled by these simulations."
- Open problem 4 (section 7) asks for that separation, and for the rate as a function of ε, the region size and the onset.

Kaneko saw the growth first, and they're careful about scope. We agree that counts are the main contributor at ε ≥ 0.1. Their sentence that stability "is therefore reflected on sprinkled causal sets" for ε ≲ 0.03 to 0.05 is limited to their sizes and windows. Even there it holds for the tube median, not for single elements at ε = 0.03.

## What ours adds

- **Separation.** Noise is enough on its own. Leftover modes aren't needed, because both averages are stable. Region edges aren't either, because the solution at a point uses only elements between it and the start.
- **Position noise alone also gives growth.** Counts make it faster, but removing them doesn't stop it.
- **Persistence.** Theorem A (PROVED, checked by AI only) says the mean square from a point start grows exponentially at every ε > 0. So the decay can't last in mean square.
- **Rate and onset.** A finite-time curve with nothing fitted in the volume-only model, and a lower bound of 1.259√ε (K=5) and 1.040√ε (K=7) as ε → 0.

**Limits:**

- Theorem B needs a stable average. For their kernels that is NUMERICAL (their count and ours agree).
- Their start, φ = 1 on a layer, isn't literally the point start of Theorem A. The extension to smooth sources was corrected after its referee, and nobody has re-read it.
- The theorems are about the mean over sprinklings. That typical elements grow too is NUMERICAL.
- The full-operator prediction isn't a theorem. It uses noise ratios (1.95, 1.5, 1.2, 1.0) from another kernel.

## What we couldn't check

- **Their code.** Zenodo returned 403 for our network, so we worked from the paper alone. Tube radius, bin width, fit range and the exact shape of the "initial layer of height 1" are our guesses (1.5, 0.125, windows from 3.1 on, and t < 1).
- **Their amplitudes.** At ε = 0.03 ours sit within about a factor of 2 to 3 of their figure data, and no single tube radius matches every window. So our setup isn't identical to their.
- **The prediction's date.** The formula predictions are in commit 868234f (00:55 UTC, 27 December 2026), before we opened their table at about 01:02. The version with our own runs added was written at 01:01 but only committed at 01:09. No record outside this session shows when the table was opened, and the paper was already public.

**What would change our mind:** single-element rms at ε = 0.03 falling again in larger regions, or a full-operator rate below 1.26√ε at small ε over a long enough time.

## Files

| File | What it does |
| --- | --- |
| `kernels.py` | Their kernels, with M1 = M3 = M5 = 0 checked exactly |
| `rates.py`, `rates.out` | Theorem B rates, with the Green function checked against time stepping |
| `curve.py`, `curve.out`, `long.py`, `long.out` | Finite-time theory in their setup |
| `layer.c`, `sim.py`, `sim.out`, `sim2.out`, `sim3.out` | Our own runs |
| `sens.py`, `sens.out` | After looking: effect of tube, bin and fit range |
