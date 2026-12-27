# Kaneko's simulations, with their own definitions

Kaneko (zenodo.23091783) stepped fields forward on random spacetimes and saw them grow at strong noise and fall at weak noise. Our theorem says that the mean square must grow at any strength in the end. We checked that the two fit. AI agents did this, on 27 December 2026. No specialist has checked it.

**This replaces `kaneko-test`.** That comparison guessed three of Kaneko's definitions, and guessed them wrongly.

**Kaneko's signal.** Take the median of the field over elements with r < 0.4·min(t, T − t) + 0.3, in time bins of 0.2. Average it over sprinklings, then take the rms in time windows and fit a rate. A median averaged over sprinklings hides most of the noise until it dominates. We also fitted the rms of single elements in the same tube, over the last four windows.

## In Kaneko's own data

One raw run is published: ε = 0.03, n_k = 3000, three sprinklings. `their_data.py` reads it, and `their_data.out` has the numbers.

| | 6 layers | 8 layers |
| --- | --- | --- |
| Signal, all windows (matches the paper) | −0.08 | −0.12 |
| Signal, last four windows | +0.22 | +0.16 |
| Signal, windows 4 to 6 (without the last) | +0.10 | −0.00 |
| Signal with true volumes, last four windows | −0.35 | −0.09 |
| Single elements, last four windows, each sprinkling | +0.11, +0.15, +0.11 | +0.06, +0.10, +0.08 |
| The same with true volumes for counts | +0.09, +0.07, +0.07 | +0.05, +0.05, +0.04 |

**A correction.** We first set the signal over all seven windows against single elements over the last four, and said one falls while the other rises. That wasn't fair: over the same four windows both rise. Andrew's review caught it on 27 December 2026. Kaneko's caption had already said the signal's last window is noisier because the region narrows, and `signal_windows.py` agrees: for 8 layers the signal's whole late rise comes from that window. Single elements still rise without it. With true volumes the signal does fall over the last four windows while single elements rise.

The rise in single elements is smaller without the last window, and over all seven windows it's about zero for 8 layers. So this is a hint from three sprinklings, not a proof. The proof is in the paper.

## In our own runs

`rerun.py` is separate code with the same definitions. Each error is the scatter of batches the size of Kaneko's. Rates are per nonlocality length. NUMERICAL.

| ε, n_k | Signal, 6 layers: ours, Kaneko | Signal, 8 layers: ours, Kaneko | Single elements, 6 and 8 layers |
| --- | --- | --- | --- |
| 0.3, 3000 | +0.96 ± 0.07, +0.91 | +0.82 ± 0.06, +0.78 | +0.86, +0.71 |
| 0.1, 3000 | +0.37 ± 0.04, +0.38 | +0.25 ± 0.05, +0.29 | +0.39, +0.32 |
| 0.03, 1000 | −0.17 ± 0.03, −0.24 | −0.18 ± 0.07, −0.30 | +0.05, +0.02 |
| 0.03, 3000 | +0.03 and −0.07 (two batches), −0.08 | −0.08 and −0.21 (two batches), −0.12 | +0.13, +0.09 (rising in all 6 sprinklings) |
| 0.01, 1000 | −0.22 (one batch), −0.20 | −0.26 (one batch), −0.22 | **−0.10, −0.14 (falling in all 3)** |

**What counts against us.** At ε = 0.01 single elements still fall. The theorem says the mean square must turn up later, for a compact source, but no run has shown it. [P15](../../../../PREDICTIONS.md) says when it should. At ε = 0.03 in the smaller region, single elements with volume weights fall slightly for 8 layers.

Our ε = 0.03 rates sit a little above Kaneko's in the smaller region, by one and a half to two errors. Kaneko's table gives no errors, so we don't read anything into it.
