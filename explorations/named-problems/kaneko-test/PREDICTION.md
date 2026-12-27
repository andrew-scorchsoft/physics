# Prediction for Kaneko's single-sprinkling runs, written before opening his rate table

**What we had seen when writing this.** The setup text, kernels, table headers and row labels (ε, n_k) of zenodo.23091783. His table values and figure were not opened. We already knew, from the task or from stray sentences:
- growth for ε ≥ 0.1, decay over his window for ε ≤ 0.03, a rate roughly linear in ε, an onset near 0.03 to 0.05
- the K=7 rate at ε = 0.1 (0.26, 0.29, 0.23 at three sizes)
- the first row of his figure data (one time bin at ε = 0.03)
- that his true-volume runs grow "much" more slowly, but not the number

So the signs are not blind. The other sizes are.

## Set-up as we read it

- Kernels: f(V) = e^{-V} Σ a_k V^k/k!, local term −F0. All three pass M1 = M3 = M5 = 0 exactly (`kernels.py`). F0 = 1 (Benincasa–Dowker), 0.99254 (K=5), 1.19921 (K=7). The K=5 and K=7 averages have no growing mode by our own count.
- Lengths and times are in nonlocality lengths ℓ_k. Diamond of n_k = 1000 or 3000 nonlocality volumes, so n_k/ε elements and total height 9.35 or 12.30.
- φ = 1 on "an initial layer of height 1", which we take as t < 1 above the bottom tip. Bφ = 0 above it.
- Signal: median over a central tube per time bin, then its rms in windows of 1.25, then a log-linear fit.
- **Not stated, so guessed:** tube radius (1.5), bin (0.125), fit range (window centres 3.1 to 8.1 or 10.6). We could not get his code: Zenodo refused our network.

## Theorem B rates (volume-only model, any observable, t → ∞), per ℓ_k (`rates.py`)

| ε | K=5 exact root | K=5 1.259√ε | K=7 exact root | K=7 1.040√ε |
| --- | --- | --- | --- | --- |
| 0.3 | 0.520 | 0.690 | 0.452 | 0.570 |
| 0.1 | 0.334 | 0.398 | 0.287 | 0.329 |
| 0.03 | 0.198 | 0.218 | 0.168 | 0.180 |
| 0.01 | 0.120 | 0.126 | 0.100 | 0.104 |

These are not what he should measure. His window is too short.

## Finite-time prediction in his set-up (`curve.py`, `curve.out`), nothing fitted

- The mean decays at about 0.25 per ℓ_k over his window. The noise starts small and grows.
- Averaging over the tube cuts the noise by 3 to 6 but not the mean, so the tube signal shows the mean for longer than single elements do.

| Kernel, ε, n_k | Volume-only: slope of tube signal | Volume-only: slope of single-element rms | Noise passes mean: single element / tube | Tube signal lowest near | **Full operator, tube slope (rough)** |
| --- | --- | --- | --- | --- | --- |
| K=5, 0.3, 3000 | +0.38 | +0.39 | 1.7 / 2.0 | 3 | **+0.88 ± 0.2** |
| K=5, 0.1, 3000 | +0.14 | +0.19 | 2.9 / 2.2 | 4.4 | **+0.32 ± 0.1** |
| K=5, 0.03, 3000 | −0.13 | +0.02 | 4.2 / 8.7 | 9.4 | **−0.09 ± 0.06** |
| K=5, 0.03, 1000 | −0.19 | −0.03 | 4.2 / 8.7 | past the end | **−0.16 ± 0.06** |
| K=5, 0.01, 1000 | −0.24 | −0.16 | 6.7 / after 12.3 | past the end | **−0.24 ± 0.04** |
| K=7, 0.3, 3000 | +0.31 | +0.32 | 1.7 / 2.1 | 3 | **+0.74 ± 0.2** |
| K=7, 0.1, 3000 | +0.09 | +0.14 | 3.0 / 2.3 | 4.4 | **+0.24 ± 0.1** |
| K=7, 0.03, 3000 | −0.16 | −0.01 | 4.4 / 8.7 | 9.4 | **−0.12 ± 0.06** |
| K=7, 0.03, 1000 | −0.21 | −0.07 | 4.4 / 8.7 | past the end | **−0.18 ± 0.06** |
| K=7, 0.01, 1000 | −0.25 | −0.19 | 6.4 / 12.3 | past the end | **−0.25 ± 0.04** |

- The last column is not a theorem. It multiplies the noise by exp((c−1)·σ·(t−1)), with c = 1.95, 1.5, 1.2, 1.0 at ε = 0.3, 0.1, 0.03, 0.01. Those ratios were measured earlier for a different kernel (`q0031/solve`). The errors are guesses covering c, tube size and few sprinklings.
- For his true-volume runs the volume-only columns apply directly, with no such factor.
- Benincasa–Dowker: its mean grows, with slope about 0.20 over his window (the 0.376 mode minus the spreading of a small source).

## What this says before looking

1. An apparent onset between ε = 0.03 and 0.1 is expected, with no real threshold. It's where noise overtakes the decaying mean inside the window.
2. The onset should move to smaller ε as n_k rises.
3. At ε = 0.03 single elements should be flat or rising by the end of his n_k = 3000 window, while the tube median still falls.

**What would count against us:** a true-volume rate far above the volume-only columns, a full-operator rate well below them at ε ≥ 0.1, or an onset that doesn't move with size.

## Added at 01:01 UTC, 27 December 2026, still before opening his table: our own runs of his set-up

Our solver (`layer.c`, `sim.py`, `sim.out`), same guesses for the tube and fit. Slope of the median-tube signal over window centres 3.1 to the end. ± is the spread over sprinklings, not the error of the mean.

| ε, n_k (sprinklings) | K=5 count | K=5 volume | K=7 count | K=7 volume | BD count |
| --- | --- | --- | --- | --- | --- |
| 0.3, 3000 (8) | 0.84 ± 0.04 | 0.42 ± 0.04 | 0.71 ± 0.04 | 0.34 ± 0.05 | 0.81 ± 0.05 |
| 0.1, 3000 (6) | 0.30 ± 0.07 | 0.21 ± 0.06 | 0.24 ± 0.07 | 0.14 ± 0.06 | 0.35 ± 0.06 |
| 0.1, 1000 (8) | 0.34 ± 0.09 | 0.17 ± 0.08 | 0.27 ± 0.09 | 0.12 ± 0.07 | 0.40 ± 0.12 |
| 0.03, 3000 (1) | −0.06 | −0.17 | −0.14 | −0.18 | 0.23 |
| 0.03, 1000 (6) | −0.06 ± 0.05 | −0.13 ± 0.05 | −0.10 ± 0.05 | −0.19 ± 0.06 | 0.21 ± 0.03 |

Single-element rms at ε = 0.03, n_k = 3000, last four windows: K=5 +0.11, K=7 +0.07 (count weights, one sprinkling). So we predict the field is already growing where the tube median still falls.
