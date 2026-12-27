# What the sign changes in Kaneko’s fitted rate

**Numerical diagnostic.** A limiting rate for the magnitude of a signed point response does not, by itself, explain the decay of Kaneko’s signal. In the six-layer count run, moving the absolute value inside the bin median changes the seven-window slope from −0.082 to +0.059. The same change takes the eight-layer fit from −0.118 to approximately zero. This comparison holds the tube, elements, bins, averaging and time windows fixed.

The data are S. Kaneko’s [published run](https://doi.org/10.5281/zenodo.23091783), `paper_code.zip`, `data/win/retard_3000_0.03_16.npz`, ε = 0.03, nₖ = 3000, three sprinklings. To reproduce, run `python -I comparison.py PATH_TO_NPZ` with NumPy installed. The script checks the file digest before reading the object arrays.

## Matched fits

In each 0.2-wide time bin of the central tube, form three statistics across the three sprinklings, then take each statistic’s RMS over bins in the same 1.25-wide window.

- **K** averages the signed bin medians (Kaneko).
- **H** averages the absolute values of those medians.
- **A** averages the bin medians of the absolute field.

For comparison, **G** and **R** use individual elements within the exact window edges. G is the geometric mean of |φ|, R the RMS. For each of these two columns the table averages the slopes fitted separately to each sprinkling. No fitted element had zero field. All entries are slopes of log amplitude against window centre, per nonlocality length. Windows 1–7 span times 2.5 to 11.25, windows 4–6 span 6.25 to 10 and exclude the sparsely sampled final window.

| Weights | Layers | Windows | K | H | A | G | R |
|---|---:|---:|---:|---:|---:|---:|---:|
| Counts | 6 | 1–7 | −0.0818 | −0.0212 | +0.0592 | +0.0541 | +0.0515 |
| Counts | 8 | 1–7 | −0.1179 | −0.0853 | +0.0024 | +0.0068 | +0.0054 |
| Counts | 6 | 4–7 | +0.2243 | +0.3628 | +0.1530 | +0.1231 | +0.1237 |
| Counts | 8 | 4–7 | +0.1597 | +0.2409 | +0.0943 | +0.0770 | +0.0815 |
| Counts | 6 | 4–6 | +0.0990 | +0.1903 | +0.1306 | +0.1046 | +0.1073 |
| Counts | 8 | 4–6 | −0.0041 | +0.0562 | +0.0614 | +0.0543 | +0.0642 |
| Volumes | 6 | 1–7 | −0.2073 | −0.1032 | +0.0130 | +0.0238 | +0.0242 |
| Volumes | 8 | 1–7 | −0.1269 | −0.1232 | −0.0383 | −0.0004 | −0.0105 |
| Volumes | 6 | 4–7 | −0.3545 | −0.0795 | +0.0956 | +0.0683 | +0.0783 |
| Volumes | 8 | 4–7 | −0.0852 | −0.0755 | +0.0421 | +0.0466 | +0.0490 |
| Volumes | 6 | 4–6 | −0.3047 | −0.2265 | +0.0794 | +0.0604 | +0.0681 |
| Volumes | 8 | 4–6 | −0.0973 | −0.0929 | +0.0366 | +0.0351 | +0.0346 |

Because log slopes add, the slope for K equals the slope for A plus the slopes for H/A and K/H. In the six-layer count run over all seven windows this gives +0.0592 − 0.0804 − 0.0606 = −0.0818. The first reduction measures how mixed signs affect the median within bins. The second measures cancellation of signed medians across sprinklings. These are exact descriptive ratios for this data reduction. They cannot identify which microscopic mechanism produced the signs.

**Checks and limits.** A separate calculation using sorted medians and explicit element selection reproduced the binned amplitudes. Direct polynomial fits reproduced the element slopes. The archive contains early-layer fields at correlated elements with different positions and times. It lacks repeated fixed-endpoint point-source responses. The fitted G measures average log magnitude within a window, whereas Theorem 13 concerns log magnitude divided by proper time in probability. That limit alone gives neither convergence of unregularised log expectations nor a signed spatial median. The late rise persists for G in each sprinkling even without the last window, but this one run cannot establish a limiting exponent, distinguish exponential from power growth or locate an onset. No specialist has checked this analysis.
