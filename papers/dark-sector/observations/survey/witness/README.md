# Can a masked temperature map witness entanglement?

This audit tests a specific statistic proposed for sky maps and compares it to a controlled Bell experiment. Neither dataset measures the origin of dark matter or dark energy.

## WMAP audit

We used the nine-year foreground-reduced V-band temperature map and KQ85 temperature mask from NASA LAMBDA. We averaged the 64 nested children of each HEALPix pixel from Nside 512 to 64, retained mask values of at least 0.5, and evaluated signs at the nearest pixel. The synthetic signal is a single deterministic dipole of amplitude 3.355 mK at Galactic longitude 263.99°, latitude 48.26°. The V residual is the released temperature without this added signal. The public sources are the [NASA maps](https://lambda.gsfc.nasa.gov/product/wmap/dr5/maps_forered_band_r9_i_9yr_get.html), [NASA masks](https://lambda.gsfc.nasa.gov/product/wmap/dr5/masks_get.html) and [NASA mask documentation](https://lambda.gsfc.nasa.gov/product/wmap/dr5/masks_info.html).

Using the strongest WMAP angle set from Dale et al., the four coplanar vertices A, A′, B, B′ have position angles 0°, 90°, −133°, 135°, giving the pair separations 133°, 135°, 137°, 45°. For 2,097,152 uniform random rotations we estimated the four correlations with the fourth sign reversed. One estimate uses a separate acceptance mask for each pair. The other uses all four unmasked directions on the same rotation. We also repeated the calculation with the full sky. This is an independent sign-map control. Dale et al. additionally use uncertainty-based probabilities, pixel pair bins and their own sampling scheme. Their Table 2 reports 2.4262 for V, and their Appendix B reports an unmixed estimate of 2.4637 for Q. [Dale et al. (2025), sections 2–5 and Appendix B](https://arxiv.org/html/2502.13846v2).

| Field | Separate pair masks, abs(S) | Four directions unmasked, abs(S) | Full sky, abs(S) |
|---|---:|---:|---:|
| Released V residual | 0.01294 | 0.03489 | 0.04206 |
| Classical dipole alone | 2.48865 | 1.99999 | 1.99993 |
| Released V residual + dipole | 2.48549 | 1.99988 | 1.99149 |

The pair-mask integration standard error for the dipole is 0.00078. The error measures only the numerical integration over this fixed sky. The four pair counts were 1,186,084, 1,191,505, 1,195,219 and 1,197,253; 566,845 rotations passed all four. At each jointly observed rotation the CHSH sum is exactly +2 or −2. In an actual Bell experiment the four measurement choices need an appropriate shared ensemble; its incompatible outcomes cannot all be read on the same trial.

Let P_i(R) be the four densities of accepted rotations. Their common submeasure has mass w = integral(min_i P_i). Its CHSH contribution is bounded by 2w, while the four residual terms contribute at most 4(1−w) in absolute value. For binary sky masks, w equals the probability of passing all four divided by the largest pair-pass probability. These counts give w = 0.473455 and an exposure-dependent bound of about 3.05309, evaluated using sampled rotations. This applies a known overlap argument to the Galactic mask. [Larsson and Gill (2004)](https://doi.org/10.1209/epl/i2004-10124-7).

## Robustness checks

A separately implemented sampler drew independent point pairs in four 2°-wide bins (uniform in cosine within each bin, 1,048,576 pairs per bin). The angle set stayed fixed. We tested the Q band, KQ75 mask and two additional dipole axes chosen before this check. The table shows absolute values with Monte Carlo errors typically 0.002.

| Map or injected field | KQ85 | KQ75 | Full sky |
|---|---:|---:|---:|
| Q + published dipole | 2.489 | 2.641 | 1.987 |
| V + published dipole | 2.489 | 2.641 | 1.992 |
| Published dipole alone | 2.492 | 2.647 | 2.000 |
| Dipole aligned with Galactic pole | 2.968 | 3.310 | 2.001 |
| Dipole in Galactic plane, l=0° | 1.530 | 1.282 | 2.002 |

On the complete sphere a pure sign dipole has correlation 1−2α/π: two directions separated by α fall on opposite sides of a randomly rotated hemisphere with probability α/π. For these four exact angles the analytical absolute CHSH sum is two. The large separately masked values of the injected signal establish that this estimator can give an apparent excess with a completely classical sky. They do not establish which primordial fields were quantised. For practical limits on cosmological Bell observables, see [Martin and Vennin (2017)](https://doi.org/10.1103/PhysRevD.96.063501).

## Delft positive control

The officially deposited 2015 event-ready record has 4,746 candidate heralds. The authors' fixed herald windows, invalid-marker cuts and readout rule give 245 accepted trials. For independently chosen settings the local game-winning probability is at most 3/4, up to the documented random-generator bias. Our script counts 196 wins and gives S = 2.42250, conventional standard error 0.20383 and the authors' memory-robust binomial upper-tail bound 0.039175 after the random-generator correction. The trial counts for settings 00, 01, 10, 11 are 53, 79, 62, 51. The protocol and causal assumptions attach the number to laboratory electron spins. [Hensen et al. (2015)](https://doi.org/10.1038/nature15759) · [4TU original release](https://doi.org/10.4121/uuid:6e19e9b2-4a2d-40b5-8dd3-a660bf3c0a31).

## Local information geometry cannot establish entanglement across a chosen partition

For p=(1+s)/2, compare the coherent two-qubit vector sqrt(p)|00⟩+sqrt(1−p)|11⟩ with its separable Schmidt-basis dephasing. Rotating the A system identically produces the same two marginal families, including the qubit information metric and Berry curvature used in v10. Even the complete Schmidt-basis coincidence distribution agrees. For a separable state, the sum of the XX and ZZ expectations is at most one, by Cauchy–Schwarz for local Bloch vectors and convexity. The coherent state gives 1+sqrt(1−s²); its natural-log negativity is ln(1+sqrt(1−s²)). The dephased state attains one and has zero negativity. At s=0.647918, the two witness scores are 1.761710 and 1. This demonstrates what genuinely complementary cross-region measurements can add. In a field theory the regions or local detector algebras and the coupling to the claimed sector must first be specified. An unrelated quantised field can generate real entanglement too.

## Run

Run `python prepare_sky.py .` first to generate `wmap_nside64.npz`. It contains 49,152 double-precision temperature pixel averages per band (mK) and the mean child mask values for KQ85 and KQ75. Maps use NESTED Galactic coordinates. The FITS download URLs and SHA-256 checksums are in `prepare_sky.py`. The Delft script retrieves and verifies the 153 KB archival ZIP on first use. You can pass a downloaded copy as its sole argument. The JSON files contain every reported result.

```sh
python -m pip install numpy scipy astropy astropy-healpix
python prepare_sky.py .
python sky_audit.py
python sky_holdout.py
python state_witness.py
python delft.py
# Optional: rebuild the derived arrays from the four NASA FITS files.
python prepare_sky.py .
```

Tested with Python 3.12, NumPy 2.3.5, SciPy 1.17.0, Astropy 8.0.3 and astropy-healpix 2.0.1. The WMAP inputs total 96 MiB uncompressed. The derived arrays occupy about 613 KiB compressed.
