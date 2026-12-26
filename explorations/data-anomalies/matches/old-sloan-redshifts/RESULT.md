# Result: passed, but smaller than predicted, and one side check failed

Tested 26 December 2026 by an agent that had no part in the [prediction](PREDICTION.md). Status: NUMERICAL. Nobody has refereed this test yet. It's about a software fault, not new physics.

**DESI agrees that older Sloan redshifts read low for galaxies with old stars. The gap between old and young galaxies is +11.1 ± 0.7 km/s.** The prediction was +15.1 ± 5, and the pass range was +10 to +20.

| Rule, written beforehand | Found | Met? |
| --- | --- | --- |
| Between +10 and +20 km/s | +11.12 ± 0.66 | Yes, by 1.7 of its own errors |
| At least 5 errors above zero | 16.9 | Yes |
| At least 200 matches in each group | 1,518 old, 3,687 young | Yes, so the fallback file wasn't used |
| Planted 15 km/s comes back | +15.3 ± 0.6 | Yes |

**Don't read this as "the same number twice".** The first dataset gave 15.1 ± 0.4. The 4 km/s shortfall is about five times the combined random error. It passes because the prediction allowed 5 km/s for flaws in the other surveys' model spectra.

## Before the real run

- 10,797 galaxies matched, over 30 sky patches. With DESI's positions moved by an arcminute, only 3 matched by chance.
- With D4000 (our measure of stellar age) shuffled, the gap was +0.3 ± 0.6 km/s over 300 shuffles. The largest was 1.8.
- The real statistic was then computed once.

## Side checks, which don't decide the result

**It rises with stellar age: yes, but only just at the top.** The last step is smaller than its error.

| D4000 | DESI minus Sloan, km/s | MaNGA minus Sloan (first dataset) |
| --- | --- | --- |
| 1.0 to 1.4 | -0.5 ± 0.3 | -0.4 ± 0.3 |
| 1.4 to 1.6 | 0.0 ± 0.7 | +1.6 ± 0.4 |
| 1.6 to 1.8 | +6.0 ± 0.4 | +5.1 ± 0.3 |
| 1.8 to 1.9 | +9.9 ± 0.5 | +9.2 ± 0.3 |
| 1.9 to 2.1 | +10.6 ± 0.5 | +14.8 ± 0.3 |

**It rises with star speed: no.** This part of the explanation failed against DESI.

| Star speed, D4000 above 1.8 | DESI minus Sloan | Predicted, plus any constant |
| --- | --- | --- |
| 70 to 150 km/s | +10.9 ± 0.6 | 8.8 |
| 150 to 200 | +10.5 ± 0.5 | 11.0 |
| 200 to 250 | +9.2 ± 0.7 | 14.1 |
| 250 to 400 | +9.7 ± 1.7 | 20.6 |

## Could something ordinary do this?

The claim is itself an ordinary cause. So the question is whether it's Sloan's software or something else. We chose these checks after seeing the result, so treat them as clues. All of them are in `results/ordinary.csv`.

- **Brightness, distance, dust or exposure: no.** Allowing for all of them gives +11.7 ± 0.6. Splitting by redshift, signal, brightness, plate, sky or match distance gives +10.0 to +12.4. Medians give +10.3 ± 0.7. Some of these touch the lower edge, so the pass is thin on size, though not on whether the gap exists.
- **DESI's fault: unlikely to be most of it.** MaNGA, DESI and Sloan share 363 of these galaxies. For the old ones (D4000 1.8 to 2.1), DESI and MaNGA agree to 0.5 ± 0.7 km/s, and both sit about 12 above Sloan.
- **Sloan's instrument: unlikely.** Glowing gas in the *same Sloan spectra* also says the catalogue redshift is low. The gas offset rises from +0.2 for young galaxies to +7.8 ± 0.3 km/s for old ones, across every old Sloan spectrum with clear gas. A fault in the wavelength scale should move gas and stars together. But gas can really move differently from stars, and few old galaxies have any, so this isn't clean.
- **Shared model spectra: we found no sign of it.** The [paper on DESI's software](https://arxiv.org/abs/2611.23636) (section 3.1.1 and Appendix A) says its galaxy models are built from theoretical spectra, not from Sloan's.
- **Radio speeds: no help.** Too few of these galaxies have both, and none of the useful ones are old.

**The star-speed puzzle.** The gas offset does grow with star speed, from +5.8 ± 0.2 to +14.8 ± 2.0 km/s, as MaNGA's did. So DESI may have a smaller fault of its own for the fastest-moving stars. That's a guess, not a finding: only 27 of the shared galaxies have fast stars, and there MaNGA sits 5.8 ± 2.7 above DESI.

## What it does and doesn't show

- It supports a fault of roughly 10 to 15 km/s in the older Sloan redshifts of old galaxies. A model-spectrum fault is the best fit we have, but we haven't opened Sloan's model spectra to find it.
- It isn't independent. The accused Sloan redshifts are in both comparisons, and MaNGA used Sloan's telescope.
- The warning still stands. DESI's [sample paper](https://arxiv.org/abs/2411.12020) (section 9) finds Sloan slightly *higher* than DESI, by 1 to 4 km/s, using mostly newer spectra. We didn't test newer spectra, so don't apply this result to them.
- **What would change our mind:** refitting the old Sloan spectra with different model spectra and still finding the gap, or radio redshifts of several hundred old galaxies siding with Sloan.
- **Already known?** Two more web searches on 26 December 2026 found no earlier DESI-against-old-Sloan comparison split by stellar age. That's a short search.

## Sources

All fetched 26 December 2026. Sums are the first 16 characters of SHA-256.

| Data | Where | Made by, and how to cite | Terms |
| --- | --- | --- | --- |
| DESI Data Release 1, "iron" version, `zpix-sv3-bright.fits`, file dated 10 July 2026, sum 85e292b857d6c307 (matches DESI's own list) | [Catalogue folder](https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1/) | DESI Collaboration 2025, [arXiv:2503.14745](https://arxiv.org/abs/2503.14745) | CC BY 4.0, with [DESI's acknowledgement](https://data.desi.lbl.gov/doc/acknowledgements/) |
| Old Sloan redshifts (reduction 26), 563,979 galaxies on plates up to 3100. Sums s1 to s7: 5bbbfef99ff343fa, ae9428c93e168c80, 6c11060227bdc289, a1471d9787576127, b065d5326a38461a, 3376461f85acbe7c, 77baa1c959f3fd9a | [SkyServer DR18](https://skyserver.sdss.org/dr18/), query in `scripts/fetch.sh` | SDSS Collaboration, Almeida et al. 2023 | Public, with the SDSS acknowledgement |
| D4000 and gas lines (`galSpecIndx`, `galSpecLine`) | Same query | MPA-JHU group: [Brinchmann, Kauffmann, Tremonti and others](https://www.sdss4.org/dr17/spectro/galaxy_mpajhu/) | Same |
| MaNGA and ALFALFA | Already fetched, see [galaxies sources](../../galaxies/SOURCES.md) | Listed there | Listed there |

## Rerun

Set `DATA` to an empty folder and `GALDATA` as in the galaxies folder. From `scripts/`, run `fetch.sh`, `check.py`, `real.py` and `ordinary.py`. It takes about five minutes. Errors come from resampling sky patches; the MaNGA, gas and radio checks use simple errors.
