# Locked claims

Written on 26 December 2026, after the 41 tests on the open half and **before** the hidden half was opened. Each claim is run once, with `scripts/locked.py`. All are one-sided, because the open half fixed the direction.

The split: a burst, shower or source goes in the open half if the first byte of sha256("20261226:" + its name) is even. All bursts from one repeating source stay together. Auger showers use `sdid`, Fermi sources `Source_Name`, gamma-ray bursts `name`, IceCube events "IC" plus the date to 8 decimals.

| Lock | Test | Exact claim about the hidden half | Statistic | Open-half p |
|---|---|---|---|---|
| L1 | F01 | Blazars nearer the ecliptic (the Sun's yearly path) look **more** variable | Rank correlation between distance from the ecliptic and the catalogue's `Variability_Index`, after removing its trends with source significance and spectral index, is **below zero** | 0.003 |
| L2 | A11 | Auger showers landing towards the direction 24 degrees south of east of the array centre have **higher** energy | First harmonic of log energy around the array centre, projected on phase -24.0 degrees, is **above zero** | 0.045 |
| L3 | C03 | Fast radio burst excess dispersions pile up at a fixed place in a 187.5 pc/cm3 cycle | First harmonic projected on phase -117.6 degrees is **above zero** | 0.076 |
| L4 | G04 | Gamma-ray bursts last **longer** towards RA 239.0, Dec -8.5 | Dipole in log T90 projected on that direction is **above zero** | 0.078 |

A pass is p under 0.05 in the hidden half. With four locks, about one in five sets would give a false pass, so the corrected p is given too. L1 is the only one that stood out in the open half. L2 to L4 are the next in line and are most likely chance.

**Not locked: N02.** The northern neutrino rate follows the solar day (p < 0.001). But the southern events, which are mostly cosmic-ray muons, do the same thing at nearly the same hour, and the difference between them is nothing special (N05, p = 0.87). That is the detector's uneven live time. The null in N02 was wrong, not the sky.
