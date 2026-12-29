# P58 tested: the limits hold, the Mars forecast fails

D259 · 29 December 2026 · Claude Code agent, independent tester. Forecast: [FREEZE.md](FREEZE.md), commit `1337d204`, scored with its frozen numbers. Code: [`test58_modes.py`](test58_modes.py). `tide_control.py` was not opened.

| Item | Verdict |
|---|---|
| Moon, 918 to 1070 s | **PASS** on the three tabulated models we could open (not a blind item) |
| Mars, 2280 to 2730 s | **FAIL**: some published models miss on each side |
| $n=1.5$: $1/\langle\omega^{-2}\rangle=2.1420$ | **PASS**: 2.141977 |
| $n=3$: 7.826 | **PASS**: 7.826397 |
| $n=1.5$ fundamental at or below 2.1420 | **PASS**: 2.11938 |

The Mars miss does not refute the inequality. It refutes the forecast that published models would all sit in the range.

## Published $_0S_2$ values: every one found

**Moon**

| Source, opened | Interior | Period | In range |
|---|---|---:|---|
| arXiv 2312.11665, Table I | Three models from its ref. 23 (Garcia et al. 2019) | 1.020, 1.050, 1.047 mHz: 980, 952, 955 s | yes, all |
| arXiv 2509.15452, sec. 2 | Apollo-based model, MINEOS | "near 1 mHz", about 1000 s | yes, but rounded |

**Mars**

| Source, opened | Interior | Period | In range |
|---|---|---:|---|
| Kemper et al. 2022, GJI 229, 915, Table 2 | Stähler et al. 2021 elastic model, fluid core | 2742.1 s | **no**, 12 s (0.4%) too long |
| Zheng, Nimmo and Lay 2015, accepted text, lines 250–253 | Liquid core, 1650 km, low-velocity zone | 2260 s | **no**, 20 s too short |
| same | without that zone | 2267 s | **no**, 13 s too short |
| NASA report (NTRS 19920005731), citing Okal and Anderson 1978 | liquid core | 2100 ± 200 s | **no**, except its top edge |
| same | solid core | about 1350 s | no, but no fluid core |
| arXiv 1906.11082, Fig. 14 | Khan et al. 2016 model, non-rotating | 0.402 mHz, about 2486 s (read off the plot) | yes |
| Brennan et al. 2020 preprint, Fig. 9a | Four core sulphur contents | about 2350 to 2530 s (read off, ± 40 s) | yes |

**Not opened, so not scored.** Gudkova and Raevskii 2013 (Moon; abstract only), Khan and Mosegaard 2001 (abstract only), Bolt and Derr 1969, Gudkova and Zharkov 2004, Okal and Anderson 1978 itself, and Lognonné et al. 2023. A search excerpt of Van Hoolst et al. 2000 gives 30 to 40 minutes for Mars as the core grows. That would add more misses below 2280 s. An excerpt giving 53.5 minutes for a "Moon" paper compares itself with an earthquake record, so it is about the Earth.

## Are the frozen inputs right?

- **Moon.** Williams et al. 2014 (opened, Table 4) measure $k_2=0.02405\pm0.00018$ at monthly periods for $R=1738.0$ km, and $I/MR^2=0.39273$. They put the monthly value 5 to 9% above the short-period one, so elastic $k_2$ is nearer 0.0221 to 0.0229. Their value for the Weber model is 0.0232 ([abstract](https://ntrs.nasa.gov/citations/20130013614)). The frozen 0.0235 is a little high. The floor should be about 890 to 912 s, not 918 s. The verdict does not change.
- **Mars.** The PDS label does say 0.169. Stähler et al. 2021 call $0.169\pm0.006$ "earlier and slightly lower". arXiv 2403.06763 lists 0.174 (Konopliv et al. 2020), which moves $T_*$ from 2358 to 2392 s and makes the short misses worse. It also gives $I/MR^2=0.363779$ from Bagheri et al. 2019, matching the freeze; we did not open Bagheri. We did not check the radii against a primary source.

## What the Mars miss says

$T_*$ equals 2260 s when $k_2=0.155$. Zheng et al. say their model "satisfies the measured k2". So either its elastic $k_2$ is about 0.155 or less, with creep making up the tide, or a slower quadrupole mode carries response. Otherwise the inequality fails for it. Their model tables are in a supplement we did not have. **This is a real check left open:** compute $k_2$ and $_0S_2$ from the same elastic table. At the other end, 2742 s breaks the "no looser than the Earth" guess.

## Polytropes

Two methods share only the background star. One is Rayleigh–Ritz on the energy functional. The other is two-sided shooting on the fourth-order equations. Both keep the gravity perturbation.

| Known case | Ours | Reference |
|---|---:|---:|
| $n=0$ fundamental, $\omega^2$ | 0.80000000 | 0.8 (Kelvin) |
| $n=1$, $\Gamma_1=2$, fundamental $\omega^2$ | 1.50541 | 1.5055 (as quoted in PRIOR-TIDE) |
| $n=3$, $l=2$, first pressure mode, $\omega$ | 3.906874 | 3.906874 (arXiv astro-ph/0605503, Table 4) |

| Mode | $n=1.5$: $\omega^2$ | weight | $n=3$: $\omega^2$ | weight |
|---|---:|---:|---:|---:|
| g2 | none | | 2.82815 | 0.0221 |
| g1 | none | | 4.91457 | 0.1101 |
| f | 2.11938 | 0.98680 | 8.17534 | 0.6255 |
| p1 | 10.2871 | 0.01273 | 15.2637 | 0.1672 |

Ritz weights sum to 1 to eight figures. That is automatic, because the tidal field lies in the trial space. The real test is shooting: five modes reach 0.999999 for $n=1.5$, and thirteen reach 0.99901 for $n=3$. Their partial averages are 2.14198 and 7.873, the second still falling towards 7.826 as slow modes are added. The Ritz average is unchanged to seven figures from 15 to 40 radial functions.

For $n=3$ the slowest modes are buoyancy modes far below 7.826, while the fundamental at 8.175 lies **above** it. So the inequality is met there by weak slow modes, not by the fundamental.

## Failures kept

- The first shooting run had the wrong surface condition for $n=0$ and found no root. It omitted the density jump.
- A first $n=1$ check used $\Gamma_1=5/3$ and gave 1.5041, not 1.5085. That star is unstable to convection, and we had dropped its unstable modes. With $\Gamma_1=2$ it gives 1.50850. This is the stability assumption at work.
- With gravity perturbations switched off, $n=1.5$ matches arXiv 1503.04273 to 0.08%. For $n=3$ all seven modes are 0.5% above its Table 3. We don't know why. The seven-figure match above, with gravity on, points away from our code.
- The Ritz runs show small negative eigenvalues in the slow-mode tail, from rounding (total weight below $10^{-12}$). They were dropped.
- Runtime is about 63 s. No random numbers were used.
