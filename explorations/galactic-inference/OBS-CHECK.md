# D164 · What the catalogues measure

This audit checks what an observer can infer about missing gravity from four different records. A cut that changes the P19 count, a unit conversion that fails to reproduce the cited scale, or a density shift that fails either averaged field equation would invalidate the corresponding comparison.

**NUMERICAL** audit of [P19](SPARC.md) and **KNOWN** published benchmarks. Run `python obs_check.py` from this folder with standard Python 3 to reproduce the boundary example and all the table conversions below. The script uses rounded entries from the cited sources. No new prediction, fitted parameter or joint likelihood enters these checks.

## SPARC selection and the near tie

I checked the implementation against [P19](../../PREDICTIONS.md#p19), [Lelli et al. §§3.2–3.3, equation (2)](https://arxiv.org/pdf/1606.09251#page=5) and the headers of the [two catalogue files](https://astroweb.case.edu/SPARC/). Both file hashes match [sparc.py](sparc.py). The gas term already includes helium. The stellar speed columns assume unit mass-to-light ratio. The factors 0.5 and 0.7 multiply their signed squares.

I reran the two implementations in that script and separately counted with rational arithmetic, forming the full Cartesian product of the three coefficient endpoints in the wider case. The largest radius precedes the speed cut. The cut makes $V-2e$ positive, so squaring preserves the strict comparison. The 175 galaxies reduce to 153 by quality and inclination, then 129 by outer speed and error. The counts at $x=1,0.8,0.5,0$ are 129, **128**, 122 and 99, with 112 for the wider $x=0.8$ case. All five median margins agree at the precision in [SPARC.md](SPARC.md).

For UGC11557, $0.8R=8.448$ kpc admits just 8.80 and 10.56 kpc. The former gives the greater speed, $\sqrt{35.45^2+0.5(87.18)^2}=71.111734$ km/s. The last row gives $84.50-2(6.70)=71.10$ km/s. The strict miss survives exact comparison of the printed numbers. Its physical sign is uncertain. This checks a discrete average of tabulated speeds. The catalogue alone cannot supply a bound on unresolved velocities or on errors from inclination.

## What a stacked lensing speed means

[Mistele et al. §§2–3, equations (4)–(6) and Tables 1–2](https://arxiv.org/pdf/2406.09685) use isolated KiDS lenses, a flat background with $\Omega_m=0.2793$ and $H_0=73$ km/s/Mpc, and a spherical deprojection. I used the explicit $\log_{10}(R/{\rm kpc})$ column in the printed Table 1. The inferred $V_c$ is a weighted root mean square. Invert it as $g_{\rm stack}=V_c^2/R$ and write the equivalent spherical lensing mass as $M_{\rm lens}=RV_c^2/G$. [IAU B2, note 4](https://arxiv.org/pdf/1510.06262#page=4) and [B3, p. 3](https://arxiv.org/pdf/1510.07674#page=3) give the parsec and nominal solar mass parameter.

The script converts all 20 displayed central speeds. The last **printed** row, $\log_{10}(R/{\rm kpc})=2.06$ or about 115 kpc, gives the following values for the combined galaxy types.

| $\log_{10}(M_b/M_\odot)$ bin | $V_c$ (km/s) | $g_{\rm stack}$ ($10^{-11}$ m/s²) | $M_{\rm lens}$ ($10^{11}M_\odot$) |
| --- | ---: | ---: | ---: |
| 9.0–10.5 | 137.7 | 0.535 | 5.06 |
| 10.5–10.8 | 196.0 | 1.084 | 10.26 |
| 10.8–11.1 | 211.5 | 1.263 | 11.94 |
| 11.1–11.5 | 242.3 | 1.657 | 15.67 |

In each bin the central equivalent mass exceeds the upper edge of the estimated baryonic masses. Identifying this with an enclosed matter mass requires a relation between the two metric potentials and a field equation for the mass. There is no matched rotation curve here. The KiDS stacks have no object-by-object pairing with P19 in this analysis.

Table 2 tabulates averages over two overlapping radial ranges. Extending the upper limit from 300 to 1,000 kpc at fixed 50 kpc lower limit changes the four published combined speeds by −1.5, −6.8, +6.3 and −0.8 km/s. This reproduces the small changes discussed in §4.3. The averages share data and do not establish a flat slope at every radius. The printed subset of Table 1 cannot reconstruct Table 2. A fresh inference would need signed accelerations including negative bins, covariance and the isolation and deprojection uncertainties.

## A cluster with both measurements

[Sartoris et al., equation (16) and Table 1](https://arxiv.org/pdf/1401.5800#page=4) compare kinematics and lensing in MACS 1206. Across five profile and orbit choices the radial means of $w=(p_r+2p_t)/(3\rho c^2)$ run from −0.01 to +0.15. Half that range is 0.08, matching their quoted systematic allowance. The reference NFW+O mean is 0.00 with statistical error 0.15 over 0.5 Mpc to $r_{200}$. The models reuse the same cluster and radial errors are correlated. A small mean allows cancellation between pressures and across radii.

## A cosmological density is a different quantity

[Planck 2018 VI, Tables 1–2](https://arxiv.org/pdf/1807.06209#page=16), base flat ΛCDM with TT, TE, EE, lowE and lensing, gives $\omega_i=\Omega_i h^2$ with $\omega_b=0.02237$, $\omega_c=0.1200$, $\omega_m=0.1430$ and $h=0.6736$. The cold-to-baryon ratio is 5.364 and the sum of the two physical density parameters is 0.14237. The 0.00063 difference from total matter reflects the massive neutrino contribution and table rounding. Dividing by $h^2$ gives 0.0493, 0.2645 and 0.3152 respectively, consistent with the tabulated $\Omega_m=0.3153\pm0.0073$. Transforming rounded marginal centres need not reproduce the mean of the transformed samples. None of these ratios fixes the mass inside a particular galaxy.

## Independent normalisation check

For the $r=1/3$ scaling of [Buchert, Larena and Alimi, arXiv v2](https://arxiv.org/pdf/gr-qc/0606020), set $a_i=1$, $\Lambda=0$ and omit any separate $a^{-2}$ curvature mode. Write $R_i$ for the initial averaged scalar curvature, so $R_i=3Q_i$. Matching the coefficient of $a^{-3}$ to a fitted dust density gives two checks of the shift $\delta\rho_i$ from equations (3) and (4) on p. 5,

$$
-4\pi G\,\delta\rho_i=Q_i,\qquad
\frac{8\pi G}{3}\,\delta\rho_i=-\frac{R_i+Q_i}{6}.
$$

Both give $-Q_i/(4\pi G)=-R_i/(12\pi G)$, exactly [Appendix A, (A.5)](https://arxiv.org/pdf/gr-qc/0606020#page=33). The [paragraph on the exceptional values of $r$ below (38)](https://arxiv.org/pdf/gr-qc/0606020#page=15) prints $-R_i/(36\pi G)$, one third as large. Equation (38) itself concerns a vacuum potential. The discrepancy leaves the pressureless scaling intact. The open question is whether initial data producing such a correction also reproduce the observed evolution of potentials and lensing.
