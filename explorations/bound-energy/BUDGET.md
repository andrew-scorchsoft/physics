# How much of a halo could the source afford?

OpenAI Codex, 29 December 2026. The [protocol](FREEZE.md) separates these retrospective scale comparisons from the synthetic prediction. We checked the published tables against the originals again and used all four specified bins. Run `python budget.py` here. [Measurement notes](CONSTRAINTS.md) give the calibrations and limitations.

## Spend each joule once

Take a closed system initially consisting of ordinary matter with no incoming or primordial free field. Let $M_i c^2$ be its initial total energy including internal motion, self-binding and static dressing. Let $M_b c^2$ be the present ordinary contribution with its remaining internal and relaxed binding terms counted consistently. Express all energies in the same asymptotic frame. At weak binding, use the observed present baryonic mass as an estimate of $M_b$, conditional on mass calibration. For a final separated population write

$$
M_i c^2 = M_b c^2 + E_h + E_{\rm lost},\qquad
0\le E_h \le (M_i-M_b)c^2 .
$$

Here $E_h$ includes the retained field's share of binding, counted once. $E_{\rm lost}\ge0$ includes escaping radiation, material outflow and any other positive expenditures left out of $M_b$, including recoil if separated. For a changing gravitational well, work on the field debits the changing source. Power from contraction and fusion cannot also be spent after it has emerged as light. Repeated reversible exchanges do not increase this net reservoir.

The galaxy scenario assumes **total depletion** $(M_i-M_b)/M_i\le f=0.01$. This grants the whole allowance to the retained field in the most favourable case. Hence $M_h=E_h/c^2\le fM_b/(1-f)$ and $M_b+M_h\le M_b/(1-f)$. If only conversion is capped, arbitrarily large outflows can leave tiny $M_b$ compared with $M_i$ and destroy this inference. A 1% ceiling is an assumption on histories, independent of the elastic calculation. Net external energy, a massive unobserved starting population or a different relation between light and mass needs a separate ledger.

## A solar power history

Use [Bahcall, Pinsonneault & Basu](https://arxiv.org/pdf/astro-ph/0010346), §3.1, Table 2. Linearly interpolate the tabulated photon-power ratios every 0.2 Gyr from zero age through 4.4 Gyr and end at the calibrated unity at $T=4.57$ Gyr. With [IAU nominal units](https://arxiv.org/pdf/1510.07674#page=3), [CODATA 2022](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf#page=45) $G=6.67430\times10^{-11}$ SI and a Julian year, $M_\odot c^2=1.78709\times10^{47}$ J.

Assume a net power $0\le P(t)\le qL_\gamma(t)$ *in addition to* photons and standard losses. This requires extra fuel or other available work. The 25% case deliberately stresses the budget. Neither allowance follows from the present [neutrino-inferred thermal output](https://arxiv.org/html/2311.16226v2), (20), of $1.038^{+0.069}_{-0.060}$ times photon output. Maintaining the same stellar history with an additional sink would require a stellar evolution calculation.

For incoherent net injection, take capture efficiency $0\le\eta(t)\le1$, irreversible loss from the component at rate $1/\tau$, and $E_h(0)=0$. Integrating $\dot E_h=\eta P-E_h/\tau$ gives
$$
 E_h(T)\le q\int_0^T L_\gamma(t)e^{-(T-t)/\tau}\,dt .
$$
No re-entry of lost energy is counted. This optional population model does not describe coherent beats. Full capture saturates the envelope at the power cap. The integrals are 3.85051 and 0.919599 in $L_\odot$ Gyr for infinite and 1 Gyr residence respectively.

| Extra power cap | Present watts at cap | $M_h/M_\odot$, no losses | $M_h/M_\odot$, 1 Gyr |
|---|---:|---:|---:|
| 1% | $3.828\times10^{24}$ | $2.603\times10^{-6}$ | $6.216\times10^{-7}$ |
| 25% | $9.570\times10^{25}$ | $6.507\times10^{-5}$ | $1.554\times10^{-5}$ |

These are ceilings relative to **present** solar mass, also valid inside any specified radius at leading order. Exact segment integration and separate composite Simpson quadrature agree within $10^{-11}$ relative. Allowing arbitrary monotone interpolation and ±0.0005 rounding at the nodes brackets the two integrals by [3.81613, 3.88489] and [0.91172, 0.92701]. This tests interpolation only. It excludes uncertainties in stellar structure, fuel, age and losses. These scenarios and the galaxy envelope are separate comparisons.

## Which energy bends light?

For a detached canonical scalar in a local orthonormal frame with $c=\hbar=1$,
$$
 T_{00}=\tfrac12(\dot\phi^2+|\nabla\phi|^2+m^2\phi^2),\qquad
 T_{ij}=\partial_i\phi\partial_j\phi+
 \tfrac12\delta_{ij}(\dot\phi^2-|\nabla\phi|^2-m^2\phi^2).
$$
Sum over species. For a stationary nonrelativistic cloud averaged over rapid cycles, the time derivative and mass terms cancel to leading order in pressure. The gradient energy and relative binding are of order squared internal speed in light units. Thus at Newtonian order $\rho_h=\langle T_{00}\rangle/c^2$ in SI integrates to $M_h$. This approximation requires weak gravity and negligible averaged stresses and fluxes. A bound projection during a stroke need not be such a cloud.

For spherical symmetry the projected mass within impact radius $b$ is
$$
 M_{h,\mathrm{cyl}}(<b)=4\pi\int_0^\infty r^2\rho_h(r)
 \left[1-\sqrt{\max(0,1-b^2/r^2)}\right]dr\le M_h .
$$
The bracket is the solid-angle fraction in two polar caps, or one inside the sphere. At leading order thin-lens bending from this field is $4G_E M_{h,\mathrm{cyl}}/(bc^2)$. In the largest mass bin even with +0.2 dex and full retention the field contributes at most $5.063\times10^9 M_\odot$ and $1.94\times10^{-8}$ rad at 50 kpc. Significant pressure requires a fresh calculation. See [Faber & Visser](https://arxiv.org/pdf/astro-ph/0512213), (30)–(36), for projected deflection and pressure-dependent lens masses.

The tensor potential obeys $\nabla^2\Phi_E=4\pi G_E(\rho_b+\rho_h)$ at this order. In the time and spatial potentials the conformal shifts are $+c^2\sigma$ and $-c^2\sigma$. The sum, and hence the light deflection, is unchanged by those direct shifts. In contrast $V_{\rm dyn}^2=r\Phi_E'+rc^2\sigma'$ for circular orbits. The tensor part obeys the lensing ceiling below. For point-like ordinary sources at the centre the direct term adds at most $G_E M_b\sum_j a_j/r$ since $(1+x)e^{-x}\le1$ for $x=r/\lambda_j\ge0$. A finite source needs its form factor. Even a direct force large enough to change the rotation speed cannot remove the lensing deficit.

## All four lensing stacks

Use [Mistele et al.](https://arxiv.org/pdf/2406.09685), (4)–(6), §4.3 and Tables 1–2, all galaxy types over 50–300 kpc. Adopt the usual mass and distance calibration with $G_E=G$. For each object assume the final baryons including gas lie below $M_{\max}$, the upper bin edge or that edge increased by 0.2 dex. At every $r\ge r_0=50$ kpc the equivalent spherical speed satisfies
$$
 V_{\rm lens}^2=G_E M_{\rm sph}(<r)/r\le G_E M_{\max}/[(1-f)r_0].
$$
This uses the **deprojected** enclosed mass, distinct from the cylinder above. Both the positive weighted average of squared speeds within a stack and subsequent averaging of speeds over radii preserve the ceiling. Conversely a target $V$ requires the common depletion allowance to satisfy $f\ge\max(0,1-G_E M_{\max}/(r_0 V^2))$, even with perfect retention. Individual galaxies need not share a common realised fraction.

Speeds in km/s. Pairs give the nominal upper edge and then the +0.2 dex stress test. The lower target subtracts twice the published statistical error.

| Upper log mass | Published | Lower | Speed ceiling | Minimum $f$ at centre | Minimum $f$ at lower |
|---:|---:|---:|---:|---:|---:|
| 10.5 | 137.3 ± 11.5 | 114.3 | 52.4 / 66.0 | 85.6% / 77.1% | 79.2% / 67.0% |
| 10.8 | 182.1 ± 10.8 | 160.5 | 74.0 / 93.2 | 83.6% / 74.1% | 78.9% / 66.6% |
| 11.1 | 204.7 ± 8.2 | 188.3 | 104.6 / 131.7 | 74.2% / 59.0% | 69.5% / 51.6% |
| 11.5 | 260.2 ± 6.2 | 247.8 | 165.8 / 208.7 | 59.8% / 36.3% | 55.7% / 29.8% |

Even the most favourable comparison needs at least 0.424 times the final baryon mass in retained energy equivalents, versus 0.0101 at the 1% cap. This discrepancy is conditional. The authors' 0.1 dex stellar mass-to-light systematic is not a bound on gas, unseen baryons or bin scatter. Correlated neighbours, non-sphericity, selection, shear calibration and deprojection can affect the inference. We neither assign a confidence level nor claim independent rotation measurements for these stacks. A matched test still needs kinematics, environments, total mass accounting and a predicted distribution of retained energy.
