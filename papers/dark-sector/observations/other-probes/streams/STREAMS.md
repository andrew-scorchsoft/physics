# Sagittarius stream and differential acceleration

The Sagittarius dwarf loses stars into leading and trailing tidal arms. If the remnant retains dark matter, an external dark-only force accelerates the remnant relative to the escaping stars. This can change the escape rate through the near and far tidal boundaries. Two separate checks below address the candidate counts and the acceleration of the present core.

## What Gaia counts in each arm

Ramos et al. released two overlapping RR Lyrae candidate samples. The Strip sample selects a broad swathe around the orbital plane; the nGC3 pole-count sample adds a more restrictive kinematic selection. We counted the positive (leading) and negative (trailing) populations in mirrored windows $30^\circ<|\tilde\Lambda_\odot|<100^\circ$. The window avoids the remnant and is within the authors’ lower-contamination range. It includes the leading apocentre and does not include the distant trailing apocentre, so it measures selected counts in an angular footprint. [Catalogue, Table E.1](https://doi.org/10.26093/cds/vizier.36380104) · [Paper, §4.5](https://doi.org/10.1051/0004-6361/202037819)

| Membership rule | Leading | Trailing | Leading/trailing |
|---|---:|---:|---:|
| Strip | 2,967 | 685 | 4.33 |
| nGC3 | 576 | 583 | 0.988 |
| In both | 566 | 577 | 0.981 |

Of the broad candidates, 19.1% in the leading window meet both cuts, versus 84.2% in the trailing window. The selected count ratio changes by a factor of 4.38. The same sense of change occurs for the four alternative window choices in the JSON. The sightlines cover different distances and different portions of the orbit. Ramos et al. identify increased contamination and greater proper-motion uncertainties near the leading apocentre. The two catalogues share stars; the counts require no assumption that the selections are independent.

Let $p_j$ be purity and $c_j$ be completeness for true arm members in the respective windows. The intrinsic number ratio satisfies $R=r_{\rm sel}(p_L/p_T)(c_T/c_L)\geq r_{\rm sel}p_Lc_T$. An intrinsic ratio $R\leq0.20$ in **this footprint** therefore requires $p_Lc_T\leq0.0462$ for Strip or $p_Lc_T\leq0.2024$ for nGC3. This algebra gives a concrete target for calibrating membership and completeness. The 0.20 value is a conditional example.

Kesden and Kamionkowski’s published dark-rich progenitor simulations give leading/trailing ratios above 0.5 with ordinary gravity and below or equal to 0.2 for an attractive force 4% as strong as dark–dark gravity. They used orbit-specific apocentric windows, with exceptions for two sets of simulations. Their $\beta^2$ corresponds to the present comparison's unscreened pairwise $\alpha=2M_{\rm Pl}^2/\chi^2$. The two strong v10 examples give $\alpha=0.365,0.195$ today, both above their fiducial simulation grid; the weak example gives 0.000488, 82 times below the 4% test. Interpolating or extrapolating an arm ratio to these models is unjustified. In particular the sharp suppression in selected dark-rich simulations cannot be transferred to the mirrored Gaia footprint. [Kesden & Kamionkowski, §VI and Fig. 13](https://arxiv.org/abs/astro-ph/0608095)

A physical degeneracy also remains. If the bound remnant had already separated from most of its dark matter before shedding the measured stars, both remnant and debris could predominantly follow the metric acceleration. Keselman et al. demonstrated a version of this mechanism; Kesden disputed the consistency of the simulated initial conditions. Modern ordinary-gravity fits to Sagittarius kinematics find a present mass of about $4\times10^8M_\odot$, roughly one quarter in stars, and independent modelling requires the LMC's perturbation and Milky Way recoil. These results motivate fitting remnant and stream simultaneously. The present dark fraction inferred under ordinary gravity cannot be assigned as an independent measurement of its past value in a scalar-force model. [Keselman et al.](https://doi.org/10.1103/PhysRevD.80.063517) · [Kesden](https://doi.org/10.1103/PhysRevD.80.083530) · [Vasiliev & Belokurov](https://arxiv.org/abs/2006.02929) · [Vasiliev, Belokurov & Erkal](https://arxiv.org/abs/2009.10726)

## Does the measured present motion allow cancellation?

Assume the scalar's homogeneous cosmological frame coincides with the CMB frame and the Sagittarius dark component shares the measured systemic velocity of its stars. At the same position and velocity the differential *external* acceleration between a phase particle and a star is $\Delta\mathbf g=\alpha\mathbf g_{\rm DM}^N-Hd\,\mathbf u_{\rm CMB}$, where $d=d\ln m/d\ln a$. For a whole remnant with a retained phase fraction $q$, the bulk anomaly has another factor $q$. This fraction cancels from the ratio of the two effects on a closed, co-moving remnant.

We reconstruct the remnant velocity from the distance modulus $17.13\pm0.11$, equatorial proper motions $(-2.736\pm0.044,-1.357\pm0.043)$ mas/yr, line-of-sight speed $140\pm2$ km/s, and the Planck Solar System CMB dipole. We add the dipole vector to the barycentric velocity, subtract the small local Hubble difference across the heliocentric distance, and project along the line from the remnant towards the Galactic centre. With $R_0=8.178$ kpc, this gives a present Galactocentric radius of 18.90 kpc, CMB-frame speed of 737 km/s, and **inward radial component of only +53.4 km/s**. Varying the four inputs independently with their stated errors gives a 16th–84th percentile interval of 49.6–57.5 km/s. This sensitivity omits astrometric covariance and systematics. [Astrometry, Table C3](https://academic.oup.com/mnras/article/490/4/5647/5625932) · [Planck Solar dipole, Table 3](https://arxiv.org/abs/1807.06205) · [Galactic centre distance](https://arxiv.org/abs/1904.05721)

For a local force scale we use $g_{\rm MW}\simeq v_c^2/R$, with $v_c=209.60$ km/s measured in the Galactic plane at 18.74 kpc. This spherical approximation omits the difference between the midplane field and the off-plane field at Sagittarius. Taking the radial phase-sourced gravity to be an illustrative half of this yields the following dimensionless ratios. They scale inversely with the assumed force fraction. A spherical dark halo points towards the Galactic centre. The table’s vector-norm check also covers arbitrary orientations for the stipulated force magnitude. [Eilers et al., Table 1](https://doi.org/10.3847/1538-4357/aaf648)

| Benchmark | $d$ today | Radial mass-drift contribution / radial phase force | Full drift magnitude / phase-force magnitude |
|---|---:|---:|---:|
| Strong, $x_i=1.2$ | −0.2800 | +0.247% | 3.40% |
| Strong, $x_i=1.8$ | −0.2243 | +0.370% | 5.10% |
| Weak, $\chi_0/M_{\rm Pl}=64$ | +0.000441 | −0.279% | 3.86% |

Today the strong branches add a small **inward** component. The weak branch subtracts it. Even the full velocity term could equal the scalar gradient only if the local dark acceleration were at most 1.70%, 2.55% or 1.93% of this reference total, respectively. These thresholds depend on the assumed local scalar coupling and host field. They do not evaluate the force over earlier pericentric passages, establish a stream detection, or validate the assumed common dark and stellar velocity. A quantitative likelihood would require the stripping history, a time-dependent Milky Way–LMC potential, and a selection model that predicts the same RR Lyrae tracers.

## Reproduction

Run **python sgr_counts.py** and **python sgr_vector.py** with Python 3 and NumPy. The former reads ramos_counts_by_degree.csv, which records counts by the authors' original longitude and three mutually exclusive membership flags. It verifies the release totals of 11,677 Strip, 6,608 nGC3 and 6,564 shared candidates. **python sgr_counts.py --refresh** rebuilds that table from the CDS catalogue; the timestamp-independent SHA-256 of the selected catalogue columns sorted by Gaia source ID is 782f4c2ddee43c82ecee60ab35a2ac0fcf54b48dd3f28600afee8ebd2cf1ac07. The JSON files contain the full window and vector checks. Galactic axes point towards the Galactic centre, Galactic rotation and the north Galactic pole. The solar height is neglected.
