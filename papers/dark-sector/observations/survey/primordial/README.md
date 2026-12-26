For this repository copy, run `python analyse_cdi.py --from-archives` once to rebuild the compact 13 MB sample archive.

# Primordial compact-phase pilot

This is a post-processing analysis of measured CMB-derived posterior samples. The archive, new sample transformations, and conditional spectator assumptions are distinct. The absence of angular noise in the CMB is permitted by the whole family as the inflationary scale tends to zero.

## Data and execution

The [ACT DR6.02 posterior archive](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_chains_iso_get.html) contains the original Cobaya files from [Calabrese, Hill et al.](https://arxiv.org/abs/2503.14454). The [chain readme](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_chains_info.html) specifies 10% per-chain burn-in. The script removes floor(0.1 × row count) independently in each of four files per dataset, retains official multiplicities, and computes empirical weighted quantiles using unrounded derived powers. Input archive SHA-256 values are hard-coded in the script. The Planck label denotes the ACT team's Planck PlikLite high-ell + low-ell TT + Sroll2 EE combination. P-ACT-LB includes ACT DR6, its complementary Planck data, lensing, and DESI first-year BAO. They share data. Their posteriors cannot be multiplied.

Run `python analyse_cdi.py` next to the included compact_samples.npz to reproduce results.txt without network access (Python 3, NumPy). To regenerate the lossless column selection from the original tarballs run `python analyse_cdi.py --from-archives`; this mode needs Python 3.11 or newer and automatically downloads any missing archive. The compact file contains six numeric source columns and a chain identifier. Raw archives total approximately 240 MB compressed. No raw CMB maps are refit here.

## Fixed spectrum

For uncorrelated, perturbative, full-phase harmonic misalignment with fixed inflationary radius, frozen superhorizon angle, and standard cold matter transfer, the measured isocurvature amplitude constrains H*/(f* abs(theta_i)) = pi sqrt(P_II). For the full-DM benchmark we carry the sampled physical CDM density into the relic normalization (f3 theta_i)^2 proportional to omega_cdm, at fixed physical radiation density, and use the sampled adiabatic power at 0.05/Mpc. This yields an induced constraint on r under the frozen-radius assumption; the samples contain no fitted tensor amplitude. The ordinary adiabatic null is P_II=0. For both fixed-index chains the first amplitude bin is the most populated for widths of 1e-11 and 2e-11. For width 5e-12 its density is 100% and 94.3% of the maximum, respectively. This is a binning control with the release's flat power prior, not a Bayes factor or an exclusion of arbitrarily weak spectator fluctuations.

| Selection | P_II 95% | beta 95% at k=0.05/Mpc | H*/(f* abs(theta_i)) 95% | r 95% for 3e-20 eV |
| --- | ---: | ---: | ---: | ---: |
| Planck | 9.03e-11 | .04110 | 2.985e-5 | 1.503e-5 |
| P-ACT-LB | 1.128e-10 | .05055 | 3.337e-5 | 1.846e-5 |

The endpoints reproduce the rounded lower- and upper-pivot beta bounds in the collaboration's Table 6. Different likelihood versions and priors yield different limits. The pivot bound in the separately sampled, uncorrelated free-spectrum Planck chain is .3785, with limits .02098 and .7705 at the two data pivots. These three marginal limits do not constitute a simultaneously allowed curve. The free run samples independent nonnegative endpoint amplitudes. Its blue posterior index distribution by itself has no interpretation as evidence for nonzero isocurvature, especially as index loses physical meaning at the adiabatic null.

## Histories with a moving orbit radius

In leading de Sitter, let f scale as a^s during CMB horizon exit; s > -3/2. Assume a subdominant light phase, Bunch–Davies initial state, and conserved superhorizon angular solution with no radial sources. For v=a f delta-theta, the mode equation has Bessel order 3/2+s. A Hankel match then gives n_II=1-2s and rms angular power per log k = C_s H/(2 pi f_k), with C_s=2^s Gamma(3/2+s)/Gamma(3/2). This extends the standard dynamical-decay-constant calculation; see [Kobayashi & Takahashi](https://arxiv.org/abs/1607.04294). A finite slow-roll epsilon can also tilt the spectrum. These prescribed histories are tests of specified branches and require separate radial dynamics if used as physical cosmologies.

Set P*=P_II(0.05/Mpc). With endpoint pivots k1=.002, k2=.1, the map P_j=P* (k_j/k*)^(n-1) has absolute Jacobian J=P* ln(50) (k1 k2/k*^2)^(n-1). The public free Planck chain samples a flat prior in P1 and P2. Weighting by 1/J within a finite 0.05 half-width of target n induces a flat prior in P* and n on that window (subject to the original prior edges). Reporting the sampled 95% P* and applying the central slope's Hankel normalization gives a local approximation to fixed-s limits. Use the dedicated n=1 chain for s=0. Its control window in the free chain has only 35 weight-effective rows and gives a bound roughly 9% higher, so the free-chain slice is less reliable at that slope.

| s | n_II | f(k2)/f(k1) | P* 95% | H*/(f* abs(theta_i)) 95% | Retained rows | Weight-only ESS |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 (dedicated) | 1 | 9.03e-11 | 2.99e-5 | 78,984 | -- |
| -0.25 | 1.5 | .376 | 3.28e-10 | 6.61e-5 | 3,079 | 646 |
| -0.5 | 2 | .141 | 6.23e-10 | 9.83e-5 | 8,891 | 2,326 |

Repeating with half-widths .025 and .10 changes the two projected H limits by at most 1.2%. Individual chain files span (6.50–6.74)e-5 and (9.72–9.93)e-5. Weight-only ESS omits chain autocorrelation. The limits give an upper envelope on the initial angular ripple under specified f(a). No radial history or CMB signal is selected by these comparisons. If a primordial tensor level and the phase relic fraction/mass were established independently, a stipulated f*/f3 and radial history would predict both amplitude and slope; this permits a genuine rejection. A fully evolving coupled sector changes the transfer functions; interpreting these compressed posteriors then requires a new foreground and cosmology fit.
