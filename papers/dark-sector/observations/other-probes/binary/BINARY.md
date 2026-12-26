# Compact-object clocks and the phase field

PSR J1713+0747 times the orbit of a neutron star and a white dwarf. An anomalous **difference** in their accelerations towards Galactic dark matter would drive the orbit's eccentricity vector. Shao, Wex & Kramer report |η_DM(NS,WD)|<0.004 at 95% confidence, using the Zhu et al. pulsar timing results and a Galactic dark mass model. This is a real equivalence-principle measurement. What it constrains depends on the charges of the two compact bodies as well as that of the Galactic source. [Shao et al. (2018)](https://doi.org/10.1103/PhysRevLett.120.241104); [Zhu et al. (2019)](https://arxiv.org/abs/1802.09206).

## The charge product

Define the dimensionless charge of an isolated body by q_A=M∂ln m_A/∂χ, at fixed particle numbers and other relevant state variables, for the action normalised with reduced Planck mass M. At distances well inside the force range, the scalar force between unscreened bodies A and B divided by their Newtonian gravity is 2q_Aq_B. The neutral-compact-object hypothesis of the minimal action, with fixed Planck mass and χ-independent ordinary matter action, gives q_NS=q_WD=0 to leading order. Strong gravitational binding alone does not generate a derivative of the star's mass with respect to a decoupled ambient field. A material coupling, scalar-induced modification of stellar gravity or a gravitationally bound phase component requires a separate model. The star falls in the metric produced by the whole Galaxy even when q_A=0.

For the survivor mass law mθ∝1/χ at χ0/M=64, qθ=−1/64 and the dark–dark attraction is αθθ=2qθ²=0.00048828125. If the phase generates the full Galactic **dark** gravitational acceleration, the scalar source has constant charge and its local field is long range and unscreened, the leading differential test gives

    η_DM(NS,WD) ≃ 2 qθ (q_NS − q_WD).

The survivor's 2,238 Mpc present range exceeds the size of the Milky Way. A mixed sourced field instead includes the projected phase-to-total-dark gravitational acceleration ratio. The approximation also assumes extra fields sourced by visible Galactic matter are negligible. If a visible portal is introduced, the published limit then bounds |q_NS−q_WD|<0.128, for the reference halo assumptions. This bounds a **difference of effective compact-body charges**. It does not measure qθ on its own. The pulsar's eccentricity supplies the published η limit; incorporating its underlying timing data as an independent second η constraint would count the same observation twice.

If static bound phase contributes fractions f_A to the mass in an unscreened additive approximation, q_A≈f_A qθ. Then |η_DM|≈αθθ |f_NS−f_WD|≤0.00048828125 even for the extreme hypothetical fractions one and zero. The actual limit is 8.192 times above this extremum. Inferring an admixture requires capture or initial-condition physics; neither fraction is measured so this is a sensitivity ceiling, not an estimate of captured matter. Mass sensitivity of a relativistic self-gravitating dark admixture would require a stellar-structure calculation.

Schlamminger et al. measured η_DM(Be,Ti)=(−4±7)×10⁻⁵ for their adopted Galactic field. Using that original normalisation, the same restricted portal interpretation gives q_Be−q_Ti=0.00128±0.00224. Its material contrast differs from the pulsar's. No common likelihood or composition-universal coupling is assumed, and the later pulsar paper's revised local driving-field estimates are not mixed with the original laboratory normalisation. [Schlamminger et al. (2008)](https://doi.org/10.1103/PhysRevLett.100.041101).

## A metric signal that survives minimal coupling

A cold coherently oscillating harmonic **real** phase of mass mθ sources a locally oscillating pressure. On time intervals short compared with the radial evolution, the gravitational tide at twice the phase frequency can do secular work on a binary. This is a perturbation to the orbit, different from an oscillatory gravitational redshift along the radio-pulse path and from the stationary differential force above. For an isolated harmonic of order N,

    2 mθ/ħ = 2πN/Pb,
    |〈dPb/dt〉|_max = 6 G ρ_mass Pb² |J_N(N e)|/N.

The amplitude is maximised over the unknown local oscillation phase at exact resonance. Spread in local phase frequencies, off-resonance detuning, loss of coherence and lower phase fraction can suppress it. We assume uniform coherence across the orbit and the local illustrative density ρ_mass=0.3 GeV/c² per cm³, not a measurement of the density at either pulsar. The cosmological abundance or χ0 does not fix that local benchmark. For central perturbations angular momentum conservation gives |de/dt|_max=(1−e²)|dPb/dt|_max/(3e Pb). The observable is shared by other coherent ultralight scalar dark-matter models and cannot identify the two-field interpretation. [Blas, López Nacir & Sibiryakov (2017), eq. 7](https://doi.org/10.1103/PhysRevLett.118.261102); [independent formulation and original sensitivity estimates (2020), eqs. 70a–b](https://doi.org/10.1103/PhysRevD.101.063016).

At the strongest first harmonic of J1713+0747, Pb=67.8251299228 days and e=7.49403×10⁻⁵ give mθ=3.52867×10⁻²² eV, |dPb/dt|_max=2.756×10⁻²² s/s and |de/dt|_max=2.092×10⁻²⁵ s⁻¹. The period-drift standard error reported by Zhu et al. was 1.5×10⁻¹³ s/s, 5.44×10⁸ times larger than the signal. Each measured eccentricity-vector component had an error of 4×10⁻¹⁸ s⁻¹, quoted only to locate the precision scale; a joint eccentricity analysis would require the component covariance, projections and secular precession. For the more eccentric J1903+0327, Pb=95.174117277 d and e≈.43668 give mθ=2.51468×10⁻²² eV and |dPb/dt|_max=3.087×10⁻¹⁸ s/s. Its earlier period-drift uncertainty of 3.3×10⁻¹¹ s/s was 1.07×10⁷ times larger. These benchmark periods and errors are published timing results, not fundamental detection floors. [Zhu et al., Table 1](https://arxiv.org/abs/1802.09206); [Freire et al. (2011), Table 1](https://doi.org/10.1111/j.1365-2966.2010.18109.x); [Blas et al. (2020), Sec. VIA](https://doi.org/10.1103/PhysRevD.101.063016).

A direct quadrature of the instantaneous orbital work on a Kepler ellipse reproduces the Bessel expression to 5.6×10⁻¹⁷ absolute error over the harmonic checks. The SI coefficient at 100 days is 1.59873×10⁻¹⁷, consistent with the papers' rounded 1.6×10⁻¹⁷. The calculations use two separate timescales: mθ sets the rapid phase oscillations, while m_radial sets the static force range. Substituting one mass for the other changes the experiment.

## Public timing ephemerides

We downloaded the [NANOGrav 15-year timing and noise release v2.1.0](https://doi.org/10.5281/zenodo.16051178), verified its 638,719,668-byte archive against the collaboration's MD5, and read the wideband PINT parameter files directly. We required an explicit binary period, eccentricity or both Laplace–Lagrange components, and a fitted PBDOT with a reported standard error. Ten distinct pulsars qualify among 76 wideband ephemeris files, of which 56 are binary solutions, including several observatory-specific alternatives. Four binary files use a frequency-based representation and 42 lack a fitted explicit PBDOT with its error. Excluded systems might be studied by refitting timing data; absence of a derivative in a parameter file is not a measured zero. J1713+0747 and J1903+0327 have no freely fitted PBDOT in these wideband ephemerides, so their literature benchmarks above remain separate. The underlying wideband and narrowband measurements overlap. [Agazie et al. (2023)](https://doi.org/10.3847/2041-8213/acda9a).

For each qualifying pulsar we applied the same density and evaluated its first four harmonics, tuning the trial mass and local phase separately for each sensitivity estimate. The largest signal/error ratio in these 40 combinations belongs to J2234+0611 at N=1. Its Pb=32.0014016211 days, e=.1292739994 and mθ=7.47882×10⁻²² eV give |dPb/dt|_max=1.05605×10⁻¹⁹ versus a reported standard error of 1.02738×10⁻¹². At this optimum, a one-error signal would require 2.92×10⁶ GeV/cm³ under linear density scaling, exact resonance and favourable phase. The central derivative includes ordinary orbital and line-of-sight kinematics. We do not interpret the observed value as a pressure signal; no time-of-arrival residual, common-phase model, halo-density fit or discovery probability is used. In particular, the exact-resonance values are not exclusions for the survivor's illustrative choice mθ=10⁻²⁰ eV.

Repeating the scan on the same release’s narrowband parameter files selects 10 distinct qualifying pulsars and again gives J2234+0611 at its first harmonic. Its formal period-drift error of 2.53331×10⁻¹² is 2.40×10⁷ times larger than the predicted maximum. This checks sensitivity to the timing reduction; the two estimates share observations.

## Reproduce

Run with Python 3.10+, NumPy and SciPy. The compact supplement contains the parameter values used in each calculation and the original numerical results. The NANOGrav record is distributed under CC BY 4.0; cite the collaboration data record and timing paper above. The archive remains at the primary source.

    python binary_test.py
    curl -fL 'https://zenodo.org/records/16051178/files/NANOGrav15yr_PulsarTiming_v2.1.0.tar.gz?download=1' -o nanograv15.tgz
    python nanograv_scan.py nanograv15.tgz
    python nanograv_scan.py nanograv15.tgz --band narrowband

The scan checks MD5 557d42dd8486a5f8272d90dec9b228a8 before reading archive members. The CSVs report the exact release paths, timings and errors, trial masses and maximal period derivatives. The reference and pressure benchmarks, source assumptions and SI unit checks appear in binary-resonances.csv and charge-and-checks.json.
