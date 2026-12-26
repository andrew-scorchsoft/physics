# An oscillating-pressure entanglement test in a scalar patch

Can the amplitude of a classical gravitational oscillation carry a specifically quantum signature? For an isolated pair of travelling modes there is a precise sufficient test. Its maximum useful excess is extremely small at the illustrative astrophysical occupations.

## Measurement and assumptions

Consider a minimally coupled, free **real** scalar on scales and time intervals where its mass can be held fixed and expansion neglected. Assume a specified periodic volume V, with only the two distinct momenta +k and −k populated. Let a and b annihilate these travelling modes. Write ω²=m²+k², N=⟨a†a+b†b⟩, C=⟨ab⟩ and η=1−k²/(3ω²), with ħ=c=1. Volume-average the normal-ordered stress. The proposed measurements are an independently calibrated mean energy density and the phase-resolved amplitude of the oscillatory *isotropic pressure of the same pair*. Identifying a scalar component and defining these two modes are essential. A timing power spectrum by itself does not give both quantities.

Direct substitution into T00 and one third of the spatial trace gives

    ρ = ω N/V
    p(t) = k² N/(3ω V) − (2ωη/V) Re[C exp(−2iωt)].

The anomalous a b term cancels out of mean energy and survives in pressure. At nonrelativistic speed η is close to one. A product state has |⟨ab⟩|=|⟨a⟩⟨b⟩|. Convexity and Cauchy–Schwarz give |C| ≤ √(⟨n_a⟩⟨n_b⟩) ≤ N/2 for every separable mixture. Consequently **a pressure amplitude greater than ηρ would witness entanglement between these two momentum modes**, provided the stated observables and energy calibration can be realised. A phase-coherent product of equal-amplitude coherent states saturates the limit. The underlying mode inequality is established quantum optics. [Hillery & Zubairy (2006)](https://doi.org/10.1103/PhysRevLett.96.050503)

There is also an upper bound for *any* quantum state. Applying Cauchy–Schwarz in both operator orders gives |C|² ≤ min[(⟨n_a⟩+1)⟨n_b⟩,(⟨n_b⟩+1)⟨n_a⟩]. At fixed N the maximum occurs at equal occupations n=N/2. The most a state can exceed the separable pressure ceiling, as a fraction of that ceiling, is √(1+1/n)−1. A two-mode squeezed vacuum attains it. A sharp total occupation or uniform average over the temporal oscillation phase gives C=0. The real scalar has no exact microscopic particle-number superselection in this model. A time/phase reference would still be needed to infer the oscillation coherently. Time correlations can persist after phase averaging, but then the mean-pressure inequality cannot be applied directly to the observed power.

## Independent check and observational scale

The code evaluates the field and its time and space derivatives on a grid and averages their vacuum-subtracted quadratic stresses. At k/m=0.001 and 0.7, it tests the full stress formula at three times. A coherent product reaches the separable ceiling. The state √0.8 |00⟩ + exp(0.41i) √0.2 |11⟩ gives twice that ceiling, while the mixture with the same occupation probabilities has zero oscillatory mean pressure. The calculation witnesses a chosen momentum partition of a specified state. It does not derive the particle mass or state from v10's entropy hypothesis.

For a dimensional scale we took a cubic box one de Broglie wavelength on a side, speed 0.001c, energy density 0.4 GeV/cm³ and the two equally populated modes. At rest mass 10⁻²² eV this is approximately 402 pc and 3.81×10⁹³ quanta per mode. Its pressure frequency is 48.36 nHz. The largest possible relative excess above the separable ceiling is **1.31×10⁻⁹⁴**. This number depends on the box, density, mode allocation and mass. The tabulated boxes reach beyond a homogeneous Galactic patch at the lowest masses, where the dimensional estimate has no local-halo interpretation.

We also scaled the previously calculated [InPTA J1909−3744 cadence and white-noise envelope](../../survey/timing/timing_readme.md) by this excess. Even if the oscillation were fully phase calibrated and both endpoint pressure-to-timing transfers worked at optimal phase as in that envelope, the excess signal-to-noise at 10⁻²² eV is below 8×10⁻⁹⁷. This last quantity is an optimistic scaling under the same local-density assumptions. It uses reported arrival-time uncertainties without fitting timing residuals. A realistic multimode halo, vacuum reference and matched density estimate introduce further identifiability questions. Finite-volume gravitational transfer must be forward-modelled for actual lines of sight. An ordinary scalar pressure line would be valuable astrophysics even if its quantum excess could not be resolved. [Khmelnitsky & Rubakov](https://doi.org/10.1088/1475-7516/2014/02/019) · [Smarra et al.](https://arxiv.org/abs/2306.16228) · [Hu et al.](https://arxiv.org/abs/2605.02172)

Run `python test_pressure.py` from this directory with NumPy and SciPy, or supply `--timing PATH --output PATH`. The numerical check uses an explicit occupation cutoff of 14 states per oscillator. The high-occupation sensitivity calculation instead uses the analytic bound and a numerically stable expression for its excess.
