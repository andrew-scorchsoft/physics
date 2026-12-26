# What pulsar timing power can tell us about a quantum tensor state

A pulsar timing array tests correlations in pulse-arrival times across the sky. A Hellings–Downs angular correlation constrains a common tensor background under the fitted noise and gravity model. An entanglement test asks for another quantity, the coherence between distinct, counterpropagating positive-frequency modes. We calculate how these two questions differ using the NANOGrav 15-year release.

## Reproduction

Use Python 3.10 or later and NumPy. From this directory run

```sh
python pta_witness.py
```

The script downloads and checks the original 3 MB version 2.0.0 archive. For offline use give it `--archive ceffyl_data.zip`. The SHA-256 is `9784c9d047f437a138bb8ede41b6a93aa87d530e9557f7225617df4cb82068a5`. The collaboration issued this version on 7 August 2026 after correcting a sampler problem. The script integrates each released log-density over its supplied grid in log10 residual amplitude, using trapezoidal integration, and transforms the 5th, 50th and 95th percentiles. The 30 primary marginal densities integrate to between 0.999996 and 1.000022 before normalisation. `quantiles.csv` records all 30 marginal distributions' quantiles. `nuisance-control.csv` repeats the calculation for the release's HD component with additional monopole, dipole and uncorrelated common processes. Each product uses its own frequency grid. `results.json` records selected numbers.

## Occupation-equivalent power

For a timing-residual RMS amplitude per Fourier bin $\rho_i$, span $T=1/f_1$, and residual power density $S_r$, the adopted one-sided convention gives $\rho_i^2=S_r(f_i)/T$ and $h_c^2=12\pi^2 f_i^3 T\rho_i^2$. For an isotropic unpolarised free tensor field with two helicities, the short-wavelength energy per logarithmic interval is $\pi c^2 f^2 h_c^2/(4G)$. Counting modes in a volume gives $16\pi^2\hbar f^4 n/c^3$ for the same vacuum-subtracted energy, with equal mean occupation $n$ in each helicity. Equating the two gives

$$
n=\frac{h_c^2}{64\pi (t_P f)^2}
  =\frac{3\pi}{16} Tf\left(\frac{\rho_i}{t_P}\right)^2,
\qquad t_P=5.391247\times10^{-44}\ {\rm s}.
$$

Here $n$ expresses the observed classical strain spectrum in quantum units, conditional on this propagation model and on assigning the fitted component to freely propagating waves. It is neither a graviton count nor a measurement of a primordial fraction. An astrophysical binary background supplies a physical alternative. The intervals describe the collaboration's posterior including its priors. Each bin alone need not establish a detection.

| Free-spectrum bin | Frequency (nHz) | Median characteristic strain | Median equivalent $n$ (central 90%) |
| --- | ---: | ---: | ---: |
| 1 | 1.976826 | $6.597\times10^{-15}$ | $1.906\times10^{73}$ ($3.366\times10^{72}$ to $6.439\times10^{73}$) |
| 5 | 9.884132 | $7.567\times10^{-15}$ | $1.003\times10^{72}$ ($7.835\times10^{69}$ to $4.111\times10^{72}$) |

The additional spatial noise components move the first and fifth medians to $2.493\times10^{72}$ and $2.304\times10^{71}$ at 1.975621 and 9.878103 nHz. These broad changes give a useful measure of the model dependence of the numbers. Both released likelihood summaries retain power alone.

## A separable source with almost all of the pure-state coherence

Let $a,b$ annihilate distinct positive-frequency tensor modes travelling in opposite directions, with compatible polarisation basis and fixed normalisation. They are different Hilbert-space modes. The negative temporal frequency of one real strain record is its complex conjugate and does not supply the second subsystem. Write $n_a=\langle a^\dagger a\rangle$, $n_b=\langle b^\dagger b\rangle$ and $M=\langle ab\rangle$. Every state separable between the specified modes satisfies

$$
 |M|\le\sqrt{n_a n_b}.
$$

For a mixture of product states apply Cauchy–Schwarz across the mixture weights, then use $|\langle a\rangle|^2\le\langle a^\dagger a\rangle$ within each component. This moment witness is sufficient in general. In the zero-mean symmetric Gaussian family with $n_a=n_b=n$, vanishing local anomalous and intermode normal moments, the least partially transposed symplectic eigenvalue is $n+1/2-|M|$ in vacuum-variance-$1/2$ units, making $|M|>n$ sufficient and necessary there.

Three states illustrate the ambiguity. Two independent thermal modes have $M=0$. A separable ensemble of coherent products $|\alpha\rangle|\alpha^*\rangle$, with circular Gaussian $\alpha$ of variance $n$, gives $M=n$. A pure two-mode squeezed vacuum gives $|M|=\sqrt{n(n+1)}$. Each state has identical mean number spectra. These are distinct hypotheses for a measurement retaining phase. The likelihood compressed to stationary phase-averaged mean power contains no coordinate for $M$. Their uncompressed time-domain predictions can differ.

At the HD first-bin median, $(\sqrt{n(n+1)}-n)/n=2.624\times10^{-74}$. For independent Gaussian uncertainty of standard deviation $\sigma_\phi$ in the phase of $M$, the coherence falls by $\exp(-\sigma_\phi^2/2)$, so this moment certifies entanglement for the pure source only when

$$
\sigma_\phi < \sqrt{\ln(1+1/n)}=2.291\times10^{-37}\ {\rm rad}
$$

at that median. This is an illustrative condition on phase mixing of this witness, conditional on assigning all the power to that squeezed state. It does not bound the sensitivity of every measurement. A state can retain entanglement after the chosen moment ceases to certify it. Complete number-basis dephasing of the squeezed state gives a separable mixture of $|j,j\rangle$ with exactly the original joint number-counting statistics.

## Unequal observing times and a possible discriminator

At a given frequency, the two-point covariance of a real, freely evolving strain quadrature contains a stationary term proportional to $(2n+1)\cos[2\pi f(t-t')]$ and an anomalous term proportional to $2\operatorname{Re}[M\exp(-2\pi i f(t+t'))]$. Measuring a coherent sum-time term would discriminate a stationary ensemble from some phase-coherent alternatives. The coherent product mixture above explains such a term up to $|M|=n$. A positive entanglement test further requires calibrated vacuum normalisation and enough information to bound $|M|$ above the separable ceiling for the chosen modes.

Suppose propagation multiplies a slowly varying primordial anomalous amplitude by $\exp(-4\pi if\tau)$ with a frequency-independent effective conformal travel time $\tau$. Averaging over a rectangular bin $\Delta f=1/T$ gives $|\sin(2\pi\tau\Delta f)/(2\pi\tau\Delta f)|\le T/(2\pi\tau)$. Taking the measured grid's $T=16.0298$ years and an illustrative $\tau=10^{10}$ years yields at most $2.551\times10^{-10}$ of the amplitude. The NANOGrav analysis uses irregular cadence, multiple pulsars and timing fits. This rectangular-window calculation illustrates loss of a rapidly winding phase and does not estimate its actual transfer function. A narrow line, different phase history or differently prepared source can change this result.

A future targeted analysis would require retaining directional and polarisation responses to two independent travelling modes, a shared phase reference, a traceable calibration of the vacuum term, raw timing and detector response, and a predictive phase template that survives finite observing windows. One could then preregister a lower confidence bound for $|M|$ against an upper bound for $\sqrt{n_a n_b}$, including shared measurement errors, clock, ephemeris and astrophysical source models. No inference about the source of a dark scalar sector follows even if a tensor state passes this test. Such an inference requires a dynamical transfer law linking the scalar state to the tensor observable.

## Sources

- NANOGrav 15-year background analysis. [Agazie et al., 2023](https://doi.org/10.3847/2041-8213/acdac6).
- NANOGrav collaboration's corrected free-spectrum KDE release. [Version 2.0.0, 7 August 2026](https://doi.org/10.5281/zenodo.21844115). [Related sampler erratum](https://doi.org/10.3847/2041-8213/ae8764).
- Free-spectrum normalisation, especially Eq. (8). [Lamb, Taylor & van Haasteren, 2023](https://doi.org/10.1103/PhysRevD.108.103019).
- GW characteristic-strain and energy conventions, Eq. (2.22). [Romano & Cornish, 2017](https://doi.org/10.1007/s41114-017-0004-1).
- Opposite-mode primordial squeezing and finite-duration phase resolution. [Allen, Flanagan & Papa, 1999](https://doi.org/10.1103/PhysRevD.61.024024).
- Gaussian mode coherence and separability in cosmological perturbations. [Campo & Parentani, 2005](https://doi.org/10.1103/PhysRevD.72.045015).
- Adopted Planck time. [CODATA 2022 recommended values](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf).
