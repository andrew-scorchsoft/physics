# Search and verification notes for the pulse manuscript

27 December 2026. The searches covered web-indexed papers, full-text arXiv searches, targeted GitHub and Zenodo queries and recent results. The scope includes the [preceding searches](../../PRIOR.md) on linear scattering, smooth and shell crossflow and the chosen angular theory. This is a working bibliography, with no exhaustive priority certification. The paper is a research draft and has no specialist review.

## Questions compared

* **Which quantities can increase along a black-hole horizon?** [Hayward](https://arxiv.org/pdf/gr-qc/9408002) describes spherical mass and trapping. [Dafermos, §5](https://arxiv.org/pdf/gr-qc/0403032) studies an outermost apparent horizon and a Penrose inequality. [Ashtekar and Krishnan](https://arxiv.org/pdf/gr-qc/0407042) review dynamical-horizon flux. The mass budget on the outer tube uses this established framework.
* **Do mass estimates and redshift suppress a linear prediction?** [Dafermos, pp. 14–15](https://arxiv.org/pdf/gr-qc/0209052#page=15) discusses mass growth changing the redshift regime. [Dafermos and Rodnianski, §§4–6](https://arxiv.org/pdf/gr-qc/0309115#page=18) use a renormalised mass, a characteristic wave derivative and redshift estimates for self-gravitating waves. [Costa](https://arxiv.org/pdf/2005.03434) treats trapped-surface formation with a positive cosmological constant. We use the same kinds of estimates. The observable here is the advanced-time delay across a regular bottleneck, constrained by an earlier signal through a spacelike slice.
* **What scattering result is already known?** [Kehle and Shlapentokh-Rothman, §3.4](https://arxiv.org/pdf/1804.05438#page=21) prove injectivity of interior reflection in a linear charged black hole. [Dafermos and Shlapentokh-Rothman, §7.2](https://arxiv.org/pdf/1512.08260#page=23) use translated exterior signals and linear blueshift in Kerr. Neither is the one-exterior mass balance in the quadratic collar. [Bahamonde](https://arxiv.org/pdf/2604.15758) gives the fixed-norm angular construction. The present proof needs only its spherical stress structure, together with the specified additional scalar.
* **What is known about absorption and transmission?** [Malec, Ó Murchadha and Chmaj](https://arxiv.org/pdf/gr-qc/9712022) bound the backscattering of outgoing spherical radiation. [Boonserm and Visser](https://arxiv.org/pdf/0806.2209) give frequency-dependent transmission bounds on a fixed Schwarzschild geometry. [Guzmán and Lora-Clavijo](https://arxiv.org/pdf/1201.3598) compute nonlinear accretion of spherical scalar profiles with varying wave number and width. The manuscript compares accumulated incident energy and the increase in marginal mass up to the same advanced time, starting from an unperturbed ingoing cone.

Searches included renormalised Hawking mass, apparent horizon, scalar field collapse, redshift transport, null flux, compact pulse, trapped region, advance time delay, almost degenerate horizons, mass inflation, one-sided Cauchy horizon scattering, greybody factors, time domain transmission, finite time absorption, scalar wave backscatter and nonlinear spherical accretion. We found no earlier example in the sources checked of the specific return-flux and delay estimates for this angular theory or the finite-window exponential lower bound for accumulated mass transfer. The elementary energy identities and the general suppression of a linear prediction by backreaction are known in other settings. No claim of priority for the methods.

**What does the inverse-square power mean?** The low-energy scalar cross section is known from [Das, Gibbons and Mathur](https://arxiv.org/pdf/hep-th/9609052), and frequency-dependent transmission bounds are established. A quadratic suppression of transmission for small frequency on a fixed background should therefore be expected. The manuscript's claim concerns an infimum over compact incoming radiation, the same finite window for incident energy and marginal mass gain and a variable amplitude below any positive ceiling. The absorbed fraction has a lower bound throughout this class. A linear construction and a finite-time nonlinear small-amplitude limit give the matching upper order. We found no earlier example in the sources checked of that combination, which is more specific than the known frequency scaling. Searches did not establish priority.

## Reproduction

Run the following from the repository root using Python with NumPy, SciPy 1.12 or newer and SymPy.

~~~sh
OPENBLAS_NUM_THREADS=1 python explorations/horizon-information/exterior_check.py
~~~

The symbolic calculations derive the null connection and verify the scalar, mass and radial transport identities. A radial comparison uses strong synthetic profiles with both signs of scalar gradient, including large displacements and substantial attenuation of the null lapse. The static delay check resolves the shrinking minimum by an arctangent change of variables. The initially Schwarzschild test solves a time-dependent characteristic equation, integrating the radial mass constraint on each slice. It independently integrates the flux law on the moving marginal tube and compares that with the geometrical mass increase. None of these numerical comparisons implements exterior-to-interior propagation through the full angular model.

The integral estimates were checked by other AI readers. These are analytic arguments with supporting calculations. There is no observed signal, measured astrophysical bound, proof assistant certificate or completed nonlinear scattering construction at the minimum. See [the timing note](../../timing.md) for the earlier compact-collar comparison and its limitations.

## Additional checks

Two approaches to bounding the radial characteristic norms were compared. Extending the horizon trace inwards and applying the integrated mass balance at each fixed radius gave a direct proof of the polynomial estimate. Separate readers checked the inverse Volterra construction, energy contraction used for compact cutoffs, propagation of the remaining mass equation and finite-time Picard estimates. The exterior numerical code uses a second grid and quadratic grading for the long pulse. Doubling resolution on that case changed the absorbed fraction by about 0.000022. It tests the equations on representative smooth-in-the-window profiles, without numerically optimising over the traces in the sharpness theorem.

## Two endpoint conventions

A further search on 27 December 2026 checked spherically symmetric absorption fractions, incoming characteristic data, transmission and backscattering from Schwarzschild, finite advanced time, wave duration, time-dependent horizons, Poincaré inequalities with one fixed endpoint, and zero-mean constraints. Web-indexed articles, arXiv, Zenodo and GitHub results were included. The spectral inequalities and the low-frequency power have known mathematical and physical antecedents. The paper derives the constants from the time-domain comparison. We found no earlier example in the sources checked of the combination of the same-time mass fraction, nonlinear comparison with a linear operator, and two leading coefficients distinguished by the endpoint condition. Searches can miss equivalent formulations.

Two readers checked the positive comparison and the denominator in the finite-time operator formula. A separate derivation recovered the constrained eigenvalue condition and reviewed the uniform bounded-radius argument for the compact case. The script [inverse_check.py](inverse_check.py) checks profiles in the linear limit at 128 and 256 intervals. The scaled fractions at duration 10,000 on the finer grid are 9.8876 and 80.9669. These are upper examples approaching the analytical limits, with only the incident endpoints constrained in the second numerical test. Density and small-amplitude arguments in the text are needed to pass to the prescribed compact nonlinear class.

Run from this directory with Python 3, NumPy and SciPy.

~~~sh
OPENBLAS_NUM_THREADS=1 python inverse_check.py
~~~

## Version 2 · 27 December 2026

These notes were written for version 1. The independent review then found the closest source, which our first search missed: [De Cesare and Oliveri](https://arxiv.org/abs/2305.04970). Their equations (3.12) and (4.2) give the mass gained from a slowly varying weak pulse. All four long-pulse constants follow formally from it. Version 2 credits them. [The search behind this](../../independent-review/literature/G27-G28.md) lists what was opened.

Version 1's interior result is now [a separate note](../delay/early-pulse-and-delay.pdf). The script `individual_pulse.py` here reproduces the example of a pulse that self-gravity makes bounce slightly more.
