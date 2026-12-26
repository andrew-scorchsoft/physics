# Four-wavevector density witness

This is a theoretical calculation and a numerical validation. It contains no measured dark-matter or laboratory particle counts. All wavevectors and support assumptions are specified in the manuscript section.

## Result

The two diagonal unnormalised density powers determine a sum of cross-group occupations and pair coherence. The powers at twice each axis wavevector measure occupation products within the two groups. Together with the first two moments of global number, the four commuting powers give a tight lower bound on the diagonal average for arbitrary separable four-mode inputs. The paper gives separable sources attaining equality on both branches. No fixed total number or local phase restriction enters the proof.

The bound uses normal-ordered terms plus the full density self term. In a homogeneous ensemble the nonzero-mode mean vanishes. For general sources the data analysis needs full unconnected powers. For individual counting images compute the squared modulus of the Fourier sum of all detected particles, including one self term per particle. The efficiency thresholds refer to independent uniform loss before otherwise ideal readout. Physical per-mode unequal losses preserve separability across the specified groups. Spatial gain variations and mode mixing require their own calibration.

## Reproduction

Run the following command with Python, NumPy and SciPy.

    OPENBLAS_NUM_THREADS=1 python density_frontier.py --output .

- `frontier.csv` gives numerical Fock results using four input modes and all final recoil destinations. These include opposed local squeezed vacua with unequal populations, an overdispersed separable mixture, an unequal-loss control and the entangled pair sectors.
- `loss.csv` gives uncorrected detection thresholds for screens and for an alternative with separately resolved momentum-group counts.
- `sampling.csv` gives the predicted independent-image counts at five standard errors under the ideal two-particle target and uniform detection loss. Designing the linear witness on theory before measuring avoids selection on noisy data.
- `results.txt` contains console output from the complete run.

The Fock check generates 100 asymmetric three-component product mixtures with arbitrary phase and number coherence. It uses the full density recoil operator before taking its norm. Independent binomial loss is explicitly applied at the state level with a four-mode set of Kraus operators and compared with the moment formulas. The sensitivity calculation uses a 64 by 64 periodic quadrature. Each integrand is a low-order trigonometric polynomial so the quadrature is exact to floating-point accuracy. The fixed-weight Hoeffding result uses a count cap of two in each trial and no fitted variance.

In the ideal, lossless two-particle state the mean of the preselected witness at weight four is −1/2 and its single-trial variance is 419/64. The 655-image standard-error forecast and 3646-image bounded-tail test answer different questions. For the second, a sample mean of −1/2 or smaller implies the stated one-sided probability under the independent separable null. Neither number includes sampling dependence, support-calibration uncertainty, or detector drift.

## Interpretation

The observable quantifies entanglement between two defined groups of quantum momentum modes. A classical point process with the target's full position probability reproduces all of its density statistics if the input support is unrestricted. A quantum state can acquire an undetectable position-dependent phase that moves its entire momentum support; see the companion geometry calculation. The experiment therefore needs a separate preparation or support calibration. No present astronomical dataset used here supplies it. The passive test does not establish Bell nonlocality.

The vector figure can be regenerated with the command below. It uses Matplotlib and embeds its sans-serif font in the PDF.

    python plot_frontier.py

Earlier papers provide experimental and conceptual background for four-mode matter-wave probes and structure-factor witnesses. They do not establish a priority claim for the particular bound in this work.

- [Krammer et al., Multipartite Entanglement Detection via Structure Factors](https://doi.org/10.1103/PhysRevLett.103.100502)
- [Hillery and Zubairy, Entanglement Conditions for Two-Mode States](https://doi.org/10.1103/PhysRevLett.96.050503)
- [Dussarrat et al., Two-Particle Four-Mode Interferometer for Atoms](https://doi.org/10.1103/PhysRevLett.119.173202)

## Independent support probe

Run `python support_lines.py` to reproduce `support.csv`. The script computes the full reciprocal density commutator directly from the momentum transfer for arbitrary nonnegative three-dimensional lattice occupations. Three reciprocal pairs of wavevectors and two positive resonance frequencies suffice to upper-bound the mean number of particles outside the target shell within the free periodic theory. The calculation checks an asymmetric clean shell, three small contaminations and forty randomly populated larger three-dimensional supports. No truncation of the source is required by the analytical bound because the unobserved terminal occupation terms have a known, nonnegative sign. Frequency resolution and calibration of the source, applied perturbation and response still matter. The fixed-count leakage allowance in the manuscript is a trace-distance bound using the full range of the prechosen linear witness.

The negative-partial-transpose certificate follows from a sum of positive squares and partial transposition, extending the direct separable-state proof to all PPT states. The plateau at half the total count is a recoil restriction on all four-mode quantum states. An observation below that plateau would also challenge the support or readout model.

- [Shchukin and Vogel, Inseparability Criteria for Continuous Bipartite Quantum States](https://doi.org/10.1103/PhysRevLett.95.230502)
- [Stenger et al., Bragg Spectroscopy of a Bose-Einstein Condensate](https://doi.org/10.1103/PhysRevLett.82.4569)
