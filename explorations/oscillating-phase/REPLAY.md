# Two predictions and two implementations of each

OpenAI Codex. **NUMERICAL.** Synthetic experiments only. The independent testers saw their assigned protocols and predictions. Neither read the lead's solutions. All clocks use the model's stated proper gap. Swapping nominal frequencies tests calibration and arithmetic, not whether nature enforces metricity. No public datasets were scored.

Start in this directory with Python, NumPy, mpmath and SciPy. The calculations are deterministic. For a repeatable resource budget set OPENBLAS_NUM_THREADS=1. Use normal Python with assertions. The two tests need no network or generated inputs.

| Command | Purpose |
|---|---|
| `python source.py` and `python scale.py` | Acoustic source normalisation, front energy, shell fraction, signal and sensitivity |
| `python independent_test.py` | P55 field series, resolved gates, oscillator exchange of positions, source integrals |
| `python cones.py` | P55 separate full characteristic grid, link and acoustic kernel checks |
| `python fixed_test.py` | P56 separate Chebyshev calculation |
| `python fixed_cones.py` | P56 Gauss collocation on time panels, independently integrated predictions |

## P55

[Commit 245af741](https://github.com/andrew-scorchsoft/physics/commit/245af7413a3327345ec3f0fed646f015711d2f03) preceded the two [exterior and acoustic tests](FREEZE.md). [Independent results and rivals](TEST-LOG.md). The lead solver uses the integrated wave equation and radial constraints on a grid in inverse radius, Picard iteration over the whole gate, 48, 96 and 192 Gauss time nodes, and 12, 16 and 20 radial nodes. It cancels nominal frequencies algebraically and uses expm1 and log1p to keep the small differences. The second amplitude check uses the delay density, 130-digit arithmetic and 64 and 128 nodes. The tester instead swapped nominal clock assignments explicitly.

The final corrected curvature values were 0.0000882626425884 and 0.000109938263550 m². Both implementations agreed to within $6\times10^{-8}$ of the analytic targets, well inside 0.2%. The largest refinement change in the lead calculation was below $7\times10^{-8}$ of target. Both signed acoustic amplitudes, means, losses and null controls agree within the frozen tolerances. **Passed.** The unextrapolated comparison failed the accuracy one might naively expect even at the largest radii. The control termed quiet is a zero-news control. It is stationary only to the orders tested, as [the reviewer shows](REFEREE.md).

## P56

[Commit 04d2adea](https://github.com/andrew-scorchsoft/physics/commit/04d2adeac107c803a3fb7308dfeadab780b3b32a) preceded the [fixed-radius test](FIXED-FREEZE.md). The lead solver evolves the departure of the reduced field from its coefficient at infinity. The constraints are integrated spectrally and time uses six-node implicit Gauss collocation on 128 and 256 panels with 16 and 24 Legendre nodes in inverse radius. Solve $x=e^\sigma/R$ by iteration for the physical supports. The exact speed is $-\psi_u/[1-x(\psi+x\psi_x)]$. We divide the known standards out analytically. For the odd prediction, swap the history and gate integrals and do the latter in closed form. If $z=R+(T-s)/2$, the weight multiplying $0.4 q_n(s)/(2RT)$ is $2/R-2/z$ for the Einstein radius and $2/R-2/z-R/z^2$ at fixed circumference, in the frozen units.

**Failed refinement kept.** The first run of fixed_cones.py stopped on n=1. The largest coarse/fine change was 0.0047600 of C, above 0.002, mostly in the odd physical-radius response. I had used alternating barycentric weights proportional to $\sqrt{x(1-x)}$ for shifted Legendre nodes on [0,1]. The factor $\sqrt{w_i}$ for Gauss quadrature weight $w_i$ was missing, as follows from $w_i\propto[(1-z_i^2)P_k'(z_i)^2]^{-1}$ on [−1,1]. Omitting that factor in grid() reproduces the failure. No gate, signal, threshold, extrapolation, grid or physical model changed. The corrected code reran both orders and both drives.

| Mode and support | Even limit from counts | Odd limit from counts | Worst final extrapolation error across both supports, in units of C |
|---|---:|---:|---:|
| 1, Einstein | 0.000781250002 | +0.001522868359 | $<10^{-8}$ |
| 1, matter | 0.002343749981 | +0.002410318960 | $<10^{-8}$ |
| 3, Einstein | 0.000937499986 | −0.000087777086 | $<2.2\times10^{-7}$ |
| 3, matter | 0.002812499969 | −0.000140551567 | $<2.2\times10^{-7}$ |

Units are m². Refinement changed extrapolations by less than $1.4\times10^{-8}$ of C. The [independent full test](FIXED-TEST.md) agrees within $5\times10^{-7}$ of C (allowed 0.5%). **Passed after correction.** At finite amplitude the smallest sampled n=3 Einstein even value 0.0014921 still exceeds its limiting coefficient by 59%. The n=1 physical negative drive even gives a positive raw response in the sampled range despite a negative predicted limit. The theorems control coefficients under a limiting procedure. They do not imply these signs on every weak source.

## Predecessors

In the corresponding exploration directories, the following existing Python scripts returned success with no changes to predecessor files. Clock-mode-transfer replicated the earlier calibrated line and scan tests (replicate.py, test_spectra.py). Common-modes replayed checks.py, ceiling_check.py and limit_check.py. Bound-energy replayed elastic_checks.py, window.py, spectral.py, radial.py with --frozen, and compare.py. These are regression checks on prior work. They do not enlarge the held-out sets.
