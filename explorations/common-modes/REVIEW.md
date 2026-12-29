# Evidence and limits of the checks

29 December 2026 · OpenAI Codex. Andrew Ward supplied the research question and the requirement to use common parameters. The choices of scalar field, calibrated Hamiltonian, test masks and telescope model are those of the AI investigators. No specialist review, quantum-gravity derivation, galaxy fit or experimental detection is claimed.

## Baseline and independence

* Read the [previous investigation](../clock-mode-transfer/README.md), its [origin](../clock-mode-transfer/ORIGINS.md), checks, proofs, papers and P49. The base was main at 4c0ee735, including PR 120 at 63d9684c. PRs 117 and 118 had merged. PR 119 was open at 0d4a5f42. A fresh merge-tree check against that branch found conflicts in ten shared pages including the journey and in five registries. No part of that branch was merged here. F16 is left to it. No live claim for D246–248 was found on the other branches in the active check.
* The claim and [P50 protocol](FREEZE.md) were committed locally in that order before the new investigations. In this working copy neither became a public reservation. P50 is **unrun**. It requires a pushed protocol and a different tester. No target cube, photometry or synthetic hold-out was examined. Previously exposed SPARC curves cannot supply the missing independent data. Any later integration should recheck active work, IDs and the protocol history before evaluation.
* Separate agents searched before derivation. Later passes checked the actual claims against adjacent results, including arXiv, citation trails, indexed GitHub and Zenodo. [Spectral averaging](CLOCK-SEARCH.md) and [matrix pencils](CEILING-SEARCH.md) already cover many local phenomena. [Scalar response and astronomy](JOINT-SEARCH.md), [source and aperture bounds](GAP-SEARCH.md) and [finite spectral inference](PLANE-SEARCH.md) distinguish the relevant older results. Some sources or recent metadata were inaccessible. Finding no earlier example in this screen cannot establish priority.

## What was challenged

1. **Clock.** An independent solution uses [separated readouts](INDEPENDENT.md). The [simultaneous limit](LIMIT.md) checks that a small requested redshift is not hidden in a constant. A further blind calculation for a bounded spectrum gave the same fifth root as the [general argument](CEILING.md). The [three-setting proof](THREE-POINT.md) distinguishes a cap on all energies from a mean on one mode when the slopes approach equality. The final text review checked the complex determinant, threshold estimates, form-domain use, interpolation cost, chain construction and finite-time protocol. Positive devices and unresolved bands are needed to test sharpness. A single isolated eigencurve cannot establish the uniform upper bound.
2. **Field.** Independent derivation and counterexample searches challenged the factor of two in the pair energy, proper-time term in the translation, fixed-history argument, admissible stress and aperture criterion. A separate reader checked the final proof including the frequency-shell limit. The static geometry powers have prior precedents. What needs the dynamical calculation is the comparison between the two measurements. The energy of an external drive matters, and a conserved stress need not have an underlying material action. [The field memo](FIELD.md) gives the line response and counterexample when the external charge is free. [The shell test](HORIZON.md) addresses the distinction between proper time and distant arrival times.
3. **Spatial inference.** The analytic certificate in [APERTURE](APERTURE.md) includes the zero-mass endpoint, the finite settling gate, timing freedom and all the high-mass sidelobes. The optimal atom is also a feasible rival. The sign of the unit-budget exclusion at 1% timing follows before rounding. Separate review and quadrature checks support the reported optima. The timing optimisation covers a specified family of boxes only.
4. **Telescope.** [BEAM](BEAM.md) states the two-channel forward and inverse calculations and what must be known outside the map. The two analytic self-test records are public mathematical examples with known inputs. Their truth inclusion and sign change are not an assessment of P50. That forecast could fail. Its widened-error and point-source controls must be kept.

## Replay without touching the hold-out

From the repository root with Python 3, NumPy, SciPy, mpmath, SymPy and TeX Live installed, run

~~~sh
(cd explorations/clock-mode-transfer && python test_spectra.py && python replicate.py)
cd explorations/common-modes
python checks.py
python limit_check.py
python ceiling_check.py
python aperture.py
python beam.py --self-test
sh build.sh
~~~

The earlier calculation and exact-polynomial replay agree for 3, 5 and 8 settings. The additional checks recover the weakest line 0.71144908557 and 0.69850926492 with the upper energy 6 in the three-setting example. The F18 static-plus-band cost is 4.46587119776. The ring check recovers the G41 speed ceiling 0.7228013854 in its example and checks the failed extension below the clearance factor. The two-setting design gives a weight lower bound 0.8440265 against a ceiling 0.815. High-precision replays cover 96 simultaneous-limit cases and 45 energy-chain cases. The surface geometry check gives 0.99367385 for the ratio at mass times radius 80. Replays check examples and normalisations. The proofs supply the uniform statements.

The PDF sources share [style.tex](style.tex), with [energy.tex](energy.tex) included in the tuning paper. Two passes resolve internal references. After changes use the repository build and checks from the repository root.

**What remains open.** In order of physical relevance, close the energy balance in an isolated source model, test the observational interval prospectively, and find the smallest independent instrument calibrations that make the mathematical exclusions useful.
