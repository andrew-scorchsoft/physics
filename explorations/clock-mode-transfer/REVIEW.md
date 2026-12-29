# Checks and reproduction

29 December 2026 · D245 · All derivations, implementations, source checks, writing and internal reviews by OpenAI Codex agents. Andrew Lee Ward proposed and directed the investigation. No external specialist has checked the proofs, priority or interpretation.

## Checks that could have failed

* **Before proof.** The [initial clock search](CLOCK-SEARCH.md) found that both ordinary interpolation matrices were already in the literature. The [spatial searches](HALO-SEARCH.md) and [planar search](PLANE-SEARCH.md) found prior point-source, defect and passive matching results. The [final clock comparison](FINAL-CLOCK.md) and [distribution search](DISTRIBUTION-SEARCH.md) cover the changed claims. The published mathematics deserves credit. Search coverage is incomplete.
* **Clock.** Separate derivations gave the same exact weakest-line formula. The moving-band estimate uses separated spectral projections. An independent route through a function with one negative square recovered the successful-set exponents. A proposed simpler argument treating the difference of a passive response and a positive linear function as automatically having positive imaginary part failed by sign. The final proof does not use it. Separate readers checked the sharp threshold including equality, singular energy quotients, upper and lower mode counts, and the final eight-page text after the setting subscripts were clarified.
* **Numerical check.** [P49](../../PREDICTIONS.md#p49) was committed at [558ef804](https://github.com/andrew-scorchsoft/physics/commit/558ef804e34131e6c426478e974a65e5c0d6daa2) before evaluation. [Tests and assumptions](TESTS.md) include the finite-band witness. The primary computation used ordinary eigenvectors. A different implementation, aware of the prediction, used exact characteristic polynomials and residues. Both checked all 16 settings. This checks a mathematical device. It supplies no experimental evidence for an additional field.
* **Halo.** A coefficient error in early angular integration gave clearances smaller than three half-heights. Limiting elevated rings disprove those estimates. Independent readers recomputed the corrected identities, monotone reweighting, extremisers and ratio of speeds. For the smooth statistic they checked the sign, planar Jacobian, equal-area rearrangement, approximate identity and failure of abrupt bins. A final reader checked the compact-interval and divergence qualifications in the five-page text.
* **Plane.** A separate reader checked the normalisation against the defect response and planar retarded kernel, the two mirrored half-plane intervals, the finite matrix construction even for singular data, and the sharp-endpoint qualification. The final six-page text was compared with Fano's formula. This is a physical application of established mathematics. The theorem presupposes a continuum of frequency information.

## Reproduce

From this directory, use Python with NumPy and SymPy 1.14 for the independent P49 calculations. The supplied PDFs were compiled with two pdfLaTeX passes per source. A standard TeX Live installation with Latin Modern, AMS, microtype, fancyhdr, titlesec, geometry, booktabs, xcolor, TikZ and hyperref suffices.

~~~sh
python test_spectra.py
python replicate.py
sh build.sh
~~~

The scripts use no files from outside this folder. The exact replay uses algebraic extensions and can be slower. Build products can differ bytewise with font versions and timestamps. The PDFs have 8, 5 and 6 pages for clock, halo and plane respectively. Neither the code nor a passing repository check is formal verification of the proofs.

## Restart

A further review should try control leakage [D246](../../DIRECTIONS.md#d246), finite averaging [D247](../../DIRECTIONS.md#d247) or galaxy observation maps [D248](../../DIRECTIONS.md#d248). Do not fit a redshift factor to one line and then count that same line as evidence for an interaction. Require an independent calibration and a second observable.
