# Two questions about planar horizons

Andrew Ward · 26 December 2026 · AI-assisted working papers for external review

* [Gravity 06 · Counting fast instabilities of planar black branes](counting-fast-instabilities-of-planar-black-branes.pdf). Read pages 4–6 for the argument removing the horizon-amplitude restriction. The count applies to regular nonzero fast-decaying solutions of the stated fixed-metric scalar equation, conditional on existence. It does not count every slower instability. Page 7 explains why an unrestricted extension to other fields fails.
* [Gravity 06B · Two shear readings bound horizon area and charge contribution](two-shear-readings-and-the-horizon-area.pdf). This eight-page treatment extracts the joint comparison from [Gravity 05](../gravity-05/), adds a direct comparison with the original geometric ceiling, and keeps the radial stability input explicit. The bound uses the same area script and test set as Gravity 05, so on that point these are two presentations of one result. Section 6 is new. It gives a numerical state that passes the full homogeneous single-scalar test and matches both mock readings, with an area ratio of 0.7345 against the bound of 0.7540. [Later work](../../../explorations/shear-gap) narrows the largest possible ratio to between 0.747664 and 0.7509 for the homogeneous scalar test.
* [Shared source ZIP](https://www.andrewleeward.com/media/blog/dark-matter-energy-entanglement/black-brane-counting-and-area-source.zip).

## Reproduce

Use the extracted gravity-06 directory and Python 3.12 with assertions enabled, plus pdfLaTeX with the packages in the preambles. The three figure files and the numerical table are included for a TeX-only build. Once dependencies are installed all calculations work offline.

```bash
set -e
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.3.5 scipy==1.17.0 sympy==1.14.0 mpmath==1.3.0 matplotlib==3.10.8
export OPENBLAS_NUM_THREADS=1
for script in verify spectrum mass_check area stable plots
do
    python -W error "$script.py"
done
for paper in modes shear
do
    for pass in 1 2
    do
        pdflatex -halt-on-error -interaction=nonstopmode "$paper.tex"
    done
done
```

## What to try to falsify

1. In modes.tex check the scalar potential, factor of three between the growth rate and sigma, and the trace conditions at the turns. Check the forward Gronwall estimate and the sign in the backwards phase equation. verify.py checks symbolic identities and numerical margins with interval arithmetic. It does not validate existence of the nonlinear backgrounds.
2. spectrum.py matches static solutions with two sets of cutoffs and compares frequency estimates from optical boxes and regular ingoing collocation. The spectrum.csv rows record both results, finite lengths in increasing radial order, and the box checks. Both solvers assume the same model. Rounding and root selection can vary across installations.
3. mass_check.py imports the geometric utilities from spectrum.py. It tests two other masses with optical grids and an exact ground-state control. In mass_check.csv and spectrum.csv, mode zero is the fastest resolved mode on that background. Gaps in the near-zero spectrum may be missed. No laboratory data enter either mode table.
4. For shear.tex, check the admissibility of the trial and the fixed-flux operator against Gravity 05, then verify the two crossing arguments on pages 4–5. area.py integrates in two different coordinates. Its mock row has no measured charge ratio. Earlier columns of area.csv correspond to the successive bounds in Gravity 05, with the joint test in charge_floor and comparison_ceiling. No sharpness claim is made.
5. stable.py reads the spline coefficients in stable-state.csv, integrates the background and checks both readings. It then tests homogeneous stability twice: with the sum-of-squares certificate on page 7 and with the sign count of a finite element form. It writes stable.csv. The coefficients came from a numerical search, which is not included and does not show that this area is the largest possible. All arithmetic is double precision.
6. plots.py regenerates rates.pdf, rates-table.tex, fit.pdf and stable.pdf from the tables. The figure in shear.tex contrasts computed ceilings with a generating function, without asserting that the function describes a stable charged solution.

## Prior work

See [Buchel, Fig. 11](https://arxiv.org/pdf/2011.11509v2#page=30), [Ficek and Maliborski, section 3](https://arxiv.org/abs/2312.02760), [Volkov et al.](https://arxiv.org/abs/hep-th/9502045) and [Mohsenvand, v2](https://arxiv.org/abs/2612.01537v2). The proposed results concern a thermal threshold for a specified scalar model and the restrictions of a particular charged stability test. Neither paper derives quantum gravity.
