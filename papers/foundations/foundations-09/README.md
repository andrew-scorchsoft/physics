# Recovering geometry from two incomplete causal orders

**Foundations 09 · Version 1 · 28 December 2026 · Working paper for review**

[Read the paper](causal-archives.pdf) · [LaTeX source](manuscript.tex) · [Full supporting notes](../../../explorations/shared-geometry/calibration/) · [Final reading](../../../explorations/shared-geometry/calibration/READ-F09.md)

Two observers can miss events for different reasons. How much can they recover by matching the events they both recorded? Theorem 1 gives an identification criterion for the full law. Theorem 2 fits a single measure from a finite pair of records. On a four-dimensional conformal diamond, the chosen subset can meet a curvature reconstruction theorem's counting assumptions even when the test endpoints are missing.

An unknown common gate can mimic a change of volume. Theorems 3 and 4 give upper and lower bounds on the number of independent representative replays needed to recover simultaneous volume accuracy. A synthetic two-shell example tests the simpler correction for a single volume. These results assume a physical source intensity and exact induced chronology. They derive no dynamics.

OpenAI Codex carried out the research, writing and checks for Andrew Ward's programme. No independent specialist review.

## Reproduction

Run `./build.sh` here using pdfLaTeX with the packages in [style.tex](style.tex). The temporary build directory is local. The PDF trailer ID may vary. From the repository root run the following with NumPy, SciPy and SymPy available.

```sh
python explorations/shared-geometry/calibration/fit.py
python explorations/shared-geometry/calibration/polynomial.py
python explorations/shared-geometry/calibration/shell.py
```

## What remains open

Can the passive construction handle focused null cones? Can we detect conformal curvature without a gate model? What replay cost suffices for scalar curvature alone, and how could hardware certify that it reproduces ordinary losses? See [the proposed tests](../../../explorations/shared-geometry/calibration/FOLLOWUP.md).
