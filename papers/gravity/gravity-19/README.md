# Bounded forces and charged horizons

**Gravity 19 · Version 1, 27 December 2026 · Research draft for review**

[Paper (PDF)](bounded-forces-and-charged-horizons.pdf) · [Source](manuscript.tex) · [Prior work](PRIOR-WORK.md) · [Exact checks](check_bounded.py)

**D42 asks whether the two extra bounds restore finiteness. Our proposed answer is no.** The scalar force, Maxwell coefficient and its reciprocal stay bounded on the entire real field line. Even the first derivatives of the potential and both gauge functions tend to zero as the magnitude of the field increases. A single specially chosen analytic action still admits infinitely many different area densities at fixed mass density, charge density and chemical potential. Temperature varies and would distinguish the areas.

## What to check

- [Construction](profile.tex) and [positive superpotential root](barrier.tex). Replace the steep electric profile of [Gravity 17](../gravity-17/) by an almost linear one. The small quadratic term matters for the sign of the root and the energy test.
- [Stability](modes.tex). A new total derivative bridges the two energy estimates from [Gravity 16](../gravity-16/). The result excludes exponentially growing ingoing, source-free Fourier modes under that paper's assumptions. It gives no nonlinear stability guarantee.
- [Analytic matching](law.tex). The construction uses [Gravity 15](../gravity-15/) to restore every exact match. It also controls first derivatives through all the changes on the real line.
- [Necessary condition](plateau.tex). On a ray where the neutral limit runs to infinite field, write the limiting potential as −6L². If the reciprocal Maxwell coefficient has a limit, it must be L divided by the limiting horizon coordinate, whose cube is 12L/5. The proof permits turning charged profiles under the full homogeneous energy test. It leaves finite stationary endpoints open.

Parallel AI-assisted derivations and critical readings checked the algebra and arguments. The result remains conditional on earlier drafts, without outside specialist review. It makes no calibrated observational prediction.

## Reproduce

From this directory, use Python 3.10+ with SymPy and TeX Live with Latin Modern, TikZ, titlesec and microtype.

```sh
python check_bounded.py
pdflatex -halt-on-error -jobname=bounded-forces-and-charged-horizons manuscript.tex
pdflatex -halt-on-error -jobname=bounded-forces-and-charged-horizons manuscript.tex
```

The script runs the inherited local checks and tests exact algebra. It cannot certify the limits, existence argument or physical mode assumptions.

## Open question

Can the same phenomenon occur with globally bounded second derivatives of the potential and Maxwell coefficient? [Section 16](context.tex) shows where the present example violates the extra restriction.

**Follow-up.** [Gravity 20](../gravity-20/) gives a conditional negative answer to D53. The first three derivatives of the couplings can tend to zero at both ends of the real field line.
