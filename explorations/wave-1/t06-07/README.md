# T06-07: which theories keep a charged extremal horizon smooth?

**Question.** Take a black hole carrying as much charge as it can (an extremal hole) and let distant matter pull on it gently. In plain Einstein-Maxwell theory the
horizon stays perfectly smooth. Quantum physics adds small correction terms. Does any set of corrections keep the horizon smooth, or does only the uncorrected theory manage it?

**Answer.** The original claim is **FALSE**, in an interesting way. It's right for the first layer of corrections (four derivatives): every one of them spoils the
horizon. In the second layer (six derivatives) 10 of the 11 possible terms can be ruled out and exactly one combination survives. That one looks like the correction
allowed by N=2 supersymmetry. It's the first member of an infinite family that passes the same tests.

This is about small tides and small corrections, to first order in each. No outside specialist has checked it.

## What we claim

Notation: `F+`, `W+` are the self-dual parts of the electromagnetic field and Weyl curvature, `S = F+.F+`, `Sbar` its conjugate, `D` the covariant derivative.

| # | Statement | Status |
| --- | --- | --- |
| 1 | If static extremal holes of every size and electric/magnetic mix keep C-infinity horizons under aligned axisymmetric static tides with l=2 and l=3, all four-derivative couplings vanish and the six-derivative correction is `cK + conjugate`, with `K = S^2 Sbar - (1/2) S tr(W+W+) - F+W+W+F+`. Parity-breaking terms are included. | **PROVED** (computer-assisted, exact, unrefereed) |
| 2 | `K` is non-trivial but has no smoothness obstruction for even tides on electric holes, for every l. | **PROVED** (computer-assisted) |
| 3 | The same for odd tides and every charge mix. So the claim as registered is false at linear order. | **NUMERICAL** (exact arithmetic, random test points) |
| 4 | For every holomorphic `f`, the term `(1/2) f'(S) tr(W+W+) + f''(S) F+W+W+F+ - 2 f(S) Sbar` passes too. | **NUMERICAL** (exact; power of `S` and `l` both random) |
| 5 | With the eight-derivative term `(*W.W)^2`, every static Einstein-Maxwell solution is still an exact solution, so static tides of any strength do no new damage. | **PROVED** (two lines) |
| 6 | For the four-derivative term `c(S^2+Sbar^2)`, the exponents that start at `l-1` shift by `(c/r_h^2) b_l (cos 4phi ± 1)`, `b_l = 4l(l^2-1)/(4l^2-1)`, where `tan(phi)` is magnetic over electric charge. For a generic mix one goes down and one goes up, whatever the sign of `c`. | **NUMERICAL** (exact data, fitted formula) |
| 7 | The surviving family is exactly the N=2 supersymmetric "F-terms". | **CONJECTURE**. The four-point amplitude of `K` does match. |

**Correction to our own notes.** The registry says four-derivative terms don't shift tidal exponents in four dimensions. That's true only for the even (scalar) tides. The odd (vector)
ones do shift, and arXiv 2403.00051 already said so for electric holes.

## Why it matters, without overselling

- Smoothness of an extremal horizon is close to a test for supersymmetry in the photon-graviton sector. Ordinary charged matter fails it: 2403.00051 (section 2.1) lists the
  terms left by an electron-like fermion or a charged scalar. Their `F^4` parts, the largest for light charged matter, give a non-zero `c` in row 6 (proportional to `c_7 + c_8/4`), with opposite signs.
- Row 6 means that choosing the sign of a coupling, as in the positivity and weak-gravity arguments, can't rescue holes with a generic mix of electric and magnetic charge.
- It isn't evidence for supersymmetry, and it says nothing about black holes we can observe, which are nowhere near this charge.

## Check it

`cd scripts && python3 verify.py` takes about a minute and needs numpy and g++. It

- reproduces four published shifts (2403.00051 appendix, taken to zero spin): 128/5, 1536/35, 32/5, 384/35;
- checks that trivial terms give zero and a planted duplicate is caught;
- recalculates the ranks, `K` and the family;
- checks the charge-rotation step directly on a mixed-charge hole;
- repeats the key numbers with a second program (`static_check.py`) that shares no code and uses true fractions.

`python3 symbolic_l_even.py` (about 20 seconds, needs sympy) proves row 2 with `l` left as a symbol. The reasoning is in [PROOF.md](PROOF.md).

## What would change our mind

A second program disagreeing with a rank in `classify.py`, a missing on-shell term in the six-derivative list, or a non-zero residue for `K` with odd tides at some `l`.

## Limits

- First order in the couplings and in the tide. We haven't tested whether `K` survives non-linear tides. (Row 5 is the only all-orders statement.)
- One photon, four dimensions, no cosmological constant, no light neutral particles. Loops of massless particles, which give non-local terms, are left out.
- "Not smooth" isn't "destroyed". A logarithm at l=2 first shows up as `y^3 log y`, which leaves the curvature finite. We didn't calculate which shifts make tidal forces blow up.
- The aim holds only for tides sharing an axis: 2611.39093 reports that off-axis tides spoil even uncorrected Einstein-Maxwell horizons at third order, citing a Letter we couldn't find.
- The classification stops at six derivatives. At eight, static tides alone can't pin down the theory (row 5).

## Closest earlier work

All opened on 2026-12-26 as arXiv source, unless noted.

- **2403.00051** (Horowitz, Kolanowski, Remmen, Santos): four-derivative exponent shifts for electrically charged spinning holes, including the vector shifts at zero spin. No six-derivative
  terms for charged holes, no magnetic charge, no inverse question.
- **2303.07358**, **2503.19646**: no shift for scalar tides in four dimensions. In fairness, both papers say it's scalar perturbations they study.
- **2611.39093** (Discussion): states that four-derivative corrections make "even linear tides produce a logarithm", citing a Letter "in preparation". **So the four-derivative logarithm isn't our discovery.**
  We add which terms cause it, the closed form and the inverse statement.
- **2601.20962**: logarithms far from the hole for parity-odd tides, a different effect.
- **2408.05549**, **2509.07058**, **2503.06005**: exponents in other dimensions or for pure gravity.
- **hep-th/0009234** (abstract only): supersymmetric multi-centre solutions with holomorphic Weyl-squared terms are built from harmonic functions. This makes half of row 3 plausible in advance (the tides made by other
  extremal holes), but not the other half, since general tides break supersymmetry.
- **1906.07734** (abstract only): four-derivative one-loop protection in N>=2 supergravity. **hep-th/9307158** (abstract only): names the F-term series `W^{2g}`.

Searches: tidal or scaling exponents with EFT corrections, extremal RN with four- or six-derivative terms, supersymmetric protection of horizons, N=2 F-terms and horizon regularity, and the
unpublished Letter by title. None turned up the inverse question or the family in row 4. That isn't proof they're new: an N=2 supergravity specialist should look first.
