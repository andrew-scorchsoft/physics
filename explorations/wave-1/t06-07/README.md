# T06-07: which theories keep a charged extremal horizon smooth?

**Question.** Take a black hole carrying as much charge as it can (an extremal hole) and let distant matter on a single axis pull on it gently. In plain Einstein-Maxwell theory,
the standard theory of gravity plus electromagnetism, the horizon stays perfectly smooth. Quantum physics is expected to add small correction terms. Can any set of corrections keep the
horizon smooth, or does only the uncorrected theory manage it?

**Answer.** Only the uncorrected theory manages it, as far as the claim goes (corrections with four or six derivatives, to first order in their size). Every correction leaves a mark on the horizon.
All but one show up as soon as the tide is switched on. The exception, a single six-derivative term we call `K`, hides at first order in the tide and gives itself away at second order. The mark is mild:
the curvature stays finite, but it can't be differentiated for ever.

**Status: PROVED**, computer-assisted, for that scope. No outside specialist has checked it. An earlier version of this page called the claim false, because it had tested tides only to first order. An AI referee caught that.

## What we claim

Notation: `F+`, `W+` are the self-dual parts of the electromagnetic field and Weyl curvature, `S = F+.F+`, `Sbar` its conjugate, `y` the distance from the horizon, `P_2` the quadrupole shape. Everything is to **first order in the couplings**.
"Aligned" tides are static, share the hole's axis, and don't make it spin.

| # | Statement | Order in the tide | Status |
| --- | --- | --- | --- |
| 1 | If extremal holes of every size and electric/magnetic mix keep C-infinity horizons under aligned l=2 and l=3 tides, all four-derivative couplings vanish and the six-derivative correction is `cK + conjugate`, `K = S^2 Sbar - (1/2) S tr(W+W+) - F+W+W+F+`. Parity-breaking terms are included. | First | **PROVED** (computer-assisted) |
| 2 | `K` has no smoothness obstruction for even tides on electric holes, for every l. | First only | **PROVED** (computer-assisted) |
| 3 | The same for odd tides and every charge mix. | First only | **NUMERICAL** (exact arithmetic, random test points) |
| 4 | `K` fails. On an electric hole with `r_h = 1` and Lagrangian `R - F^2 + eps K`, an l=2 tide with `F^2 = F0^2 (1 + u y P_2 + ...)` forces the term `-6 u^2 eps y^3 log(y) P_2` into `F^2/F0^2`. | Second | **PROVED** (computer-assisted, exact fractions) |
| 5 | **So the registered claim holds**: through six derivatives only the theory with every coupling zero passes, up to field redefinitions. | First and second | **PROVED** (from 1 and 4) |
| 6 | For holomorphic `f`, the term `L_f = (1/2) f'(S) tr(W+W+) + f''(S) F+W+W+F+ - 2 f(S) Sbar` passes too. | First only | **NUMERICAL** (exact; power of `S` and `l` both random) |
| 7 | Every non-trivial member of that family fails. For `f = S^n` the coefficient in row 4 is `(-1)^n (6/35) n(n-1)(4n-3)(6n-5)`, zero for whole `n` only at the trivial cases n=0, 1. | Second | **PROVED** (computer-assisted) |
| 8 | With the eight-derivative term `(*W.W)^2`, every static Einstein-Maxwell solution is still an exact solution, so static tides of any strength do no new damage. The claim can't be extended to eight derivatives as it stands. | All | **PROVED** (two lines) |
| 9 | For `c(S^2+Sbar^2)`, the exponents that start at `l-1` shift by `(c/r_h^2) b_l (cos 4phi ± 1)`, `b_l = 4l(l^2-1)/(4l^2-1)`, where `tan(phi)` is magnetic over electric charge. For a generic mix one goes down and one goes up, whatever the sign of `c`. The l-dependence `b_l` is already in 2612.01349. We add the mixed-charge factor. | First | **NUMERICAL** (exact data, fitted formula) |
| 10 | `L_f` is exactly the family of N=2 supersymmetric "F-terms". | - | **CONJECTURE**. Only the four-point amplitude of `K` has been matched. |

**Correction to our own notes.** The registry says four-derivative terms don't shift tidal exponents in four dimensions. That's true only for even (scalar) tides. The odd (vector)
ones do shift, and arXiv 2403.00051 already said so for electric holes.

## Why it matters, without overselling

- A smooth horizon under aligned tides is a special property of Einstein-Maxwell theory itself. No correction with six derivatives or fewer shares it.
- It isn't a test for supersymmetry. An earlier version said it nearly was. If `K` is the supersymmetric term, as we suspect, supersymmetric corrections spoil the horizon as well.
  In fairness to supersymmetry, the damage needs "slow" tides (those starting at `y^(l-1)`), which the supersymmetric multi-hole solutions of the uncorrected theory don't have. With only "fast" tides `K` does no harm (Remark in [PROOF.md](PROOF.md)).
- Row 9 means that choosing the sign of a coupling, as in the positivity and weak-gravity arguments, can't rescue holes with a generic mix of electric and magnetic charge.
- It says nothing about black holes we can observe, which are nowhere near this charge.

## Check it

`cd scripts && python3 verify.py` takes one to two minutes and needs numpy and g++. It

- reproduces four published exponent shifts (2403.00051 appendix, taken to zero spin) and four published logarithms (2612.01349 supplement), all exactly;
- checks that trivial terms give zero and a planted duplicate is caught;
- recalculates the ranks, `K` and the family;
- finds the second-order logarithms in true fractions (`second_order.py`, a separate program), with three controls that must give zero and do.

`python3 symbolic_l_even.py` (about 20 seconds, needs sympy) proves row 2 with `l` left as a symbol.
The referee's separate floating-point programs in `scripts/referee/` agree with rows 1, 4 and 7 (n=2, 3). Their report, [REFEREE.md](REFEREE.md), judges the version before this one.

## What would change our mind

A program finding no `u^2 y^3 log y` term for `K`, a second program disagreeing with a rank in `classify.py`, or an independent six-derivative on-shell term missing from the list in PROOF.md.

## Limits

- First order in the couplings. For fixed couplings this is the leading effect on large holes. We say nothing about strong corrections.
- "Every coupling zero" means zero after field redefinitions and total derivatives, which change nothing physical.
- One photon, four dimensions, no cosmological constant, no light neutral particles. Loops of massless particles, which give non-local terms, are left out.
- "Not smooth" isn't "destroyed". `y^3 log y` leaves the curvature finite. We didn't calculate which exponent shifts make tidal forces blow up.
- That Einstein-Maxwell theory itself passes for aligned tides of every strength is Zhang's result (2612.01349), not ours. We checked it only to second order for one l=2 tide. Tides on different axes spoil even that theory at third order (same paper).
- Rows 1 and 5 use holes of every charge mix. We don't claim electric holes alone would do.

## Closest earlier work

Opened on 2026-12-26 as arXiv source, unless noted.

- **2612.01349** (Zhang, v2 of 20 December 2026), "Horizon Resonances Give Black Holes Cubic Love Numbers". The supplement section "Keeping the exponents and changing the logarithms" gives the four-derivative logarithms for static tides on electric holes,
  `kappa_2 = -(24/35)(20a+31d)` and `kappa_3 = -(10/21)(44a+67d)`, with a formula fitted for other l. Those two already force `a = d = 0`, so **much of the four-derivative half was known**. In fairness, the paper doesn't ask which
  theories stay smooth, says its `b` term "drops out in the static electric sector", and has no odd tides, magnetic charge or six-derivative Weyl terms. Those, the converse statement and the six-derivative result are what we add.
- **2611.39093** (Discussion): says four-derivative corrections make "even linear tides produce a logarithm", citing a companion Letter by Zhang. 2612.01349 has that content.
- **2403.00051** (Horowitz, Kolanowski, Remmen, Santos): four-derivative exponent shifts for electrically charged spinning holes, including the vector shifts at zero spin. No six-derivative terms for charged holes, no magnetic charge.
- **1702.08458** (Charles, Larsen, Mayerson): "supersymmetry does not allow for a W^2 term in the four-derivative action". This is the ordinary reason no supersymmetric term survives at four derivatives.
- **2303.07358**, **2503.19646**: no shift for scalar tides in four dimensions. In fairness, both papers say it's scalar perturbations they study.
- **2601.20962**: logarithms far from the hole for parity-odd tides, a different effect. **2408.05549**, **2509.07058**, **2503.06005**: exponents in other dimensions or for pure gravity.
- **hep-th/0009234**, **1906.07734**, **hep-th/9307158** (abstracts only): supersymmetric multi-centre solutions with holomorphic Weyl-squared terms, four-derivative loop protection, and the F-term series `W^{2g}`.

We found no earlier example of the converse statement, of `K` as the exception at first order, or of its second-order failure. Searched on 2026-12-26 with general web search and arXiv: tidal or scaling exponents with EFT corrections, extremal
Reissner-Nordstrom with four- or six-derivative terms, supersymmetric protection of horizons, N=2 F-terms and horizon regularity, second-order static tides with corrections, and which theories keep extremal horizons smooth. That isn't proof there's none. An N=2 supergravity specialist should look.
