# T06-07 working log

All entries 2026-12-26.

## 1. Reading

- Opened as source text: arXiv 2303.07358, 2403.00051, 2408.05549, 2503.19646, 2601.20962, 2509.07058, 2611.39093.
- KNOWN (2303.07358, eq. for gamma; 2503.19646, "Results for 4D"): in D=4 the four-derivative terms do not shift
  the static tidal exponents of extremal Reissner-Nordstrom (RN). So a "finite matrix of published shifts" is a zero matrix in D=4.
  Any obstruction must come from logarithms.
- KNOWN, but unpublished: 2611.39093 (Discussion) says four-derivative corrections "leave the exponents unshifted but break
  the integrability, and then even linear tides produce a logarithm", citing a Letter "in preparation, 2026" that we could not find.
  So the four-derivative logarithm itself is not ours. The inverse question (which theories avoid it?) isn't asked there.
- 2601.20962 computes logs far from the hole (running Love numbers) in the parity-odd sector. That's a different log: ln r, not ln(r-r_h).

## 2. Kill test, written before running

Count on-shell independent photon-graviton terms from self-dual (chiral) building blocks W+, W-, F+, F-:
3 at four derivatives, 11 at six (parity even). For each, compute the exact obstruction to a smooth corrected tide.

- Kill: some nonzero combination of coefficients has zero obstruction for every l tested, and a reason why it's zero for all l.
- Planted failure the test must detect: operators that are pure field redefinitions or topological (R^2, Ric^2, Gauss-Bonnet) must
  come out as exact zeros, and a duplicated operator must reduce the rank by one.
- Reproduction: D=4 zero shifts for d1..d8, and the nonzero D=5 shift of 2303.07358.

Method: if h1 is a regular tide and h2 a singular static solution of the same l, any smooth corrected solution forces
Res_{horizon} [ second variation of the action correction (h1,h2) + background shift term ] = 0, because the left side is
the residue of a total derivative. The residue is a rational number, so there is nothing to round.

## 3. Engine built and checked

- `scripts/engine.cpp` + `tides.py`: exact tensor calculus mod p, answers rebuilt as fractions from several primes.
- First bug, caught by the reproduction step: my first normalisation W let a total derivative of a logarithm leak into the residue, and gave
  a published shift as 384/7 instead of 128/5. Cure: move the two exponents in opposite directions. Zero/nonzero results weren't affected.
- REPRODUCED: 2403.00051's appendix, taken to Z=1, gives vector-mode shifts (128/5, 1536/35) for d7 and (32/5, 384/35) for d8, zero for d2 and d6.
  We get exactly those four numbers. A separate symbolic near-horizon calculation (sympy) also gives 128/5.
- Consequence: the scorer's note "no four-derivative exponent shift in D=4" is only true for the scalar (even) modes. Vector modes do shift.
- Planted failures: R^2 gives 0 everywhere, Riem^2 = 4 Ric^2 (Gauss-Bonnet drops out), Ric.FF = 2 F^4 - F2^2/2 as the field equations demand.

## 4. Kill test result

- Four derivatives: full rank, claim survives. Purely electric holes and l=2,3 are enough.
- Six derivatives: CLAIM KILLED at linear order. Using holes of every electric/magnetic mix, 10 of the 11 terms are visible, and exactly one
  combination has zero obstruction in every channel for l=2..8:
      K = S^2 Sbar - (1/2) S tr(W+ W+) - F+ W+ W+ F+ ,  S = F+.F+ .
- I expected full rank, so this was a surprise. First worry: is K secretly trivial? No: its first-order free-energy shift on a non-extremal RN hole is
  proportional to (r+^2-Q^2)(r+^2-Q^2/2), nonzero away from extremality.
- Reason found: its four-point amplitude h+h+A+A+ is [12]^2(a^2+b^2+c^2), a=[12][34], b=[13][24], c=[14][23], the unique one allowed by N=2 supersymmetry.

## 5. From one exception to a family

- Guess: K is the supersymmetric F-term int d^4theta (W^2)^2 of N=2 supergravity. Then (W^2)^n should work as well. The ratio of the two Weyl terms is then
  forced to be n/2 : n(n-1). A blind fit to eight-derivative terms (S^2 trWW, S FWWF, (WFF)^2, S^3 Sbar, S Fb F dF dF; l=2..8) found a one-dimensional
  kernel with exactly that ratio for n=3, and fixed the last coefficient at -2.
- Formula: L_f = (1/2) f'(S) tr(W+W+) + f''(S) F+W+W+F+ - 2 f(S) Sbar. Tested with f = S^n, both n and l random elements of F_p, three primes,
  all 12 channels: always 0. n=0 and n=1 are the known trivial cases (charge rescaling, Gauss-Bonnet), which is a check, not a result.
- Second implementation (`static_check.py`, no shared code, true fractions, even tides, electric hole) agrees with every number compared and gives exact 0 for n=1,2,3,
  including at l=22/7.
- Side example that needs no calculation: the eight-derivative term (W.*W)^2. *W.W is zero in every static spacetime, so its field equations vanish on
  every static solution. It is visible to stationary (magnetic, parity-odd) tides.

## 6. Dyons

- The duality step (rotate the hole's charge, equivalently rotate the correction term) was tested by a direct calculation on a hole with
  charge ratio 3:4, no rotation used: all residues for (F^2)^2 and F^4 (six pairings each at l=2) agree, up to one overall sign convention for the angle.
- For c(S^2+Sbar^2) the two exponents gamma=l-1 shift by c b_l (cos 4phi +- 1). One goes down and one goes up whatever the sign of c.

## 7. A gap in my own argument: l=2 even tides have exponent 1

- "No logarithm" is not quite "smooth". The part h_IJ of the tide along the throat is smooth at order y^g only if (H0,H2) y^g is a combination of
  y^g g_IJ and Hess(y^g). That covers every (H0,H2) for g>=2 but only H0=H2 for g=1, which is the l=2 even mode. If H0-H2 is nonzero
  there, the tidal curvature along infalling geodesics grows like (H2-H0)/y without any log. GR has H0=H2=0 at that order. Must check K.

- Checked (`leading_response`): H0-H2 = 0 at leading order for every solvable four- and six-derivative term at l=2, K included. Gap closed.

## 8. Wrap-up

- Minimal certificate: static aligned tides with l=2 and l=3 only. l=2 alone leaves three more directions open at six derivatives.
- `verify.py` passes in 43 s.
- Changed course once: from "prove injectivity" to "explain the kernel", because the kernel turned out to be the supersymmetric term.
- Not done: non-linear tides for K, the full eight-derivative list, a short conceptual proof, a check of K's S^2 Sbar coefficient against the supergravity literature.
- Correction made while checking the write-up. My first draft called K's even-tide result proved using exact zeros at 70 values of l plus a bound on the polynomial degree. I had
  estimated that bound, not derived it, so it wasn't a proof. Replaced by `symbolic_l_even.py`: l is a symbol and the three residues are identically zero in Q(l) (21 s).
- Also added the odd-to-even pairing to `dyon_check.py`. The sign in row 6 depends on it. It passes.
- Checked the matter coefficients in 2403.00051 section 2.1: c7 + c8/4 is -1/1920 for a fermion and +1/3840 for a scalar (times q^4/(pi^2 m^4)).
- Fixed a sign convention for the F+W+F+ term in `static_check.py` (it had the opposite sign to the engine; same size, no result used it).
- The independent sympy check of the l=3 published shift was stopped before it finished. Only l=1 was confirmed that way.

## 9. After the referee's report (same day, a different agent)

Checked each point rather than taking either side's word.

- **Status "false" was wrong. Referee right.** Tested with a third program, `second_order.py`: true fractions, static 3+1 split, no code shared with the engine or the referee. K gives exactly -6 at order u^2 eps y^3 log y,
  n=3 gives -4212/35, both as the referee's floating-point run suggested. Zeros for Einstein-Maxwell theory, a field redefinition and Gauss-Bonnet. It also reproduces the four logarithms in 2612.01349 exactly.
- **Went further than the referee.** The last step was NUMERICAL in their report. It's now exact, with a written argument (Lemma 3, Theorem B), so the registered claim goes to PROVED, computer-assisted, to first order in the couplings.
  Lemma 3 covers a gap neither side had written down: that the free choices made at earlier orders can't remove the logarithm.
- **Imaginary couplings.** The referee dealt with these through an odd logarithm found numerically. The proof doesn't need it: change the charge mix instead, which rotates the phase of the coupling.
- **Family.** Values at n=1 to 10 fit (-1)^n (6/35) n(n-1)(4n-3)(6n-5). The degree bound of 4 makes this a proof, so no member escapes.
- **"Close to a test for supersymmetry" withdrawn. Referee right.** One addition: fast tides alone can't break K, by power counting, so the failure doesn't count against K being supersymmetric.
- **2612.01349 cited. Referee right.** Opened v2 and checked the formulas and the "drops out" quotation. Novelty claims for the electric four-derivative logarithms dropped. b_l credited to it.
- **1702.08458 cited. Referee right.** Opened, and the quoted sentence is there.
- **The operator count** is now written out case by case in PROOF.md instead of by one example.
- **proposals.jsonl** reworded. The two T06-07 challenges are merged into one.
- One small difference with the referee: they suggested not claiming a proof until the -6 was exact. It now is, so "PROVED (computer-assisted)" is used, with the scope stated each time.
- Statements in sections 4, 5 and 8 above that K "survives" or that the claim is killed refer to first order in the tide only. Left as written, as a record.
