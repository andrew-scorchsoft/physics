# Referee report: T02-102

2026-12-26. I had no part in the work. I attacked the claims from their statements alone, then read the proofs line by line, ran the author's scripts and wrote my own in `referee/check.py` (no shared code, about a minute).

## Verdict

**Holds, with changes.** All five claims survive. The proofs are correct. One sentence in the README's plain-English answer is false, one limiting case (D = 4) is mis-stated, and a published disagreement about the key input isn't mentioned.

The mathematics (claims 1, 3 and 4) stands on its own. Claims 2 and 5 also rest on other people's supersymmetry results, which I checked in two ways. Claim 2 is a short step from two published statements. A specialist may well call it folklore, as the README already says.

## Claim by claim

| | Claim, as it should read | Verdict | Label |
| --- | --- | --- | --- |
| 1 | If the smeared rule 1 holds for all small enough eps, then sum rho/m^6 converges and equals g2 | Holds | PROVED |
| 2a | g2 = 0 in 11D from supersymmetry beyond four points | Holds | KNOWN (1009.0743 section 2) |
| 2b | So under smeared rule 1 no massive state couples to two gravitons in 11D. If also s^2 F -> 0 at some t < 0, gravity itself switches off | Holds | PROVED, given 2a |
| 3 | The g2 rule at each separate t < 0 isn't enough. A power bound at t = 0 *together with* room to spare at t < 0 is | Holds if reworded | PROVED |
| 4 | "F/s^2 bounded" isn't enough, using four-point conditions alone | Holds | PROVED |
| 5 | For 4 <= D <= 11, g0 and g2 in Planck units can't both be independent of the scalar fields | Holds, with a small repair at D = 4 | PROVED, given 1009.0743 |

## Best attacks

1. **Uniformity in spin and mass.** At large spin with J eps/m fixed, the kernel becomes a Bessel transform that oscillates. If it went negative for some tower of states, claim 1 would fall. It doesn't. The author's proof removes the spin before any estimate: a function that is positive definite in flat space stays so on every sphere. My own scan, up to impact parameter 2 J eps/m = 40, found no negative value with the author's weight (1-r)^N q^(D-3) dq, nor with a plain (1-r)^N dq.
2. **A spike at t = 0.** Couplings spread evenly over all impact parameters are invisible at t < 0. This breaks the unsmeared version, which is claim 3, and can't break the smeared one.
3. **The 2010 input.** Later papers say supersymmetry *allows* D^4R^4 in 11D. This was the most serious threat. It ends in the author's favour, as set out below.
4. **The README's "mild condition".** This one succeeded. See fault 1.

## The proofs, step by step

**Setting.** The residues are right: the graviton pole is -kappa^2/(t w), so it drops out of every rule with k >= 0, and f_1(0) = 2 g2. The scalar Gegenbauer expansion with positive weights is right in every D, because two massless multiplets of 256 states make exactly one long massive multiplet times an orbital part.

**Theorem A.**
- Step 1 follows. Restricting a positive definite function on R^(D-1) to a sphere gives non-negative Gegenbauer coefficients.
- Step 2 follows. I re-derived the change of variable, K_k, the exponent c = k + D/2 - 1 and the sign of the Taylor coefficients.
- Lemma 1 follows, including the bound on the odd terms.
- Lemma 2 follows. G has a zero of order p+1 at the edge, which the Taylor formula needs, and p+1 = N-1 steps use up exactly the signs that Lemma 1 supplies. I checked mu > 0 separately, at the certified values, for D = 4, 7, 10, 11.
- Step 4 follows. Positivity bounds every finite set of states, then |P_J| <= 1 gives uniform convergence and equality. The sequence of cut-offs may even depend on eps. Taking eps to zero is essential; one fixed eps isn't enough.

**Theorem B.** Follows. In part 1 the weights vanish to high enough order at both ends, the j-th derivative of P_J is a positive multiple of a Gegenbauer polynomial for dimension D+2j, and the induction closes. Part 2 is a correct use of the two-constants theorem, and the harmonic measure does go to zero.

**Proposition C.** Follows. The Fourier transform of G_L is a constant times e^(-b^2/4L), so differences are positive. I confirmed positive coefficients by direct quadrature in D = 4 and 11. The telescoping, the even-spin step and the cut in spin are all fine. E2 is the stronger example: F/s^2 -> 0 at each t < 0 and every low-energy side is analytic. In E1 even f_1 isn't analytic at t = 0, so E1 doesn't look like a theory with a gap.

**Proposition D.** Correct, and exact.

**Corollaries 1 and 2.** Follow, apart from fault 2. Pure 11D supergravity at tree level has F -> 0, so the weaker condition alone doesn't exclude it. The corollary says so correctly.

## Is g2 = 0 in 11D really established?

Yes. I opened 1009.0743. Section 2, just after eq. 2.22, says "there are no invariants of types ∂^4R^4 or ∂^6R^4 in eleven dimensions", with an allowance for a ∂^6R^4 term that completes R^4. The ∂^4R^4 part has no such allowance. The argument reduces 11D to 4D, where the invariant is unique and its scalar function must obey (Laplacian + 60) f = 0. The 11D term would give 560/9 in place of 60.

Two independent supports:

- **1009.1643** (Beisert and others) finds the same 60 from an explicit six-point amplitude (eqs. 4 and 11) and lists the possible four-dimensional operators.
- **My check in nine dimensions.** 11D on a two-torus gives a D^4R^4 function that misses the published 9D equation by (20/9) g2. The four-dimensional mismatch is also 20/9.

**The disagreement in print.** 1808.10554 (abstract and section 1) says supersymmetry allows D^4R^4 in 11D. 1505.05861 (sections 4.4 and 6) lifts the D^4R^4 vertex to 11D. Both are statements about four gravitons, and at four points they're right. The obstruction appears at six points, which neither checks in 11D. So they don't refute the 2010 result, but a reader who knows them will think claim 2 is wrong. The wave-1 README explains this. This README doesn't.

The argument relies on uniqueness of the four-dimensional invariant, which I took from those papers and didn't re-derive.

## Do non-polynomial or anomalous terms spoil claim 5?

No. The known extra terms in these equations are the one-loop anomaly in D = 8 and the logarithms where an eigenvalue vanishes. They come from loops, so they're suppressed at weak coupling. The term quadratic in R^4 first enters at D^6R^4. Nothing with maximal supersymmetry sits below R^4 to act as a source for D^4R^4. I checked the algebra of eqs. 2.20 and 2.21 for each D, and 10D separately from eq. 2.23. D = 8 allows a constant g0 only, D = 7 a constant g2 only.

In D = 11 there are no scalars, so "can't both be independent of the scalars" really means no such theory exists.

## Faults

1. **README, "The answer", the paragraph starting "The caveat": false as written.** It says that for the unsmeared g2 rule, a forward amplitude growing no faster than some power of the energy "shuts them out". It doesn't. The author's own family E2 obeys the g2 rule at every small t < 0, and sum rho/m^10 converges, so its forward amplitude grows only like s^2 times a power of log s. Yet sum rho/m^6 diverges (checked in `referee/check.py`, part 6). Theorem B needs the *unsubtracted* relation at t < 0, or equivalent room to spare, as well. Table row B and PROOF.md are right about this.
2. **D = 4: PROOF.md, the example under Hypothesis S_k, and Corollary 2.** The example needs F bounded by q^(-a) with a < D-2. The graviton pole alone has a = 2, which fails in D = 4. The smeared F is infinite there. Subtract the pole first, or state the condition for the circle integrals. The pole drops out of them exactly, so the result survives.
3. **README, table row B, and PROOF.md, Corollary 1 item 1.** Both drop "absolutely convergent and locally bounded for t < 0", which Theorem B uses.
4. **README, end of "Limits": too strong.** "The dial is then a field" isn't shown. What is shown is that g0 or g2 changes with some scalar. A theory could have a second, fixed parameter. Say "at least one coupling or mass then depends on a field".
5. **README, "Closest earlier work".** Add 1808.10554 and 1505.05861, and explain the four-point against six-point difference. Add 1009.1643 as support for the input.
6. **README, entry on 2607.14230: understated.** Its eq. 6.4 is g_2k = a positive sum over states, and eq. 6.5 follows. Setting g2 = 0 there removes every massive state at once. With 1009.0743, claim 2b in its forward form is one line from print. What this folder adds is the removal of the forward assumption.
7. **Minor.** The smearing weight is (1-r)^N q^(D-3) dq, not (1-r)^N alone. Any summary should say so.

## Scripts

`verify.py` passes, and the README's numbers match its output. The scripts test what the text says. `evader.py` uses all spins and doesn't test the even-spin or finite-spin steps, which it states. `functional.py` samples a grid, so it supports the proof but doesn't replace it.

## Earlier work

Opened, with the parts I read:

- 1009.0743 section 2; 1009.1643 pages 1 to 3; 1505.05861 sections 4.4, 5.2 (part), 5.5 (searched) and 6.
- 2607.14230 section 6.1. The quoted sentence is there. It assumes the forward step and tests it numerically. It mentions M-theory only as future work.
- 2102.08951 section 3.8 and footnote 13; 2406.12959 eq. 3.5; 2205.01495 appendix A.3. All quoted correctly.
- 1804.00949 section 1. Says D^4R^4 is absent in M-theory from string comparisons.

Text-searched only: 2410.21499, 2212.00151, 2202.08280, 2501.14880, 2606.09980, 2612.29286, 2612.37743, 1406.5527.

Web searches on 2026-12-26 covered: tree-level completion of 11D supergravity, vanishing D^4R^4 and massive states, why no weakly coupled 11D theory, smeared sum rules and forward limits for all spins, and M-theory without a coupling. I found no paper that states claim 2 or 5, or proves claim 1. That M-theory has no dimensionless coupling is textbook material, but as an observation about M-theory, not a statement about every possible theory.

## Not checked

- Uniqueness of the four-dimensional D^4R^4 invariant, which the input needs.
- Whether full crossing symmetry rescues the unsmeared version (the author's open claim E).
- The GitHub preprint and Martin's 1966 paper. Neither is needed by the proofs.
- Table entries for k = 2 and 3 in `delta0.py` beyond re-running it.

## Plain meaning

If gravity in eleven dimensions had maximal supersymmetry and a dial that made it simple and weak, it would need new heavy particles that show up when gravitons collide. The rules forbid them. This supports the usual view that M-theory has no such dial. It says nothing about whether M-theory is true.
