# Log: T02-02, is a tree-level string possible in eleven dimensions?

## 2026-12-26

**Entry 1. Reading.** Opened (full text): 1505.05861 (Wang and Yin), 1502.03810 (Wang and Yin), 1009.1643 (Beisert and others), 1001.2535 (Green, Russo, Vanhove), hep-th/0510027 (Green, Vanhove), 2607.14230 (Berman and others), 2601.11705 (Elvang, Herderschee, Morales), 1808.10554 (Binder, Chester, Pufu), hep-th/9503228 (Bars), 1411.3373 (Bossard, Verschinin). Searched parts of 2212.00151 and 2406.12959. None states the target claim. Several contain pieces of an answer.

**Entry 2. Change of course.** The entry planned a level-by-level search through massive multiplets. By hand I found two shortcuts.

- Five points: with only massless particles outside, a five-point 11D amplitude lives in a 256-dimensional space, and exactly three elements respect the seven unused directions. The string's own five-point functions can be moved into those three slots. If the regularity condition holds, five points cannot kill the idea.
- Six points: put the 11D theory on a flat seven-torus. The coefficient of each D^{2k}R^4 term then depends on the torus volume by simple scaling. Supersymmetry fixes the Laplacian of that coefficient at six points. The scaling may not fit.

**Entry 3. Kill tests, written before running the scripts.** (I had done the first Laplacian sum by hand, so that number was not a surprise.)

- K1, six points. The no-go FAILS if the volume power for D^4R^4 has the Laplace eigenvalue supersymmetry demands (-60 in 4D). Controls: the string-tree powers and the R^4 powers must pass. The 11D D^6R^4 term must reproduce the published M-theory ratio.
- K2, the uniqueness lemma. The no-go FAILS if there is an independent local, SU(8)-singlet, six-point supersymmetric vertex with 12 derivatives. Controls: the same code must accept a planted solution, and must find the two published solutions at 16 derivatives.
- K3, five points. The five-point obstruction SURVIVES if the moved amplitude is not invariant under the larger rotation group when the four momenta become dependent. Control: a wrongly normalised middle term must be rejected.

**Entry 3a. A trap.** The first run of `laplace.py` printed FAIL in 9D and 10D, though 4D to 8D passed. Cause: in 9D and 10D the published operator is not the plain Laplacian. 9D passes with the published operator. I dropped 10D from the script. The proof uses 4D only.

**Entry 4. K1 result.** The no-go survives. 11D D^4R^4 misses by exactly -20/9 (4D to 9D). R^4 fits exactly. The D^6R^4 ratio comes out as 3/10, equal to the published M-theory value. PROVED given the lemma.

**Entry 5. K2 result.** The no-go survives. Zero vertices at mass dimension 12 at six and five points. Controls: planted solution accepted, corrupted one rejected, 2 found at dimension 16 (published: 2). A separate longer run (220 seconds) of `count5(18)` found 1 at five points, dimension 18 (published: 1).

**Entry 6. K3 result.** The five-point obstruction is dead. The moved amplitude is invariant when the middle form has squared size 14/9. The string's size, 2, is rejected. The soft-volume slope needs the same ratio, 7/9, at every order. Spins at all levels to 40 couple with positive strength in 11D.

**Entry 7. Something better.** The R^4 and D^4R^4 equations are two linear equations for two unknowns if the scalars act through one mass scale. They force the rate 1/sqrt(D-2), the string value, in every dimension from 4 to 11. The third equation then gives kappa^2 g3 = g0^2/2. Eleven dimensions fails because it has no scalar to do the job. This became Theorem 2.

**Entry 8. Clash with the literature.** 1808.10554 says supersymmetry allows D^4R^4 in 11D. Reopened it. The context is the four-graviton amplitude, where we agree. The clash is only about six points.

**Entry 9. Search for Theorem 2.** Opened 2506.03253, and searched the text of 2310.07213, 2310.07708 and 2603.11157. Found the R^4 equation used for decay rates, not the pair of equations.

**Next.** (a) Ask a specialist to check Lemma 2 and the torus step. (b) Prove 11D positivity at all levels. (c) Remove the single-scale assumption from Theorem 2.

## 2026-12-26, after the referee's report

A third agent weighed the author's work against REFEREE.md. It opened 1009.0743, 1804.00949, 1009.1643, 2506.03253 and 2604.27835, and reran every script.

**Entry 10. The verdict is accepted.** 1009.0743, section 2, has the argument and the conclusion. "g2 = 0 in 11D" is now KNOWN, and the Virasoro-Shapiro statement is its one-line consequence. Entry 1's line "None states the target claim" was true of the papers opened then, but the decisive one was missing. The referee is also right that 1808.10554 already clashed with it, so entry 8 is not a new clash.

**Entry 11. The eight fixes.** All made.

1. 1009.0743 cited first and quoted.
2. One massless multiplet and a mass gap now appear in README and in the theorems.
3. The full "no" is separated from the string-only "no".
4. The spin argument is written out (PROOF.md, Theorem 3, steps 7 to 9). The referee's sufficient reason is right. It also needs the fact that two massless multiplets fill exactly one copy of the supercharge algebra, so we added that, and the step showing that the moved residue stays polynomial in 11D.
5. The level limit is restated as a positivity condition, checked to level 200.
6. The loop remark is corrected. We recounted by derivatives: one loop gives 11, D^4R^4 has 12, two R^4 vertices give 14.
7. Theorem 2 is called a uniqueness statement. `laplace.py` now gets -42 and -60 from the 8D and 7D supergravity divergences. One limit on the referee's suggestion: this frees the rate from string input, but not the g3 relation, whose source size still comes from the string.
8. 1804.00949 cited.

**Entry 12. Something both sides missed.** 2604.27835 (section 2, eqs 10 to 13) gets the string's rate in type IIB from the R^4 equation, as one of two solutions, and says the exponential rate "may be considered a consequence of the above Laplace equation". Theorem 2 is therefore partly anticipated. README and PROOF.md now say so. What remains ours, as far as we found, is adding the D^4R^4 equation, which removes the second solution and works from 4D up.

**Entry 13. A new test, and a slip.** `regularity.py` tests the step the referee said nobody had tested on the author's side. Its first run printed FAIL (3 dimensions found, 2 expected at level 2). The expectation was wrong, not the residue: changing p3, p4 and p5 tilts the axis used, so all odd or even polynomials on the sphere are allowed, giving 3 and 1, then 10 and 6. We corrected the counts by argument, raised the sample size so that a larger rank could show, and it passes. Planted errors are caught.

**Entry 14. Where the referee was wrong.** We found no error in the report. Two gaps are noted in entries 11 (item 7) and 12.

**Entry 15. A lead on claim 2.** The t = 0 assumption may be removable. Averaging the spin-J polynomial P_J(1 - 2q^2/m^2) over q^2 between 0 and e^2, with weight (x(1-x))^((D-5)/2) in x = q^2/e^2, gives exactly P_J(sqrt(1 - e^2/m^2))^2. That is never negative, for every mass and spin at once. This is Gegenbauer's product formula, checked numerically here at D = 4.5, 7 and 11. The gap: the dispersion kernel for g2 also depends slightly on t/m^2, and that correction still has to be bounded. Status: CONJECTURE. Added to proposals.jsonl.

**Final state.** Original claim: the five-point half is FALSE, the six-point half is KNOWN in substance. Claims 2, 3 and 4 stand with the limits above.
