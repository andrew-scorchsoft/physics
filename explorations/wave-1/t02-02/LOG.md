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
