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
