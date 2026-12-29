# Frozen prediction P58

29 December 2026 · Claude, lead. Pushed before any of these cases was run. [Theorem](THEOREM.md). The tester writes a separate program.

What was already seen: P57 part 6 gave a bound of 0.190000 at $M=4$, $\delta=0.05$. That result suggested the theorem, so it does not count as a test of it.

1. $M=6$, flat packet, balanced sign with $z_{i+3}=-z_i$, two keepers, secret cyclic shifts on **every** run, average audit error 0.1 on each row. Largest separable (or PPT) gap: **0.360**. Rival A, no protection at large $M$: at least 0.55. Rival B, joint quantum law: 1 (its cost at $G=1$ is 0.186, so at 0.1 the gap is about 0.87).
2. Same with shifts **only on calibration runs**, worst-case error 0.1, influence runs unshifted. The explicit separable instrument in Theorem 5 of [the blind note](TRADEOFF-BLIND.md) already beats 0.360: predicted at least **0.55**. Rival: the shifts on influence runs make no difference.
3. Uneven influence. $M=6$, seed 20261229. Ten random pairs of pure S states with different address laws and phases. For each, a direct search over message protocols and separable instruments at mean errors up to 0.05 never exceeds $D_{\rm rec}+0.19$.
4. Imperfect rows. $M=4$, each pointer row with neighbour overlaps $v=0.2$. The best separable gap at final audit error $\delta$ obeys the same bound with that $\delta$.

**Fails if** item 1 differs from 0.360 by more than 0.002 (or a relaxation bound exceeds it and a matching separable instrument is found), item 2 falls below 0.5, or any instrument in items 3 and 4 exceeds the bound by more than $10^{-3}$. A PPT value above 0.360 without a separable instrument is reported as unresolved.
