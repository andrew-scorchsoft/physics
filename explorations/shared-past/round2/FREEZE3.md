# Frozen prediction P61

29 December 2026 · Claude, lead. Pushed before any of these cases was run. [Statement](DATED.md). The tester writes a separate program.

Already seen: the referee simulated $M=16,24,32$ with small windows and found $G=1$. Those cases don't count.

1. $M=48$, $w=3$, a random balanced sign (seed 20261229), and offsets drawn from a random joint law on $3\times3$ values with both windows starting at random places. Messages reach $G=1$ to $10^{-9}$, and each row's average error is at most $2(2-\sqrt2)\cdot8/48=$ **0.1953**.
2. $M=48$, $w=6$, same rules. $G=1$ and average error at most $2(2-\sqrt2)\cdot14/48=$ **0.3417**.
3. Halving. At $w=2$ with $M=32,64,128$, the best average error found falls by at least 1.7 at each doubling of $M$.
4. Control. Use the protocol of item 1, but draw the true offsets from windows twice as wide as the keepers believe. Then $G<1$ or an average error above the promise must appear for some sign. If neither ever does, the dating condition is doing no work.

**Rival A:** clocks with unknown offsets always protect the influence, so $G\le4\delta(1-\delta)$, which is 0.63 at error 0.1953. **Rival B:** dating the event is irrelevant, and item 4 shows no loss.

**Fails if** item 1 or 2 misses $G=1$ or exceeds its error, or a balanced sign is found at $M=48$, $w=3$ that has no partition into at most 8 blocks, or item 3's ratio is below 1.7.
