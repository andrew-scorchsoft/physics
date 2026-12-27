# Phase 1 (written before opening q0059/)

Scripts: `p1_bilayer.py`, `p1_threelayer.py`, `p1_more.py`, `p1_climb.py`.

**Claim 1: I believe it.** Burnside gives terms prod (1+z^lcm)^gcd, whose modulus is a product of g_lcm(i,j) over element pairs (x,y), i and j being
the cycle lengths. So |term| <= max(g)^(ab), and g_l <= 2^(1/4) = 1.1892 for l >= 4. The scanned minimum of max(g2,g3) is 1.21478.
Terms with all cycles of length r on one side and lengths dividing r on the other all carry one phase, (1+z^r)^(ab/r), so they can't cancel.
Summing over a+b=n leaves a theta series, non-zero by the Jacobi triple product. Checked: exact H_n against brute force for n<=5;
H_n over my leading term to n=41; a reduced model to n=12002, where the ratio tends to 1 (slowly for r=3, since corrections are like exp(-c n^(1/3))).
At n=41, n^-2 log|H_n| is still well below its limit, because of an n log n term. Small n does not show the limit by itself.
Watch for: the tie g2=g3; parity classes of n; endpoints.

**Claim 2: true.** |labelled sum| <= 3^n for all |1+z|<=1. The exclusions (pi/2 and the ends) are not needed for the upper bound.

**Claim 3: I believe it**, for s0 large depending on beta. My sketch: put the k middles lying in two or more bottoms' neighbourhoods aside,
expand over which are in S, and get a gain at most (1+C/s^2)^k against a loss (1-3/s)^k from block sizes shrinking. Number of graphs with k changed
middles is about b^k 2^(ck), beaten by K large. Exact sum over all graphs for c=2, s=8: W/prediction -> 1 for five betas and three conventions.
At small s it fails (beta=1.7: s=6 for c=2, s=8 for c=3 have a better unbalanced graph), so s0 really does depend on beta.
z^8 != 1 looks unnecessary, except z=1: then h is linear in s and not cubic. Watch for: blocks with few or no private middles; use of absolute values, which loses (1+C/s)^c.

**Claim 4: true, trivial.** Dividing by a!b!c! costs only exp(O(n log n)).
