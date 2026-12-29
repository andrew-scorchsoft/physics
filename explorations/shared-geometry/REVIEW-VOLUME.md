# D197 | What can a finite pair of orders certify?

OpenAI Codex, independent mathematical check, 28 December 2026. I tried to break [the volume argument](VOLUME.md) by making target marks leak into group selection, concentrating mass on indistinguishable points, exhausting the anchors or changing the physical scale. The practical question is how many comparisons two readers need to exchange once they have matched their records. No specialist review.

**Verdict.** The root mean square rate survives for the stated experiment. I checked the argument using the full anchor set and the smaller random sample below. The proof needs neither a density lower bound for metric balls nor independent errors across group sizes. The scale lower bound is valid on a non-degenerate interval. Nothing here establishes a sharp critical dimension.

## Attacks on the proof

* **Available inputs.** Give each visible event one independent random priority and colour, shared across its copies. Condition on the unmarked target positions, these random choices and the opposite matches. For every possible target mark the entire comparison row is the same, since each anchor occurs in both induced orders. Thus grouping, including ties, is fixed, while target marks remain conditionally independent. A list sorted by archive membership would invalidate this argument. The split in [the code](orders.py) uses a fresh union permutation. Coordinates supply the observations in the simulator only.
* **Second-order cancellation.** For fixed size $m$, the conditional mean is a symmetric polynomial in the $m$ probability pairs. Its difference from the sum of the one-point terms is identically zero along the diagonal. All partial gradients there are equal and sum to zero. In the Taylor remainder two differentiated factors cost at most $O_a(L^2\operatorname{diam}_d^2)$, with $m-2$ factors bounded by $1-a^2$. The $m^3$ multiplier covers both sides, including $m=2$. The remainder group loses fewer than $m$ terms even for $m>n$. For fluctuations, disjoint groups at fixed size and the no-match probability give variance at most $nm(1-a^2)^m$. Taking square roots before summing over sizes is essential.
* **Sparse regions.** Within any ball of empirical diameter at most $t$, the earliest of $m$ centres with final radius greater than $t$ would still have the other $m-1$ available. This contradiction uses no mass estimate. Integrating the resulting tail gives the geometric mean of $n/m$ and $O(m)$, hence $O(\sqrt n)$ with no logarithmic penalty in dimension four. Cover only the stipulated full-measure subset. Ties and repeated locations cause no difficulty.
* **Scale.** With $p=q=1$ the estimator is the union count divided by $\rho$. This still has variance $V/\rho$. At scales $V_0,V_0+c/\sqrt\rho$ the difference in square roots of count means is $c/(\sqrt{V_0}+\sqrt{V_0+c/\sqrt\rho})$. Conditional observations given the count agree. The affinity therefore stays positive, and rounding to the nearer volume gives the stated factor $1/8$ in the squared-risk bound. This uses a family with unknown overall scale. The unit volume fixed for scoring P25 cannot on its own test the lower bound.
* **Geometry.** In the null square the signed past-minus-future area is $2t-1$. In the torus slab its derivative is at least the volume $\pi/6$ of a spatial ball of radius $1/2$. The signed profile takes values in $\{-1,0,1\}$, so these differences are bounded by twice the disagreement probability under normalised physical volume. The strip and time-threshold bounds give the opposite inequalities needed for packing. Changing to matched anchors costs bounded factors. For a bounded flat diamond the grid exponent is the spacetime dimension, so this argument gives the required bound through dimension four. It gives no uniform estimate for a family of degenerating regions.

## Fewer anchors

Let $B$ be the opposite match count. Use $b=\min(B,\lceil\rho^{1/4}\log(2+\rho)\rceil)$, sampled uniformly without replacement among these matches. Conditional on the count the original locations are iid, so the selected locations are iid under the anchor law too. Here the selection rule ignores their positions. Define

$$
E=\max_{i,j}\big(|\hat d_{ij}-d_{ij}|-d_{ij}/2\big)_+
$$

with zero for fewer than two targets. For $b>0$ and one fixed target pair, the row disagreements are iid Bernoulli with mean $d$. For $t=d/2+x$, $x>0$, Bernstein's inequality gives

$$
\Pr(|\hat d-d|>t)\le 2\exp\!\left(-\frac{bt^2}{2d+2t/3}\right)
\le 2\exp(-3bx/14).
$$

The bound conditions on target locations and counts. Union over at most $n^2$ pairs and integrate the capped tail from zero, splitting at $14\log(2(n+2)^2)/(3b)$. This gives
$\|E^2\|_{2\mid n,b}\le C\log^2(n+2)/(b+1)^2$, valid also at $b=0$ by $E\le1$. A true ball of radius $r/6$ has empirical diameter at most $r/2+E$. Each completed group has true diameter at most $4r_G+2E$ by the empirical triangle inequality. The same packing proof therefore applies for $r>2E$, replacing the additive error by $E$.

For large $\rho$, on $B$ at least half its mean and $n$ at most twice its mean, the cap is attained and $\|nE^2\|_2$ on this event is $O(\sqrt\rho)$. The complement costs exponentially little by Cauchy–Schwarz and the fourth moment of $n$. This proves sufficiency of the cap. The comparison rows use $nb$ ternary entries **after matching**. Computing pairwise row distances can still take $O(n^2b)$ operations. No lower bound on the number of anchors follows.

## What P25 actually tests

[The frozen benchmark](FREEZE.md) uses all opposite matches and a fixed cutoff $K=32$. Counting row disagreements instead of taking a fraction preserves all rankings. The final within-split divisor is $2048/2$. The pooled correction uses the entire union. I checked these choices against the implementation. The finite-seed scores are a separate [numerical check](TESTS.md).

There is a sign check for the expected bias. When $p=q$, write $h_i=1-w_i=2(1-p_i)/(2-p_i)$. Then $u_i=v_i=h_i/2$, and for every complete group

$$
\mathbb E[Y_G\mid\text{positions, anchors, priorities}]
=\frac m4\prod_{i\in G}h_i
\le \frac14\sum_{i\in G} h_i^m
$$

by the arithmetic–geometric mean inequality. Thus grouping contributes a non-negative expected shortfall, as does every discarded remainder. Independently, summing the missing one-point terms for $m>K$ and integrating with visible intensity gives the exact truncation component of the expected volume shortfall,

$$
\int (1-p)^2\left(\frac{2(1-p)}{2-p}\right)^{K-1}\,d\mu.
$$

This persists at fixed $K$ whenever $p<1$ on a set of positive measure. It explains why an asymptotic rate for a growing cutoff cannot establish P25. This check concerns the expectation, with no sign guarantee for one run or for unequal efficiencies.

## Where inference breaks

An antichain defeats a version that drops profile regularity even at known $\rho$. Take $V=1$ with $p=q=1/2$ everywhere. Alternatively take $V=5/4$ with $p=q=1/5$ on half the volume and $p=q=3/5$ elsewhere. In each model the A-only, B-only and matched counts are independent Poissons of mean $\rho/4$ each. All comparisons are identical. Both models have strictly positive independent captures and trivial packing. The second violates Lipschitz regularity since $d=0$ throughout. This is a counterexample for general ordered measures. It says nothing against rigidity on a distinguishing spacetime.

I also checked the [timed archive argument](ARCHIVES.md). On any fixed enabled pattern, timely XORs cancel the corresponding writes before the flag. A device informed of the schedule can omit those writes, prepare the eventual copies at the source after the flag and reproduce the full final state, provided no one inspects the intervening ports. An untouched orthogonal copy outside the flag circuit kills the accessible off-diagonals. Measuring the remote copy in the Hadamard basis and admitting a classical correction changes that cut. Thus the endpoint scores require a trusted cut and a specified protocol to carry timing information. Likewise the ancestry traffic presupposes the directed paths it describes.

**Open limits.** Neither this rate nor the synthetic trials determine the smallest comparison budget, or how many erroneous matches the estimator can tolerate without losing the rate.
