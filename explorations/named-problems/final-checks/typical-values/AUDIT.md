# Independent audit of Section 7

27 December 2026. Reviewed against [the original note](../double-check/does-weak-noise-grow.md) on main at 7a8d39e. No specialist review. This file checks the argument as written. [A separate proof](README.md) avoids the conditional concentration step and gives quantitative bounds.

**Verdict.** I found no counterexample to Theorem C. It holds at fixed density for the point source described there. The original outline needs detail at several steps. The following checks fill them in. I did not rely on its numerical results, Theorems A and B or the correctness of the entire Gravity 13 paper.

**What could have broken it?** Insertions could bias the law, a single edge count could couple many groups, bypass terms could cancel the mixed difference, or the good configurations could all be carried by a rare original sprinkling. Exponential variance alone rules out none of those possibilities. The fourth-moment estimate in §7(a) gives only a possibly vanishing lower bound for a rare event.

## 1. Geometry and volume

Fix the number of groups $m$ before taking $T$ large. Take $0<\alpha<\alpha+\omega<\pi$ with $\alpha+\omega/2\ne\pi/2$ if distinct middle directions are desired. For longitude difference $\Delta$, the squared chord between the two latitudes exceeds the same-longitude value by $2\sin\alpha\sin(\alpha+\omega)(1-\cos\Delta)$. Thus every cross-group pair is strictly spacelike. Shrink all the neighbourhoods at fixed $m$. The three successive edge lengths in coordinate time are of order $T$ and their adjacent Minkowski products are bounded below by $c_mT^2$.

There is a direct Jacobian check. Set $a=t_1/T$, $b=1-t_2/T$, let $s_i$ be the three consecutive squared proper times, let $\Omega$ describe the direction of the first point and let $\varphi$ be the azimuth of the second about that direction. In the two spatial volume elements the radial factors after changing variables to $s_1,s_3$ are $r_1/2,r_2/2$. The derivative of $s_2$ with respect to the cosine of the included angle is $2r_1r_2$. Therefore

$$
d^4z_1\,d^4z_2=(T^2/8)\,da\,db\,ds_1\,ds_2\,ds_3\,d\Omega\,d\varphi .
$$

The central angle is strictly between 0 and $\pi$. A fixed neighbourhood in these parameters stays admissible for large $T$, giving volume comparable to $T^2$ per group. Holding either point fixed leaves a two-shell integral bounded by $\pi |S|^2/2$ by the rest-frame Jacobian in the separate proof.

## 2. Bias from inserting points

In Step 2, read “does not change the law” as **vanishing total variation distance for fixed $m$**. The laws differ at finite time. For a uniformly inserted ordered pair the Radon–Nikodym density is its Poisson pair count divided by $\rho^2|\Gamma_i|$, by [Last and Penrose, Theorem 4.4](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf). In the second moment the four-distinct-point term cancels the squared mean. Reversal is impossible. The first and second time windows are disjoint, leaving two single-vertex matches bounded by the section volumes and one identical-pair match. This gives the stated $O_m(T^{-2})$ variance. Single insertions have the same order by their bounded marginal densities. Cauchy–Schwarz, mixing over the four states and total variation contraction under independent additions give $O_m(T^{-1})$ total error. This is an unconditional comparison, before fixing the original sprinkling.

## 3. Cross-group effects and bypasses

For a mixed difference, every mark must be a vertex or strictly inside an edge. Two spacelike marks can only occur together inside a single edge. A diamond containing both has proper time at least their spacelike distance by its rest-frame diameter. For fixed $m$, such an edge costs $O_m(e^{-c_m T^4})$ in expected absolute weight, including differences of any order up to $2m$. In this mixed term **all** marks are bypassed on the same edge, since each is spacelike to one in another group. Summing over all chains costs at most $Ce^{CT}$ by the exponential integral in the separate proof. Thus even the sum of absolute mixed errors vanishes.

For the two marks of one group, here is a short alternative to the reference to Proposition 1. Every contributing vertex belongs to one of the three adjacent open intervals or is an endpoint or mark. Their union has bounded volume. After Mecke integration bound all ordinary weights by a constant. A bypass edge skipping one mark has residual displacements $u,v$ in the adjacent diamonds. Except on a set of volume tending uniformly to zero, both have proper time at least $\delta>0$ (first let $T$ grow, then $\delta$ decrease). Indeed in either rest frame the small-proper-time layer shrinks to the null boundary, uniformly for lengths in a compact positive interval. Endpoint atoms are whole steps. On the complement, the rapidity of each residual relative to its own step is bounded in terms of $\delta$ by the reverse triangle relation. The relative rapidity of the full steps diverges, so the bypass length diverges. An edge skipping both marks contains the entire middle step and the same estimate applies at its first junction. Thus its expected absolute difference tends to zero. For fixed vertex count these estimates are uniform over the chosen pairs. The tail is bounded by a constant times $\sum_{n>K}C^n/n!$ by time ordering the free vertices in the bounded union. This justifies taking absolute values and summing even with signed weights.

## 4. Why conditional non-degeneracy survives

At fixed inserted positions the product of the three responses uses disjoint Poisson restrictions. For one factor $R$ put $d=\varepsilon m_0>0$. Uniformly on the shell, $\mathbb E|R|\ge d$, $\mathbb ER^2\le B$. Cauchy–Schwarz on $|R|>d/2$ gives probability at least $d^2/(4B)$. Independence gives a product bound independent of $m$.

Independence between two different choices of positions on the **same** sprinkling needs more care. To bound their overlap, first ignore the directional cut but retain all three shells. This full pair measure is rotation invariant and has volume $O(T^2)$ by the Jacobian. Hence each of its step directions is uniform apart from a null set of zero spatial momenta. Restricting to one group multiplies angular probabilities by at most a constant depending on $m$. For each of the nine possible step pairs from two independent draws the chance of angular separation below $\delta$ is $O_m(\delta^2)$. Otherwise their Minkowski product is at least $c_mT^2\min(1,1-\cos\delta)$ for $0<\delta<\pi/2$, including obtuse angles.

Two translated diamonds with bounded positive squared lengths and axes $d,d'$ have overlap $O(1/(d\cdot d'))$ for large products. In the first rest frame, align a null coordinate with the second spatial axis. The second diamond has width $O(e^{-\eta})$ in the contracting coordinate, and the first is bounded in the other three, where $\cosh\eta=(d\cdot d')/\sqrt{d^2d'^2}$. This estimate is independent of translations. Resample the overlap with an independent copy. The probability that either original or copied overlap contains points bounds the covariance in absolute value. Bounded convergence gives vanishing variance for the conditional success probability. Markov's inequality handles the conditional bypass error. The union over groups is finite at this step.

## 5. Small intervals

Given the original process, each group's positions and coins are independent of the other groups' choices. A length-$\ell$ interval carrying more than $1-c_4$ of a table's conditional mass must contain zero, since the empty choice has mass at least $1/4$. The three nonempty choices then each exceed $\ell$ in absolute value with probability below $4c_4$ over the positions. The triangle inequality contradicts the conditional bound for the mixed difference exceeding $3\ell$ if $12c_4$ is smaller than that bound. This argument needs no maximising interval.

Apply [Kolmogorov–Rogozin, stated in Juškevičius](https://arxiv.org/abs/2201.09861) at scale $\ell$ and cover the target interval enlarged by 1 on both sides. The concentration is at most $C(1+L/\ell+1/\ell)m^{-1/2}$ outside an event of probability $o_m(1)$ as $T$ grows. The centre may depend on the original process. The constants $c_4,\ell$ come from the fixed proper-time shell and are independent of $m$. First take $T$ to infinity, then $m$ to infinity. Interchanging those limits without quantitative estimates would be unjustified.

## 6. What changes for a compact source?

Section 7(c) correctly isolates the event of one active source. Conditioning on its position uses the Poisson law outside the active set and costs a finite void-probability factor. The original argument does not resolve cancellation when several source points occur. The separate proof resolves it by exposing one source directionally. There is still a positive probability that the source is missed altogether.

The exponential rate for typical values, and the relation to a tube median or prescribed initial layer, remain open.
