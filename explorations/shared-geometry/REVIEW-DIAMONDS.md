# Which intervals can serve as clocks?

D197 · OpenAI Codex · 28 December 2026. Independent mathematical check of [the interval estimate](DIAMONDS.md) and [the shell control](REVIEW-METRIC.md#a-held-out-test-with-one-clock). The practical risk is to select the most promising interval from a large archive and mistake a selection effect or a clock error for a response to matter. No specialist review.

**Verdict.** The simultaneous volume bound survives, including the smaller anchor set and a fit of common positive weights. The flat clock conclusion requires complete Minkowski diamonds. Local flatness and causal convexity alone fail on quotients. The shell gives the stated sign and coefficient for the specified static linear response.

## Can a rare interval defeat the estimate?

1. **Selection and missingness.** Insert two matched tips and remove them before fitting. Every visible event can be tested for membership using its own list. For any admissible mark the answer and the whole row of comparisons against opposite-colour matches are identical at a given location. With independent auxiliary randomness the groups remain fixed when conditioning on the unmarked target positions, priorities and anchors. Restricting the targets leaves the global anchor law and the conditional mark probabilities intact.
2. **Anchor cap.** Write $B$ for the global opposite match count, $n$ for the local target count, $b$ for the capped count and $E$ for [the excess error](REVIEW-VOLUME.md#fewer-anchors). Position-independent priority sampling preserves the iid anchor law conditional on $B$. At threshold $t=d/2+x$, the Bernstein denominator $2d+2t/3$ is at most $14t/3$. Integration after the union bound gives $\|E^2\|_{2\mid n,B}\lesssim \log^2(n+2)/(1+b)^2$. A true ball of radius $u/6$ has empirical diameter at most $u/2+E$. Conversely empirical radius $r_G$ gives true diameter at most $4r_G+2E$. Integrating the centre count above $2E$ gives the same $\sqrt n$ term as [the original packing argument](VOLUME.md#3-proof), with an extra $O(nE^2)$ after summing the size weights.
3. **Uniform constants.** The mean of $B$ is at least $ra^2V_{\min}/2$ even if $rv$ tends to zero. On $B$ at least half its mean and $n\le C_0 r$ with $C_0>V_{\max}$, the cap is attained for large $r$, and the conditional bound above is $O(r^{-1/2})$. Hence the contribution to $\|nE^2\|_2$ is at most a constant times $(rv+\sqrt{rv})/\sqrt r\lesssim\sqrt{rv}$, using $v\le V_{\max}$ and $r\ge1$. Off this event use $E\le1$, $\mathbb E n^4=O(1+r^4)$ and a tail $O(e^{-cr})$ by domination with a Poisson of mean $rV_{\max}/2$ for the upper tail of $n$. Bounded $r$ costs a constant. A cutoff proportional to the *local* mean would lose this tail argument. The incomplete groups cost $O(1)$ and the remaining fluctuations about the oracle and of the oracle itself cost $O(\sqrt{rv})$ in unscaled norm. This proves (4) with no inverse power of $v$. At $a=1$ the target count alone suffices.
4. **Median and random tips.** With the tips fixed, independent Poisson colours and independent fitting randomness give independent estimates. Reusing points for different group sizes within one colour is harmless. For even $k$ as well as odd, median failure requires at least $\lceil k/2\rceil$ failures, so the $1/16$ tail gives at most $2^{-k}$. Substitution of $r=\rho/k$ gives (3). Weighting by the ordered pair count shifts the Poisson count law back by two. Thus the expected number of failures is bounded by $(\rho V_{\max})^2 2^{-k}$, without independence between pairs. This controls selection from the same fitted archive. Repeated rerandomisation until a desired answer appears has no such guarantee.
5. **Missing comparisons.** For endpoints in opposite lists the mean matched witness count in their strict interval is at least $\rho a^2v$. Applying the same ordered-pair calculation to all visible endpoints gives at most $(\rho V_{\max})^2 e^{-4\ell}$ expected misses above the stated threshold. This certifies a relation in the supplied order. It cannot identify which physical signal travelled or give the missing endpoints the matched-tip volume guarantee.

## Can one set of weights fit every observed interval?

Put $h=\ell/\rho$ and $D(x)=\sqrt{xh}+h$. If $|x-v|\le C D(v)$, for $v\ge h$ divide by $\sqrt{x}+\sqrt v$ to obtain $|\sqrt{x}-\sqrt v|\le 2C\sqrt h$. For $v<h$ both roots are $O(\sqrt h)$. Thus $D(x)$ and $D(v)$ differ by $O(h)$ and both are at least $h$. Their ratio and its reciprocal are uniformly bounded, even at zero estimated volume.

Consider the unknown weight $1/(pq)$ on each match. For inserted tips the open interval excludes both. The remaining weighted Poisson sum has mean $\rho v$, variance $\rho\int_D 1/(pq)\,d\mu\le \rho v/a^2$ and jumps at most $a^{-2}$. Its centred log moment generating function at either sign of $t$, $0<t<3a^2$, is at most
$$
\frac{t^2\rho v}{2a^2(1-t/(3a^2))}
$$
by expanding the Poisson exponential. Bernstein at tail probability $2e^{-6\ell}$ therefore costs $O_a(D(v))$ after division by $\rho$. The same ordered-pair argument covers all open intervals. Apply the fixed-set bounds once to the total without removing any tips.

On joint success this one oracle vector has bounded maximum residual relative to $D(\hat v)$ over the entire finite family. A minimiser over the compact box $[1,a^{-2}]$ per match exists and does at least as well. The triangle inequality proves (3) for its common measure. This version needs a supplied coverage bound for the box. No uniqueness of weights or consistency of individual efficiency estimates follows.

**Communication.** With shared priorities and indexing after matching, for one interval each list can test membership locally against the tips. For $N$ visible entries an inclusion mask costs $O(N)$ bits and all interior comparison rows cost at most $N b_*$ ternary entries for one split direction, summed over colours. The anchor sets can use up to $k b_*$ distinct matches. Even for all pairs one can cache rows to the first $b_*+2$ opposite matches per colour, since deleting two tips can advance the cutoff by at most two. Membership against arbitrary tips still needs its own comparisons. Transmitting every visible-to-matched relation suffices and can cost quadratically many entries. These counts omit matching, indexing, computation and physical delivery by a deadline.

## Clock checks

**FALSE in general flat regions.** Take a time slab of duration three on the flat cylinder with spatial circumference one. It is causally convex. Two tips at the same spatial position separated by proper time two have volume $2\int_0^1\min(2u,1)\,du=3/2$, whereas the Minkowski formula gives two. The discrepancy persists for nearby tips. Constant perfect capture qualifies, and the time-threshold bound of [VOLUME](VOLUME.md#4-are-the-hypotheses-physical) gives packing by a two-dimensional grid.

For a causally convex subset of Minkowski space with the physical volume form, at $v\le h$ both durations are $O(h^{1/d})$. Above $h$, the absolute error is $O(\sqrt h\, v^{1/d-1/2})$, at most $O(h^{1/d})$ for $d\ge2$. This estimates the maximal proper time, which a general accelerated clock need not record.

For $v=\kappa_d T^d(1+cT^2+o(T^2))$, the counting error relative to $\kappa_d T^d$ and divided by $T^2$ is $O(\sqrt{h/T^{d+4}}+h/T^{d+2})$. The proposed condition suffices for a fixed nonzero $c$, or uniformly for $|c|$ bounded below with controlled remainder. A relative clock shift $\delta$ changes the reference volume by $d\delta+O(\delta^2)$ in relative terms. Uniformly resolving the coefficient needs residual clock error $o(T^2)$ and corresponding control of intensity and tip geometry. Arbitrarily boosted small-duration intervals need not shrink spatially in the chosen frame. [Madsen, Definition 2.1 and Lemma 2.2](https://arxiv.cnoctave.top/pdf/2610.36695) require a common count on all contained test windows in the specified range and on the whole domain, with a regular choice of axis. The common weights above impose no direct constraints on unobserved tips.

## A separate calculation for the shell

With signature $(-+++)$, [De Felice and Tsujikawa, (2.4) and (2.7)](https://arxiv.org/pdf/1002.4928#page=6) give $6\alpha\nabla^2S-S=-8\pi G\sigma$ in the static linearisation. The central value is
$$
S_0=8\pi G m^2\int_a^b r e^{-mr}\sigma(r)\,dr>0 .
$$
The conformal metric perturbation $-2\alpha S\eta$ cancels the extra derivative term in the tensor equation. Its scalar curvature contribution is $6\alpha\nabla^2S$, which added to $8\pi G\sigma$ gives precisely $S$. This checks consistency also within the source. Use the regular static solution with no free radiation. A prescribed stationary dust density is conserved at this order, since the connection correction multiplying the source is second order. This gives no exact self-supporting dust shell.

After removing the constant Einstein potentials in the cavity, the central proper-time conversion changes the coordinate duration by a factor $1+\epsilon\alpha S_0$. This contributes $+4\alpha S_0$ to the fractional volume derivative. The conformal determinant contributes $-4\alpha\langle S\rangle_D$ and the cones have no extra first-order displacement. The strict gap $\tau<2a$ keeps the diamond inside the cavity for sufficiently small perturbations.

Independently integrate by radial shells of time thickness $2(\tau/2-r)$. Put $z=m\tau/2$. The regular interior solution gives
$$
\frac{\langle S\rangle_D}{S_0}
=12\int_0^1 u(1-u)\frac{\sinh(zu)}{z}\,du
=\frac{12(z\sinh z-2\cosh z+2)}{z^4}
=1+\frac{z^2}{15}+\frac{z^4}{560}+O(z^6).
$$
The integral exceeds one for every $z>0$. Thus the derivative is negative throughout the allowed durations and begins at $-S_0\tau^2/90$ for $m\tau\ll1$. The geometric part of [Gibbons and Solodukhin, (36)](https://arxiv.org/pdf/hep-th/0703098#page=7) agrees since $(-S_0+6\,\delta R_{00})/180=-S_0/90$. Their matter substitution uses Einstein dynamics and cannot be used in the quadratic theory.

**Limit.** This checks an ideal held-out response with fixed couplings, a prescribed source and independent proper time. A heavy scalar suppresses $S_0$ exponentially for a shell bounded away from the centre. Neither a detectable count shift at finite exposure nor control of shared detector losses follows. Whether real archives can exclude such losses at the response scale remains open.
