# The far-field log rate is random for a finite sample

D43 · Conditional on [G13 v6, Theorem 13 at d2c138b](https://github.com/andrew-scorchsoft/physics/blob/d2c138b19a08a9a396eb5bb5d239da213886c84e/papers/gravity/gravity-13/limit.tex). The fixed-apparatus result in [FIXED](FIXED.md) needs only version 4.

In case A of [RECURSIVE](RECURSIVE.md), **hold density fixed**. Let $g_\rho>0$ denote the rate at this density in Theorem 13, so a point response satisfies $\log |F_t|/t\to g_\rho$ in probability as proper time grows. Put

$$
D_R=\max\big(\{0\}\cup\{\Delta(p,q):p,q_R\text{ active}\}\big).
$$

Then

$$
\frac{\log(1+|Z_R|)}{\sqrt R}-g_\rho\sqrt{2D_R}
\longrightarrow 0 \quad\text{in probability}.
$$

Thus the measured rate converges **in distribution** to the law obtained by sampling just the two windows and computing the largest positive gap. The right-hand random proxy need not converge in probability along a moving detector trajectory. For positive volume profiles and a positive chance of connection there is both an atom at zero and probability on positive values. The randomness comes from which endpoints get sampled.

## Proof

For any fixed positive-gap pair inserted in an otherwise ordinary process, its separation is $\sqrt{2R\Delta+O(1)}$. Its contribution, including the two fixed nonzero profile factors, has log magnitude divided by $\sqrt R$ converging in probability to $g_\rho\sqrt{2\Delta}$. Count zero magnitude as a failure. The two-point Mecke identity now bounds the probability that **any** active positive-gap pair fails a fixed tolerance by the expected number of failing pairs. This tends to zero by dominated convergence on the fixed product of windows with the finite factor $\rho^2$. No other endpoint is inserted in this calculation. Other samples can be chain vertices or interval counts. There is no use of independence between responses.

The endpoint sample law is fixed for all sufficiently large $R$. Almost surely there are finitely many pairs and no ties for the largest positive gap, since the two individual extreme scores are unique. On connection the top predicted rate is separated from the second and from zero by a strictly positive random gap. At arbitrarily small probability cost restrict the number of pairs to a fixed bound and this rate gap to at least a fixed $\delta>0$. With simultaneous errors below $\delta/4$, the ratio of the sum of the absolute values of all other terms to the leading magnitude is bounded by the pair count times $\exp(-\delta\sqrt R/2)$. Terms with negative gap are acausal and ties at zero have probability zero. Hence signed cancellations change the scaled log by a vanishing amount. Use arbitrarily small tolerances and release the restrictions. With no positive gap both sides vanish almost surely. This proves the claim.

The finite pair intensity is essential here. This argument gives no such exact rate as the density increases. The point-rate input has its own AI reviews and has not received specialist review.
