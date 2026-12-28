# What is lost by keeping only ordinary readings?

D134 · 28 December 2026 · [Finite expansion](FINITE134.md) · [Arithmetic](check_cost134.py)

Consider the two endpoints $f_{37},f_{50}$ of the weak family in FINITE134 §2 multiplied by a known $0<a\le1$. Use the same five poses and $T=X=\rho=1$. For each fixed $a$ the entire interpolating class has energy above $a^2/20000$. This is a family of comparisons with decreasing energy floors as $a$ decreases. Durations do not change with $a$.

**Claim.** Any procedure estimating squared duration to absolute error 0.002 with probability at least 0.95 on both alternatives from at most $N$ ordinary scalar readings on **fresh independent sprinklings** must satisfy
$$
 N\ \ge\ \frac{2\log(1+0.9^2)}{(1-2/\exp(1))\,(1.149)^2 a^4}
 \ >\ 3.36/a^4.                                                   \tag{1}
$$
The bound allows adaptive choices among the five settings and arbitrary processing, even exact noiseless readings. Parameter-independent electronics or randomisation cannot improve it. It does not cover joint views of one sprinkling, modified gains or access to the raw geometry.

## A symmetry cost for any statistic of the reading

Use the common homogeneous process as reference, also for a fictitious experiment with zero field. For one alternative and any one pose, denote its unscaled relative change on $H$ by $g$. The ordinary reading is invariant under the reversal in FINITE134. Thus a fair independent mixture of the two signs of $ag$ gives exactly the same reading law as the proposed sign. The point likelihood of this mixture has second moment $\cosh(a^2 Q)$ under the reference by the product formula, where $Q=\int_H g^2<1.149$. This argument uses reversal separately on **each** independent reading. A single hidden sign common to an entire collection of raw points would lead to a different bound.

Reveal the endpoint cubes. Only if some source has smaller $t-x$ than some receiver do we reveal the rest of the points with the mixture law. Otherwise the reading is identically zero. This richer experiment can generate the scalar and any parameter-independent read noise. The event has probability $p_*=1-2/\exp(1)$ under all three models and is independent of the pulse region. Hence the likelihood second moment is at most
$$
 M=1+p_*[\cosh(1.149a^2)-1].
$$
Condition first on the $N$ independent eligibility bits (pad after early stopping). Their law is identical in all models. With $k$ eligible draws the reference second moment of the sequential likelihood is at most $\cosh(x)^k\le\exp(kx^2/2)$ for $x=1.149a^2$. Indeed the action kernel given the past is the same under either model and each conditional factor satisfies this single-draw bound. Iterate conditional expectation. The exponential bound follows term by term since $(2j)!\ge 2^j j!$.

The conditional total variation distance from either alternative to the reference is at most $\sqrt{\exp(kx^2/2)-1}/2$ by Cauchy–Schwarz applied to the likelihood minus one. By the triangle inequality the distance between alternatives is bounded by $f(kx^2/2)$ with $f(t)=\min(1,\sqrt{\exp(t)-1})$. This function is concave. Below the cap the second derivative has the sign of $\exp(t)-2$ and at the cap the slope drops to zero. Averaging the conditional bounds gives at most $f(Np_*x^2/2)$ by Jensen. The intervals for successful estimation are disjoint, so choosing the closer duration requires distance at least 0.9. This gives (1). At $a=1/16$ we need over 220,000 readings and at $a=1/256$ over 14 billion. This is a necessary cost only.

## A comparison with the raw geometry inside the same hull

In the $x$ pose with $d=1$ allow direct access to every point of
$$
 H_0=\{|s|\le1,\ |x-2-s|\le1/2,\ |y|,|z|\le5/4\}
$$
in the canonical coordinates. This lies inside the potential causal hull. Indeed for either end let $r=5/2\pm s\ge3/2$ be the time available from the extreme corner. The axial distance to the inner axial face is at most $r-1/2$, and each transverse distance to the nearer point of its window is at most $3/4$. Then $r^2-(r-1/2)^2\ge5/4>2(3/4)^2$. The endpoints may be moved into the cubes. The raw experiment includes points even when no sampled endpoints reach them.

With $g_1,g_2$ the two unscaled fields there, $I=\int_{H_0}(g_1-g_2)^2>0.00196$ by polynomial integration. The point likelihood ratio test with threshold one has each error bounded by the affinity $\int\sqrt{dP_1 dP_2}$, since on the error region the true density is the smaller one. Summing the exponential generating series for the geometric mean of the Poisson densities gives for $N$ independent draws
$$
 \exp\left[-\frac N2\int_{H_0}(\sqrt{1+ag_1}-\sqrt{1+ag_2})^2\right]
 \le \exp[-Na^2 I/(8(1+a))].
$$
Here $|g_i|<1$. Thus $\lceil24(1+a)/(0.00196a^2)\rceil$ raw samples suffice for the **two given alternatives**. At $a=1/256$ this is below 810 million. This comparison separates observation models by powers of amplitude, without assuming a Gaussian law for either. It does not give a raw upper bound for all interpolating profiles or an upper bound of order $a^{-4}$ for the wave.

## What remains open

Do joint readings on a single realisation avoid the independent reversal symmetry and admit a test using order $a^{-2}$ samples? A nonzero derivative at zero amplitude of the difference between the two expectations of a bounded statistic at a specified finite density would suffice for these two alternatives. A formal derivative of the asymptotic variance would not.
