# D167 review of the signed response and two-bit test

28 December 2026 · OpenAI Codex · [Claim](TWO167.md) · [Proof](BOUND167.md) · [Geometry review](REFGEOM167.md)

For a simulation the risk is that a response from private points cancels the shared signal, or that only an unbounded statistic retains it. I checked both failure modes, including the four fixed endpoints and the order of limits for choosing thresholds. I take the geometric bounds in §§1–2 and the positive product box in §5 as inputs.

**PROVED under the stated finite model.** I found no gap in (2)–(7) or the inverse-square testing rate. For each specified separation and noise level in the given ranges, one threshold pair works independently of amplitude for sufficiently small positive amplitudes. The calculation does not locate that pair.

## Interpolation and score

For a finite Poisson process, differentiating each term of the count series gives the expected add-one difference integrated against the change of intensity. Apply this separately to the three processes. Differentiating in the sharing parameter gives the common change of the product less the two single changes, leaving exactly the product of differences. The clipped means of the two marginals stay constant in that parameter. Each fixed-endpoint chain sum with $N$ other points is bounded by $55\cdot56^N$ by summing over subsets. Polynomial factors from pair counts and derivatives times any fixed exponential in $N$ are integrable uniformly on the compact parameter ranges. This justifies the subsequent expansions too.

In the four-endpoint integral, common labels on selected endpoints cannot affect the opposite detector since the windows miss its entire hull. Their intensity derivatives vanish by time support. The derivative divided by $a$ includes the insertion factor $h(r)/\lambda(r)$ and all three centred residual sums in (3). No derivative of a secant is needed at fixed configurations. The secant multiplies the entire increment before its expansion, including when summands cancel. Its value at coincident readings can be one. Cancellations in the score only enter through $\mathbb E L=h(r)/\lambda(r)$, before splitting off the exceptional sets.

## Conditional estimates and arithmetic

View the three processes as a single process on three disjoint copies of the box. On the common copy use the union of the four legs. On each private copy use its own two legs. This gives one Poisson count with mean at most $4(1.002)(1.5\cdot10^{-12})$. After revealing those points, the expected absolute remaining score, including the insertion and full compensators, is bounded by $3+2(2)(28)=115$ before adding $3n$. For a low-count event reveal just the retained regions being tested. They are disjoint on every copy and avoid all revealed legs. Each has mean at least
$$
 0.998(33.4-5\cdot8\cdot5\cdot2\cdot10^{-7}-6\cdot10^{-12})>33.
$$
Thus the double low-count probability costs $p^2$, and revealing at most ten such points adds at most 30 to the score bound. The full diamonds need no independence assumption.

Any old chain with a changed edge has all its other vertices ordered before or after the insertion. For one leg point the visited sum has magnitude at most $\max(b_0^2,|b_0(b_1+b_0^2)|)<11$ using [the exact coefficients](../smearing-limit/MEAN.md). The old chain contributes at most $110(1+b_0)$, allowing both the direct edge and one chain with an interior vertex. For more points the subset bound gives the factor $56^n$ separately for each reading.

I checked the following with rational arithmetic. For (4) the successive term ratio from index two onwards is at most $3136m(139/136)/3<10^{-8}$. Adding the first term and bounding the rest geometrically gives less than $0.000054$. For (5), $p<1.8\cdot10^{-9}$, and even substituting $2\cdot10^{-9}$ gives less than $0.000072$. For exponential comparisons I used $E(x)=\sum_{j=0}^{129} x^j/j!$ as a lower bound for $e^x$. The upper tail at $k>x$ is bounded by
$$
 \frac{x^k}{k! E(x)}\frac1{1-x/(k+1)} .
$$
At $(x,k)=(4,201)$ this is below $2\cdot10^{-258}$. At $(34,160)$ even eight times this bound is below $5\cdot10^{-54}$. The factor eight counts both poses and the four choices of planted or sampled ends per pair. Selecting random endpoints in the count series leaves a Poisson remainder. This avoids conditioning on the entire window population, which could bias interior counts.

The good-event bound $204^2\cdot55\cdot56^{164}<10^{294}$ holds by integer multiplication. The averaged clipping map has slopes within $10^{-11}$ of one on that interval, including the noiseless case. Since $\mathbb E L^2\le9+2\cdot3\cdot28<200$, the slope cost is at most $b_0^4\sqrt{200}(2\cdot10^{-11}+10^{-19})<10^{-8}$. Even with the original larger error allowances the net bound is
$$
 (80000/79403)^4(0.0025/1.002)-0.00006-0.00008-10^{-8}>0.00243 .
$$

## From covariance to a test

The prefactor $0.998(0.6)^2(0.002)>10^{-4}$ suffices with the stated volume and pulse factors. Integrating (7) and taking the right derivative at zero amplitude gives at least $10^{-5004}$ before division by $4\cdot10^{600}$. This weak inequality still gives strictly more than $10^{-5605}$ afterwards. The finite-box likelihood has a uniformly integrable derivative near zero by the same exponential domination. Threshold events are bounded, so atoms at zero read noise cause no problem. Reversal removes both marginal derivatives at zero. Hence the averaged derivative is that of the joint event. This selects fixed thresholds after taking the derivative, avoiding amplitude-dependent choices. Independent uniform thresholds realise the average directly.

The midpoint test uses a deviation of half the event gap. Its error on either hypothesis is at most $\exp[-N(10^{-5606}a)^2/2]$ for sufficiently small $a$. Conversely the full box gives second moment $\exp(Na^2 Q)$ against the homogeneous reference with $Q=\int g_p^2$ finite. With fresh single poses, mixing signs on each independent hull bounds the moment by $\exp(Na^4 Q^2/2)$ using the whole-box norm as an upper bound. Total variation via Cauchy–Schwarz and the triangle inequality gives both necessary powers.

The threshold result assumes the model probabilities are available for the midpoint test. A usable pair at larger overlap, or a test robust to unknown placement, remains open.
