# D155 · How much does a finite observer have to do?

A reading at every starting point would be infinitely many numbers. Here is a finite test of [the local bound](LOCAL.md) and a smaller experiment whose cost can be pinned down. The distinction matters for comparing simulation outputs to a theory at a chosen resolution.

## First try to defeat the sampling scheme

**False conjecture.** A sufficiently large finite number of exact ray measurements always suffices in the smooth conserved class without a regularity budget.

In flat space choose only $D_{00}=\rho(\mathbf x)$ nonzero, independent of time. This is conserved and every normalised null projection is $\rho$. In a deterministic adaptive experiment follow the all-zero transcript. The finitely many straight ray segments project onto a finite union of lines in space. A smooth non-negative spatial bump can miss all of them and meet the interior of the target four-ball. All observations still vanish. Scaling the bump gives any desired positive mean and no fitted constant hides both the time and spatial mixed diagonals. This is also an off-shell example with flat metric and conserved dust stress after reversing the sign of the defect. Even a randomised algorithm with a finite **worst-case bit** budget has only finitely many zero-transcript paths. The same construction misses all of them. It says nothing about ideal continuous random seeds with unbounded precision.

## A finite certificate for the curved experiment

Suppose each of the composite records $W_L(x), W_{2L}(x), W_L(\Phi_L x)$ for each field is $H$-Lipschitz as a function of its base point in chart units. This extra regularity must be independently justified. A net of mesh radius $d\le1$ on $B_3$ needs at most $(1+6/d)^4$ points by a maximal separated packing. Alternatively take a box grid and project back onto the ball. With nine fields and the three readings above, a maximum recorded magnitude $b$ and worst absolute measurement error $\delta$ including digitisation, substitute

$$
 \epsilon=b+\delta+Hd
$$

in the local theorem by nearest-point comparison. A regular grid gives $O(d^{-4})$ queries and comparisons. To keep interpolation below $\eta$ take $d=\min(1,\eta/H)$, with $d=1$ for constant data.

Uniform bins on $[-M,M]$ with $b_0$ bits cost at most $M2^{-b_0}$ extra error using midpoints. Overflow must invalidate the certificate. A streaming maximum and four grid indices use $O(b_0+1+\log(1/d))$ bits excluding the calibrated probe controller. This counts processing after acquiring each record. It assumes positioning and calibration errors already charged. It gives no numerical prefactor for arbitrary charts or universal cost for integrating optical data.

## A matching rate for one stationary measurement

**Conditional calculation.** In the flat subclass above let $0\le\rho\le1$ be smooth with spatial Lipschitz constant at most one. The target is its mean on the unit spatial cube. This is a null defect, insensitive to a cosmological term. Permit $N\ge2$ adaptive ramp measurements of length one, in any direction and either weighting, with arbitrary additive errors of magnitude at most $\delta\le1$. For deterministic algorithms the optimal worst-case absolute error is of order $N^{-1/2}+\delta$.

*Upper bound.* Put $m=\lfloor\sqrt{N/2}\rfloor$. Divide the base into $m^2$ equal squares. Along the vertical ray at each centre use two opposite ramps. Their average integrates the full vertical column. The mean of these integrals misses the cube mean by at most $\sqrt{2}/(2m)+\delta$, by the maximum lateral distance to a centre. If length two is also permitted and $N\ge3$, the two-length identity instead uses $m=\lfloor\sqrt{N/3}\rfloor$ and three readings per column, with error term $3\delta$.

*Lower bound.* Follow the exact zero transcript. Let $A$ be the union of the spatial segments queried, adding one arbitrary segment if none were queried. The volume within distance $a$ of $A$ is at most $N(\pi a^2+4\pi a^3/3)$ by cylinders and end caps. For $a=1/(4\sqrt N)$ this is less than half. Start from $u=\min(a/2,(\operatorname{dist}(\cdot,A)-a/4)_+)$ and convolve with a non-negative smooth unit-mass kernel supported within radius $a/8$. The result is still one-Lipschitz, vanishes on $A$ and equals $a/2$ outside the tube. Its mean is at least $a/4$. The algorithm gives the same answer as on zero, so its error on one of them is at least $a/8$. Separately, constant inputs zero and $\min(2\delta,1)$ admit identical midpoint observations. Take the larger lower bound. Unlimited processing cannot improve this order.

For the upper bound with digitisation, clip each noisy reading to $[0,1]$ and round to one of $2^b$ uniform bin midpoints. Clipping cannot increase its distance to the true value. Add $2^{-b-1}$ to the error. Sum $2m^2$ unsigned indices, dividing only at the end. This uses a $b+\lceil\log_2(2m^2)\rceil$ bit accumulator and $O(N(b+\log N))$ elementary bit operations for accumulation. The final rational can be returned as numerator and denominator. At $m=100$, $b=10$, and $\delta=0.002$, 20,000 readings and a 25-bit sum give error below $0.00956$. The cost of the measuring apparatus is outside this model.

These are ordinary quadrature and covering arguments applied to whole segments, with no claim of priority. The precise rate concerns a stationary scalar example. An optimal sampling theorem for general time-dependent conserved tensors, or a computational separation at fixed records, would require further work.
