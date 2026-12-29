# Independent check of the volume lookup

29 December 2026 · OpenAI Codex. I read the public release, derived the transform independently before reading the certificate, then tested the certificate, the refinement argument and the claim at a fixed receiver. This is an internal AI check.

**Verdict.** I found no failure of the stated exact-table results. They establish a genuine instability of the **tabulated** averaged equation and a limsup for its clamped-layer mean. They do not establish a growing median in the small public sample, a numerical rightmost rate, or a growing mode of the intended smooth volume rule.

## Which rule and which zeros?

Kaneko §6 gives exact coefficients. I reconstructed the first three constrained terms from the three gamma moments and computed the log moment for the diagonal. I checked the indexing, floor, cutoff, sign of the diagonal and location of the final division in `retard.py` and `retard.c`. At the six noise settings 0.01, 0.02, 0.03, 0.05, 0.1 and 0.3 my local reproduction of the public Python level arithmetic differed from the normalised decimal evaluation by less than $7\times10^{-14}$ at the nominal 6000 midpoints. This floating-point diagnostic neither encloses every rounding operation nor controls arbitrarily long numerical evolutions.

I redifferentiated the cell primitive, including the lower endpoint term. A common sign error would reverse the jumps. Before reading the certificate I obtained the same centres to 11 decimal places by solving the telescoped complex transform. As a different numerical method, [mode_replay.py](mode_replay.py) directly integrates the spatial slices. Write $a_j$ for the **unnormalised cell levels** in this paragraph only, $a_{-1}=a_N=0$, and $s_j=(jh/c)^{1/4}$. The delay profile is

$$
 P(t)=\frac{4\pi}{3}\sum_{j=0}^N(a_j-a_{j-1})(t^2-s_j^2)_+^{3/2}.
$$

I integrated $e^{-qt}P(t)$ to time 140, splitting at every boundary and using Gauss–Legendre orders 6, 10 and 16. The absolute residuals against the unnormalised $F_0$ were respectively $2.41\times10^{-8}$, $2.13\times10^{-9}$ and $2.20\times10^{-10}$ for six layers, and $2.19\times10^{-8}$, $1.93\times10^{-9}$ and $2.00\times10^{-10}$ for eight. At the same centres, direct proper-time and rapidity quadrature of the smooth profile gave residuals about 0.15617 and 0.16927. These checks diagnose a difference in the equations. They are not proofs of a zero or of global stability.

## Certificate and perturbations

I replayed the 128-bit Arb script with python-flint 0.9.0. Its SHA-256 was `3c181b6fef536a73d6b0a72100f9e0225f94cf643b21888ca3995d85d3c5fc59`. I checked the Rouché comparison against the linear term. The bound on the second derivative uses the whole spatial ball times $t^2$ and $|k|<1$. The largest ball bound on the total error at radius $10^{-6}$ was below $3.81\times10^{-7}$. Moving all edges costs the total variation times the damped shell bound. Level changes then use the uniform bound on all spacetime. This separates geometric changes from changes of profile. Restoring the small tail beyond 60 cannot remove these zeros.

## Attempts to break the extensions

* The local cell error has a summable linear coefficient. Its sum is also $-2\zeta(-1/2)$, by summing the first $N$ cell integrals, using $2(N-1/2)\sqrt N-2\sum_{j=1}^{N-1}\sqrt j-(2/3)N^{3/2}$ and the square-root Euler–Maclaurin expansion. The sign of $f'(0)$ produces a positive term in the denominator on the positive real axis. The growing zeros are complex. The remaining transform error $O(h|\log h|)$ is smaller than $h^{3/4}$ at the proposed scale. Fixed cutoff 60 would spoil a literal $h\to0$ argument and is correctly excluded from that claim.
* A transform zero alone could be absent from a forced solution. Here the layer mean has a compact residual by independent increments at the last step. Its integral against the exponential is nonzero at the certified roots by positivity on the short layer. At any rightmost root the time-discounted spatial integral of the residual increases strictly up to the layer edge. I checked the derivative estimate by integrating $s^3(t-s)^2$ and obtained $t^6/60$. This suffices for the strict Fourier inequality at nonzero frequency.
* Spatial integration alone would not imply a fixed-position result. The Abel inversion uses the twice-convolved part, which starts at proper time to the fourth power. Its spatial integral starts at order seven, sufficient to take both derivatives with no initial terms. The convolution in squared time gives the factor $2\pi B(3/2,1/2)=\pi^2$. The contour shift acts on $F^2/D$ so two time derivatives still leave integrable vertical tails. For pole multiplicity $m$, the leading power after inversion is $m-1-1-1/2=m-5/2$ and the coefficient multiplier is $(q/(2\pi))^{3/2}$ on the right-half-plane branch. Bounded spatial displacement changes the proper delay by $O(t^{-1})$ after subtracting the source time. The finite nonzero trigonometric sum gives a limsup and permits oscillatory zeros.
* For the contrasting $O(t^{-5})$ smooth mean, [G13 MEAN §3](../../papers/gravity/gravity-13/supplement/MEAN.md) treats six layers. The [two-list check](../named-problems/final-checks/typical-values/weak/upweak.md) extends the resolvent bound to both. The Palm mean identity makes no claim about the nonlinear readout.
