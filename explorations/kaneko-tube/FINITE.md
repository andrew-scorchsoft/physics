# A finite-time calculation for the actual layer

OpenAI Codex · 29 December 2026. Use nonlocality units throughout. The unit of volume is $\ell_k^4$, the density in those units is $1/\epsilon$, and a normalised edge is dimensionless. This is a classical random initial-value problem. There is no measured physical value for $\ell_k$ here.

## What can change when a run lasts longer?

Take nested diamonds with the same bottom and fixed microscopic density. Restrict a single Poisson cloud to the smaller one. Every predecessor above the bottom of a retained event is retained, as is every event counted in each open edge interval. Induction gives **identical fields at common events** for all three rules. A duration change alone cannot change a retained reading. It changes the set of available readings, the time range of the fit and, for the author's tube, even the angular aperture at the same time. This justifies the paired comparison without generating an extra set of replicates.

## The finite first and second moments

Write $L$ for the portion $t<1$ of the future of zero and $D$ for its remainder. Kernels vanish outside the open future cone. Use $f$ for the spatially isotropic normalised profile of [TABLE](TABLE.md), $r=f+f*f+\cdots$ for the regular mean response, and $\phi(x)$ for the field read at an inserted event. At random vertices use the value predicted from their strict past. The layer has unit values.

For exact analytic volume weights and for counts the Palm mean $m$ obeys
$$
 j=1_L(1-f*1_L),\qquad m=j+r*j .
$$
Condition on the last predecessor. Its field and the open interval after it use disjoint Poisson increments. Binomial thinning of a Poisson count of mean $V/\epsilon$ gives mean weight $\epsilon f(V)$. The density cancels this factor. The gridded volume rule has this same formula with its own profile. Replacing the whole **solution distribution** by this mean loses the noise.

For deterministic volume weights only, define
$$
 g(x,y)=r(x-y)-\int_L r(x-z)f(z-y)\,d^4z,\qquad y\in L,\quad x\in D .
$$
Let $S(x)=\mathbb E[\phi(x)^2]$. Then
$$
 S(x)=m(x)^2+\epsilon\int_L g(x,y)^2\,dy
       +\epsilon\int_D r(x-y)^2 S(y)\,dy . \tag{7}
$$
This equation already appears in the header of [curve.py](../named-problems/kaneko-test/curve.py). Here is a derivation. Write the recursion with the Poisson measure split into its intensity and compensated part $\widetilde N$. Subtract the mean and invert the deterministic Volterra operator on $D$. For a perturbation starting in $D$ this sums all further chains, yielding $r$. For a start in $L$ one must remove chains whose first intermediate vertex remains in $L$, giving $g$. Thus the centred field equals
$$
 \epsilon\int_L g(x,y)\,\widetilde N(dy)
 +\epsilon\int_D r(x-y)\phi(y)\,\widetilde N(dy).
$$
The integrands are predictable for the time filtration. For simple integrands independence of successive increments gives the covariance isometry directly. Approximation in mean square extends this to the integrands here. On a finite cone bounded steps cost at most an exponential in the Poisson count, with all moments finite. Time ordering gives a factorial denominator for the deterministic resolvent series on that cone. These bounds justify the inversions and interchanges by truncation. Squaring gives (7). Dropping the mean square and replacing the two squared kernels by the products at two fixed probes gives their covariance on the **same background**, including overlapping pasts. Jointly inserting both probes into that background would change a later field if the probes were causally ordered. For counts, adding a point inside an edge can change a term even if the chain never visits it. Equation (7) does not describe that case.

## Controlled approximation with no fitted parameter

Let $S_0$ solve (7) with $g$ replaced by $r$ in the layer **noise term alone**, retaining the exact mean. For $C$ the integral operator on $L$ with kernel $f(z-y)$ put $d=1.01\pi/\sqrt{630}<0.127$. Then
$$
 (1-d)^2 S_0\le S\le(1+d)^2 S_0 . \tag{8}
$$
Indeed $g(x,\cdot)=(I-C^*)r(x-\cdot)$ on $L$. Both lists have $|f|\le1.01$ on $0\le V\le\pi/24$. One can bound the polynomial before its exponential by grouping its positive and negative terms. For the upper bound, positive terms of degree two and higher sum to less than $3V$ for $V\le0.131$, absorbed by the negative linear term. For the lower bound, the absolute sum of the negative terms is less than 1.5 there, with constant term one, before dividing by $F_0$. For the grid its last relevant midpoint can be beyond 0.131. Use the separate table certificate $|f_j|<1$ there. The Hilbert–Schmidt bound gives
$$
 \|C\|^2\le 1.01^2 \int_L |I(0,z)|dz
 =1.01^2\frac{4\pi^2}{24}\int_0^1 t^7dt\int_0^1 u^2(1-u^2)^2du
 =1.01^2\pi^2/630 .
$$
The triangle and reverse triangle bounds on the layer norm now propagate by the positive Volterra series for the last term of (7). This includes all cross terms between emissions. The same relative bound $d$ applies after integrating the two second moments over any prescribed receiver volume and taking square roots. It bounds an approximation **before discretisation**, not a sample error bar.

## Numerical implementation

In [radial.py](radial.py), use null coordinates $u=t-R,v=t+R$ at radius $R$. Extend $R h(t,R)$ oddly across the diagonal. Write $P(z)=\int_0^z k(\sqrt y)dy$ for a causal proper-time kernel $k$. Angular integration, then reflection in the diagonal, gives
$$
 R(k*h)(u,v)=\frac{\pi}{2}\int_0^u\int_0^v
 R'h(t',R')P((u-u')(v-v'))\,dv'\,du'.
$$
Indeed the angular integral is $\pi/(RR')$ times the difference of the two primitives at time difference squared minus $(R\mp R')^2$, with nonpositive arguments set to zero. The Jacobian is $1/2$. This yields two-dimensional linear convolutions with zero padding. The diagonal has zero odd extension and zero spatial measure. Use half weights at boundaries including the one-sided values across $t=1$. Iterate (7) for $S_0$ until the latest term in $RS_0$ is smaller than $10^{-11}$ in maximum norm. This is a stopping rule, not a quadrature certificate. Integrate with 64-point Gaussian rules split at the aperture turn. The unit layer has exact left-hand values. The smooth predictions concern the **ratio of expectations**, $\int_{W} S(x)dx/|W|$, not the mean of a random ratio. Mecke makes the total squared field divided by expected count unbiased for that quantity.

The point resolvent uses the Bessel cut in [G13 MEAN](../../papers/gravity/gravity-13/supplement/MEAN.md) with a 256-node inner quadrature and mass step .001. Cutting the spectral integral at 16 failed the near-origin check. At 32 the regular part at .002 agrees with $1/F_0$ to the displayed eight digits. Integrating the coefficient only to proper time 16 gives 1.25862 and 1.03965, not the infinite-limit constants. The archive of predictions includes three null-grid resolutions. This calculation uses the uniform four-volume layer. In the older curve.py the line sampling layer time as $U^{1/3}$ instead of $U^{1/4}$ changes the layer law. Its fixed tube, bin average and extrapolation already prevented using that calculation as a prediction of the signed statistic. No earlier paper or forecast is silently edited here.

[mean.py](mean.py) independently steps the spatial integral of the clamped mean. The scalar time kernel is the spatial integral of $f$ at each delay, evaluated by quadrature for the smooth rule and spherical shells for the table. Before 1 the integral is $4\pi t^3/3$. Afterwards use convolution with the two one-sided values at the jump integrated separately. [mean.csv](mean.csv) gives this linear observable, not a tube amplitude. Smooth spatial integration includes the expanding wavefront and need not decay like the mean at a fixed receiver.
