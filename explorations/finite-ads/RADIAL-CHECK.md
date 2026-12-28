# Adversarial checks on the radial test and its transfer

28 December 2026. Independent AI check. The question for an observer is whether the rate survives an interior target, arbitrary adaptive queries and conversion back to the physical reading. I tried a free integration constant, fractional tails from hidden bumps and the apparent gain in precision near zero radius. No human specialist has reviewed these arguments.

## Geometry and constants

I checked [the radial calculation](RADIAL.md) and [the independent inverse](BLIND.md) against [Jokela et al., (3.28)](https://arxiv.org/pdf/2504.07016). Setting $n=d$, $y=z$ and $\delta f(y)=a(z)$ in that paper gives the area integral before the substitution $u=z^2$. As a test outside the collar assumption, $a=z^{d+2k}$ for integer $k\ge1$ gives
$$
 \delta A(R)=\frac{\omega}{4}
 \frac{\Gamma(k+1)\Gamma((d+1)/2)}{\Gamma(k+(d+3)/2)}R^{d+2k}.
$$
The direct beta integral and application of $I^{(d+3)/2}$ to $-(d-1)k x^{k-1}$ agree, including the sign in the area conversion. The $k=0$ mode would contribute $\omega R^d/[2(d+1)]$ with zero time-time defect. Dropping the collar without fixing $q(0)$ would invalidate the inference from $f$ to the radial component.

I also formed the coordinate Christoffel symbols and contracted the Ricci tensor directly in SymPy for $d=2,3,4,5,6$, leaving $B(z)=1+\lambda a(z)$ symbolic. All five cases gave
$$
 2E_{\hat t\hat t}=(d-1)(d-d/B-zB'/B^2),\quad
 E_{\hat i\hat i}=-E_{\hat t\hat t},\quad
 E^z{}_z=\tfrac12 d(d-1)(1/B-1)
$$
for each spatial boundary direction $i$. Thus $\delta E^z{}_z=(d/2)z^d\int_0^{z^2}f(y)\,dy$. This checks the warped-product proof and the factor $d/2$ in the error bound. The collar, fixed warp and symmetry matter. [Faulkner et al., (4.18)–(4.23)](https://arxiv.org/pdf/1312.7856) use neighbouring radii, other frames and boundary conditions in the more general argument.

For $d=3$, $c_d=\pi/4$. Expanding the proposed data bump gives $u-16u^3+O(u^5)$, hence $f(1/2)=-96$. At $u=1/8$ the exponent is $-1/3$, giving the stated negative area. The absolute sum of the third-difference coefficients is eight and the mean total offset is $3r/2$, giving the stated noise and bias constants. A dilation contributes a net factor $s^{2p+2-d-1}=1$ to area while scaling $f(s^2x)$ in the dilated model to $s^{-d-2}f(x)$.

## Endpoints, sharpness and averages

* **Upper estimate.** The interpolation step only needs $f(0)=0$ and the Lipschitz bound. For $\nu=1-b$ the two kernel integrals controlling the increment of $I^\nu f'$ over a step $s$ sum to at most $2Ms^\nu/\Gamma(1+\nu)$. For the half integral the first backward kernel difference has absolute integral $2h^{1/2}/\Gamma(3/2)$ including the tail. Subsequent differences cost at most two each. The resulting noise factor is $h^{-\alpha}$, even for $\alpha=1/2$. No values past the right endpoint are used. Returning zero for $N<m$ in the point proof costs at most $m$ times the displayed order.
* **Point lower estimate.** A bump at the far endpoint suffices for the whole-range noise bound. For sampling, the common null vector on $N+1$ separated input bumps survives adaptation because both signs reproduce the zero transcript recursively. All these bumps lie where $z^{d+2}$ has a fixed positive lower bound. The tangential component alone therefore gives the lower estimate for the full mixed tensor.
* **Interior lower estimate.** In [the transfer proof](TRANSFER.md), $I^\alpha(I^b B)^{(m)}=B$ has no boundary polynomial because $B$ vanishes on the left. Each inverse bump contributes $O(cM)$ to the derivative locally and $O(cM j^{-2-\alpha})$ at distance $j$ cells downstream. The sum is uniform in the cell count. Thus the data can vanish exactly beyond a bump even when its input has a tail. The right adjoint obeys $I^\alpha_{\rm right}H=\phi$, ensuring a fixed-sign interval inside the window. For $w>\gamma h$, choosing $\lambda<\min(1/32,\gamma |J|/2)$ leaves order $1/\ell$ cells after deletions. Integrating their counts over admissible centres gives some centre with at least a constant times $w/\ell$ usable cells. The factor $\ell^{2+\alpha}$ per cell includes one power for its length. This proves the stated order for the **uniform** target. The centre may depend on the transcript. A single centre specified in advance is a different lower-bound question.
* **Separated layer.** For integral $p$, the coefficient of each moment through degree $p$ is a nonzero signed binomial coefficient. For nonintegral $p$, the series in $1/R^2$ converges locally uniformly inside the stated disc, with nonzero coefficients multiplying all moments. Density then forces a continuous difference with all moments zero to vanish. With $k+1$ bumps of width proportional to $1/k$, the maximum coefficient controls the derivative from below on its own support. Two derivatives of $q$ cost $O(k^2)$ times its height, so the allowed height $cM/k^2$ leaves order $M/k$ in $f$. The area tail is bounded by the stated geometric factor times $\|q\|_1=O(M/k^2)$ because $R$ stays away from zero. This rules out every positive power of the noise. A matching logarithmic upper bound remains open here.

## Calibrations

* **Normalisation.** For the AdS, fixed-endpoint chiral and affine experiments, division by small powers of radius or length might compromise a lower bound. The hidden *data* in the transfer proof lie in $[1/8,7/8]$. Reverse conversion there has bounded cost. Across the full domain the forward normalisations only multiply the raw error by bounded factors.
* **Chiral and affine.** As a factor check take $p(y)=y^j$, $v'''=-2y^{j-1}$, $j\ge1$, outside the collar class. In the conventions of [the interval calculation](INTERVALS.md) and [the pressure ramp](../horizon-information/records/INDEPENDENT.md), both $x\,\partial_\lambda s(0,x)|_0$ and $x^2 W_x/2$ give $x^{j+2}/[(j+1)(j+2)]$. The equivalence uses $p=yq$, the tangent entropy response, matching admissible profiles and equal error sets **after** normalisation. Uniform errors on the two raw instruments give matching orders. They need not give identical sets of possible replies.
* **Optics.** With $\Delta A=R^2(2-R^2)^j$ on the traversed annulus and zero above it, direct integration of both legs gives $\Delta\mathrm{angle}=b\sqrt\pi\,\Gamma(j+1)(2-b^2)^{j+1/2}/\Gamma(j+3/2)$. This checks the half-order normalisation. The known exterior implies $f(0)=0$, enough for the upper estimate. The examples for the lower estimate have a whole zero collar. The derivative of $m/r$ with respect to $A$ is $(1-q)^{-2}A^{-3}$ at fixed lapse. The pressure formulas require only $A,A'$ when the lapse is fixed. Tapering the inverse tails below the turning band preserves their uniform smallness in $C^1$ on a compact annulus, so the strict background energy margins survive for sufficiently small amplitude. The multiplier can depend on the fixed background and on $M$. There is no uniform claim as the margin tends to zero.

I found no counterexample under the stated assumptions. The trial equation test supplies no pair of physical boundary states. The tangent experiment assumes access to first variations, the optics requires exterior calibration, and converting a uniform profile bound to compactness does not convert a smooth mean of the profile into a mass mean. The costs of obtaining these readings from physical samples remain open.
