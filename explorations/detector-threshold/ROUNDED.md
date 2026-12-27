# How curvature changes the detector crossing

D59 · 27 December 2026 · Logarithmic band

**PROVED** for Euclidean four-balls, and more generally for the class with positive curvature at both ends specified below. This uses the same computer-assisted estimate for the mean resolvent as [Gravity 21](../../papers/gravity/gravity-21).

For balls the tilted pulse and the middle of the chain spread over the **same** spatial scale in all three directions. The noise therefore depends on a convolution of three Gaussian densities. Two come from the shapes of the windows and one from propagation. A local fourth moment of the pulse, as used for [flat faces](LOCATION.md), would miss this effect.

## 1. Two four-balls

Use the [six-layer reading](../smearing-limit/PROOF.md#1-the-measurement-and-the-bound) on one sprinkling with the same coefficients, normalisation $\kappa$, source centre $0$ and receiver centre $c=(R,R,0,0)$, $R\ge4$. Change only the pulses. In laboratory coordinates take

$$
 J(x)=\exp[-\log^2(1/4-|x|_E^2)]\quad (|x|_E<1/2),
 \qquad W(x)=J(x-c),
$$

with $J=0$ elsewhere. Here $|\cdot|_E$ is Euclidean in four dimensions. Each pulse is smooth and flat at its boundary. In window units put

$$
 T=1/h,\qquad L=(h/\ell)^2,\qquad X=T/L,\qquad \epsilon=L^{-2}.
$$

Take $T\to\infty$ with $X/\log T$ in any fixed compact subinterval of $(0,\infty)$. Write $\lambda=\lambda_*$ for the [limiting rate](REDUCTION.md), $C_0=1/(\kappa\lambda^2)$ and $m=\mu_A>0$ for the [squared mass of the signed step at one end](PROFILE.md#1-fixed-step-variables-and-the-limiting-squared-mass). Define

$$
 \begin{gathered}
 R(1-\beta)=\frac{2\beta}{\sqrt{1+\beta^2}},\qquad
 0<\beta<1,\qquad \Gamma=(1-\beta^2)^{-1/2},\qquad
 H=\Gamma\sqrt{1+\beta^2},\\
 D=\Gamma R(1-\beta)+H,\qquad
 \gamma=\lambda D,\qquad a=\lambda H,\\
 I(a,X)=\int_0^1 \exp[-2\log^2(d(1-d))-2aXd]\,dd,\\
 K_{\rm ball}=\kappa C_0^2m
 \left(\frac{\pi}{2a}\right)^{3/2}
 \left[\frac{\lambda(\lambda/\pi)^{3/2}}
 {(D+H^{-1})\sqrt{D+H^{-3}}}\right]^{1/2}.
 \end{gathered}
$$

**Theorem.** With $\sigma_T(X)$ the standard deviation of the reading $S$,

$$
 \sigma_T(X)=(1+o(1))\,\frac{K_{\rm ball}e^{\gamma X}}{T X^{13/4}}I(a,X),
 \qquad
 \frac{S-\mathbb ES}{\sigma_T(X)}\ \Longrightarrow\ \mathcal N(0,1).
 \tag{1}
$$

There is a unique unit standard deviation crossing for large $T$. With $x=(\log T)/\gamma$ and $u=\log\log T$ it satisfies

$$
 \begin{aligned}
 X_*&=x+\gamma^{-1}\left[\tfrac{13}{4}\log x-
             \log(K_{\rm ball} I(a,x))\right]+o(1),\\
 \gamma X_*&=\log T+2(u-\log u)^2+O(u).
 \end{aligned} \tag{2}
$$

The continuum signal $S_0=\langle W,G_0*J\rangle$ is positive because the separation of the centres is null and the pulses are positive near them. In the stated band, recovery in probability and in mean square are both equivalent to $X-X_*\to-\infty$. At $X-X_*\to s$ finite the reading tends in law to $\mathcal N(S_0,e^{2\gamma s})$, with variance as second parameter. For $X-X_*\to+\infty$ within the band, the probability of belonging to any interval of fixed length tends to zero uniformly in its centre.

There are two changes from the cubes. The **leading rate** uses a shorter maximum proper time $D<2\sqrt R$. The **boundary cost** in (2) has coefficient two instead of four. The first change dominates at fixed $R$. For example, at any $X=b\log T$ with

$$
 \frac{1}{2\lambda\sqrt R}<b\le \frac{1}{\lambda D}
$$

the [cubical detector](README.md) escapes every bounded interval while the ball detector recovers its own continuum reading. This distinction holds even if both readings use the same sprinkling.

## 2. Geometry and the general formula

The equation for $\beta$ has a unique root since the left side decreases from $R$ to zero and the right side increases from zero to $\sqrt2$. Set $n=\Gamma(1,-\beta,0,0)$. The boosted time is $n\cdot x$ with a Euclidean dot product. The earliest source and latest receiver in this frame are the unique tips

$$
 p=-n/(2H),\qquad q=c+n/(2H).
$$

Their boosted spatial separation vanishes by the defining equation for $\beta$. Their time difference is $D$, an upper bound on every future proper separation and attained on the closures. It is strictly below the cubical maximum since the balls cannot simultaneously span laboratory time $R+1$ and attain the minimum spatial distance $R-1$. The boosted time projections overlap since $\Gamma R(1-\beta)<H$. This matters when applying the stochastic reduction below.

Translate the boosted tips to $(0,\mathbf0)$ and $(D,\mathbf0)$. Write $(t,\mathbf z)$ for local coordinates in that frame, measured from the source tip, or reflected through the midpoint when measured from the receiver tip. In either set of coordinates the defining function of the corresponding ball is

$$
 \Psi(t,\mathbf z)=t/H-
 \left|\left(\Gamma(t+\beta z_1),\Gamma(z_1+\beta t),z_2,z_3\right)\right|_E^2 .
 \tag{3}
$$

Thus the local boundary is $t=g(\mathbf z)$ with
$g(\mathbf z)=H(H^2 z_1^2+z_2^2+z_3^2)+O(|\mathbf z|^3)$.

Here is a more general version of (1). Take two fixed smooth compact pulses ordered with a positive time gap in the laboratory. Suppose there is a future timelike separation of maximum proper time $D>0$ on their supports. In its rest frame assume the tips are the unique earliest source and latest receiver. For convex supports these extremum properties follow from maximisation and strict convexity. Indeed varying either endpoint towards any other point of its support has nonpositive first derivative of squared proper time at the maximum. In the rest frame this gives the two supporting time planes. A strictly convex body meets each supporting plane in only one point.

Use the same local coordinates as in (3) at each tip $i=J,W$. Assume the support there has interior $t>g_i(\mathbf z)$, with smooth $g_i$ and

$$
 g_i(\mathbf z)=\tfrac12\mathbf z^{\mathsf T} P_i\mathbf z+O(|\mathbf z|^3),
 \qquad P_i>0.
$$

Assume the pulse on that interior is $A_i(t,\mathbf z)\exp[-\log^2\Psi_i(t,\mathbf z)]$ with smooth real amplitude $A_i$ nonzero at the tip, and smooth defining function $\Psi_i$ vanishing on the boundary and positive inside, with $\partial_t\Psi_i(0,\mathbf0)=b_i>0$. Only a neighbourhood of each tip needs this form. Define, with $\mathrm{Id}_3$ the identity matrix,

$$
 \begin{aligned}
 a_i&=\lambda/b_i,\qquad
 Q_i=\frac{|A_i(0,\mathbf0)|^2}{b_i}
           \frac{(\pi/\lambda)^{3/2}}{\sqrt{\det P_i}},
 &\Sigma_i&=(2\lambda P_i)^{-1},\\
 V&=\frac{D}{2\lambda}\mathrm{Id}_3+\Sigma_J+\Sigma_W,
 &B_D&=\frac{\lambda}{(2\pi)^{3/2}\sqrt{\det V}} .
 \end{aligned}
$$

Then (1), (2) and the probability assertions hold with $\gamma=\lambda D$ and the following substitution, using the appropriate continuum reading in each case,

$$
 K_{\rm ball} I(a,X)\quad\longmapsto\quad
 K\,\sqrt{I(a_J,X) I(a_W,X)},\qquad
 K=\kappa C_0^2m\,\sqrt{Q_J Q_W B_D}.
 \tag{4}
$$

For the balls, (3) gives $b_i=1/H$, $P_i=2H\,\operatorname{diag}(H^2,1,1)$ and $A_i=1$. Thus $Q_i=(\pi/(2a))^{3/2}$ and
$2\lambda V=\operatorname{diag}(D+H^{-3},D+H^{-1},D+H^{-1})$, giving exactly (1). At fixed $D$, $b_i$ and tip amplitudes, changing the two positive curvature matrices changes the crossing by the bounded amount $-\gamma^{-1}\log(K_{\rm new}/K_{\rm old})+o(1)$.

## 3. Tilted mass and frequency localisation

Use boosted smearing units for the stochastic calculation, so a local position $(t,\mathbf z)$ in window units becomes $T(t,\mathbf z)$ relative to its tip, with the reflection at the receiver. Choose the [same damping](REDUCTION.md) as for cubes, with $\lambda_L=\lambda+O((\log L)^{-2})$. Then $X|\lambda_L-\lambda|=o(1)$. Let $J_*,W_*$ be the transformed pulses tilted by $\exp(-\lambda_L X t)$ in their respective local coordinates. Put $N_i=\|i_*\|_2$ in smearing units. We show

$$
 N_i^2\sim T^4 X^{-3/2} Q_i I(a_i,X),\qquad
 \sqrt X\,\mathbf z\ \Longrightarrow\ \mathcal N(0,\Sigma_i),\qquad
 t=O_{\Pr}(\log X/X)
 \tag{5}
$$

under the probability measure of the squared tilted pulse divided by $N_i^2$. We also need the spacetime gradient bound in smearing units

$$
 L\|\nabla i_*\|_2=O((\log X)^{-1/2})N_i. \tag{6}
$$

Fix a tip and suppress its subscript. The tilt can use $\lambda$ in the mass calculation with uniform relative error $o(1)$. Near the tip take $d=\Psi$ as the fourth coordinate. By the implicit function theorem,

$$
 t(d,\mathbf z)=g(\mathbf z)+d/b+O(d|\mathbf z|+d^2),\qquad
 \partial_d t\to 1/b,\qquad t\ge c(d+|\mathbf z|^2).
$$

The last bound follows by positivity of $P$ and of $\partial_d t$. Off a fixed neighbourhood the tilt gives exponential suppression by uniqueness of the tip. Inside, restrict to $d\le(\log X)^3/X$ and $|\mathbf z|\le(\log X)^2/\sqrt X$. The omitted squared mass divided by $T^4$ is $O(e^{-c(\log X)^3})$, also with any fixed factor $(1+|\log d|)^j d^{-k}$ near the tip, since this times $e^{-2\log^2 d}$ is integrable. On the restricted set,

$$
 2\lambda X t=\lambda X\mathbf z^{\mathsf T}P\mathbf z+2aXd+o(1)
$$

uniformly. Replacing $\log^2 d$ by $\log^2(d(1-d))$ costs $o(1)$ in the exponent there. The one-dimensional integral is therefore asymptotic to $I(a,X)$. The [scalar saddle](PROFILE.md#2-the-two-longitudinal-faces) gives, for $w e^w=aX/2$, $w>0$,

$$
 I(a,X)\sim \sqrt{\frac{\pi}{2(1+w)}}\,e^{-2w^2-5w},
 \qquad d/e^{-w}\longrightarrow1\quad\text{in probability}.
 \tag{7}
$$

Both discarded tails are negligible relative to $X^{-3/2}I(a,X)$. Gaussian integration in $\sqrt X\,\mathbf z$ gives (5), including the Jacobian $1/b$.

For (6), use a smooth cutoff equal to one near the tip. Its derivatives and the remainder away from the tip cost only a polynomial in $X$ times $e^{-cX}$ in window units. Write the cut-off pulse there as $F e^{-U}$, with $F$ the cut-off amplitude and $U=\log^2 d+\lambda_L X t$. In local Cartesian coordinates, integration by parts gives

$$
 \int |\nabla(F e^{-U})|^2
 =\tfrac12\int (|\nabla F|^2-F\Delta F+F^2\Delta U)e^{-2U}.
$$

Indeed expand the square and integrate the divergences of $F^2 e^{-2U}\nabla U$ and $F e^{-2U}\nabla F$. Flatness removes boundary terms. Both $|\nabla F|^2$ and $F\Delta F$ are bounded. The linear tilt drops out of $\Delta U$, and $|\Delta U|\le C(1+|\log d|)d^{-2}$ on the patch. The weighted domination in [PROFILE §2](PROFILE.md#2-the-two-longitudinal-faces) after $d=e^{-w-y}$ bounds the expectation of this majorant by $O((1+w)e^{2w})=O(X^2/\log X)$, using the same restricted set and tails as above. Returning to smearing units multiplies the gradient by $1/T$. Since $L/T=1/X$ this proves (6).

## 4. Keeping the signed ends

Use the notation of [REDUCTION](REDUCTION.md). In particular $\mathcal R(y)=e^{-\lambda_L y^0/L} r(y)$, $a_{\rm step}=\mathcal R^2$, $\delta=(\log L)^{-2}$ and $\epsilon\|a_{\rm step}\|_1=1-\delta$. The source kernel $A_y(z)=A(z,z+y)$ includes both a visit and a single changed count, including propagation beyond the changed edge. Write $B_{y'}(q)=B(q,q-y')$ for its reversed analogue. Let $F$ now denote the stochastic integral in that reduction.

Here and below a factor $X^{O(1)}$ permits fixed polynomial losses. The reduction gives

$$
 \|S-\mathbb ES-\kappa T^{-6}L^4 e^{\lambda_L DX}F\|_2
 \le X^{O(1)}(L^{-1}+L^{-2}e^{\lambda_L DX}). \tag{8}
$$

To verify its scope, the only contributing chains lie in $0\le z^0\le DT$. Their first point has nonnegative boosted time and their last has time at most $DT$. This remains true for the marks inside changed edges. Neither the disjoint supports nor the time order of **causally related** points changes under the boost. No order is imposed between unrelated points of the two supports. Even if unused parts extend beyond the slab, one can use the full smooth inputs in the unrestricted convolution estimates. In the ordered expansion the contacts between a source and receiver at the same point vanish by disjointness.

In coordinates scaled by $T$, the tilted inputs have fixed compact support and derivatives of each fixed order bounded by $X^{O(1)}$ since their respective local times are nonnegative. Convolution with $L^{-2}(I+\mathcal R*)$ or its adjoint preserves these bounds by the damped $L^1$ estimate. Thus the initial norm, terminal bounds with cutoff, Fourier $L^1$ bounds and envelope used in [the reduction](REDUCTION.md) hold with its small face factor replaced throughout by one. The interior operator bounds, reversal and fixed-order estimates are independent of the shape. This gives (8) and the hypotheses on the kernels and box of [GAUSSIAN §§1–2](GAUSSIAN.md). The same polynomial estimates hold at half the damping rate, since that rate stays in a compact positive interval.

In full space we have

$$
 \|A_y(z)-C_0J_*(z)\chi_L(y)\|_{L^2(dz\,dy)}=o(LN_J),
 \qquad \|\chi_L\|_2^2\sim mL^2, \tag{9}
$$

and the corresponding statement for $B$ and $W_*$. In fact (6) and Plancherel place all but a vanishing fraction of the squared Fourier mass of the tilted input in $L|\xi|\le(\log X)^{-1/4}$. The multiplier estimate of [PROFILE §§1, 3](PROFILE.md) is shape independent. For the transform in $z$ at fixed $y$, the multiplier differs from $C_0\chi_L$ in $L^2(dy)$ by $o(L)$ on that band, with bound $O(L)$ everywhere. This proves (9). The reversed constant-input step has the same squared mass by reflection. The signed interference of visits and changed counts thus remains in $m$.

## 5. A spatial local limit for propagation

Put

$$
 v_n(d)=\epsilon^{n-1}a_{\rm step}^{*n}(d),\qquad
 v_{\ge12}=\sum_{n\ge12}v_n,\qquad
 G_D(\eta)=\lambda\left(\frac{\lambda}{\pi D}\right)^{3/2}
                         e^{-\lambda|\eta|^2/D}.
$$

The finite cutoff avoids the concentration of individual steps near the light cone. We need

$$
 \begin{aligned}
 \sup_{\mathbf d,\ DT/2\le d^0\le DT} L^2 X^{3/2}v_{\ge12}(d)&=O(1),\\
 L^2 X^{3/2}v_{\ge12}(d)&\longrightarrow G_D(\eta)
 \quad\text{if }\ d^0/(LX)\to D,\quad \mathbf d/(L\sqrt X)\to\eta .
 \end{aligned} \tag{10}
$$

For a step with probability density $\epsilon a_{\rm step}(y)/(1-\delta)$ in $y$, let $f_L$ be the four-dimensional density of $U=y/L$. Then

$$
 L^2 v_n(d)=(1-\delta)^n f_L^{*n}(d/L).
$$

The radial integration and Fourier estimates of [POINT §2](../typical-smearing/POINT.md#2-the-comparison-process-and-its-size) apply before choosing the number of steps. The limit of $U$ is $(u,u\omega)$ with uniform independent direction $\omega$ on the unit sphere in three dimensions and time density $4\lambda^2u e^{-2\lambda u}$ on $u>0$. The time has a uniformly bounded small positive exponential moment by the same radial bound. Hence the step mean is $(\mu_L,\mathbf0)$ with $\mu_L\to\mu=1/\lambda$ and its covariance tends to $\nu\mathrm{Id}_4$, $\nu=1/(2\lambda^2)$. Indeed $\mathbb E u^2/3=\nu$.

For clarity, the characteristic functions from POINT have modulus at most $C/(1+|\xi|)$ uniformly, with a common Gaussian bound near zero and a bound strictly below one off any neighbourhood of zero for large $L$. The first estimate uses the angular sinc integral and bounded variation in scaled time. It gives bounded sixth-power integrals in dimension four. Inversion therefore yields $\|f_L^{*n}\|_\infty\le Cn^{-2}$ for $n\ge6$. For $L,n\to\infty$ the densities of the centred sums divided by $\sqrt n$ converge uniformly to the centred Gaussian density $\varphi_4$ with covariance $\nu\mathrm{Id}_4$. The inner Fourier integral uses the uniform third moment and Gaussian domination, and the outer integral after scaling is bounded by $C n^2\theta^{n-6}$ for some $\theta<1$.

Write $u=d^0/L$ and $r_n=|u-n\mu_L|$. For $n\ge12$ splitting into two nearly equal groups gives, uniformly in $\mathbf b$,

$$
 f_L^{*n}(u,\mathbf b)\le C n^{-2}
               \exp[-c\min(r_n^2/n,r_n)]. \tag{11}
$$

One group must deviate in time from its mean by at least $r_n/2$. Bound the density of the other by $Cn^{-2}$ and use the exponential Markov bound for the first, with parameter of magnitude $c_1\min(r_n/n,1)$ and the appropriate sign. The centred log moment generating function is uniformly $O(s^2)$ near zero.

Now $n_0=u/\mu_L\asymp X$ on the indicated time range. Outside $[n_0/2,2n_0]$ the sum in (11) is exponentially small in $X$. Inside, (11) is at most $CX^{-2}e^{-c(n-n_0)^2/X}$. This proves the uniform bound and leaves a negligible rescaled tail beyond $M\sqrt{n_0}$ as $M\to\infty$. On the central range $(1-\delta)^n\to1$ uniformly because $\delta X\to0$. The local limit and a Riemann sum in $(n-n_0)/\sqrt{n_0}$ now give the second line of (10), with limit

$$
 \left(\frac{\mu}{D}\right)^{3/2}
 \int_{\mathbb R}\varphi_4(-\mu s,\sqrt{\mu/D}\,\eta)\,ds
 =\frac{1}{\mu}\,
 \frac{\exp[-|\eta|^2/(2D\nu/\mu)]}{(2\pi D\nu/\mu)^{3/2}}
 =G_D(\eta).
$$

This is the usual Gaussian profile around the drift of a renewal process. Here the step law varies with $L$ and the density estimate applies after removing a fixed number of terms.

## 6. Assembly of the variance

In [REDUCTION (2)](REDUCTION.md#variance-of-the-retained-integral), write $y=x-z$, $y'=q-p$ and $d=q-z-y-y'$. The terms with $n\ge1$ middle steps are

$$
 \epsilon^4\int A_y(z)^2\,v_n(d)\,B_{y'}(q)^2\,dz\,dy\,dq\,dy'.
 \tag{12}
$$

For $n=0$ take $v_0$ to be $\epsilon^{-1}$ times the unit point mass at zero. This gives exactly the term with one common visit. We first discard $n<12$ and the region $d^0<DT/2$ for the remaining orders, at total cost $O(e^{-cX}L^2 X^{O(1)})$.

Indeed halve the damping throughout both ends. The product of their squares extracts $e^{-\lambda_L(DT-d^0)/L}$ by telescoping from each pulse through its visit. This gives the required exponential on the short-time region. For $0\le n<12$ halve the damping in each middle step too, extracting $e^{-\lambda_L DX}$ overall. To bound the remaining integrals, fix $x,p$ and integrate the squared end envelopes in $z,q$ separately. Each costs at most $L^2 X^{O(1)}$ by [GAUSSIAN §2](GAUSSIAN.md#2-the-envelope-at-the-two-ends). The full-rate sum of middle kernels has mass at most $L^2/\delta$ including $v_0$, while the finitely many half-rate terms have mass $O(L^2)$ by radial integration. The volume for $x$ is $O(T^4)$. With $\epsilon^4$ these estimates give the claimed bound.

On the retained region (10) bounds (12) summed over $n\ge12$ with any endpoint families $U,U'$ by

$$
 C\epsilon^4 L^{-2} X^{-3/2}
 \|U\|_{L^2(dz\,dy)}^2\|U'\|_{L^2(dq\,dy')}^2 .
$$

Thus (9) and the triangle inequality in this weighted $L^2$ norm permit both replacements at cost $o(1)$ in units of $\epsilon^2 L X^{-3/4}N_JN_W$ in root mean square. This estimate uses all three spatial directions, so it requires no transverse derivative of the approximation error. The full-space integrals agree with the causal-hull integrals for the actual and replacement kernels, since every mark lies between the two supports whenever the middle kernel contributes.

Normalise the two squared pulses by $N_J^2,N_W^2$ and each squared step by $\|\chi_L\|_2^2$. In this deterministic product measure the step times divided by $L$ are tight by [PROFILE (3)](PROFILE.md), and their spatial norms are at most their times. By (5),

$$
 \frac{d^0}{LX}\longrightarrow D\quad\text{in probability},\qquad
 \frac{\mathbf d}{L\sqrt X}\Longrightarrow
             \mathcal N(0,\Sigma_J+\Sigma_W).
$$

The indicator $d^0\ge DT/2$ tends to one in probability. By (10) the rescaled middle kernel on this region has expectation tending to $\mathbb E G_D(Z)$ for $Z$ with this limiting spatial law. Indeed the sequential limit in (10) is uniform on compact spatial sets as $d^0/(LX)\to D$, and the uniform bound controls the rest by tightness. Gaussian convolution gives $\mathbb E G_D(Z)=B_D$. In particular the limit is strictly positive.

Consequently

$$
 \begin{aligned}
 \mathbb E F^2
 &\sim \epsilon^4 C_0^4 (mL^2)^2 N_J^2N_W^2 L^{-2}X^{-3/2} B_D\\
 &\sim C_0^4 m^2 L^2 X^{7/2}\,
     Q_JQ_W B_D\, I(a_J,X) I(a_W,X).
 \end{aligned} \tag{13}
$$

The discarded contributions are negligible on this scale by (7). In particular $\mathbb E F^2=L^{2+o(1)}$, so [the martingale argument](GAUSSIAN.md) proves the standard normal limit for $F$. Restoring $\kappa T^{-6}L^4 e^{\lambda_L DX}$ in standard deviation gives (1) with (4). The relative root mean square error from (8) is bounded by $L^{o(1)}(e^{-\gamma X}+L^{-1})=o(1)$ throughout the band. The reverse triangle inequality and convergence of the normalised difference in mean square transfer both conclusions to the signed reading.

## 7. Locating the crossing and using it

By the [mean estimate](../smearing-limit/MEAN.md#4-bounds-on-a-fixed-apparatus), $\mathbb ES=S_0+O(T^{-2})$ for these lab-time separated pulses. At fixed $T$ the exact [variance series](../smearing-limit/TRANSITION.md) in $(X/T)^2$ has nonnegative coefficients, no constant term and converges even at $X=T$. By (1), (4) and (7) its square root lies below and above one at any two multiples of $\log T$ straddling $1/\gamma$ for all large $T$. Hence some coefficient is positive and continuity and strict monotonicity give the unique crossing.

Both scalar integrals in (4) have logarithm $-2(\log X-\log\log X)^2+O(\log X)$ by (7). The correction proposed in (2) is $O(\log^2 x)$. Changing $x$ by this amount changes each $I(a_i,x)$ by a factor $1+o(1)$. Indeed both measures concentrate on $d\le C\log x/x$ for fixed sufficiently large $C$ by (7), and the change in exponent is uniformly $o(1)$ there. The power of $x$ has the same relative stability. At the proposed centre plus any fixed $s$ the standard deviation therefore tends to $e^{\gamma s}$. Monotonicity traps the true crossing to within any fixed positive tolerance, proving (2), and the normal limit gives the finite-shift law.

Comparison with arbitrary fixed shifts gives vanishing variance at offsets tending to minus infinity and divergent variance at offsets tending to plus infinity. In the first case the mean bound gives recovery. In the second, within the band, the distribution functions of the standardised readings converge uniformly to the continuous normal distribution function, so intervals of any fixed length have vanishing probability uniformly in their centres. Any offset sequence in the band failing to tend to minus infinity has a subsequence tending to a finite offset or plus infinity. Either excludes recovery in probability. The comparison for the variance alone also works outside the band.

## Numerical checks and comparisons

[check_rounded.py](check_rounded.py) runs with the Python standard library. It checks the proper-time maximisation by an independent angular calculation in the laboratory, integrates the Gaussian overlap, and recovers the earlier projected constant by integrating out two spatial coordinates. It also compares two direct integrations of the exact tilted squared mass, using planar slices and concentric three-spheres in four dimensions. At $R=4$, the ratios to the leading term in (5) are approximately $0.901434$, $0.997922$ and $0.999996$ at $X=10^2,10^4,10^7$ respectively. These are numerical checks of the pulse integral alone.

For example, at $R=4$ we obtain $D\simeq3.388826$ and $1/\gamma\simeq0.234322$, compared with $0.198519$ for the cubes. The separation at $X=0.22\log T$ follows even without these rounded values. The trial boost of speed $0.7$ gives the upper bound $D\le(1.2+\sqrt{1.49})/\sqrt{0.51}<3.4$ from the boosted time span. With the [rate enclosure](https://github.com/andrew-scorchsoft/physics/blob/d8e8f809894b9726aeef03cba74a2609ae9c9f3b/explorations/named-problems/final-checks/typical-values/weak/upweak_enclose.md) $1.25<\lambda<1.26$ we get $0.22\lambda D<1<0.22\lambda\cdot4$.

The [independent literature search](PRIOR2.md) includes prior work on random flights, renewal around a drift and convex overlap. A further search on 27 December 2026 for curved detector variance, fixed smooth sources, Gaussian limits, causal-set propagation and renewal with varying step laws included indexed GitHub, Zenodo and arXiv material and recent releases. We found no earlier example of (1) or (4) for this inverse. The [translated renewal limit](https://arxiv.org/pdf/1110.3603#page=5) and [curvature dependence of ordinary overlap](https://arxiv.org/pdf/1312.7816#page=6) are known separately. The comparison with embargoed material remains open.

## What remains open

Smooth strict convexity allows zero principal curvature. If one tip has a quartic direction, the tilted mass can spread on the larger scale $T X^{-1/4}$ there. The bounded-kernel replacement in §6 then need not have a positive limit in the units used here. A relative estimate at that smaller overlap would be needed. The argument also leaves open single-sample escape for these pulses when $X/\log T\to\infty$. The separate [far-side proof for cubes](../typical-smearing) uses their geometry. Neither an accessible finite-density error bar nor an astronomical prediction follows from (1).
