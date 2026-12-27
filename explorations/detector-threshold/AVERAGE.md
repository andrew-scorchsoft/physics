# How many orientations are enough?

D62 · 27 December 2026 · Same sample, unchanged mean

Use the aligned quartic pairs of [MITIGATION](MITIGATION.md). Rotate the source and receiver **together** on the same Poisson sample. Use count weights throughout. The averaged quantity is the scalar detector reading, formed separately for each pulse pair. No new points or exact interval volumes are needed.

Let $\sigma$ denote the standard deviation of one reading, $\bar S$ its uniform angular average over a half-turn and $\widehat S_N$ the mean on $N$ equally spaced angles modulo $\pi$. Set $r=X^{1/4}$, $a=\lambda H$ as in [FLAT §1](FLAT.md). In the logarithmic band put
$$
 C_a=\frac{\int_{\mathbb R}e^{-a t^2}\,dt}
           {\int_{\mathbb R}e^{-16a t^4}\,dt}
     =\frac{4\sqrt\pi}{a^{1/4}\Gamma(1/4)},\qquad
 D_a=\frac{2C_a}{\pi}.
$$
Then
$$
 \begin{aligned}
 \frac{\operatorname{Var}\bar S}{\sigma^2}
    &\sim D_a\frac{\log r}{r},\\
 \frac{\operatorname{Var}\widehat S_N}{\sigma^2}
    &\sim\frac1N+D_a\frac{\log(\min(N,r))}{r}.
 \end{aligned}                                                    \tag{1}
$$
The second equivalence is relative to the sum, for any sequence of positive integers. There are diminishing returns at $N$ of order $r/\log r$. Already $N=\lceil r\rceil$ gives the same leading variance as continuous rotation. Both averages, centred and divided by their own standard deviations, have standard normal limits. These are asymptotic comparisons, not a finite-density prescription.

**Optimality at every density.** The common mean and the continuum target are invariant under a simultaneous rotation. Moreover $\operatorname{Cov}(S_\phi,\bar S)=\operatorname{Var}\bar S$ for every $\phi$, by invariance. Thus for a deterministic signed angular measure of total mass one and finite total variation, the resulting average has variance equal to $\operatorname{Var}\bar S$ plus the variance of its difference from $\bar S$. This is the [usual group projection](PRIOR3.md). It gives exact optimality within this linear class. It makes no assertion about nonlinear estimators or other windows.

In fact the variance reduction relative to one orientation is strict at every positive finite density. In the bounded union of the causal regions and supports require just two points, near $(-0.1,0,0.3,0)$ and $(R+0.1,R,0,0)$. For every $R\ge4$ these are timelike separated. The count weight of the only edge is $\epsilon b_0$. The receiver value at the second point is independent of angle at its specified centre in the transverse plane, and the source value at the first varies between angle zero and $\pi/2$. By continuity a nonconstant angular reading persists on an open event of positive probability. Averaging the squared difference from the angular mean therefore gives a strictly positive quantity, equal by symmetry to the variance reduction. No useful lower bound on its size is implied by this event alone.

The projection identity and (1) also imply $\|\widehat S_N-\bar S\|_2=o(\operatorname{sd}\bar S)$ whenever $N\log r/r\to\infty$. In particular this holds for $N=\lceil r/\sqrt{\log r}\rceil$. No independence between the grid and the continuous mean is needed.

## 1. The angular range that matters

Write $\rho_X(\theta)$ for the correlation at separation $\theta\in[0,\pi/2]$ modulo reflections and the half-turn. The main step is
$$
 r\theta\,\rho_X(\theta)\longrightarrow C_a
 \qquad\text{whenever }\theta\to0,\quad r\theta\to\infty .            \tag{2}
$$
The upper bound $|\rho_X(\theta)|\le C/(1+r\sin\theta)$ is [MITIGATION (3)](MITIGATION.md). Equation (2) fills in the coefficient over the range contributing the logarithm. The two cases of a fixed angle and a bounded scaled angle each contribute only $O(1/r)$ to the continuous average when restricted respectively to $\theta\ge c>0$ and $\theta\le C'/r$.

### Local replacement

Use the cells, $b=L\sqrt X$, $M_0=T b^3 I(a,X)$ and $h_\phi$ of [MITIGATION §3](MITIGATION.md). Work with boosted coordinates based at each tip. Uniformly in spatial cell $k$ and orientation $\phi$, the error in replacing the source end $A_{\phi,y}(z)$ by $C_0 J_{\phi,*}(z)\chi_L(y)$ has norm in that cell
$$
 o(L\sqrt{M_0})\, e^{-c h_\phi(k)}                              \tag{3}
$$
for some fixed $c>0$. A cell restricts only the spatial component of $z$. The receiver estimate is identical.

To verify this, first discard output with $z^0+y^0>L\log^3 X$. Its full norm is $O(L\sqrt{M_0} X^{-j})$ for every fixed $j$. For the exact end use the half-damping identity of MITIGATION, the $O(L)$ bound on the half-rate operator, and the factor $e^{-c\log^3 X}$. The half-tilted input norm is $O(T^2)$ and $I(a,X)^{-1}=e^{O(\log^2 X)}$. For the replacement the same argument uses the step tail in [PROFILE](PROFILE.md) and the tilted pulse. On the remainder all input positions precede the base causally and are within $L\log^3 X=o(b)$ of it. One may therefore multiply the input by a smooth spatial cutoff equal to one on the cell and its $b/2$ neighbourhood and vanishing outside its $2b$ neighbourhood, with derivative bounded by $C/b$.

For this restricted tilted input $f$ we have
$$
 \|f\|_2\le C\sqrt{M_0},\qquad
 L\|\nabla f\|_2\le C\sqrt{M_0/\log X}.
$$
Indeed the spatial volume is $O(b^3)$, so the depth integral of [FLAT §3](FLAT.md) gives the first estimate. For the second write $f=\chi e^{-V}$ with $V=\log^2\Psi+\lambda_L Xt$ in local window coordinates and $\chi$ the cutoff. Integrating the divergence of $\chi^2 e^{-2V}\nabla V$ and using $2xy\le x^2+y^2$ gives
$$
 \int\chi^2 e^{-2V}|\nabla V|^2\le\int e^{-2V}(|\nabla\chi|^2+\chi^2|\Delta V|).
$$
The extension at the support boundary is flat, so there is no boundary term. The normalised depth integral of $(1+|\log\Psi|)/\Psi^2$ is $O(X^2/\log X)$, uniformly on the restricted patch by the same saddle bound. The spatial cutoff costs only $O(X)$ in squared window derivatives. Tails are negligible as in FLAT. Converting to smearing units gives the claim.

Apply the multiplier bound in [PROFILE](PROFILE.md) to this cell input, splitting at $L|\xi|=(\log X)^{-1/4}$ as for FLAT (6). It gives (3) without the exponential factor, uniformly in the cell. Both terms separately satisfy a bound $CL\sqrt{M_0}e^{-c' h_\phi(k)}$ before any restriction, by MITIGATION (4)–(5). Taking the geometric mean proves (3) with smaller $c$.

### Mixed overlap in the intermediate range

Take two pairs with axes at angles $\pm\theta/2$ about the bisector. For spatial coordinates $p=(x,y,z)$ in units $b$ along the longitudinal, short bisector and long bisector axes respectively, set
$$
 P_\pm(p)=H^2x^2+(y\cos(\theta/2)\pm z\sin(\theta/2))^2
      +4\left(\frac{z\cos(\theta/2)\mp y\sin(\theta/2)}r\right)^4 .
$$
In these coordinates the central overlap for the mixed covariance uses
$$
 \mathcal I_\theta=\int_{\mathbb R^3\times\mathbb R^3}
   e^{-a(P_+(p)+P_-(p)+P_+(q)+P_-(q))}\,G_D(p+q)\,dp\,dq,           \tag{4}
$$
where $G_D$ is as in [FLAT §2](FLAT.md). Use reversed coordinates at the receiver. In the intermediate range of (2) the correlation is
$$
 \rho_X(\theta)=\frac{\mathcal I_\theta+o(1/\theta)}
                       {\mathcal I_0+o(r)}.                         \tag{5}
$$

We give details because the absolute $o(r)$ error in a single variance is insufficient for the numerator.

* In the ordered isometry for the retained integrals use the product of the two $A$ kernels and the product of the two $B$ kernels. In the notation of [FLAT (9)](FLAT.md) take out the common factor $\epsilon^4 C_0^4(m L^2)^2 L^{-2}X^{-3/2}(H M_0)^2$. In these units, fixed orders, short central times and reduction errors are negligible to every polynomial order in $X$, by the same estimates and Cauchy–Schwarz. Discard step times exceeding $L\log^3 X$ using half damping. For every pair of spatial cells $k,l$, the remaining central kernel in its scaled units is bounded by $Ce^{-c|k+l|^2}$ by FLAT (7). Reflected coordinates at the receiver account for the plus sign. Both step offsets divided by $b$ tend uniformly to zero.
* By Cauchy–Schwarz on each cell, (3) and MITIGATION (4)–(5), replacing any end costs at most
$$
 o(1)\sum_{k,l\in\mathbb Z^3}
 e^{-c(|k+l|^2+h_+(k)+h_-(k)+h_+(l)+h_-(l))}.
$$
Here the subscripts on $h$ denote the two orientations. Summing in $l$ against the Gaussian first, then in $k$, gives $O(1/(\theta+1/r))$ for the sum. Indeed $h_++h_-\gtrsim |x|+|y|+(\theta+1/r)|z|$ for $0\le\theta\le\pi/2$. The lattice may be chosen in the bisector frame. This estimate bounds the replacement errors at the required precision. It also shows that the common integrals outside $|x|,|y|,(\theta+1/r)|z|,|p+q|\le K$ are at most $Ce^{-cK}/(\theta+1/r)$, adjusting constants for cell diameters.
* On this restricted set both $P_\pm$ at either end are bounded for fixed $K$. For a single orientation, in the inward time variable $w=Xt/H$ in window units, the tilted pulse is asymptotically a translate by $P_\pm$ of the same depth profile, with amplitude $e^{-aP_\pm}$. More precisely, let
$$
 D_X(w)=\exp[-\log^2(w/X)-aw]\,\mathbf1_{w>0}.
$$
Uniformly on the restricted set the $L^2(dw)$ error in using $e^{-aP_\pm} D_X(w-P_\pm)$ is $o(\sqrt{X I(a,X)})$. To see this, $X\Psi=w-P_\pm+O_K(X^{-1/2}\log^6 X)$ for $0\le w\le C\log^3 X$ from the boosted quadratic longitudinal terms and the exact transverse polynomial. Also $\lambda_L H w=aw+o(1)$ there. For $w-P_\pm\ge1$ these errors give a uniform relative $o(1)$. The part below 1 is bounded in squared integral by $C_K e^{-2\log^2 X+O(\log X)}$, negligible by the saddle estimate, and the upper tail is negligible by the tilt. The same saddle calculation gives $\|D_X\|^2\sim X I(a,X)$. Integration by parts as above in one dimension, or [PROFILE §2](PROFILE.md), gives $\|D_X'\|^2/\|D_X\|^2=O(1/\log X)$ since the second derivative of the cost is $2(1-\log(w/X))/w^2$. Hence translations by a bounded amount have relative $L^2$ error $o(1)$. The integrated mixed product of the two pulses at that spatial position is therefore $HT I(a,X)e^{-a(P_++P_-)}(1+o(1))$ in smearing time.
* Restrict both depths to the same polylogarithmic range. Then the central elapsed time divided by $LX$ tends uniformly to $D$. The local limit of [ROUNDED (10)](ROUNDED.md) replaces the scaled kernel by $G_D(p+q)$ with absolute error $o(1)$ on the restricted set, whose six-dimensional volume is $O_K(1/(\theta+1/r))$. The two squared steps integrate to $(mL^2)^2(1+o(1))$. Sending $K$ to infinity now gives (5), using the same exponential tails for (4).

For the intermediate range change variables from $z,z'$ at the two ends to $t=\theta z$ and $w=z+z'$. The Jacobian is $1/\theta$. Each sum $P_++P_-$ tends to $2H^2x^2+2y^2+t^2/2$ in its respective short coordinates. Together with the Gaussian in $w$ these quadratic terms give an integrable majorant, since $\sin(\theta/2)/\theta$ stays positive and bounded away from zero. For the aligned denominator instead put $t=z/r$ and keep $w=z+z'$. Here the Jacobian is $r$ and the two ends together give the long factor $e^{-16a t^4}$ with domination by $e^{-8a t^4}$. In both limits the same strictly positive integral over $w$ and the four short coordinates cancels. The remaining ratio is $C_a$, proving (2).

The same calculation gives the full limit at the boundary of this range. If $r\theta\to q_0$ finite, use $z=rt$ in the mixed numerator as well. Both long quartic terms survive and the two short-axis projections yield a combined factor $e^{-a q_0^2t^2}$. The bounds preceding (5) give $o(r)$ error and domination on this scale. Thus
$$
 \rho_X(\theta)\longrightarrow
 \frac{\int_{\mathbb R} e^{-16a t^4-a q_0^2 t^2}\,dt}
      {\int_{\mathbb R} e^{-16a t^4}\,dt}.
$$
This tends to one at zero and is asymptotic to $C_a/q_0$ at infinity. Recovering (2) for arbitrary diverging $r\theta$ still requires the separate relative argument above.

## 2. Arrays, optimality and the crossing

Fix a relative tolerance $\eta>0$. By the sequential statement (2), choose $M$ large and $\delta>0$ small so for all sufficiently large $X$, the correlation on $M/r\le\theta\le\delta$ lies between $(1\pm\eta) C_a/(r\theta)$. Integrate over a half-turn using symmetry and the upper bound outside. This gives (1) for the continuous average by sending $\eta$ to zero. On an equally spaced grid sum over $\theta_j=\pi j/N$ up to the midpoint, counting a possible midpoint only once. The zero separation contributes $1/N$. The two outer regions excluding zero contribute $O_{M,\delta}(1/r)$ by the same bound. The harmonic sum over the intermediate region gives
$$
 (1+O(\eta))\frac{2C_a}{\pi r}
      [\log(\min(N,r))+O_{M,\delta}(1)] .
$$
This proves (1) whenever $N\to\infty$, and fixed $N$ follows by [MITIGATION §1](MITIGATION.md). Taking subsequences suffices for arbitrary lists of grid sizes.

The leading averaged retained variance before restoring physical units is still $L^{2+o(1)}$, since (1) loses at most a polynomial in $X$. The reduction errors are negligible on that scale. The fourth-moment and bracket bounds in [MITIGATION §4](MITIGATION.md) are uniform in the number of orientations, as the weights are nonnegative and sum to one. They hold also for the continuous average by integrating the pairwise bracket bounds, or by taking Riemann sums at fixed parameters in the common finite box. The samplewise integrals are continuous in the angle and have integrable moment majorants on that box by the finite-chain bounds for the detector and the bounded-kernel Volterra expansion for the retained integrals. The martingale proof then gives the standard normal limits.

Put $x=\log T/\gamma$. For continuous rotation or $N=\lceil x^{1/4}\rceil$ equally spaced angles held fixed while varying $X$ at given $T$, the unit crossing is
$$
 X_{*,{\rm av}}=X_{*,{\rm aligned}}+
 \frac{1}{2\gamma}\log\frac{x^{1/4}}{D_a\log(x^{1/4})}+o(1).           \tag{6}
$$
Indeed this shift is $O(\log x)$. The standalone standard deviation grows by the exponential of $\gamma$ times the shift to relative $1+o(1)$ by [FLAT (1)–(2)](FLAT.md) and the face estimate, while (1) supplies precisely the compensating factor. The ordered variance series of the angular average still has nonnegative coefficients by averaging the kernels before squaring. Monotonicity gives (6) and the same finite-offset Gaussian law as for a single orientation.

Halfway between the two crossings, an individual aligned reading at any prescribed angle escapes every bounded interval in probability, and the angular mean recovers the same continuum signal in mean square. Both conclusions use the same random sample. This does not claim simultaneous escape at every angle of a growing array. The logarithmic gain can develop very slowly. The finite-density accuracy of (1) and the cost of exploiting it at an accessible density remain open.

## Checks

[check_average.py](check_average.py) compares four-dimensional quadrature of the transverse part of (4) at two resolutions with the one-dimensional limits, also checked by gamma and Bessel integrals. At $R=4$ it gives $C_a\simeq1.606558$, $D_a\simeq1.022767$. At $q_0=3$ the limiting correlation is approximately $0.508154$. These are deterministic checks on the overlap calculation. They do not estimate a finite-sample covariance.
