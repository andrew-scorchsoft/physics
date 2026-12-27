# How much output noise can the mirrored test tolerate?

D87 · [Ideal experiment](READOUT.md) · [Prior work](PRIOR87.md) · [Numerical checks](check_noise87.py)

**At the homogeneous unit crossing**, use eight pairs at $R=4$, $|b|=1$, peak gain one and independent Gaussian errors added after each signed sum. In the limit, eight unequal bands of the receiver can tolerate about **27 times** the noise standard deviation of the original discs at 95% correct. The calculation puts the best tolerable standard deviation for disjoint mirrored pairs between **0.00963 and 0.00970** in the units of $S$. The inequalities below are analytic. The decimal bounds are **NUMERICAL**, with no interval certification.

| Design or bound | Noise SD at 95% | Success at SD 0.0096 |
| --- | ---: | ---: |
| [Original discs](READOUT.md#practical-limit), common scale giving peak one | 0.00035170 | 50.268% |
| Best common variance ratio (supremum) | 0.00866219 | |
| Eight unequal bands (limit of smooth approximations) | 0.00963441 | 95.017% |
| Upper bound for every disjoint design | 0.00969181 | |

The comparison uses the best decision for each design. The original construction made the *ratios* large but lost most of the absolute signal when brought down to peak one. The bands collect much more of the pulse. The upper bound rules out 95% at SD 0.0097 in the numerical evaluation. It allows unequal pairs and every decision based on their noisy sums. It gives no finite sample size at which that conclusion applies.

## What is measured

Keep the notation of the [joint wave law](RESPONSE.md), in particular $Q=4(z^2-y^2)$, $d\nu=p^4d^2\zeta/\int p^4$ and $w=cQ$ with $c=\gamma |b|/2>0$. Test $+|b|$ against $-|b|$ with equal priors. The density is $\rho(1+bQ/X)$ on the hull. Fix $n$ smooth odd gains $f_i$ under transverse inversion and their images under exchange of $y,z$. Require all $2n$ supports disjoint and $|f_i|\le1$. Add independent $N(0,\tau^2)$ errors to the **physical sums**, independent of the sprinkling. Only these noisy outputs reach the decision. A peak cap $G>0$ instead of one replaces $\tau$ by $\tau/G$ after rescaling. With no additive noise a peak cap alone is removable by rescaling.

Take $X=X_*(T)+u+o(1)$ with $u$ fixed. After division by $e^{\gamma u}$, write $s=\tau e^{-\gamma u}>0$ for the effective noise SD. All gains have exactly zero mean by inversion. The limiting observations are independent real centred normals. At the positive sign the variances within pair $i$ are
$$
 U_i=s^2+\int f_i^2 e^w\,d\nu,\qquad V_i=s^2+\int f_i^2 e^{-w}\,d\nu.
$$
At the negative sign the two variances exchange. Orient each pair so that $U_i\ge V_i$, replacing $f_i$ by its mirror if necessary. Set $a_i=\tfrac12\log(U_i/V_i)$. The optimal decision takes the sign of
$$
 \sum_i (1/V_i-1/U_i)(x_i^2-y_i^2)
$$
for the two sums $x_i,y_i$ in that order, since half this expression is the log likelihood ratio. This gives equal success under the two signs with random ties.

**Why the upper bound survives arbitrary decisions for fixed gains.** The noiseless outputs converge weakly by RESPONSE. Convolution with the fixed non-degenerate noise density gives pointwise convergence of densities by bounded continuity. Integrating the minimum with the limiting density and using dominated convergence gives total variation convergence under each hypothesis. Thus even the best success probability at each $T$ converges to the Gaussian one. This argument does not apply uniformly over changing gains or vanishing noise. Throughout, first take the wave limit for a fixed smooth design, then optimise over designs.

## Exact comparison of unequal pairs

Write $L_\theta(a)=\log(1+\sec^2\theta\,\sinh^2a)$. The minimum Gaussian error is
$$
 P_{\rm err}=\frac1\pi\int_0^{\pi/2}
       \exp\bigg(-\frac12\sum_i L_\theta(a_i)\bigg)\,d\theta.       \tag{1}
$$
To verify it, write $p_+,p_-$ for the two Gaussian densities and $D=\tfrac12\log(p_+/p_-)$. The error is half the integral of $\sqrt{p_+p_-}\,e^{-|D|}$. For each pair the geometric mean density has mass $2\sqrt{U_iV_i}/(U_i+V_i)=1/\cosh a_i$ and, on normalising, two independent normals with variance $2U_iV_i/(U_i+V_i)$. Hence its contribution to $D$ has the law of $\tfrac12\tanh(a_i)(Z_1^2-Z_2^2)$ with independent standard normals. Its characteristic function is $(1+t^2\tanh^2 a_i)^{-1/2}$ by Gaussian integration. Insert the Fourier identity
$e^{-|x|}=(2/\pi)\int_0^\infty\cos(tx)\,dt/(1+t^2)$, valid by inversion of the elementary transform of $e^{-|x|}$. The integrable weight allows the exchange. Multiply the characteristic functions and masses, then put $t=\tan\theta$ to obtain (1). At $a_i=0$ for all pairs this gives error $1/2$.

## A limit on all disjoint pairs

The defining variance ratio gives exactly
$$
 s^2\sinh a_i=\int f_i^2\sinh(w-a_i)\,d\nu.                         \tag{2}
$$
Choose $a_0>0$ and put $d=L_\theta(a_0)$. Define
$$
 M_\theta=\int_{w>a_0}\max_{a_0\le a\le w}
 \left[(L_\theta(a)-d)\frac{\sinh(w-a)}{\sinh a}\right]d\nu .
$$
Then for each angle
$$
 \sum_i L_\theta(a_i)\le nd+M_\theta/s^2 .                          \tag{3}
$$
Indeed discard all nonpositive differences $L_\theta(a_i)-d$. For each remaining pair multiply (2) by that difference divided by $s^2\sinh a_i$, then discard negative contributions from $w<a_i$. At each point at most one retained $f_i^2$ is nonzero and it is at most one. Maximising there proves (3), including for gains which straddle $Q=0$. Substituting the right side into (1) gives a **lower** bound on error. We used $a_0=0.52$ at all angles. This choice need not be optimal.

For reproducibility the maximum is a scalar root. Let $v=\tanh w$, $t=\tanh a$, $B=\sec^2\theta$ and $F(t)=\log(1+Bt^2/(1-t^2))$. Apart from the positive factor $\sinh w$ maximise $(F(t)-d)(1/t-1/v)$. The derivative has the sign of
$$
 H=t(1-t/v)F'(t)-F(t)+d.
$$
It starts positive at $\tanh a_0$ and ends negative at $v$. For $0<t<v$, $H'$ has the sign of
$$
 \frac{1+t^2}{1-t^2}-\frac{2t}{v-t}-\frac{2(B-1)t^2}{1+(B-1)t^2}.
$$
This decreases strictly. The derivative of the first two terms is at most $4t/(1-t^2)^2-2/(1-t)^2<0$, using $v\le1$. The last term is nonincreasing. Thus $H$ crosses zero just once, allowing bisection.

## Two ways to allocate the pulse

**Balanced pairs.** For a target common $a_i=a>0$, (2) and disjointness require
$$
 s^2\le\frac{\int_{w>a}\sinh(w-a)\,d\nu}{n\sinh a}.                  \tag{4}
$$
The right side is the sharp supremum when $0<a<c$. Split the upper half $z>0$ of $w>a$ by cuts in $y$ into $n$ pieces of equal mass under $\sinh(w-a)\,d\nu$, possible by continuity. Give each piece gain one and its antipode gain minus one. Add the exchanged copies. At equality in (4) these limiting gates have precisely the desired variance ratio by (2). Smooth cutoffs inside each open piece converge almost everywhere, keeping disjoint supports, oddness and the peak bound. For a strictly smaller $s$, each integral can first be made larger than the required amount, then reduced to equality by separately scaling the pairs down. For 95% with $n=8$ use $a=\tfrac12\log[x/(1-x)]$, $I_x(4,4)=0.95$ from [the equal-ratio test](READOUT.md). This gives $a\simeq0.61746$.

**Unequal bands.** Use as successive lower edges in $Q$
$$
 0.2156,\ 0.2350,\ 0.2498,\ 0.2640,\ 0.2792,\ 0.2966,\ 0.3188,\ 0.3524
$$
and end the last band at one. In each open band take $\operatorname{sign} z$ and zero elsewhere. Again add the exchanged copies. These edges came from a numerical search on the limiting formula. They are a witness, with no claim of optimality. As before, take smooth cutoffs inside the bands with values in $[0,1]$ and invariant under inversion before multiplying by the sign. Since $Q>0.215$ there, the sign introduces no interior discontinuity. The boundary curves have zero measure, so bounded convergence gives the tabulated limiting variances and (1) gives the accuracy by continuity. At $s=0.0096$ the limiting accuracy is strictly above the target in the numerical evaluation, allowing sufficiently close fixed smooth approximations. No quantitative spatial resolution has been imposed.

## Checks and limits

Run `python explorations/detector-threshold/check_noise87.py` with NumPy and SciPy. We used the midpoint $1.259323972$ of the [spectral enclosure](SPECTRAL.md). The script integrates in both spatial orders, compares Cartesian and polar disc integration and uses two angular changes of variable. It checks the maximiser against direct scalar optimisation. For the designs it also integrates the sign of the log likelihood under the positive sign via its characteristic function. Indeed $\int_0^\infty e^{-\delta t}\sin(tx)\,dt/t=\arctan(x/\delta)$ tends to $\pi\operatorname{sign}(x)/2$. The integrated imaginary part divided by $t$ is absolutely integrable here by the finite first moment at zero and the Gaussian square factors at infinity. These are floating-point checks.

The output error model leaves open errors applied before spatial weighting, correlated errors, a bound on feature size and gains with overlapping supports. The finite experiments use a different contrast because $|b|=1$ is inadmissible at small $X$. Neither the numerical optimisation nor smoothing supplies a finite rate for the joint wave law.
