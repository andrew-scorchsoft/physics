# A fading clock and an evaporating black hole

**D60 · A test using the drift of a frequency · 27 December 2026**

Imagine a distant clock which broadcasts its ticks. The periods you receive get longer and longer. Can you decide from that effect alone whether the clock is falling into a black hole or receding with the expansion of the universe?

The leading exponential can be identical. Even so, in two precise models the bend of a graph of the measured drift has opposite signs. This comparison uses classical signals from identifiable clocks. It cannot be applied directly to a thermal spectrum.

## What the experiment measures

Take an ideal radial light signal. Let $u$ be proper reception time and $T$ proper emission time for neighbouring wave crests. Define

$$
w=\frac{dT}{du}=\frac{\nu_{\rm received}}{\nu_{\rm emitted}}>0,\qquad
K=-\frac{d\log w}{du},\qquad Y=\sqrt K.
$$

Use a part of the signal on which $K>0$. $w$ is the inverse redshift factor $1/(1+z)$. Even a receiver with no knowledge of the constant emitted frequency can measure the shape of $Y$ as a function of $w$ up to a positive scaling of the horizontal axis. A clock with drifting intrinsic frequency needs independent calibration. The measured drift requires a short record around each epoch, so three isolated photons will not do.

**Claim.** The graph of $Y(w)$ is strictly convex for a radially freely falling test emitter sending light out to a static observer in a Schwarzschild exterior. It is strictly concave for a comoving emitter and observer in flat de Sitter space, and strictly concave for comoving clocks in a flat universe of dust and a positive cosmological constant wherever $K>0$. A common exponential tail cannot distinguish the cases. The sign test uses the subleading shape, without fitting either mass, launch energy or Hubble constant.

## The black-hole clock

Work in $G=c=1$. Set $f=1-2M/r$. The receiver stays at $r_o$ with $\alpha=\sqrt{f(r_o)}>0$. The emitter has positive specific energy $E$ and falls radially inwards at $2M<r<r_o$. Write $v=\sqrt{E^2-f}$ and $dr_*/dr=1/f$. Then $dt/dT=E/f$, $dr/dT=-v$, and along the signal map $u=\alpha(t-r_*)+\mathrm{constant}$. Consequently

$$
\frac{du}{dT}=\frac{\alpha(E+v)}{f},\qquad
w=\frac{E-v}{\alpha},\qquad
K=-\frac{dw}{dT}=\frac{M}{\alpha r^2}.
$$

Here $dv/dT=f_r/2$ on the falling branch. Eliminating $r$ gives the exact relation

$$
Y=\frac{1-2E\alpha w+\alpha^2w^2}{2\sqrt{M\alpha}},
\qquad Y''(w)=\frac{\alpha^2}{\sqrt{M\alpha}}>0.
$$

As the emitter approaches its finite crossing time $T_*$, $K\to1/(4M\alpha)$. The receiver sees signals from before the crossing, with $w$ falling exponentially in $u$. There is no signal emitted at the crossing that arrives at a finite external time.

## The cosmological clock

For comoving separation $\chi>0$ in a spatially flat FLRW spacetime, $\chi=\int_T^u dt/a(t)$. Differentiate at fixed $\chi$ to get

$$
w=\frac{a(T)}{a(u)},\qquad K=H(u)-wH(T).
$$

For exact de Sitter $a=e^{Ht}$, $w=1/(1+H\chi e^{Hu})$ and $T_*=-\log(H\chi)/H$. Thus

$$
Y=\sqrt H\sqrt{1-w},\qquad Y''(w)=-\frac{\sqrt H}{4(1-w)^{3/2}}<0.
$$

If $H=1/(4M\alpha)$ the leading decay rates match. An origin shift in receiver time can even match the leading amplitude. In both cases $T_*-T=\int_u^\infty w(s)\,ds$ is finite and asymptotic to $w(u)/K(0)$, where $K(0)$ denotes the limiting rate at zero frequency ratio. Infinite reception time samples a finite interval of the emitter's life. A finite-frequency source has only finitely many cycles left in that interval. The derivative formula describes the ideal signal map, not an inexhaustible sequence of readable ticks.

For flat dust plus $\Lambda$, let $H_\infty=\sqrt{\Lambda/3}$ and suppose $0<T_*<\infty$ with the big bang at zero. The Friedmann equation gives $H(u)=\sqrt{H_\infty^2+c\,w^3/a(T)^3}$ for a constant $c>0$. Since $dT/dw=-1/K$, the limiting solution is smooth at $w=0$. Denote $H(T_*)$ by $H_*$ and its cosmic time derivative by $\dot H_*$. Expansion gives

$$
K=H_\infty-H_*w+\frac{\dot H_*}{H_\infty}w^2+O(w^3),\qquad
Y''(0)=\frac{\dot H_*-H_*^2/4}{H_\infty^{3/2}}<0.
$$

The sign follows from $\dot H_*=-4\pi\rho_*<0$. In fact the sign holds on every segment with $K>0$. Write $h=H(T)$, $A=4\pi\rho(T)$ and use primes for derivatives in $w$. Then $h'=A/K$, $A'=3hA/K$ and $H(u)'=w^2 A/K$ since $\rho(u)=w^3\rho(T)$. Hence

$$
K'=-h-w(1-w)A/K,\qquad K''=-2(1-w)A/K-w(1-w)A(3h-K')/K^2.
$$

Thus $K''<0$ and $Y''<0$ for $0<w<1$ and $K>0$. This does not assume that all sources have positive drift today.

## A finite-error test and two ways it can fail

For $w_1<w_2<w_3$ and $t=(w_2-w_1)/(w_3-w_1)$ measure

$$
D=(1-t)Y_1+tY_3-Y_2 .
$$

The Schwarzschild model gives $D=\alpha^2(w_2-w_1)(w_3-w_2)/(2\sqrt{M\alpha})>0$. The two cosmological cases above give $D<0$ in the stated regimes. At known frequency ratios and errors $|\delta Y_i|\le\epsilon_i$ the sign is certified only if the measured magnitude exceeds $(1-t)\epsilon_1+t\epsilon_3+\epsilon_2$. Uncertain ratios require varying $t$ over its allowed interval and preserving the ordering. At fixed relative ratios the signal in $D$ falls quadratically as all three frequencies tend to zero. Taking a logarithmic derivative of noisy data makes the problem harder still.

**Unrestricted motion defeats any such identification.** In flat spacetime with a resting receiver, an emitter moving along a straight line with signed rapidity (positive away from the observer) $\xi(T)$ gives $du/dT=e^{\xi(T)}$. Given any smooth positive $w(u)$ on a compact interval, integrate $dT/du=w$ and choose $\xi(T)=-\log w(u(T))$. Start the emitter sufficiently far away so that it stays on one side. This reproduces the entire frequency history in Minkowski space. The receiver cannot infer a horizon, let alone evaporation, without assumptions on motion and geometry.

**Backreaction changes the experiment.** The positive-curvature formula used constant $M$. A time-dependent evaporating geometry, a rotating hole, varying emitter frequency, non-radial images or an accelerating receiver with unknown motion need a different analysis. The signs above do not measure a Hawking flux. In fact the [engineered black hole](radial.md) gives exactly the cosmological curve, even with freely falling clocks.

## Evaporation, causal access and the two clocks

* [Loeb](https://arxiv.org/abs/astro-ph/0107568) describes the finite limiting age and exponential fading of distant objects. The [FLRW redshift drift](https://arxiv.org/pdf/2001.11964) is established. A photon freely travelling between comoving observers redshifts as $1/a$. It neither possesses a rest-frame clock nor loses its quantum state merely because its energy relative to those observers falls. Expansion can give redshift even when there is no future event horizon, as for $a\propto t^{2/3}$ where the future conformal-time integral diverges.
* [Barceló et al.](https://arxiv.org/abs/1011.5911) explain how an approximately exponential relation of **affine null coordinates** with an adiabatic condition leads to Hawking-like radiation. Our two clocks have proper times, not those two asymptotic null labels. The same classical redshift can occur in different quantum states. Neither the lost signal nor its classical redshift computes the quantum stress tensor.
* In the semiclassical collapse picture there is positive outgoing energy far away and negative ingoing energy flux in the relevant horizon balance. See [this explicit two-dimensional calculation](https://doi.org/10.1007/JHEP05(2018)140). An ideal model detector crosses a large Schwarzschild horizon smoothly in the Unruh state [Shallue and Carroll](https://arxiv.org/abs/2501.06609). Detector response depends on the trajectory, switching and quantum state. The result gives no prediction at a putative quantum endpoint.
* In exact de Sitter space an observer can have a thermal detector response with a constant horizon area. In a de Sitter invariant state with a regular invariant stress tensor, symmetry makes that tensor proportional to the metric, with zero net energy flux in a local rest frame. A temperature alone does not require evaporation. See [Galante's lectures](https://arxiv.org/abs/2306.10141). For another useful comparison, vary the mass in the family of subextreme Schwarzschild–de Sitter metrics at fixed $\Lambda$. A horizon root obeys $dr/dM=2/(1-\Lambda r^2)$. Lowering the mass shrinks the black-hole root and enlarges the cosmological one. This is a comparison of equilibria, not a dynamical evaporation solution.
* Inside classical Schwarzschild, with $g=2M/r-1>0$, every future timelike trajectory has $d\tau^2=dr^2/g-g\,dt^2-r^2d\Omega^2\le dr^2/g$. Integrating downwards gives at most $\pi GM/c^3$ of proper time from the horizon to the singularity, with $4GM/(3c^3)$ for radial fall from rest at infinity. See [Lewis and Kwan](https://arxiv.org/abs/0705.1029). This is a statement about a fixed background. The [external evaporation timescale](https://arxiv.org/pdf/1301.4995#page=6) grows like $M^3$ in the usual isolated large-hole estimate, whereas the interior time grows linearly. There is no common clock on which the whole interior future must have happened before an external endpoint.
* Distinct global states can give indistinguishable measurements in one region. For example the two Bell states $(|00\rangle\pm|11\rangle)/\sqrt 2$ give the same reduced state $I/2$ on either side but different joint correlations. Discarding access to one side is different from destroying the joint phase. [Island calculations](https://arxiv.org/abs/2006.06872) recover the expected radiation entropy curve in controlled gravitational models. They do not by themselves establish a full microscopic account of realistic four-dimensional evaporation.

## Scope and checks

The derivation is a comparison of known kinematics. [Barbado, Barceló and Garay, §4.2.1](https://arxiv.org/pdf/1101.4382) already compute the drift for infall from rest at infinity with a static receiver. [Cardoso, Duque and Foschi](https://arxiv.org/pdf/2102.07784) analyse the redshift of radial rays and the importance of other images. Searches on 27 December 2026 covered Schwarzschild infall, exponential fading, FLRW redshift drift and null peeling. No priority claim. [redshift_check.py](redshift_check.py) tests the ideal clock relations using independent light-travel integrations. The immediate research question is how large a controlled deviation from stationarity can reverse the sign before a finite signal disappears below the noise.

