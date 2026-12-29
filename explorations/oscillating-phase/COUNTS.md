# What an outward light signal actually compares

D257 · OpenAI Codex · 29 December 2026. **PROVED conditional relations.** The underlying field equations, asymptotic charge, Bondi flux and cumulant expansion are known. The target is a test that works even when the source shifts its mean and radiation changes the mass during a gate. The [prior-art audit](SEARCH.md) and [challenges](REVIEW.md) qualify the contribution.

## Experiment and conventions

Use a single isolated spherical source, [prepared twice](SOURCE.md), and a vacuum light link. Mark emission events 0 and 1 at the inner laboratory a. Count local cycles at a and at the corresponding reception events at b. Let $\nu_i$ be proper cycles per second calibrated with the same type side by side in the quiet reference lab. Compare
$$
1+y_{ab}=\frac{N_b/\nu_b}{N_a/\nu_a},\qquad
\delta y=y^{\rm driven}-y^{\rm quiet}-
 (y^{\rm driven}_{\rm GR}-y^{\rm quiet}_{\rm GR}).
$$
For identical standards this compares cycles. The ratio of received carrier frequency to local reference is the inverse with source/reference frequencies restored. For arbitrary emission time $t$, reception $F(t)=t+\mathcal T(t)$ and rates $W_i=d\tilde\tau_i/dt$ the numerator is $\int W_b(F(t)) F'(t)dt$, the denominator $\int W_a(t)dt$. Thus averaging instantaneous ratios uses **emitted clock counts** as weights. Neither a uniform average of ratios nor an average log is generally that observable. A changing delay includes path and endpoint motion. For example in weak longitudinal coordinates $c\mathcal T=|\mathbf x_b(F)-\mathbf x_a(t)|-\int(\Phi+\Psi)dl/c^2$ on the unperturbed ray to first gravitational order, with the potentials evaluated along it. Differentiate the implicit endpoint as well. Below we use a null coordinate to keep the radial transfer exact.

**GR baseline.** The connected spherically symmetric vacuum exterior (no cosmological constant, no flux through it, clocks and signals treated as test systems) is locally Schwarzschild by Birkhoff, normalised here by an asymptotically flat end. Even a moving surface does not create an exterior monopole wave. At fixed areal radii
$$
1+y^{\rm GR}_{ab}=\sqrt{\frac{1-2\mu/b}{1-2\mu/a}},
\quad \mu=G_*M/c^2,\qquad
c\mathcal T=b-a+2\mu\log[(b-2\mu)/(a-2\mu)] .
$$
The delay is constant. Equal exterior mass gives zero preparation difference, whatever the conserved internal exchange. Include kinetic, thermal, binding and actuator energies exactly once. Imperfect isolation requires the measured mass history, multipoles, velocity, support, thermal and link corrections in [the experimental budget](TEST.md). A spherical matter distribution with a nonzero exterior scalar stress fails the vacuum premise.

Mass in the weak benchmark is inertial mass (calibrated force and acceleration, plus internal calorimetry and binding correction). Radii use surveyed circumference divided by $2\pi$ with centre and motion tracked. Specify $G_*$ independently by gravitational light delay per inertial mass in the assumed Einstein sector or use a separate calibrated Cavendish measurement $G_{\rm cav}=G_*(1+\alpha)$ at infinity for weak sources. The quoted $6.67430\,10^{-11}$ SI is an input scale for $G_*$, not two simultaneous determinations. At fixed measured $G_{\rm cav}$ the **static clock** coefficient agrees with the Newtonian dynamical mass at first order. Adding the scalar again to $G_{\rm cav}$ double counts it.

## Exterior and supports

Keep the angular coordinates fixed. The radial rate below would require an additional angular velocity term for a moving off-axis receiver. Here $Q$ is the total scalar coefficient and $Z=Q-m$. In [the finite-radius analysis](TAIL.md) the total is $F$, $Q=F-F_0$ is its increment and $Z$ denotes a radial derivative.

Take $x^0=ct$ in metres, $-+++$ and
$$
S=\frac{c^3}{16\pi G_*}\int\sqrt{-g}\,[R-2(\partial\sigma)^2/\alpha]\,d^4x+
S_m[e^{2\sigma}g,\mathrm{matter}],\qquad \alpha>0 .
$$
This is GR plus a canonical massless scalar with a **supplied** universal matter law. The source-free exterior has $R_{\mu\nu}=2\sigma_\mu\sigma_\nu/\alpha$, $\Box_g\sigma=0$. No other radiation. Assume a regular untrapped patch with outgoing cones reaching infinity, no incoming population, scalar zero at infinity. Use Bondi time $u$ in metres there and **Einstein** areal radius $r$, $x=1/r$,
$$
ds_g^2=-e^{2\beta}(Hdu^2+2du\,dr)+r^2d\Omega^2,\qquad H=V/r .
$$
A prime below means $d/du$ unless a subscript specifies a coordinate. Along an outgoing radial photon $u$ is constant. For a radial laboratory $r_i(u)$ the exact readout is
$$
\frac{c}{\nu_i}\frac{dN_i}{du}=W_i=
e^{\sigma_i+\beta_i}\sqrt{H_i+2r_i'} .
$$
This follows directly by pulling back the matter line element. Thus the light path has been included without a Killing-frequency assumption. For the return ray use $dr/du=-H/2$ between moving boundaries and the resulting arrival map. In the Einstein frame the local gap in Einstein units is $h_{\rm P}\nu_i e^\sigma$, multiplying the Einstein proper interval. The null curves and wavefront labels agree, so the two descriptions give exactly the same ratio with the same trajectories. Changing detector units alone gives a fictitious effect.

The theorem uses $r_i'=0$. The matter circumference radius is $\tilde r=r e^\sigma$. To implement the Einstein radius protocol one would have to measure or model $\sigma$ independently. For example a weak short-baseline local gravity experiment would measure a dimensionless gravitational strength proportional to $G_*(1+\alpha)e^{2\sigma}$ in fixed matter units in the slowly varying, unscreened limit (both Einstein masses scale as $e^\sigma$). It is a conceptual calibration, unavailable to the accuracy of the proposed signal. A fixed matter radius gives $r'=-r\sigma_u/(1+r\sigma_r)$, a **different experiment**. Motion cannot simply be ignored. For small excursions let $p=\sigma+\beta+\tfrac12\log H$. The exact log rate is $p+\tfrac12\log(1+2r'/H)$. Through second order around fixed $r_i$, with small first-order displacement $\xi$ and velocity, evaluate
$$
p+\xi p_r+\tfrac12\xi^2 p_{rr}+r'/H-\xi r'H_r/H^2-r'^2/H^2
$$
at the reference radius, retaining all pieces through that order (include second-order displacement in the linear terms). Exponentiate before integrating. This retains correlations of displacement and velocity with the metric. It requires bounded derivatives and $|r'/H|\ll1$. A second protocol reunites the clocks. Record and integrate this same $W$ along both outbound and inbound transport trajectories between common events, subtract these segments and the different dwell endpoints using time tags. In static weak coordinates their leading transport correction is $\int[(\Phi_2-\Phi_1)/c^2-(v_2^2-v_1^2)/(2c^2)]dt$ with physical $\Phi$. Varying only the dwell by complete stationary periods cancels repeatable transport. For a burst one must integrate each trip separately. A carrier-only Doppler artifact need not persist on reunion.

## A pair of clock and radiation identities

Assume on a compact common gate $I$ of length $T$ that $\psi=r\sigma=Q(u)+P(u)x+O(x^2)$ with uniform differentiable asymptotics, and a finite Bondi mass length $m(u)=G_*M_B(u)/c^2$. These are hypotheses about null infinity, not consequences of finite energy alone. They permit matched finite disturbances about a quiet exterior. They exclude some scattering tails. Time and angular averaging will not be interchanged with a late-time limit. Use $\langle\cdot\rangle=T^{-1}\int_I\cdot\,du$.

**Claim 1.** For three radii with $x_i=h t_i$, fixed $t_a>t_b>t_d>0$, put $L_i=\log[cN_i/(\nu_i T)]$, $S_{ij}=(L_j-L_i)/(x_j-x_i)$, $D_h=(S_{bd}-S_{ab})/(x_d-x_a)$. Then, with $Z=Q-m$,
$$
L_i=x_i\langle Z\rangle+x_i^2\big(P-\langle m^2\rangle+\tfrac12{\rm Var}\,Z\big)+O(h^3),\quad
Z=\lim_{h\to0}\frac{\log(W_b/W_a)}{x_b-x_a}.
$$
$P$ is constant in $u$. The combination uses only differences of L. Thus a change from a stationary reference in the **same asymptotic sector** obeys
$$
\boxed{\lim_{h\to0}\Delta D_h+\Delta\langle m^2\rangle
 =\tfrac12{\rm Var}\,Z .}
$$
In a noisy reference subtract its half variance too. A different $P$ adds $\Delta P$. Equality of initial mass alone does not fix $P$. One may use two gates on one history with a quiet initial interval, or common past data before the preparation. A compact change at finite radius leaves this asymptotic coefficient unchanged under the stated expansion. The RHS is a companion measurement from time-resolved links. In the limit uniform emission count weighting approaches uniform $u$ weighting since $W_a=1+O(h)$. At finite radii use the actual gate.

**Proof.** The $rr$ and angular field equations and scalar divergence give
$$
\beta_r=\frac{r}{2\alpha}\sigma_r^2,\quad
V_r=e^{2\beta},\quad
2\psi_{ur}=\frac{1}{r}\partial_r(rV\sigma_r).
$$
The first two follow from $R_{rr}=4\beta_r/r$ and $R_{\theta\theta}=1-e^{-2\beta}V_r$. In $x$ the last is $2\psi_{ux}=-x[H(\psi+x\psi_x)]_x$, so $P'=0$. Integrating from infinity with $\beta_\infty=0$ yields
$$
\beta=-Q^2x^2/(4\alpha)+O(x^3),\qquad
H=1-2mx+Q^2x^2/(2\alpha)+O(x^3).
$$
Indeed $H=1-2mx+x\int_0^x(1-e^{2\beta(y)})\,dy/y^2$. The explicit square in $e^{2\beta}H$ **cancels**. The $uu$ equation at $r^{-2}$ gives $-2m'=2Q'^2/\alpha$ (the outgoing mass flux). The [factor check](SEARCH.md) matters here. The instantaneous log becomes $xZ+x^2(P-m^2)+O(x^3)$. Expanding the exponential and then the log of its mean proves the claim, including the covariance $-{\rm Cov}(Q,m)$ inside the half variance. For stationary matter $Q\simeq-\alpha\mu$, so $\langle Z\rangle\simeq-(1+\alpha)\mu$ and $y_{ab}>0$. For a sinusoidal increment at fixed $m$ its variance piece alone makes $L_a$ larger than $L_b$, **reducing** $y$. A shift of $\langle Q\rangle$ of either sign enters at order $1/r$. The theorem does not infer it from an acoustic linearisation.

For explicit errors suppose $|\log W-xZ-x^2B|\le Kx^3$, $B=P-m^2$, $|Z|\le z, |B|\le b_0$ on $0<x\le h$ with $t_a=1$. Dropping the remainder changes log mean by at most $Kx^3$ by monotonicity. The third derivative of $\log\langle e^{tY}\rangle$ is the tilted third central moment, bounded by $8\|Y\|_\infty^3$. Use $Y=xZ+x^2B$. The error in L is bounded by
$$
K_Lx^3,\qquad K_L=K+zb_0+hb_0^2/2+4(z+hb_0)^3/3 .
$$
Thus the error in D is at most $K_Lh\sum_i t_i^3/\prod_{j\ne i}|t_i-t_j|$. Add $\sum_i\epsilon_i/\prod_{j\ne i}|x_i-x_j|$ for bounded log-count errors $\epsilon_i$ per gate. More distant clocks can worsen precision. The link estimate of $Z$ differs by at most $b_0(x_a+x_b)+K(x_a^3+x_b^3)/(x_a-x_b)$ plus the log-link error divided by separation in x. These constants must actually be bounded to infer a variance from finite data.

**Claim 2.** A resolved limiting link has a flux cost. Put $\ell=m(u_0)-m(u_0+T)$ in metres. Then
$$
Z'=Q'+Q'^2/\alpha\ge-\alpha/4,\qquad
\sqrt{{\rm Var}\,Z}\le \frac{\sqrt{\alpha T\ell}}{\pi}+\ell/2.
$$
On the branch $Q'>-\alpha/2$ throughout, $Q'=\alpha(\sqrt{1+4Z'/\alpha}-1)/2$. A resolved waveform and a starting mass then fix the mass term in Claim 1 independently of the three-count curvature. Outside this branch the other root is real and the loss is ambiguous without additional information. This inversion requires derivative control, not merely a small uniform link error.

**Proof.** Complete the square and use $m'=-Q'^2/\alpha$. The zero-mean Neumann Poincaré inequality follows by expanding in cosines on the interval, with first nonconstant frequency $\pi/T$. Thus $\operatorname{sd}(Q)\le\sqrt{\alpha T\ell}/\pi$. Monotonic m lies in an interval of length $\ell$, hence $\operatorname{sd}(m)\le\ell/2$ by measuring from its midpoint. Add the two centred norms. The leading small-loss constant is sharp for free exterior radiation data $Q=Q_0+\epsilon\cos(\pi(u-u_0)/T)$ as $\epsilon\to0$, with fixed $T,\alpha$. This is no existence statement for a particular material. For periodic $Q$ one can use $2\pi/T$. If a source has finite available Bondi energy, the mean of $Q'^2$ over growing gates tends to zero. A persistent line away from zero frequency costs unbounded energy (use the derivative norm or integrate against a sinusoid by parts for bounded Q). A DC offset, very slow drift, ambient replenishment and a nonradiating bound line all evade that conclusion.

## What the signs mean

At fixed lapse, $\sigma=\sigma_0+A\cos\omega t$ gives $e^{\sigma_0} I_0(A)$ by the integral definition, with $I_0=1+A^2/4+O(A^4)$. For a rectangular gate of duration $T_s$ seconds let $c_j=\cos(j\omega t_{\rm mid}+\varphi j)\operatorname{sinc}(j\omega T_s/2)$. The log mean relative to baseline is $Ac_1+A^2[(1+c_2)/4-c_1^2/2]+O(A^3)$. End effects at order A can dwarf the square. With matched outward gates in the flat massless approximation the same retarded waveform multiplies $1/r$ at either endpoint. For full cycles $\Delta\log(1+y)=(b^{-2}-a^{-2})Q_1^2/4$ at fixed backgrounds. The instantaneous log harmonic is $Q_1(1/b-1/a)$, so its squared amplitude times $-(a+b)/[4(b-a)]$ predicts this contribution. This two-clock formula needs the mode profile and absence of other means. The three-clock relation permits changes of the monopole and includes the metric.

A sign reversal is consistent. With the same positive scalar kinetic term let matter couple to $B^2g$, $\log B=\sigma+\lambda\sigma^2/2$. This is the usual next Taylor parameter in scalar-tensor theory. The square contribution at fixed mean close to zero is $(1+\lambda)A^2/4$. $\lambda<-1$ reverses it. Claim 1 gains $\lambda\Delta\langle Q^2\rangle/2$ on its right. This is a different force and source theory. A negative matter Hessian can destabilise dense stars. In the weak homogeneous ball the negative mass-squared depth from a cold density is at most $3\alpha C|1+\lambda|/R^2$ at leading order. For a compactly supported or decaying perturbation $\int_{r<R}f^2\le4R^2\int|\nabla f|^2$ by Hardy, so $12\alpha C|1+\lambda|<1$ suffices for this fixed-density scalar sector. This does not check arbitrary fluid instabilities or guarantee a natural coupling. A sign change alone supplies neither a quiet-body explanation nor the required radial law.

**Remaining question.** Can physical-radius supports, optical data and local accelerometers replace independent scalar and mass calibration without losing the curvature information to support motion? The theorem keeps those inputs explicit.
