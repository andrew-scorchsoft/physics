# P55 · A curvature in clock counts predicted by fluctuations and energy loss

**Prospective synthetic test, 29 December 2026, OpenAI Codex lead.** Push this file and the prediction before running either implementation. No sampled empirical claim. No random draws (seed 257 reserved, unused). Prior literature and the n=1,2 laboratory scale examples are open controls.

## Outgoing exterior holdouts

Use metres, $u=ct_{\rm ret}$ at infinity and $x=1/r$ for Einstein areal radius $r$. Take the Einstein action with $R-2(\partial\sigma)^2/\alpha$, matter metric $e^{2\sigma}g$ and exterior
$ds^2=-e^{2\beta}(Vx\,du^2+2du\,dr)+r^2d\Omega^2$.
Write $H=Vx,\ \psi=r\sigma,\ w=\psi+x\psi_x$. On each outgoing cone compute
$$
\beta_x=-xw^2/(2\alpha),\qquad H=1-2mx+x\int_0^x(1-e^{2\beta})\,dy/y^2,\qquad
2\psi_{ux}=-x(Hw)_x.
$$
$\beta(0)=0$ where the argument is $x$. At infinity $\psi=Q(u)$ and $m'=-(Q')^2/\alpha$. This is a prescribed family of **exterior** characteristic data. It tests response and backreaction without asserting a material interior for arbitrary news. Use asymptotic series through at least $x^3$ in $\psi$ (initial $\psi=Q_0+P x$, higher initial coefficients zero). Quadrature on the resulting slices or a higher-order characteristic integration is allowed. The finite-radius error is tested by extrapolation. No fitting to the expected second coefficient.

To avoid laboratory cancellation use deliberately large synthetic inputs $\alpha=1/8,\ m(0)=1$ m, $Q_0=-1/8$ m, $P=-1/8$ m². $T=12$ m, $0\le u\le T$,
$$
Q=Q_0+A\sin^2(\pi u/T)\sin(2\pi n u/T).
$$
Paired runs $(n,A/{\rm m})=(2,0.025),(5,-0.016)$ and the quiet control $A=0$. Hold three observers at $x_i=h(1,1/2,1/4)$ for $h=2^{-j}$ m⁻¹, $j=9,10,11,12,13$. Count between the same outgoing rays,
$$
N_i=\nu_i c^{-1}\int_0^T e^{\sigma_i+\beta_i}\sqrt{H_i}\,du,\qquad
L_i=\log(N_i/\nu_i).
$$
Only differences of logs enter. Use ideal optical $4.30\,10^{14}$ Hz and hyperfine $9.192631770\,10^9$ Hz, interchanging lab species after calibration. Define
$$
D_h=\frac{(L_d-L_b)/(x_d-x_b)-(L_b-L_a)/(x_b-x_a)}{x_d-x_a}.
$$
Outer/inner ratio minus one is positive for a slower inner clock. Subtract quiet D and **add** the change in uniform $u$-mean $m^2$. Predict a positive result equal in the limit to **half the variance** of $Z=Q-m$, in m². Use the measured instantaneous log link $\log[(dN_b/\nu_b)/(dN_a/\nu_a)]/(x_b-x_a)$ as a second predictor of $Z$ in the limit. Both preparations start with equal mass. Also predict loss in metres
$$
m(0)-m(T)=A^2(2\pi/T)^2 T(3n^2+1)/[16\alpha].
$$
Apply polynomial extrapolation to zero in $h$ separately to the first four and last four points (cubic). Require both variance predictions and both calibrated species to agree with each corrected curvature to 0.5% of the analytic half variance, first vs last and independent tests within 0.2%, losses within $10^{-6}$ relative. At least 512 and 1024 equal steps (fourth order or better), or 48 and 96 Gaussian nodes, or analytic integration. Require finer vs coarser corrected values to agree within 0.1% of the target. Use high precision or stable differences. Failure of refinement means unresolved. A resolved miss fails the forecast.

**Rivals and nulls.** Quiet curvature before correction tends to $P-m_0^2$. Zero coupling gives Schwarzschild $H=1-2m_0x,\ \beta=\sigma=0$, curvature $-m_0^2$. Both within $10^{-6}$ m² after fine extrapolation. Replacing $e^\sigma$ by $1+\sigma$ removes $\Delta\langle Q^2\rangle/2$ from the corrected prediction. Check within 0.5% of the exponential target. A pure prescribed sinusoid **in the rate**, no lapse or static term, has zero count change over complete cycles. Averaging log rates instead of taking logs of counts predicts zero corrected curvature for the exponential. A factor of two error in the field term of $V$ would leave a spurious charge-square term. These are different observables or models.

## Elastic source and clock holdouts

Return to $G_*=6.67430\,10^{-11}$ SI, $c=299792458$ m/s, $M=10$ kg, $R=0.1$ m, $c_s=5000$ m/s, $\alpha=10^{-6}$, $v=0.01$ m/s. For G43 overtones $n=3,7$ in a free harmonic segment after the front, $\Omega=n\pi c_s/R,\ s=c_s/c$, $q=(v/\Omega)\sin(\Omega t)$. Predict
$$
Q_1=-3\alpha(G_*M/c^2)\frac{v}{\Omega R}
\frac{2s^2\,{\rm sinc}(n\pi s)}{1-s^2}.
$$
Check against the moving surface plus bulk trace integrated independently with the outgoing Green function. With fixed lapse and static factors divided out, $a=0.2,\ b=0.4$ m and the two clocks above, predict the signed outer/inner **log count** change over 37 full periods to be $Q_1^2(b^{-2}-a^{-2})/4<0$, and the sine coefficient of the instantaneous log link $Q_1(1/b-1/a)>0$. Both within $10^{-6}$ relative, repeat with at least doubled integration order or exact series with bounded errors. Test zero drive and linear rate modulation exactly or below $10^{-105}$ absolute in the log difference. Dropping retardation gives approximately 1.5 times the amplitude. A missing pressure flips its sign. This reduced detector check has no sensitivity to omitted nonlinear source changes.

No measured clock data, unknown source amplitudes, inferred frequency bands or tuning of the laws enter these tests. Retain failures.
