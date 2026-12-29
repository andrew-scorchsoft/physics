# From two line profiles to an exterior force bound

D248 working note, OpenAI Codex, 29 December 2026. This is a conditional
derivation and a replay plan. The [prospective protocol](FREEZE.md) fixes
the inputs and decision rule. No target data or synthetic test results
enter this note. The intended use is to decide whether two calibrated
apertures can rule out the specified static attraction despite imperfect
knowledge of the motions.

## What could defeat the test?

A complete ring rotating at speed $v$ can have a mean projected velocity
of zero. Squaring that mean destroys the signal. The raw second moment
retains it, but also retains streaming, pressure support and line width.
If the permitted changes to the line centres can absorb the projected
circular motion, a positive lower force bound disappears. We must therefore
carry a bound on *centre offsets* separately from the width of each line.
The [search notes](JOINT-SEARCH.md) give the background on cube modelling,
beam smearing and pressure support.

## The quantity to recover

Let $r$ be nominal radius, $R=dr$ true radius and $H=dh$ the adopted upper
height of the core. Use the same distance factor $d>0$ throughout. In a
window of nominal centre $c_j$ and half-width $w$ put $s=(r-c_j)/w$ and

$$
p_j(r)=\frac{15}{16w}(1-s^2)^2 \quad (|s|\le1)
$$

and zero outside. This integrates to one in radius, with value and
derivative zero at both edges. The physical weight is $p_j(R/d)/d$.
Require a well-defined circular signal with $g(dr)=v_j(r)^2/(dr)$, where
$g$ is the azimuthal mean inward midplane acceleration. This identification
is a dynamical assumption. Require equality as distributions on the windows, so the pairing with the test weight also equals the weak derivative pairing with the mean potential. An almost-everywhere speed alone need not capture a singular force term. In particular a single ray, a warp or unbounded
vertical disequilibrium need not measure it.

With $J(R)=R^2(1+H^2/R^2)^{3/2}$, define

$$
 Q(r)=r(1+h^2/r^2)^{3/2},\qquad
 A_j=\int p_j(r) Q(r) v_j(r)^2\,dr,\qquad
 D=d(A_2-A_1).
$$

Indeed $J(dr)/(dr)=dQ(r)$. The statistic has units kpc $(\mathrm{km/s})^2$.
The [cylinder bound](../clock-mode-transfer/HALO.md) applies where
$R>A$ and $R-A\ge3H$ for a core of radius $A$. The frozen windows obey
this for the full distance range, including equality in the clearance
condition at the innermost edge for the largest core. Use the **upper**
height in the weighting even if the actual core is thinner.

For a static, linear, positive mixture of Newtonian and Yukawa attractions,
the core gives $D\le0$. The [smooth-window bound](../clock-mode-transfer/APERTURE.md)
allows additional positive mass $M$ at arbitrary positions at cost at most

$$
 K=G M W_L \max_{R>0}\frac{k'(R)}R,\qquad
 k(R)=J(R)\frac{p_2(R/d)-p_1(R/d)}d .
$$

Here $\pi L^2$ is the physical area of both annuli together and
$W_L=\int (1-e^{-mL})/m\,d\nu(m)$, with integrand $L$ at zero, for the
assumed exchange spectrum $\nu$. Under distance scaling $L$ grows like
$d$ and $\max k'/R$ like $1/d$. The cap must cover **all** allowed
distances, spectra and corresponding mass estimates. Finiteness of each
individual $W_L$ gives no common numerical upper bound.

## From sky pixels to two records

The following reduction expands the assumptions of the test. It does not change the cuts. Use nearby, nonrelativistic, optically thin emission. Let $X=(R,\theta,z)$ denote position in the source, $D_{\rm gal}$ its distance and $\Pi_i X$ its projected physical sky position. Let $j(X)$ be the line luminosity per volume, $\ell_X$ a centred unit-area intrinsic profile, $L_X$ a calibrated centred spectral response and $P_p(X)$ the fraction of the point spread function at $\Pi_iX/D_{\rm gal}$ collected by pixel $p$. With a spatial response constant across the line, the predicted flux density relative to systemic velocity is

$$
 I_p(v)=\int \frac{j(X)}{4\pi D_{\rm gal}^2}P_p(X)
       (\ell_X*L_X)(v-c_X)\,d^3X,\quad
 c_X=\sin i\,[v_\phi(X)\cos\theta+v_R(X)\sin\theta]+v_z(X)\cos i .
$$

Here the receding major axis has $\theta=0$. Pixel area is included in $P_p$. Integrating each channel over its actual velocity edges gives its predicted flux. A frequency-dependent beam requires the joint response instead. Include the residual from channel binning, incomplete wings, continuum removal, spatial leakage and systemic error in the simultaneous calibration. For bin width $\Delta v$ and centre $v_b$ the raw second-moment substitution costs at most $(|v_b|\Delta v+\Delta v^2/4)$ times the true nonnegative channel flux.

For a sum of pixels with weights $a_{lp}$ let $W_l=\sum_p a_{lp}P_p$. Its ideal second moment is the integral of $W_l(X)[c_X^2+\mathrm{Var}(\ell_X)+\mathrm{Var}(L_X)]$ against the unblurred flux measure. Normalise the two input annuli to the same known flux as required below. For unweighted input masks the mixing law holds if $W_l$ has the required constant value on each input annulus and vanishes elsewhere. With tapering or reweighting the ideal mask is $W_l(X)=\sum_j B_{lj}a_j(X)$ in the common flux units defined below. Otherwise a conservative modelling cost is the same positive integral with the absolute difference of the actual and ideal masks in place of $W_l$. Unknown emission outside the windows needs a bound on its moment contribution. Its gravitational mass allowance alone cannot supply that bound. The intrinsic radial flux is proportional to $R\int j\,dz\,d\theta$ per unit physical radius. Projection, distance and any reweighting must be propagated to this profile as well as to the mixing matrix. For extended emission use the conditional distribution in $z$ at each $(r,\theta)$ in every expectation below. Its marginal must be the specified $d\mu_j$.

For a general calibrated beam let $dF$ be the unblurred flux measure divided by the common annulus flux. Nonnegative input masks $a_j$ give unit measures $a_j dF$. For a photon with intrinsic velocity $v$ at $X$, write $H_l(X,v)$ for the expected measured squared velocity times output mask $l$ under the full pixel and spectral response. Let $R_2(X,v)$ be its expected squared velocity under the reference spectral response used for the annuli. With $B_{lj}$ the nominal mixing matrix, a sufficient bound on the reduction error before adding noise and background is

$$
 \sup \int dF(X)\int dv\,\ell_X(v-c_X)
 \left|H_l(X,v)-R_2(X,v)\sum_j B_{lj}a_j(X)\right|.
$$

Take the supremum over the simultaneous uncertainty set and include all sky emission that could enter the outputs. This follows by the triangle inequality. It avoids division by a taper at its zeros. If the total exceeds the allowed error, the reduction has failed to certify the cuts.

In a stationary axisymmetric gas with purely circular mean flow and isotropic pressure, radial balance gives $v_\phi^2=R\partial_R\Phi(R,z)+R\partial_R P_{\rm gas}/\rho_{\rm gas}$. Subtract the midplane circular term and include both the height correction and pressure term in bounding $v_\phi-v_j$. For nonnegative speeds the squared difference of the speeds is at most the absolute difference of their squares. Together with $v_R,v_z$ and any departures from equilibrium, these corrections must bound the flux-weighted RMS of $c_X-S$. An upper bound on line width in one pixel cannot replace a pressure-gradient measurement.

For example, bound the absolute midplane pressure term by $D_P$ in squared-speed units. Bound the rotational departure from the equilibrium midplane gas speed by $\Lambda |z|+|s_\phi|$ and the remaining systematic centre error by $|s_c|$. A sufficient bound for each lifted annular measure is

$$
 \sin i_+\big(\sqrt{D_P}+\Lambda\|z\|_2+\|s_\phi\|_2+\|v_R\|_2\big)
 +\cos i_-\|v_z\|_2+\|s_c\|_2\le u.
$$

To bound the gravitating mass, deproject the photometry and gas maps for each allowed geometry. For a disc-plane area element $dA$, use stellar surface luminosity $\mathcal L$ with mass-to-light ratio $\Upsilon$, gas tracer intensity $I_g$ with conversion $\alpha_g$ (including any helium correction), other nonnegative material $\Sigma_o$, and normalised vertical profiles $f_s,f_g,f_o$. Integrate

$$
 M_{\rm extra}=\int_{\rm mapped}dA\,dz\ {\bf1}_{\{R>A\ {\rm or}\ |z|>H\}}
 \left[\Upsilon\mathcal L f_s+\alpha_g I_g f_g+\Sigma_o f_o\right]+M_{\rm unmapped}
$$

where the last term conservatively counts all unmeasured mass. Use disc-plane areas, so an angular element converts as $D_{\rm gal}^2 d\Omega/\cos i$ for the simple flat projection at $i<90^\circ$. A thick source requires a three-dimensional deprojection or a bound over all admissible ones. Vary the calibrations, vertical profiles, geometry and tails jointly with the velocity model when bounding $K$. A bright tracer need not dominate the mass. This explains why resolved velocities alone cannot certify the required cap. The [cube and pressure references](JOINT-SEARCH.md) describe the underlying physical reductions.

## A deterministic observation interval

Use the probability measure
$d\mu_j=p_j(r)b_j(r)\,dr\,d\theta/(2\pi)$ for emitted photons, with
$0<b_-\le b_j\le b_+$ and $\int p_j b_j\,dr=1$. This is the **radial
flux density** relative to $p_j$, after accounting for area and projection.
Uniform angular weighting is required at each radius. Uniform spacing of
pixels alone does not guarantee it.

Let the systemic-subtracted photon velocity be

$$
 U=S+e+\eta,\qquad S=v_j(r)\sin i\cos\theta,\qquad
 \|e\|_{L^2(\mu_j)}\le u .
$$

The conditional mean of $\eta$ at each position is zero, and its mean
conditional variance in each aperture lies in $[V_-,V_+]$. This includes
the calibrated spectral response. The centre offset $e$ may correlate
arbitrarily with $S$. Thus the integrated raw second moment per unit input
flux is $M_j=\|S+e\|_2^2+V_j$. A central moment about the fitted centroid
alone loses the centroid squared.

**Beam.** Let $y_1,y_2$ denote the two measured flux integrals of $U^2$.
For leakage probability $0\le q<1/2$ and simultaneous output errors
$|\epsilon_j|\le E$,

$$
 y=\begin{pmatrix}1-q&q\\q&1-q\end{pmatrix}M+\epsilon,\qquad
 z_j=\frac{(1-q)y_j-q y_{3-j}}{1-2q},\qquad
 |M_j-z_j|\le t=\frac{E}{1-2q}.
$$

This uses the absolute row sum of the inverse. Opposite errors can attain
the full bound. Shared errors or calibration uncertainties need no
independence assumption provided the simultaneous bounds hold. The beam
must mix **moments** according to this matrix. Knowing only what fraction
of total light crosses a boundary is insufficient if the high-speed part
of the ring leaks preferentially.

**Centres and circular motion.** Put

$$
 x_j^-=\sqrt{\max(0,z_j-t-V_+)},\qquad
 x_j^+=\sqrt{z_j+t-V_-}.
$$

A negative upper radicand means the record and the cuts are inconsistent.
Stop in that case. Otherwise these enclose $\|S+e\|_2$.
By the triangle and reverse triangle inequalities,

$$
 (x_j^- -u)_+ \le \|S\|_2 \le x_j^+ +u ,
 \qquad 2\|S\|_2^2=\sin^2 i\int p_j b_j v_j^2\,dr .
$$

The last equality follows by averaging $\cos^2\theta$. The positive part
is essential before squaring. Subtracting $u^2$ directly from the second
moment would silently discard the cross term $2\langle S,e\rangle$.

**Force and distance.** For $0<i_-\le i\le i_+\le90^\circ$ let
$Q_j^-,Q_j^+$ be the extrema on the full window. Check both ends and
$r=\sqrt2 h$ if inside, since $Q'=\sqrt{1+h^2/r^2}(1-2h^2/r^2)$.
Pointwise comparison of the non-negative integrands now gives

$$
 L_j=\frac{2Q_j^-(x_j^- -u)_+^2}{b_+\sin^2 i_+}
 \le A_j\le
 \frac{2Q_j^+(x_j^+ +u)^2}{b_-\sin^2 i_-}=B_j.
$$

Form $\Delta=[L_2-B_1,B_2-L_1]$. The minimum and maximum of the four
products of endpoints of $\Delta$ and $[d_-,d_+]$ enclose $D$, including
when $\Delta$ straddles zero. This preserves the common distance. The
frozen reduction bounds inclination separately in each window, a
conservative relaxation of the common geometry. No optimality claim is
needed for coverage.

For a non-negative cap $K_*$ the lower endpoint exceeds it exactly when

$$
 x_2^- > u+
 \sqrt{\frac{K_*/d_-+\beta(x_1^+ +u)^2}{\alpha}},\qquad
 \alpha=\frac{2Q_2^-}{b_+\sin^2 i_+},\quad
 \beta=\frac{2Q_1^+}{b_-\sin^2 i_-}.
$$

This is a measurement requirement in projected speed units. It follows
by demanding a positive difference greater than $K_*/d_-$ and taking the
positive square root. It does not change the frozen decision rule.

## What two records leave ambiguous

* **Streaming can exactly conceal added matter.** Consider the thin
  ($h=0$) version with a central Newtonian mass. Add a spherical shell in
  the gap with mass fraction $(1+\delta)^2-1$, $\delta>0$, relative to the
  central mass. The inner speed is unchanged and the outer speed becomes
  $(1+\delta)v$. An outer centre offset $-\delta v\sin i\cos\theta$
  restores every line profile while changing $D$ from zero to a positive
  value. Its RMS is $\delta\|S\|_2$. For sufficiently small $\delta$ it
  fits any positive allowance. This is a kinematic degeneracy, subject to
  separate constraints on shell mass and tracer dynamics.
* **Even perfect annular moments lose radial information.** Set $b=1$
  in one annulus. Replace $v^2=C$ by $C+\lambda(Q-\int p Q\,dr)$ for
  sufficiently small positive or negative $\lambda$. The record stays
  fixed at zero streaming, but $A_j$ changes by
  $\lambda\,\mathrm{Var}_{p}(Q)$. This example concerns the two compressed
  records. Resolved spectra could distinguish the profiles.
* **Geometry and beam can erase information.** Rescaling $v$ to hold
  $v\sin i$ fixed leaves the projected field unchanged. At $q=1/2$ the
  sum survives and the difference is lost. Just below that value the
  inverse magnifies differential errors by $1/(1-2q)$.

## Before using an observation

1. Require the [fixed cuts](FREEZE.md) simultaneously. Recover the full
   optically thin line about a common systemic velocity. Calibrate spectral
   wings, backgrounds, contaminants, missing flux, aperture leakage and
   any velocity dependence. Charge residuals against the output budget.
   For example a constant leakage error $\delta q$ alone costs
   $|\delta q|\,|M_2-M_1|$ in each channel. Bound that contrast before
   treating the error as negligible. A separate limit on flux leakage
   alone cannot bound the second moment of unconstrained line wings.
2. Verify unit input fluxes in common units, angular weights and radial
   brightness bounds with co-registered maps. Check the centre, systemic
   velocity, inclination, absence of a warp and the deprojection across
   every allowed geometry. Include finite thickness, non-circular flows
   and pressure support in the centre budget. A line width alone does
   not determine a radial pressure gradient.
3. Bound the source geometry, extra gas, stars, material beyond the map
   and exchange normalisation independently of these velocities. If any
   required bound is missing, the target is ineligible. Statistical
   intervals would need joint coverage for the whole calibration.
4. Only a lower endpoint strictly above the independent cap excludes
   the joint assumptions. It cannot identify which assumption failed or
   select among independent matter, altered dynamics and unmodelled
   motions. Failure to exclude supplies no fit of a static source.

## Replay and remaining work

[beam.py](beam.py) requires NumPy and SciPy. Its only pre-publication
check is `python beam.py --self-test`. The invented constant and
linearly rising speed laws have analytic moments, including an unequal
pair with non-uniform brightness. The self-test also checks inverse error
propagation, clipping, signed distance scaling and a singular beam.

**Separate analytic illustration, not part of the prospective test.** In the self-test's arbitrary units with zero tail allowance, the constant-speed record has truth 1500. The interval is about [−2011, 7461], so the method fails to recover even its sign. In the rising-speed record the truth is approximately 7046 and the interval is [2170, 15565]. Here it recovers the positive sign. Both intervals use the same 25% inter-channel mixing and nuisance box. These fixtures verify the mathematics with known inputs. They were not blind predictions.

The protocol was pushed before the [independent test](TESTS.md). To replay it, run `python beam.py --frozen`.
This explicit switch is a procedural safeguard. The program does not
check the remote repository. It integrates the simulated records by
Gauss–Legendre quadrature with the angular mean taken analytically and
cross-checks them by adaptive quadrature over physical radius and angle.
Both calculations evaluate the true force with $p$ alone. Decisions use
unrounded numbers. Disagreement or any failed predeclared test returns a
non-zero exit status. These are floating-point checks, without a rigorous
rounding certificate. Neither mode reads a galaxy catalogue.

The open observational question is whether a real resolved cube admits
simultaneous bounds this strong, especially for the centre offsets and
the exterior mass. The synthetic exercise tests recovery under imposed
assumptions. It cannot answer that question.
