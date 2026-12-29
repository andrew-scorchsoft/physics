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

Only after the freeze has been pushed to the research branch, run `python beam.py --frozen`.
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
