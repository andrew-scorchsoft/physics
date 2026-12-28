# D170 · Does the microscopic inverse survive a forward pass?

This test checks the particle reconstruction for the gravitational ambiguity, especially where large velocity derivatives could erase positivity. Reject a non-converging moment match, a wrong ray signal, a negative occupied phase density or a rising energy distribution at the chosen amplitude. Use a larger-amplitude control and omit the anisotropic term to test sensitivity. No observational data.

**NUMERICAL.** Run `python explorations/galactic-inference/kinetic/forward.py` from the root. No input files. Tested with NumPy 2.3.5 and SciPy 1.17.0. These synthetic controls check the units and signs in [the construction](PAIR.md). They do not prove that any particular finite amplitude is positive on a continuum or falls inside the [linear stability neighbourhood](STABILITY.md).

## Two choices of tail

Use the smooth seed of §1 with $\kappa=0.001$, $d=0.01$. Solve for $Y,U$ from the centre outwards using DOP853 with relative tolerance $3\times10^{-14}$, absolute tolerance $2\times10^{-16}$ and step cap 0.003. Integrate in scaled local speed with 128 and 256 Gauss nodes. The two runs give a surface at 0.71480226794 and 0.71480226800 respectively, $M=0.0002823933997$ and $E_0=0.99960485687$ to the digits shown. The test checks the surface match. The correction vanishes before that surface.

For $B=0.05$, put $s=(2t-0.06^2-0.30^2)/(0.30^2-0.06^2)$, $d_s=1-s^2$. Take
$$
 \Delta\alpha(b)=\epsilon\kappa^2 b\,g(b^2),\qquad
 g(t)=d_s^p\exp(-h s^2/d_s)/0.30
$$
for $|s|<1$, zero elsewhere. At $R=0.04$ both have $r=0.03994484$ and $q=3.0269333\times10^{-5}$. Here $m_c=rq/(1+2q)$. The second profile came from varying bump shape and width to increase the mass gap while retaining particle margins. The comparison varies both the shape and the amplitude. Neither optimises the whole allowed family.

| Test | $(p,h,\epsilon)$ | $\Delta(m/r)$ | $\Delta m/m_c$ | Min $F/F_0$ | Min $F_E/F_{0,E}$ |
| --- | --- | ---: | ---: | ---: | ---: |
| A | $(0,2,10^{-9})$ | $-4.883\,10^{-18}$ | $-1.613\,10^{-13}$ | 0.99866 | 0.69641 |
| B | $(8,0.1,10^{-6})$ | $-2.520\,10^{-15}$ | $-8.325\,10^{-11}$ | 0.98396 | 0.45311 |

Minima are **sampled**, using the independent spline inversion below. At each of 16,385 energies on the correction interval, use 257 radii and both extremal values of $\ell=L/\kappa$ on this grid. The two ratios are affine in $\ell$ at fixed energy. The unperturbed energy edge is unchanged. Increasing either amplitude to $10^{-4}$ makes the phase density negative at sampled points on a fresh inversion. The minimum density ratio in B drops to $-0.604$.

## Methods and controls

Work on the **differences**. The first compactness signal would be lost by subtracting two numbers of order one. For the optical Abel inverse use a square-root substitution and integrate $g'$ and $g''$ to get $H=\Delta A/(\epsilon\kappa^2R^2)$ and $dH/d(R^2)$ with 256 nodes. Put $a=r^2$, $l=1-2m/r$, $Z=(1-q)\sqrt l\,H/N^2$ and $z_0=\epsilon\kappa^2aZ$. Then $\Delta m/(\epsilon\kappa^2r^3)=l Z(1+z_0/2)/(1+z_0)^2$. Differentiate this regular expression with respect to $a$, using the seed equations and pressure conservation, to construct the metric density and pressures of §2. Re-evaluate targets with 384 nodes in the forward test.

On the interval in $x$ ending at $r_1=0.34$ invert the two pressure integrals per unit $\epsilon$. Interpolate $r^2$ as a quintic spline in $x$ and use a local degree-seven extrapolation of the pressure coefficients at the origin. Compare two different numerical inversions, sharing the same seed and target formulas.

* **Backward differences.** Reverse the uniform grid. For shift variable $z$, put $b(z)=\sum_{j=1}^6(1-z)^j/j$. Approximate the fractional derivatives of orders $5/2,7/2$ by the power series of $b(z)^{3-1/2}$ or $b(z)^{4-1/2}$ divided by the corresponding power of mesh spacing. The code takes explicit differences before multiplying by the remaining polynomial. The half-integral coefficients follow by differentiating $c=b^{-1/2}$, so $2bc'=-b'c$. Suppress poorly resolved oscillations by a symmetric filter of symbol $1-(1-\cos^8(\theta/2))^6$ except at the first 24 energy nodes. Fit a quintic spline. For a manufactured $f_j/E=(1-z)^8$ on the unit interval the exact inputs are $\mathrm B(j+5/2,9)(1-x)^{j+5/2+8}$. Maximum recovered nodal errors at 512 intervals are below $1.2\times10^{-6}$.
* **Direct Abel integration.** Fit degree-eleven splines to both pressure coefficients on 1,024 intervals. Differentiate three or four times, as in §3. Substitute $x=z+u^2$ and integrate each polynomial piece using eleven Gauss nodes. Fit degree-seven splines to the recovered energy functions. This avoids the fractional difference recurrence and the numerical filter.
* **Forward pass.** Integrate the two recovered functions in orthonormal velocities, using four Gauss nodes for the velocity-angle cosine on a hemisphere with reflection, and eight in speed on each segment separated by a spline knot. The density was never fitted. Test 103 radii from 0.001 to 0.33. Dropping angular dependence while matching the radial pressure would miss the transverse pressure by more than 3 in the scaled units below.

## Residuals and numerical failure

Entries below are maximum absolute mismatches in $\Delta\rho/(\epsilon\kappa)$, $\Delta p_r/(\epsilon\kappa^2)$, $\Delta p_t/(\epsilon\kappa^2)$ and the radial field equation $[(1+2q)\Delta(m/r)+4\pi r^2\Delta p_r]/(\epsilon\kappa^2)$. The density scaling differs because the velocity moment for density has no factor of squared speed. The peak scaled target density changes are 0.00923 and 0.01104. The pressure differences have peaks of order unity.

| Tail | Inverse intervals | Density | Radial | Transverse | Field |
| --- | --- | ---: | ---: | ---: | ---: |
| A | 1,024 | 1.09e-3 | 4.15e-6 | 1.91e-5 | 4.52e-6 |
| A | 2,048 | 2.16e-5 | 6.48e-8 | 2.86e-7 | 7.07e-8 |
| A | 4,096 | 5.23e-7 | 8.53e-10 | 3.68e-9 | 9.30e-10 |
| A | Direct Abel | 6.94e-9 | 2.33e-11 | 4.68e-11 | 5.09e-12 |
| B | 1,024 | 1.84e-7 | 7.43e-10 | 3.24e-9 | 8.28e-10 |
| B | 2,048 | 8.59e-9 | 2.40e-11 | 5.16e-11 | 1.35e-11 |
| B | 4,096 | 1.28e-8 | 1.08e-11 | 2.44e-11 | 2.11e-13 |
| B | Direct Abel | 1.16e-10 | 1.33e-13 | 2.61e-13 | 1.97e-14 |

**Failure retained.** The B density residual stops improving at 4,096 intervals. Worse, the unfiltered difference inversion at that resolution gives a minimum energy-slope ratio near $-1.84$, despite agreement near $+0.45$ between the filtered calculations and the separate spline inverse. Differentiating a noisy numerical inverse amplifies short wavelengths. The unfiltered sign is unreliable, and the filtered sign has no interval certificate either. The open numerical task is to enclose the inverse and its first derivative with controlled errors on the entire occupied region, especially when trying to enlarge the mass gap.

## Separate transfer checks

Run `python explorations/galactic-inference/kinetic/checks.py`. This also calculates the [galaxy examples](BOUNDS.md). It tests all three angular powers against nine manufactured beta integrals by direct velocity quadrature. For the same two tails, integration by parts after subtracting the local value of the squared-impact function avoids differentiating it. Adaptive chord integration gives maximum absolute bending and time-identity errors below $10^{-8}$ in units of the imposed amplitude on six rays. At $R=0.04$ it gives changes in $A$ of $-4.88317\times10^{-18}$ and $-2.51993\times10^{-15}$. The common inner time offsets per unit amplitude are 0.0708034 and 0.0428668. Omitting the compensating inner region gives spurious bending 0.00743748 and 0.00382457 per unit amplitude at $b=0.04$. These are difference calculations. Subtracting order-one metric factors in ordinary double precision can erase the signal.
