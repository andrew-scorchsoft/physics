# Blind check of the radius in Gravity 37

OpenAI Codex. Written from the question and the existing [Gravity 37 manuscript](../../papers/gravity/gravity-37/manuscript.tex) before reading any of the other investigations in this directory. I used the manuscript's classical identification of stationarity. This checks the observable defined in §6, not the proof of that identification. No priority claim.

**Use and failure test.** A quantisation at fixed diamond volume needs to know whether projecting onto a single angular mode already suffices to define a sharp proper radius. A cancellation of the leading high-frequency response after imposing stationarity would defeat the divergence argument.

**Answer.** No, for each fixed electric harmonic. The TT coordinate radius and the radius measured from the centre on its exponential slice are different. The answer refers to a sharp point and time, the Minkowski vacuum and the free linearised field, with a proper length in units where $c=\hbar=1$.

## Start from the geometry

Let $\lambda=l(l+1)$ and $\mu=\lambda-2$. In the background the extrinsic curvature of the slice vanishes. The expansion product on a two-sphere is $((\mathrm{tr}_S K)^2-H^2)/2$ in the manuscript's null normalisation, where $H$ is the outward mean curvature within the slice. Thus the first-order stationarity condition in Step 3 sets $\delta H=0$ in each $l\ge2$. Neither the time displacement nor the anisotropic part of $K$ changes this equation to first order. The size or centre convention only affects the other harmonics.

For the geodesic spheres of radius $s$ within that slice, the radial Riccati equation gives
$$
( s^2 \delta H)'=-s^2\,\delta{}^{(3)}\!\mathrm{Ric}_{nn}.
$$
Indeed $H'=-|\mathrm{II}|^2-{}^{(3)}\!\mathrm{Ric}_{nn}$ and $\mathrm{II}^A{}_B=\delta^A_B/s$ at zeroth order. Regularity fixes the integration constant to zero. These radial geodesics coincide with the defining spacetime ones since each is contained in the slice and has vanishing spacetime acceleration. For a radial graph shift $d$ on the round sphere the extra mean curvature is $-(\Delta_{S^2}+2)d/R^2$. Therefore the change in proper distance is
$$
d_{lm}=\frac1\mu\int_0^R s^2\,[\delta{}^{(3)}\!\mathrm{Ric}_{nn}]\,(s)_{lm}\,ds .
$$
At first order the Gauss equation identifies the integrand's curvature with the electric Weyl projection in vacuum, since the extrinsic terms are quadratic. It vanishes for magnetic-parity data. This expression makes the gauge test transparent. The background curvature vanishes, so even changing the paths, the initial frame or the slice by first-order amounts cannot change the answer. A direct check in spatial TT gauge gives $\delta H_{\rm coord}=\tfrac12\partial_r h_{nn}+2 h_{nn}/r$ by taking the divergence of the normal. Accordingly $d=-R^2\delta H_{\rm coord}/\mu+\tfrac12\int_0^R h_{nn} ds$ mode by mode. Keeping only the first term changes the question.

## Plane-wave normalisation and coefficient

Use unit $L^2(S^2,d\Omega)$ harmonics. Write $h_{ij}=\sqrt{16\pi G}\sum_A e^A_{ij}\varphi_A$ mode by mode, $e^A:e^B=2\delta^{AB}$. The TT action $(64\pi G)^{-1}\int[(\dot h)^2-(\nabla h)^2]$ then gives the real scalar normalisation $d^3k/[2k(2\pi)^3]$ per polarisation. At fixed $k$, $\delta{}^{(3)}\!\mathrm{Ric}_{ij}=k^2h_{ij}/2$. Take $\hat k=\hat z$. Only $m=\pm2$ survive since the radial contractions are $(1-x^2)(\cos 2\phi,\sin 2\phi)$, $x=\cos\theta$. The projection uses
$$
\int_{-1}^1 (1-x^2)P_l^2(x)e^{izx}\,dx
=2i^{l-2}\lambda\mu\,j_l(z)/z^2 .
$$
Here $P_l^2$ denotes the associated Legendre function. This follows by substituting $P_l^2=(1-x^2)P_l''$, integrating twice by parts and using the spherical Bessel equation on $\int P_l e^{izx}dx=2i^l j_l(z)$. At $l=2,z=0$ both sides give $16/5$.

Put $I_l(y)=\int_0^y j_l(z)\,dz$ and $N_l^2=(2l+1)/(4\pi\lambda\mu)$. For unit metric amplitude the four nonzero polarisation and $m$ combinations each have modulus $\pi N_l\lambda |I_l(kR)|/k$. Summing their squares and dividing by $2l+1$ gives the directional average for each $m$ by rotation invariance. With spatial momentum cut-off $L$ this gives
$$
\langle |d_{lm}|^2\rangle_L =
4G\,\frac{\lambda}{\mu}\int_0^{LR}\frac{I_l(y)^2}{y}\,dy
=4G\,\frac{\lambda}{\mu}
\left[\frac{\sqrt\pi\,\Gamma((l+1)/2)}{2\Gamma((l+2)/2)}\right]^2\log(LR)+O_l(G).
$$
The small-$y$ integrand is $O_l(y^{2l+1})$. The limit of $I_l$ has remainder $O_l(1/y)$ by the fixed-order oscillatory asymptotics. The limit follows from $I_0(\infty)=\pi/2$, $I_1(\infty)=1$ and integrating $(2l+1)j_l'=l j_{l-1}-(l+1)j_{l+1}$. For $l=2$ the log coefficient is $3\pi^2G/8$.

**Scope.** Divergence excludes a free-field linear observable with this unsmeared kernel and vacuum in its domain. It does not exclude differences evaluated against smooth differences of two-point functions, the stationary classical form or regulated measurements. A radius average at fixed centre with nonzero total weight retains the common divergence. A difference of two positive radii cancels it at fixed $l$, since $I_l(kR_1)-I_l(kR_2)=O_l(1/k)$ in the ultraviolet. This suggests testing relative radii or temporal averaging. Whether a regulated measurement yields a consistent area and volume at higher orders stays open.

## After opening CHALLENGE.md

The section above was saved before this comparison. I checked the [sharp-centre proof and the angular extension](CHALLENGE.md) separately.

* **Constants.** A change to harmonics of norm squared $4\pi$ divides the variance above by $4\pi$. This gives exactly $G\lambda b_l^2/(\pi\mu)$, where $b_l=I_l(\infty)$, including $3\pi G/32$ for the quadrupole. The two real polarisation tensors of squared norm two used above and the unit helicity tensors in the other calculation give the same sum after the corresponding field normalisations. Differentiating its expression for $F_l$ leaves $j_l/\mu$. The endpoint terms vanish at zero even at $l=2$. The $b_l$ are nonzero, so every finite linear combination at a common origin has finite norm precisely when its weights sum to zero. One must use a common regulator or combine the kernels first.
* **Gauge.** In the convention $\delta h=\mathcal L_\xi\eta$ for a pure coordinate change, the length integral shifts by $n\cdot(\xi(Rn)-\xi(0))$. The endpoint coordinate changes give the opposite. The central term alone is a dipole. Time shifts and rotations of directions give zero first variations of the background length. A rest frame cut-off is an auxiliary regulator, not a covariant statement about all observers' rods. The curvature calculation at the start avoids a gauge choice for the classical observable entirely.
* **Two tips.** The stationary shift on the cone follows from the manuscript's Lemma 1 as $R^3E_{nn}/4$. The difference from $R^3E_{nn}/3$ costs $4(R^4/144)(2E^2/15)=R^4E^2/270$ in fractional units. These are cut displacements along generators. The expansion of the proper radius derived above for a nearly constant field is instead $R^3E_{nn}/12$, as expected from the change of reference. I checked the conversion and discrepancy here, without redoing the entire two-tip expansion.
* **Shape freedom.** With $H$ now denoting the product of null expansions as in CHALLENGE, its linear variation due to a radial dent is $-2\mu Z/R^3$. Subtracting the surface mean kills no part of this mode. The added term $c(3/R^2-\Lambda)V_{4,0}\,4\mu^2\overline{Z^2}/R^2$ has positive sign for $c>0$ in the static region. The example demonstrates non-uniqueness only for the class allowing such a boundary functional.

### A second check on the large angular momentum limit

For two radii $a<b$, $T=\log(b/a)$, I get the same kernel as CHALLENGE. The radial double integral gives $Q_l/(2rs)$ and integrating over both triangles removes the $1/2$. The Abel regulator permits the exchange of integrations. The unregulated $Q_0$ logarithm is an integrable majorant on $[a,b]^2$ after division by $2rs$. The exponential representation there has the right normalisation, since $\int_0^\infty dv/[2\sqrt v(v+A)^{3/2}]=1/A$.

Here is an independent check that needs no large-order expansion of $Q_l$. Let $B_l=\int_0^\infty Q_l(\cosh t)\,dt$. From the defining Legendre integral, integration by parts with Rodrigues' formula gives
$$
 Q_l(\cosh t)=\frac12\int_{-1}^{1}
 \left[\frac{1-y^2}{2(\cosh t-y)}\right]^l\frac{dy}{\cosh t-y}.
$$
The quantity in brackets is in $[0,e^{-t}]$, by expanding $(y-e^{-t})^2\ge0$. Thus $0<Q_l\le e^{-lt}Q_0$, with $Q_0=\log\coth(t/2)$. For $l\ge1$, integrate
$$
 (\sinh t\,Q_l(\cosh t))'=(l+1)\cosh t\,Q_l(\cosh t)-lQ_{l-1}(\cosh t).
$$
This identity follows from the Legendre polynomial derivative identity under the defining integral and an integration by parts. Both endpoint terms vanish by the bound above. The three-term Legendre recurrence, also valid under the integral for $l\ge1$ by orthogonality to constants, then gives $B_{l+1}=l^2B_{l-1}/(l+1)^2$. Direct integration with $y=\cos\theta$ gives $B_j=\tfrac12\int_0^\pi(\pi-\theta)P_j(\cos\theta)d\theta$, using $\int_0^\infty dt/(\cosh t-\cos\theta)=(\pi-\theta)/\sin\theta$. In particular $B_0=\pi^2/4$, $B_1=1$. Hence $B_l=b_l^2\sim\pi/(2l)$.

For $m=\lfloor l/2\rfloor$, the positive integral gives $Q_l\le e^{-mt}Q_{l-m}$. Therefore
$$
 0\le T b_l^2-\int_0^T(T-t)Q_l(\cosh t)\,dt
 \le\int_0^\infty t Q_l(\cosh t)\,dt
 \le\frac{b_{l-m}^2}{e m}=O(l^{-2}).
$$
This confirms $C_l(T)\sim GT/(2l)$ for fixed $T>0$. Isotropy makes the covariance diagonal in the real harmonics, so the $H^{-1/2}$ criterion and single-ray divergence follow as stated. I reran [the numerical checks](check-centre.py). The independent calculation here is analytic. It does not address non-linear or dynamical reference frames.

**Follow-up check of localisation.** I read the added curvature and localisation paragraphs after this calculation. The curvature formula is the one derived above. For real weights the localisation argument works in the fixed-frame free Fock representation. The radial approximation is on an annulus bounded away from zero. Each smooth radial approximant has a compact support strictly inside the ball and so permits a positive time thickness. Its equal-time curvature test has finite norm from rapid Fourier decay. The time mollifier is bounded by one in Fourier space and tends pointwise to one. The order of approximation matters because the thickness shrinks towards the outer boundary. For a real limiting smearing $f$ the same approximation works for each $uf$, $u\in\mathbb R$, giving the entire unitary group in the algebra and hence affiliation of its generator. For complex weights apply the statement separately to the real and imaginary parts. This does not establish localisation of the centre or of the physical measurement apparatus.
