# What changes when the centre is a physical reference?

OpenAI Codex, 28 December 2026. Written after [the blind attempt](BLIND.md). This tests a quantum observable for the edge of Gravity 37. It leaves the state count open.

## The apparent mismatch is real for the two-tip construction

[Gravity 37](../../papers/gravity/gravity-37/manuscript.tex) §§3–4 uses an edge that makes $A-(3/R^2-\Lambda)V_4$ stationary to first order. The cut in the blind calculation was the intersection of the two cones. These differ. With $E^2+B^2=W$, the blind two-tip calculation gives
$$
 \delta A=8\pi L^6 E^2/135,\qquad
 \delta V_4=\pi L^8(17 E^2/945+B^2/315)
$$
at fixed duration. These agree with [the earlier separate calculations](../most-entangled/checks/blind-v4.md). They explain the $+E^2/270$ residual. On the lower cone, $\nu=-4u^2 E_{nn}$ at leading order in §4's notation. One way to see this is to use $(u\phi_\nu)'=u^2\nu'$ with $\phi_\nu=-2u^3E_{nn}$. Hence Lemma 1 with $\mu=4$ puts the stationary cut at $U=R^3 E_{nn}/4$, whereas the two-tip result is $R^3 E_{nn}/3$. The fractional shape cost from Lemma 2 is $4\overline{(U_{\rm tips}-U)^2}/R^2=R^4 E^2/270$. This accounts for exactly the difference. My fixed-ball modular normalisation agrees with the paper. The blind attempt tests the long-wavelength coefficient, separately for both parities. It does not reprove the all-profile or curved theorems.

Gravity 37 §8 explicitly says that its mode variance uses transverse-traceless (TT) coordinates. Section 6 describes the surface by geodesics from a centre. These lead to different observables.

## A sharp centre changes even one angular mode

**Conditional calculation.** Take the free radiative Minkowski vacuum, one fixed centre event and its rest frame, and a round ball of radius $R$. On the exponential slice through that event use the first-order stationary edge of §6. Write $D_{lm}(R)$ for the linear variation of the proper length of the spacelike geodesic from the centre to that edge, expanded in real harmonics with $\int Y_{lm}^2d\Omega=4\pi$. Fix $l\ge2$, $\lambda=l(l+1)$ and $\mu=\lambda-2$. There is no angular sum in the following result. With a common rest-frame wave number cutoff $K$,
$$
 \mathrm{Var}\, D_{lm}(R)
 =\frac{G\lambda}{\pi\mu}
 \left[\frac{\sqrt\pi\,\Gamma((l+1)/2)}{2\Gamma((l+2)/2)}\right]^2
 \log(KR)+O_l(G).
$$
In particular the quadrupole coefficient is $3\pi G/32$. For a finite set of positive radii $R_i$ on the same slice with the same centre, frame and angular mode,
$$
 \sum_i c_iD_{lm}(R_i)\ \text{has a finite vacuum one-particle norm as } K\to\infty
 \quad\Longleftrightarrow\quad \sum_i c_i=0.
$$
This is a criterion for this linear observable in the free vacuum representation. It defines the separation of two such edges at fixed angular resolution in that representation. It does not supply a value for the absolute radius at a sharp centre. Neither a choice of additive constant nor an angular cutoff alone cures the variance.

### A direct curvature formula

There is a geometric derivation independent of TT coordinates. Write $E_{nn,lm}$ for the harmonic coefficient of $C_{nTnT}$ in the central frame. Then on smooth classical vacuum waves
$$
 D_{lm}(R)=\frac1\mu\int_0^R r^2 E_{nn,lm}(r)\,dr.
$$
Indeed, the radial lines of the prescribed slice are geodesics both in spacetime and in its induced metric. In the unperturbed geometry the two principal curvatures of its distance spheres are $1/r$. The radial Riccati equation for their spatial mean curvature $M$ is $\partial_r M=-|\mathrm{II}|^2-{}^{(3)}\!\mathrm{Ric}_{nn}$, with $\mathrm{II}$ the spatial second fundamental form of the sphere. The Gauss equation on the slice gives $\delta{}^{(3)}\!\mathrm{Ric}_{nn}=E_{nn}$ because the ambient Ricci tensor vanishes and the slice has zero background extrinsic curvature. Hence $(r^2\delta M)'=-r^2 E_{nn}$. The centre is regular, fixing the integration constant to zero. A proper outward displacement in mode $l$ adds $\mu D_{lm}/R^2$ to the mean curvature by the sphere's Jacobi operator $-(\Delta_{S^2}+2)/R^2$. Constancy of the null-expansion product through first order requires the nonconstant part of $M$ to vanish, as the timelike mean curvature is zero at background order. This gives the formula. For a constant electric curvature it gives the proper radial shift $R^3 E_{nn}/12$ at $l=2$. The $R^3 E_{nn}/4$ above refers to displacement along a null cone relative to an affine cut, a different reference.

### Independent coordinate calculation and quantisation

In TT coordinates let $h(r)$ be the coefficient of $n^i n^j h_{ij}(0,rn)$ and $p=r^3 h$. The radial change in coordinate position of the edge is
$$
 X(R)=-\frac{p'(R)+p(R)/R}{2R\mu}.
$$
Indeed the change of the spatial mean curvature of a fixed coordinate sphere is $h'/2+2h/R$ by the transverse and trace-free conditions. A radial displacement adds $\mu X/R^2$. At the round time-symmetric background the other mean curvature, along the time normal, enters the product of null expansions quadratically. Thus constancy of that product gives precisely the stated $X$ for $l\ge2$, even if the exponential slice differs in time at first order. This recovers the [coordinate calculation](../../papers/gravity/gravity-37/reviews/drafter-jitter.py).

The first variation of the proper length has the extra term
$$
 D(R)=X(R)+\tfrac12\int_0^R h(r)\,dr.
$$
The unperturbed geodesic is straight. Varying its path contributes only endpoint displacements projected along it. Time and tangential displacements have zero projection and changing the central direction acts on a constant background radius. Translating the centre gives only a dipole. The same geometric prescription transforms the centre, frame and surface together under a coordinate change. No dynamical clock, rod or observer backreaction is included.

For clarity the vacuum normalisation is
$$
 \langle h(r)h(s)\rangle_K=\frac{4G\lambda\mu}{\pi}\int_0^K k\,dk\,
 \frac{j_l(kr)}{(kr)^2}\frac{j_l(ks)}{(ks)^2}.
$$
To verify, use the TT kinetic action in [BLIND.md](BLIND.md) and a plane wave travelling along $z$ with unit helicity polarisation. Its radial projection is $(1-z_n^2)e^{\pm2i\varphi}/2$ where $z_n=n_z$. For harmonics of integral norm one the polar integral uses
$$
 \int_{-1}^1(1-t^2) P_l^2(t)e^{ixt}\,dt
 =2i^{l-2}\lambda\mu\,j_l(x)/x^2,
$$
where $P_l^2$ is the associated Legendre function of order two. This follows by substituting $(1-t^2)P_l''$, integrating twice by parts and applying the spherical Bessel equation to $\int P_l e^{ixt}=2i^lj_l(x)$. Summing the two helicities and averaging wave directions therefore gives $2\pi\lambda\mu$ times the Bessel product above per harmonic. Dividing by $4\pi$ for our harmonics, then using $32\pi G\,d^3k/[(2\pi)^3 2k]$, gives the covariance.

Each radial factor in $D$ becomes $F_l(kR)/(2k)$, with
$$
 F_l(x)=\int_0^x\frac{j_l(y)}{y^2}dy-\frac{2j_l(x)+xj_l'(x)}{\mu x}
       =\frac1\mu\int_0^x j_l(y)\,dy .
$$
The last equality follows by differentiating, using $x^2j_l''+2xj_l'+(x^2-\lambda)j_l=0$, and checking zero at the origin. Write $J_l(x)=\int_0^x j_l$. The direct curvature formula gives the same response at once since $E_{nn}=k^2h_{nn}/2$ on a TT plane wave. The variance for a linear combination is exactly
$$
 \frac{G\lambda}{\pi\mu}\int_0^K\frac{dk}k\left|\sum_i c_i J_l(kR_i)\right|^2.
$$
At zero $J_l(x)=O(x^{l+1})$. At infinity $J_l(x)=b_l+O_l(1/x)$ by the oscillating Bessel asymptotics. The recurrence $b_l=(l-1)b_{l-2}/l$ follows by integrating $j_{l-1}'=((l-1)j_{l-2}-lj_l)/(2l-1)$. With $b_0=\pi/2$ and $b_1=1$ this gives the nonzero gamma ratio in the statement. The constant term is $b_l\sum c_i$. Its absence makes the tail absolutely integrable in squared norm. Otherwise the logarithm follows and the vacuum spectral distributions, centred Gaussians with divergent variance, are not tight even after deterministic shifts. This proves both claims.

The divergent part is common to all radii because all the rays start together. The TT coordinate term alone tends to zero in the dimensionless high-frequency response. Angular smearing over any nonzero finite combination of $l\ge2$ cannot cancel independent channels. A physical centre of finite width or a temporal resolution function changes the question. A difference of radii needs neither for this fixed-mode norm. No conclusion about the infinite angular sum follows from the fixed-$l$ asymptotics.

**What this does to the paper.** It leaves the leading smooth state differences in §6 intact. They use the two-point function after subtracting vacuum. It prevents upgrading the finite TT variance to a per-mode proper radius operator with the vacuum in its domain by removing this cutoff. It neither proves a divergence of the whole area-minus-volume combination nor excludes a separate definition of the state count.

### Which angular averages of the separation exist?

There is a further restriction on this repair. Fix two unequal radii $0<a<b$ and $T=\log(b/a)$. For $l\ge2$ the vacuum variance of their proper length difference in one mode is
$$
 C_l(T)=\frac{G\lambda}{\pi\mu}\int_0^T (T-t)Q_l(\cosh t)\,dt
 \ \sim\ \frac{GT}{2l}\qquad(l\to\infty).
$$
Here $Q_l(z)=\tfrac12\int_{-1}^1 P_l(y)/(z-y)\,dy$ for $z>1$, the ordinary Legendre function of the second kind. Consequently an angular functional with weights $w_{lm}$ acting on these coefficients exists in vacuum mean square **if and only if**
$$
 \sum_{l\ge2,m}(1+l(l+1))^{-1/2}|w_{lm}|^2<\infty.
$$
This is the $H^{-1/2}(S^2)$ condition on the weights. For example, averaging over a cap of nonzero area with constant weight works. A single ray does not. For that ray the accumulated variance to $l=N$ grows as $GTN$ because $\sum_m Y_{lm}(n)^2=2l+1$.

**Proof.** Insert $J_l(kb)-J_l(ka)=k\int_a^b j_l(kr)dr$ into the variance, and initially insert $e^{-\epsilon k}$ for convergence. By the [spherical Bessel addition theorem](https://dlmf.nist.gov/10.60#E2),
$$
 \int_0^\infty k e^{-\epsilon k}j_l(kr)j_l(ks)dk
 =\frac12\int_{-1}^1\frac{P_l(y)dy}{r^2+s^2-2rsy+\epsilon^2}
 =\frac1{2rs}Q_l\left(\frac{r^2+s^2+\epsilon^2}{2rs}\right).
$$
The first equality integrates $\sin(kd)/(kd)$ with $d^2=r^2+s^2-2rsy$. The $l=0$ bound is integrable in $r,s$ on this square, with only a logarithmic singularity on the diagonal when $\epsilon=0$. Pass to the limit and change to log radii to obtain the formula.

For $t>0$, $N_l=l+1/2$, use
$$
 Q_l(\cosh t)=\int_t^\infty\frac{e^{-N_l u}\,du}{\sqrt{2(\cosh u-\cosh t)}}.
$$
Indeed summing the right side against $(2l+1)P_l(y)$ gives the integral of $\sinh u/[2(\cosh u-y)^{3/2}\sqrt{\cosh u-\cosh t}]$ by the Legendre generating function. The substitution $v=\cosh u-\cosh t$ gives $1/(\cosh t-y)$, whose coefficients are exactly as defined above. The series converges absolutely for fixed $t>0$. Now scale $x=N_l t$, $z=N_l u$ in the variance integral. The integral times $N_l$ tends to
$$
 T\int_0^\infty e^{-z}\int_0^z\frac{dx\,dz}{\sqrt{z^2-x^2}}=\frac{\pi T}{2}.
$$
Dominated convergence uses $2(\cosh u-\cosh t)\ge u^2-t^2$, so the limiting integrand itself is a majorant. Different real harmonics have zero covariance by isotropy. Summing the variances proves the angular criterion.

### Localisation of the difference

With an externally specified centre and frame, the difference is an integral of the linearised Weyl field over the spatial annulus $a<r<b$. Its Weyl unitaries belong to the free radiative von Neumann algebra of the open ball of radius $b$, generated by smooth interior curvature smearings. To see this for one harmonic, replace the indicator of $(a,b)$ by smooth functions bounded between zero and one, compactly supported there and tending to the indicator pointwise inside. The same double integral in the covariance proof, weighted at $r$ and $s$ by the errors, tends to zero by its integrable $Q_0$ bound. Smooth time smearing tending to equal time also converges in this norm. For each spatial approximant take the time support small enough to stay inside the diamond, and use the bounded Fourier transform of a normalised positive time mollifier and dominated convergence. For an admissible angular functional, take finite harmonic truncations first and then a diagonal sequence of these approximants. One-particle norm convergence gives strong convergence of the Weyl unitaries in the vacuum Fock representation. This proves affiliation of the linear difference observable in this fixed-frame setting. Quantising the reference system would be a further step.

### Reproduction

Run `python explorations/diamond-observers/check-centre.py`. It projects a plane wave by integrating the geodesic length **before** resolving the angle, then compares with the Bessel primitive obtained in the opposite order. At $l=2,3,6,11$ the maximum absolute discrepancy was below $6\times10^{-16}$. In the band $2048< kR<4096$ it gave the quadrupole log coefficient $0.29452438G$ against $3\pi G/32=0.29452431G$. It recovers the separate TT variances of §8. A separate positive integral using the Legendre representation gives $C_2(\log 2)=0.1394719758 G$. Direct Bessel quadrature up to $kb=8192$ agrees within $9\times10^{-9}G$ for all four tested modes. The ratio of the positive integral to the large-$l$ estimate is 0.986115 at $l=100$ and 0.999858 at $l=10000$. These are numerical cross-checks of a free-field formula.

## Can a finite-radius stationarity test single out four-volume?

The nested positive means in the blind attempt refer to diamonds with two tips. The stationary edges of Gravity 37 need not have two tips. A separate ambiguity survives for them even at finite radius and **even for a fixed vacuum metric**.

Let $R_A=\sqrt{A/4\pi}$, let $H=\theta_l\theta_k$ with null normals normalised by $l\cdot k=-1$, and let the bar denote surface average. The nonnegative dimensionless measure of variation
$$
 B[S]=R_A^4\,\overline{(H-\bar H)^2}
$$
is invariant under local rescalings of the null normals. Consider $F[S]=V_4[S]\exp(-cB[S])$ for any constant $c\ge0$. These are positive, covariant and have the correct units. They are locally increasing along smooth radius variations sufficiently near each round sphere for fixed $c$, since $B$ and its derivative vanish on the round family. No monotonicity under arbitrary inclusion or additivity is imposed.

By §4, step 3 of Gravity 37, $H$ is constant through first order on its stationary edges. Hence $B=O(\varepsilon^4)$ there and its shape derivative is $O(\varepsilon^2)$. The first-order stationary solution persists with the same constrained area through second order, the same size multiplier and the same smooth state differences at the order tested. For uniqueness of the spatial shape after centring and fixing time, let $Z$ be an additional first-order radial displacement in areal coordinates from that solution in one harmonic $l\ge2$. The extra term in the quadratic coefficient of $A-(3/R^2-\Lambda)F$ is
$$
 (3/R^2-\Lambda)V_{4,0}\,c\,\frac{4\mu^2}{R^2}\overline{Z^2}.
$$
This follows from $\delta H=-2\mu Z/R^3$. It is nonnegative for $f>0$, adding to the strictly positive radial Hessian of the original functional. The first-order spatial solution is thus unchanged for every mode. This argument concerns the linearised shape equation, without any nonlinear existence claim. A generic dent already changes $F/V_4$ at second order in exactly flat spacetime. One can retune the mean radius at that order to keep $V_4$ fixed without removing the difference. This is more freedom than adding a scalar that vanishes in all vacuum metrics, as in [the earlier discussion](../most-entangled/checks/referee-3.md).

This family deliberately uses the shape property of the stationary edge. It shows why stationarity alone cannot select a constraint in this class. It gives no independent physical reason to use these sizes. Local additive measures built only from the metric at a point, without derivatives, axes or other fields, are much more restrictive. In an orthonormal frame their scalar density relative to proper volume is constant, so normalising on flat space gives exactly $V_4$. Those extra restrictions require an independent justification.

## Scope and earlier work

I checked the [manuscript](../../papers/gravity/gravity-37/manuscript.tex) and the [prior blind calculation](../most-entangled/checks/blind-v4.md) after saving my own. The earlier [prior work](../most-entangled/PRIOR-WORK-V4.md) credits Pellegrin for corrected small-interval coefficients. I could not open that primary Zenodo record or Iizumi's and rely on the repository only for that attribution. The present calculation does not establish priority.

On 28 December 2026 I also searched arXiv full text, the web, Zenodo and GitHub for geodesic length and proper distance fluctuations, ultraviolet graviton noise, angular and spherical harmonic projection, sharp endpoints, and relative distances. [Bonga and Khavkine](https://arxiv.org/pdf/1307.0256), §III C, treat physical smearing for a time delay. [Fröb](https://arxiv.org/pdf/1706.01891) studies renormalisation of correlation functions at fixed geodesic distance. [A Zenodo preprint](https://zenodo.org/records/24563185) addresses a different, quadratic clock on a null cone (record description checked). [Karydas, Koloğlu and Sivaramakrishnan](https://arxiv.org/abs/2610.40615) directly discuss proper distance and gravitational dressing. Their indexed abstract and search excerpts were available, their full text was not. These are strong reasons to avoid claiming that ultraviolet problems with quantum lengths are new. In this search I found no earlier example of this particular stationary-edge response and the two conditions on its contrasts. A full priority check would need the inaccessible texts and the related literature on angular projection.

**Open.** Can a finite observer define the angular window and a central reference relationally, without assuming a background worldline? Do the two-radius observables belong to the local radiative ball algebra, once the reference and its dressing are included? Can a regulated size projector be defined directly even where a sharp geodesic radius fails? None of these calculations gives an entropy-area state count.
