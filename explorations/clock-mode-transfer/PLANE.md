# Can a plane imitate an extra spatial dimension?

**Scope.** Andrew Ward asked whether the inverse-square law could tell us why there are three spatial dimensions. OpenAI Codex worked out this test for a single linear scalar response. It is an application of passive network mathematics. It assumes a flat background, a clock and a common wave speed. It neither derives gravity nor determines the dimension of the Universe.

**What fails.** Conservation of a radial flux through Euclidean spheres gives a field proportional to $r^{1-d}$ in $d$ spatial dimensions. Reversing that inference already assumes the geometry of those spheres, a source-free region and a local flux law. Even seeing an inverse-square force *and* a pulse with no wake behind it on one plane can be misleading.

**What can be tested.** The same planar particles must account for the steady field and the whole time response. An independent bound on their total spectral weight puts a sharp limit on how well they can do both. This is a bound on couplings in fixed units. It is neither an energy budget nor a count of particles.

## Two identical responses

Set wave speed to one. Fourier transform along an infinite plane with wave number magnitude $q$, Laplace transform time with $\Re p>0$, and put $s=\sqrt{q^2+p^2}$ with positive real part. The three-dimensional massless response, with emission and detection on the plane, is

$$
\int_{\mathbb R}\frac{dk}{2\pi}\frac{1}{s^2+k^2}=\frac{1}{2s}.
$$

For convenience double this response throughout, including the comparison data. The target is $F_*(s)=1/s$. At separation $r>0$ it has static potential $1/(2\pi r)$ and retarded impulse $\delta(t-r)/(2\pi r)$. The potential's radial gradient has magnitude $1/(2\pi r^2)$. A planar mixture of free relativistic modes with the same source and readout has

$$
F(s)=\int_{[0,\infty)}\frac{d\mu(m)}{s^2+m^2},\qquad \mu\ge 0.
$$

The spectral variable $m$ is a mass in inverse-length units. With $d\mu=2\,dm/\pi$ the responses coincide exactly, including phase and every suitably smeared linear waveform. This is the standard defect-field calculation in [Fichera, Mintchev and Vicari, equations (11)–(17)](https://arxiv.org/pdf/hep-th/0502074), with zero bulk mass and zero defect coupling. The choice of doubling agrees with their field factor $\sqrt{2}$. The same free Gaussian two-point function also gives the same Gaussian correlations on the plane under matched state preparation and smearing. This says nothing about interactions outside that channel.

The measure has infinite total weight. With finite $W=\int d\mu$, real $x^2 F(x)\uparrow W$ as $x\to\infty$, by monotone convergence. The target instead gives $x$. Exact agreement on any open interval of static wave numbers is therefore impossible by analyticity. Conversely, finite weight suffices for any *fixed* bounded static band to nonzero tolerance. Cutting the continuum off at $\Lambda$ gives $xF(x)=(2/\pi)\arctan(\Lambda/x)$, which tends uniformly to one on $0<x\le Q$ for finite $Q$.

There is also a time-domain test at one separation, requiring no spatial Fourier transform. For finite $W$ the response at $r>0$ is

$$
G(t,r)=\frac{\mathbf 1_{t>r}}{2\pi u}\int\cos(mu)\,d\mu(m),\qquad u=\sqrt{t^2-r^2}.
$$

This is the planar Klein–Gordon kernel ([Lazar, equation (50)](https://arxiv.org/pdf/2005.05317), $c=1$, $m=1/a_1$, multiply by $a_1^2$ for our operator). The cosine integral tends to $W$ at the front. Unlike the delta pulse, this kernel is locally integrable, and the absolute area collected from just before arrival to $r+\Delta$ relative to the target area satisfies

$$
2\pi r\int_r^{r+\Delta}|G(t,r)|\,dt
\le Wr\,\operatorname{arcosh}(1+\Delta/r).
$$

Integrate the envelope $W/(2\pi u)$ to obtain this bound. The massless planar mode saturates it. For a normalised unit pulse area, a measured fraction at least $1-\epsilon$ therefore needs $W\ge(1-\epsilon)/[r\,\operatorname{arcosh}(1+\Delta/r)]$. This ideal impulse test assumes calibrated emission and detection. A finite source waveform and apparatus response must be folded in before using a real gate. The bound alone does not require the same mode to fit a prescribed steady field.

## Exact combined test

Use the dimensionless mismatch

$$
H(s)=s F(s),\qquad R(s)=\frac{1-H(s)}{1+H(s)}.
$$

$R=0$ means the full complex response agrees. The condition $|R|\le\rho<1$ puts $H$ in a disc and implies $|H-1|\le 2\rho/(1-\rho)$. Conversely $|H-1|\le\delta<1$ implies $|R|\le\delta/(2-\delta)$. Only the stated mismatch criterion has the exact optimum below.

Take finitely many distinct static wave numbers $q_j>0$. At each one require $|R(q_j)|\le r_j$ with $0\le r_j<1$. For the time response require $|R(iu+0)|\le\rho$ almost everywhere on $I=[a,b]$, $0<a<b$, $0<\rho<1$. These are one-sided boundary limits from the right half-plane. The time test uses a spatially uniform impulsive source ($q=0$), or at fixed $q$ the propagating frequencies $\omega>q$ with $u=\sqrt{\omega^2-q^2}$. Width is measured in $u$, not necessarily in laboratory frequency. The negative-frequency data follow by conjugation.

**Result.** If the static matches are exact, the minimum total spectral weight is

$$
\boxed{W_{\min}=\sum_j q_j+\frac{b-a}{\pi}\log(1/\rho).}
$$

All terms have units of inverse length. A finite collection of lossless masses by itself cannot meet the time test. Its $H$ has imaginary boundary values apart from isolated poles, so $|R|=1$ almost everywhere. The optimum permits a continuous spectrum. If an infinite spectral weight is allowed, the unrestricted continuum above matches both experiments perfectly.

**Static uncertainty.** Put

$$
C=\frac{b-a}{\pi}\log(1/\rho),\quad
O(s)=\exp\left[-\frac{2\log(1/\rho)}{\pi}\int_a^b\frac{s\,du}{s^2+u^2}\right].
$$

For real $q>0$, $O(q)$ lies strictly between zero and one. The minimum for arbitrary static tolerances is $C$ plus the minimum of $w$ over real $h_j\ge0$ satisfying

$$
O(q_j)|1-h_j|\le r_j(1+h_j),\qquad
\begin{pmatrix} w& h^\top\\ h&K\end{pmatrix}\succeq0,\qquad
K_{jk}=\frac{h_j+h_k}{q_j+q_k}.
$$

These are linear inequalities and a positive semidefinite matrix constraint. For a single static reading the answer reduces to

$$
C+q\max\left(0,\frac{O(q)-r_1}{O(q)+r_1}\right).
$$

The exact-match sum can badly overestimate the cost of distinguishing nearly coincident wave numbers once noise is allowed. For example, $H(s)=q/s$ fits the static point $q$ exactly and has mismatch only $\eta/(2q+\eta)$ at $q+\eta$. Multiplication of its reflection by $O$ can only reduce those two static mismatches.

### Proof

1. **Characterise the spectra.** Each kernel $s/(s^2+m^2)$ is the average of $(s-im)^{-1}$ and $(s+im)^{-1}$. Thus $H$ is analytic in the right half-plane, real on its positive axis and has nonnegative real part. Its Cayley transform $R$ is analytic and bounded by one, with $R(x)=1-2W/x+o(1/x)$ for real $x\to\infty$.

   Conversely, take any such conjugation-symmetric bounded analytic $R$ with this expansion and finite coefficient $W$. The constant case $R=1$ gives the zero measure. Otherwise $|R|<1$ inside, and $H=(1-R)/(1+R)$ has positive real part. Apply the Herglotz representation to $f(z)=iH(-iz)$ on the upper half-plane ([Cassier and Milton, Theorem 2 and Corollary 3](https://arxiv.org/pdf/1610.08592)). Its unique representing measure $\nu$ is even and its real constant vanishes by $f(-\bar z)=-\overline{f(z)}$. In the representation,

   $$
   y\operatorname{Im} f(iy)=\alpha y^2+\int_{\mathbb R}\frac{y^2}{y^2+t^2}\,d\nu(t)\longrightarrow W.
   $$

   Hence $\alpha=0$ and $\nu$ has total mass $W$ by monotone convergence. Pairing $t$ and $-t$ gives the required $H$ with $\mu$ the image of $\nu$ under $t\mapsto|t|$. This verifies physical realisability in the model, including any atoms.

2. **Remove the frequency band.** The real part of $s/(s^2+u^2)$ is half the sum of the two half-plane Poisson kernels centred at $\pm u$ before division by $\pi$. Hence $\log |O|$ is the Poisson extension of $\log\rho$ on $I\cup(-I)$ and zero elsewhere. In particular $\rho\le|O|\le1$ inside, $O(x)=1-2C/x+o(1/x)$, and its boundary modulus is the required one almost everywhere. The quotient $S=R/O$ is bounded analytic and has boundary modulus at most one almost everywhere. It therefore has modulus at most one inside (map to the disc, apply the Poisson bound on circles and bounded convergence). Its coefficient at infinity is $w=W-C\ge0$. Conversely every such symmetric $S$ supplies an allowed band response by $R=OS$. Part 1 ensures this is a positive spectrum. Phases have not been discarded. Both the attenuation and the associated phase are fixed by the displayed analytic construction, with any remaining freedom in $S$.

3. **Exact points.** If $R(q_j)=0$ then $S$ vanishes there. Divide by $B(s)=\prod_j(s-q_j)/(s+q_j)$. Repeated use of the Schwarz lemma after mapping the half-plane to the disc shows $|S/B|\le1$. Since $B(x)=1-2\sum_j q_j/x+o(1/x)$, the coefficient of $S/B$ requires $w\ge\sum_jq_j$. Equality is attained by $S=B$. In fact equality forces $S/B=1$ by Part 1 with zero weight.

4. **Noisy points.** Write $L=(1-S)/(1+S)$ and $h_j=L(q_j)$. The static conditions now have exactly the form displayed. By Part 1, $L$ corresponds to a measure $\sigma$ of mass $w$. In the real Hilbert space $L^2(\sigma;\mathbb R^2)$ the vectors
   $$
   v(m)=(1,0),\qquad x_j(m)=\frac{(q_j,m)}{q_j^2+m^2}
   $$
   have Gram matrix as displayed. Indeed $v\cdot x_j$ integrates to $h_j$ and the numerator of $x_j\cdot x_k$ is $q_j q_k+m^2$, giving $K_{jk}$. This proves necessity.

   For sufficiency realise any feasible matrix as a real Gram matrix. Project $v$ onto the span of the $x_j$ to obtain $v_0$, decreasing its squared norm to at most $w$. On that span define $A x_j=v_0-q_j x_j$. The equations for $K$ give $\langle A x_j,x_k\rangle+\langle x_j,A x_k\rangle=0$. If a linear combination of the $x_j$ vanishes, the corresponding combination of the proposed images is orthogonal to their span and belongs to it, hence vanishes. Thus $A$ is well defined and skew-symmetric. The function
   $$
   L(s)=v_0^\top(s\,\mathrm{Id}+A)^{-1}v_0
   $$
   takes the required values. The real orthogonal block form of $A$ gives planar rotation blocks of rates $m$ and a possible kernel, yielding a finite positive mixture of $s/(s^2+m^2)$ with weights summing to $\|v_0\|^2$. It therefore realises the data within the claimed budget. The minimum is attained since exact interpolation is feasible and every bounded sublevel has $0\le h_j\le w/q_j$ by the two-by-two principal minors. For one point those minors give the whole test.

### Endpoints, resolution and scope

For almost-everywhere compliance the construction attains the minimum. If finite complex boundary values meeting the bound are required at **every** point including both sharp endpoints, the same number is an infimum. Enlarge $[a,b]$ slightly at both ends and use the same residual $S$. This decreases every $O(q_j)$ and puts the old endpoints inside the enlarged interval. The rational residual constructed in Part 4 has unit boundary modulus with removable singularities at the original poles of $L$. Choosing a slightly smaller $\rho$ also permits a strict inequality everywhere. The extra cost tends to zero.

To see nonattainment with endpoint values at the precise minimum, any minimising residual in Part 4 must have $v$ already in the span of its $x_j$, or projection would improve it. The first component of this identity reads $1=\sum c_j q_j/(q_j^2+m^2)$ almost everywhere for $\sigma$. This rational function tends to zero at infinity so the equation has finitely many solutions. The residual therefore has finite support and its reflection is rational with unit modulus on the axis. For the zero residual measure the reflection is identically one. In either case it cannot cancel the logarithmically diverging phase of $O$ at each endpoint. Indeed integrating the two simple fractions in Part 2 gives a nonzero imaginary multiple of $\log x$ in the exponent as $s=x+ia$ or $x+ib$ approaches from $x>0$. Thus the complex boundary limit fails there.

This result assumes a continuum of frequency information on a band. A finite list of frequency samples cannot be substituted for that assumption. Very narrow resonances can be missed. The static measurements are Fourier components, not isolated readings of acceleration. An independent calibration of the source, receiver and spectral normalisation is essential. A cap on particle number or stored energy is not a cap on $W$. The model also excludes contact terms, non-identical source and readout couplings, dispersion within each free mode, and arbitrary tensor interactions.

**What remains open.** With a finite aperture, finite-duration pulses and known measurement noise, how much weight is needed to match the sampled records? The exact impulse gate and the ideal band test constrain different experiments. A result for calibrated temporal and spatial averages of one protocol would connect the two. Placing clocks off the plane is another test. Under static flat Euclidean ranging assumptions, the rank of the centred Gram matrix of squared distances gives the dimension spanned by their positions. It cannot count directions none of them explores.
