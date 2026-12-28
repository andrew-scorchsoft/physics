# A state from predecessor counts on a growing de Sitter region

D132 · 28 December 2026 · OpenAI Codex. Could someone given a finite order calculate a state whose continuum limit we recognise? [Search](VACUUM-PRIOR.md) · [checks fixed before computation](BENCHMARK.md).

## Recipe and result

Use the four-dimensional [G33 v3](../../papers/gravity/gravity-33/manuscript.tex) conventions. Take the number $N$ of points, the number $n_x$ of **all** strict predecessors of each point and the population standard deviation $s$ of these counts. Use amplitude weights

$$
 w_x=\max\{(1+N)^{-1},\exp(-\lambda n_x/s)\},\qquad
 W=w^{-1}(w\,i\Delta\,w)_+w^{-1}.
$$

Use weight one if the spread vanishes, and the empty matrix on the empty set. Here $w$ denotes a diagonal matrix, $+$ keeps positive eigenvalues, and $\Delta_{xy}=\kappa\sqrt\rho$ for a link from $x$ to $y$, with its negative on reversal and zero otherwise. $\kappa=1/(2\pi\sqrt6)$. The density sets field units. The dimensionless choice **$\lambda=1/3$** works. No coordinate, Hubble constant, time stamp, mode or target covariance goes into this algorithm. The finite order itself includes a boundary and time orientation. The formula is global. It does not tell matter how to prepare the state locally as points arrive.

For every finite order $W$ is positive and $W-W^T=i\Delta$, since transposition negates the matrix inside the positive part. This is a generalised Sorkin–Johnston (SJ) state with pure covariance on the symplectic quotient. In real canonical two-dimensional blocks of the weighted skew matrix, both variances equal half the block singular value with zero symmetric cross term. Central zero directions have zero variance. This algebra and varying the auxiliary inner product are known.

**Theorem.** Use curvature radius units, with $\rho=\rho_{\rm phys}/H^4$, $u=-H\eta$, and dimensionless spatial coordinates. The metric is $u^{-2}(du^2-d\mathbf x^2)$ with future towards smaller $u$. Sprinkle at Poisson density $\rho$ in

$$
 T=\log\rho,\quad \epsilon=T^{-b},\quad 1/2\le b\le2,\quad
 \epsilon<u<T,\qquad |\mathbf x|< R+u,\qquad R=T^{100}
$$

for sufficiently large $\rho$. Fix $b$ and $\lambda$. For **$1/6<\lambda\le1/3$**, each fixed smooth compact test pair in the patch satisfies

$$
 \mathbb E\left|\rho^{-2}\sum_{x,y}\overline{f(x)}W_{xy}g(y)
       -W_{\rm BD}(f,g)\right|\longrightarrow0 .
$$

BD is the conformally coupled massless Bunch–Davies vacuum with this commutator sign. At $\lambda=1/3$ the error is $O_{f,g,b}(1/T)$. The large radius and slow schedule suffice. Any larger fixed power than 100 works. At $\lambda=1/6$ the limit is squeezed and depends on $b$. For $0\le\lambda<1/6$ some fixed compact smears have divergent mean variance. This includes ordinary SJ on this exhaustion. The threshold concerns this prescription and family of regions.

## 1. What clock the counts measure

The region contains the complete past of each element down to the initial slice. Links are therefore decided correctly. With $c=4\pi/3$ the past volume is

$$
 v(u)=c\int_u^T (r-u)^3 r^{-4}dr
 =c[\log(T/u)-11/6+3z-3z^2/2+z^3/3],\quad z=u/T.
$$

Let $\sigma$ be its population deviation for one point uniformly distributed in spacetime volume. The time law is proportional to $(R+u)^3u^{-4}du$. For $y=\log(u/\epsilon)$ this is a truncated exponential of rate 3 up to a relative $O(T/R)$ perturbation. Since $E z^2=O((\epsilon/T)^2)$, the triangle inequality for centred norms and the omitted second moment $O((\epsilon/T)^3\log^2(T/\epsilon))$ give

$$
 \sigma=c/3+O(\epsilon/T+T/R).
$$

Thus $w_0=\exp(-\lambda v/\sigma)$ takes the form

$$
 w_0=z^{p_T}B_{p_T}(z),\quad
 p_T=c\lambda/\sigma\to p=3\lambda,\quad
 B_p(z)=\exp[p(11/6-3z+3z^2/2-z^3/3)] .
$$

In particular $w_0\le1$, $w_0^{-1}\le C T^4$. Below “polynomial” means a fixed power of $T$ times a constant independent of density. Any polynomial times $\rho^{-\delta}$ for fixed $\delta>0$ beats every inverse power of $T$.

With failure probability smaller than any power of $\rho^{-1}$,

$$
 \max_x |n_x/\rho-v(u_x)|+|s/\rho-\sigma|
 \le {\rm poly}(T)\rho^{-1/4}.
$$

Under insertion of one point its strict past count is Poisson with mean $\rho v$. Use the Poisson tail at absolute error $\rho^{3/4}$ and the expected number of points (at most $\rho$ times a polynomial) to bound the chance of even one violation by the Poisson insertion formula. Conditional on $N$, positions are iid. Apply bounded-variable concentration to $v,v^2$ on $N$ within a factor two of its mean, then use the Lipschitz property of empirical standard deviation in root mean square. This bounds both weight errors (direct and reciprocal) by a polynomial times $\rho^{-1/4}$, since the floor is eventually inactive there. On the exceptional event inverse weights cost at most $1+N$. All finite quadratic estimates there cost at most powers of $1+N,\rho,T$ by the entrywise link bound. Cauchy–Schwarz and Poisson moments make that contribution negligible.

## 2. One application of the operator, including the noise

Use sampling $P$ and the empirical inner product with mass $1/\rho$ per point. Write $D_\rho=i\Delta/\rho$ as a matrix and $D$ for continuum $i$ times commutator with physical volume measure. For deterministic smooth $h$ on the slab, supported inside $|\mathbf x|<3R/4$ and bounded in spatial $C^1$ by a polynomial,

$$
 E\|D_\rho P h-PDh\|_\rho^2\le {\rm poly}(T)\rho^{-1/16}. \tag{1}
$$

A polynomial bound without the small factor holds for the **unsigned** operator applied to bounded data of polynomial size anywhere in the region. The margin ensures the continuum source sees no spatial truncation. We give details since convergence of the mean alone cannot justify an SJ limit.

Insert an observation point and do each time direction separately. Put $t=|u-u'|$, $r=|\mathbf x-\mathbf x'|$, $q=\sqrt\rho(t^2-r^2)/(2uu')$. The mean radial measure at fixed $u'$ and solid angle, including link strength, is

$$
 \kappa\,u u'^{-3} r\, e^{-\rho V(1+q/\sqrt\rho)}dq,\qquad
 V(1+h)=c[\log(1+h/2)-h/(2+h)] .
$$

This uses G33 Theorem 7. For $q\le T^2$ the exponent is $-\pi q^2/6+O(T^6/\sqrt\rho)$. Beyond there the integral is negligible even with half the exponent, by $V(1+h)\ge c_1 h^2$ for $0\le h\le1$, monotonicity thereafter and polynomial times $\sqrt\rho$ integration range. Replace $r$ by $t$ at cost at most a polynomial times $\rho^{-1/4}$ using $|r-t|\le\sqrt{2uu'q/\sqrt\rho}$. Where $r$ would be imaginary the omitted limiting radial factor $t$ satisfies the same bound. This gives the conformal cone since $\kappa\int_0^\infty e^{-\pi q^2/6}dq=1/(4\pi)$.

In the second moment the repeated endpoint costs at most a polynomial times $\rho^{-1/2}$ by the same radial bound. For different endpoints the difference between joint and product link probabilities is bounded by twice $e^{-\rho(V+V')/2}$. Discard either $t<d=\rho^{-1/32}$ or angular separation below $d$ at cost a polynomial times $d^2$, by the radial factor $r\le t$ and the solid angle. Discard $q>T^2$ on either leg. For the rest both radial deficits are at most $\delta={\rm poly}(T)\rho^{-15/32}$. At lapse $l$ an intermediate point with displacement $\mathbf z$ satisfies $|\mathbf z|\le l$ and $l-\mathbf n\cdot\mathbf z\le\delta$ for endpoint direction $\mathbf n$. Adding for the two directions gives $l\le C\delta/d^2$ in the overlap. Neither endpoint can block the other, as its lapse is at least $d$. The overlap volume times $\rho$ is at most $C\rho\epsilon^{-4}(\delta/d^2)^4\le {\rm poly}(T)\rho^{-5/8}$. The relative correction $e^{\rho V_{\rm overlap}}-1$ is of that order. Integrate over observation points (polynomial volume) to obtain (1). For the unsigned estimate just use the half-exponent bound throughout.

## 3. Passage through the positive part

Set $A_\rho=w D_\rho w$, $h_\rho=w^{-1}Pf$. The desired diagonal form is $\langle h_\rho,(A_\rho)_+h_\rho\rangle_\rho$. Compare with $A=w_0 D w_0$ on the **spatially infinite** slab and $h=f/w_0$. Multiplication by $u^{-2}$ unitarily maps our continuum Hilbert space to flat measure. There $A$ is the Minkowski commutator times $i$, flanked by $w_0/u$. The absolute cone has spatial integral $|u-u'|$, hence by the Schur bound $\|A\|\le T^2\epsilon^{-2}\le T^6$. For smooth $\chi(\mathbf x)$ equal to one within $R/4$, zero outside $R/2$ and gradient at most $C/R$, the same calculation gives $\|[A,\chi]\|\le CT^7/R$ via the spatial range $T$.

Write $o_*$ for an error smaller than every inverse power of $T$ in the indicated norm, uniformly for $T^{-20}\le t\le T^{50}$. By (1), the unsigned estimate and the maximum weight error, $A_\rho Pj-PAj=o_*$ in root mean square for any deterministic family $j$ as in (1). This requires no independence of the weights and links. Similarly $h_\rho-Ph=o_*$. Thus $E\|h_\rho\|_\rho^2=O(T^8)$ and $E\|A_\rho h_\rho\|_\rho^2=O(T^{20})$, using $A_\rho h_\rho=wD_\rho Pf$ and the sampling isometry in expectation. The linear term of $2A_+=A+|A|$ agrees to $o_*$ in mean absolute error by (1) and Poisson quadrature (variance $\rho^{-1}\int |j|^2 dV$ for the sampled integral of deterministic $j$).

For the absolute value use

$$
 |A|=\frac2\pi\int_0^\infty {\rm Re}\,[I+it(A-it)^{-1}]\,dt .
$$

The spectral integrand $x^2/(x^2+t^2)$ bounds the two discarded tails on either quadratic form by $O(T^{8-20}+T^{20-50})$ in mean. For the middle put $y=(A-it)^{-1}h$. Then $\|y\|\le CT^4/t$, also with any fixed number of spatial derivatives since they commute with $A$. The function $\chi y$ meets (1). Indeed the equation $ity=Ay-h$, the cone bound at each fixed time (integrate $|u-u'|$ by Cauchy–Schwarz) and spatial Sobolev embedding give a representative with polynomial spatial $C^1$ norm uniformly in $u$. No time derivatives are needed.

Use $P(\chi y)$ as approximate resolvent solution. Its residual is $P[A,\chi]y+o_*$ in root mean square. Multiplication by $t(A_\rho-it)^{-1}$ has norm at most one. Thus in the quadratic integrand the mean absolute discrepancy costs at most

$$
 CT^4\|[A,\chi]\|\|y\|+o_*\le CT^{15}/(Rt)+o_* .
$$

The remaining sampled inner products use ordinary Poisson quadrature on the fixed support of $h$, where $\chi=1$. Integrating costs $O(T^{15}\log T/R)+o_*$. This proves an absolute $O_f(T^{-12})$ comparison with continuum weighted SJ, without assuming a uniform bound on the random operator or a gap near zero. Polarise using four complex tests.

## 4. Which vacuum survives?

Fourier transform only in space, with measure $d^3k/(2\pi)^3$, writing $k=|\mathbf k|>0$ and $e(u)=(\cos ku,\sin ku)^t$. Form the two-dimensional Gram matrix

$$
 M=\int_\epsilon^T e(u)e(u)^t\,w_0(u)^2u^{-2}\,du,\quad
 Q=\sqrt{\det M}\, M^{-1},\quad
 r=\frac{\int_\epsilon^T e^{2iku} w_0^2u^{-2}du}{\operatorname{tr}M}.
$$

The real part of the two-point **kernel** in spatial Fourier space is
$uu'e(u)^t Q e(u')/(2k)$ and the imaginary part is fixed by the commutator. To see this, in flat measure use the two columns $C=(w_0/u)e^t$ so $C^*C=M$. The operator is $iCJC^*/k$ for a signed unit skew matrix $J$. In the orthonormal frame $CM^{-1/2}$ the absolute value is $\sqrt{\det M}/k$ times the identity. Undo both weights and the unitary change of measure. The BD value is $Q=I$ by the conformal plane waves. The eigenvalues of $Q$ are $\sqrt{(1\pm|r|)/(1\mp|r|)}$.

* For $p>1/2$, in $z=u/T$ the normalised density tends in $L^1$ to the normalisation of $z^{2p-2}B_p(z)^2$ on $(0,1)$ by domination. Thus $r\to0$ by Riemann–Lebesgue. On $[1/2,1]$ the density is uniformly bounded below, so $\lambda_{\min}(M)/\operatorname{tr}M\ge c_2\min(1,(kT)^2)$ by integrating with constant weight there (the smaller eigenvalue is proportional to $1-|\operatorname{sinc}(kT/2)|$). Hence $\|Q\|\le C(1+1/(kT))$. At $p=1$ the density on its shrinking-cutoff interval has bounded variation uniformly since $(p_T-1)\log T=o(1)$, so $|r|\le C/(kT)$ by parts. Then $\|Q-I\|\le C/(kT)$, using the small-mode bound when $kT$ is bounded.
* For $p=1/2$, up to relative $o(1)$ in total variation the normalised measure is $du/[u\log(T/\epsilon)]$. Indeed the exponent error times $\log T$ vanishes and $B_p(z)^2-B_p(0)^2=O(z)$. The integral below $u=1$ contributes $b/(1+b)$ to the limit of $r$, the rest vanishes by integration by parts. The limiting $Q$ has diagonal entries $(1+2b)^{-1/2},(1+2b)^{1/2}$ in that order. To control small modes, for $k\ge T^{-1/2}$ the interval $[\sqrt T,T]$ contributes a fixed lower bound to the normalised smaller eigenvalue by comparison with $du/(u\log T)$ (the oscillating integral before normalisation is bounded). Below that frequency the preceding half-interval argument gives $\|Q\|\le C\sqrt{\log T}(1+1/(kT))$, whose integral against $k\,dk$ there tends to zero.

In both cases the Fourier transform of any fixed smooth compact test decays faster than any power in space, uniformly over its fixed time support away from zero. The radial measure after the kernel factor is proportional to $k\,dk$. These bounds give the asserted smeared limits and the rate for $p=1$. The critical squeezed state differs on compact tests since the Fourier kernels differ on an open band.

* For $p<1/2$, the normalised measure concentrates at $u=0$ by comparison with $u^{2p_T-2}du$. Thus $r\to1$ and the large-variance eigenvector tends up to sign to the sine direction for each fixed $k>0$. Take a real product test with smooth nonnegative factors of positive integral. Its sine projection with temporal measure $u^{-3}du$ is nonzero on a small positive frequency band, as is the spatial transform. Fatou's lemma on the nonnegative symmetric quadratic form gives divergence. Section 3 transfers it to the expectation on the web. This completes the proof.

## What this leaves open

The initial slice supplies a common starting surface. The empirical spread estimates a volume scale because many points live near the future end, and past volume grows linearly in elapsed cosmic time there. Sufficient downweighting moves the SJ mode average back over many periods in conformal time. There is no uniqueness argument for that choice. The count recipe was designed with this geometry in mind. Spatially narrow regions, jagged initial surfaces, a faster joint limit, fixed density with infinite duration, and a single consistent whole-patch rule under restriction remain open. At fixed order even the old points can change state as later ones arrive. No finite-density Hadamard, pointwise continuum, interaction, gravity or backreaction conclusion follows. The threshold does not select a scale factor. The conformal commutator was itself essential.
