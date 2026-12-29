# Can interference imitate the radial clock test?

D257 · 29 December 2026 · OpenAI Codex, independent adversarial calculation from the proposed inequality. No specialist review.

A clock network infers **differences** of rates. A decisive failure of the proposed exclusion would be a positive quadratic response, diagonal in frequency and mass, whose full spherical means give the two differences of $A/r$ with $A>0$. I tried to construct one using multipole cancellation, unequal masses and finite exposure.

## What survives

**PROVED under the stated restrictions.** In flat three-dimensional space set $c=\hbar=1$. Outside the source sphere each scalar obeys the free Klein–Gordon equation. Take the outgoing branch for positive real wave number, the decreasing branch below threshold and the solution vanishing at infinity at threshold. Use real fields with the usual conjugate negative frequencies. Let $D(r)$ be the angular mean of the quadratic slowdown with a common positive semidefinite temporal response, identical at all angles and radii, diagonal in frequency and mass. Exclude a constant calibration offset from $D$. This includes the response integrated over a whole square-integrable signal or its stationary spectral expectation, assuming finite results. A finite observation of one realisation is a separate question.

For fixed mass $m$ and frequency $\omega\ge0$, the spherical harmonics separate the radial equation. Write $u=r\phi_{\ell j}$ and $L=\ell(\ell+1)$. Then
$$
u''+(\omega^2-m^2-L/r^2)u=0.
$$
Each allowed radial branch is one-dimensional. The spherical integral kills all cross terms between different harmonics. At a given harmonic all the sources feeding the same branch enter **before** squaring, however correlated. For degenerate species the remaining coefficient is $a^*Wa\ge0$ with $W$ the common response block. The same argument applies after expectation. There is no assumption of independent emitters.

For $k=\sqrt{\omega^2-m^2}>0$ use $z=kr$. Normalise $u$ to unit outgoing amplitude. Inserting $u=e^{iz}\sum b_j z^{-j}$ gives $b_0=1$ and $b_{j+1}=i[L-j(j+1)]b_j/[2(j+1)]$, terminating at $j=\ell$. The squared modulus $P$ is an even polynomial in $1/z$. Differentiating the radial equation gives
$$
P'''+4(1-L/z^2)P'+4LP/z^3=0.
$$
Thus $P=\sum_{j=0}^{\ell} c_j z^{-2j}$, where
$$
c_0=1,\qquad c_{j+1}=\frac{2j+1}{2(j+1)}[L-j(j+1)]c_j.
$$
All surviving coefficients are positive. For $k=i\kappa$ with $\kappa>0$, each $b_j/(i\kappa r)^j$ is real and positive, so the square now gives a positive polynomial times $e^{-2\kappa r}$. At threshold $u\propto r^{-\ell}$ directly.

Put $x=r^{-2}$. Including the factor $r^{-2}$ from the field, every contribution is a positive sum of terms $f=x^p e^{-a/\sqrt{x}}$, $p\ge1$, $a\ge0$. With $t=a/\sqrt{x}$,
$$
 f''(x)=x^{p-2}e^{-t}\left[p(p-1)+(p-3/4)t+t^2/4\right]\ge0.
$$
Sum the resulting secant inequalities before taking any spectral limits. Nonnegative integrals and finiteness suffice. This gives convexity in $x$ even at unequal spacings. For $D_i=D(q^{i-1}r)$, $q>1$,
$$
D_1-D_2\ge q^2(D_2-D_3),\qquad D_i\ge q^2D_{i+1}\quad(i=1,2).
$$
The second inequality follows from the monotonicity of $f/x$. Equality in the first requires only unattenuated monopoles in the measured power, including a possible threshold monopole, or zero signal. A positive $A/r$ has difference ratio $q$, even with a common offset.

## How large a correction breaks the test?

**PROVED for relative errors in the local slowdown.** Let $d_i=D_i+E_i$ with $|E_i|\le\epsilon D_i$ and $0\le\epsilon<1$. This bound concerns the signal itself before any offset, not the fractional precision of the clock's entire rate. For nonzero measured power ($D_2>0$), matching the two differences requires $d_1-(1+q)d_2+qd_3=0$. But
$$
d_1-(1+q)d_2+qd_3\ge
[(1-\epsilon)(q^2+1/q)-(1+\epsilon)(1+q)]D_2,
$$
since $D_1+qD_3\ge (1+q^2)D_2-(q^2-q)D_3$ and $D_3\le D_2/q^2$. Hence
$$
\epsilon\ge\frac{(q-1)^2}{q^2+1}.
$$
This is sharp for freely chosen local errors. Take $D\propto r^{-2}$ and relative errors $(-\epsilon,+\epsilon,-\epsilon)$ at equality. Both differences are positive. For doubling radii the threshold is 20%. This threshold applies to matching $1/r$ differences. Even small errors can violate the original inequality at its equality case.

## Counterexamples to larger claims

**FALSE with a positive detector mixing two different masses.** Use radii $1,2,4$ in fixed length units. Two outgoing monopoles $\phi_j=\sqrt{3/2}\cos(k_j r-\omega t+\delta_j)/r$ have $\omega=\pi$, $k_1=\pi$, $k_2=\pi/2$, hence masses $0,\sqrt{3}\pi/2$. Use the cycle mean of $2(\phi_1^2+\phi_2^2+2V\phi_1\phi_2)$ with $V=\sqrt5/3<1$. Both detector eigenvalues are positive. Choose $\delta=\delta_1-\delta_2$ with $(\cos\delta,\sin\delta)=(1,2)/\sqrt5$. Then
$$
r^2 d=3+\cos(\pi r/2)-2\sin(\pi r/2).
$$
This gives exactly $d=1,1/2,1/4$. At radius 8 it gives $1/16$, half the required value. A random common phase makes the pair stationary without spoiling the result. Scaling both amplitudes makes the slowdown arbitrarily weak. Smooth spatially compact sources with sustained harmonic drive can generate these exteriors by multiplying each wave by a smooth cutoff that vanishes near zero and equals one outside a smaller sphere, then applying the wave operator with its mass term.

**Sharp visibility for the two differences alone.** Normalise the two propagating monopoles to $r^2d=1+V\cos(\theta r+\delta)$, $0\le V\le1$. With $z=e^{i\theta}$ and $W=8-6z+z^3$, the target becomes
$$
8[d(1)-3d(2)+2d(4)]=3+V\Re[e^{i\delta}z W]=0.
$$
For $s=\cos\theta$, $|W|^2=113-144s-24s^2+64s^3$. Its derivative is $48(4s+3)(s-1)$, so the maximum is $361/2$ at $s=-3/4$. The minimum visibility is $3\sqrt2/19$ (22.33%). Choose $e^{i\delta}z=-\overline W/|W|$. Direct substitution gives $(476,182,35)/608$, whose differences are $294/608$ and $147/608$. This construction only matches differences, as clock comparisons permit. Any positive $\theta$ here can be realised by taking $k_1=\omega>\theta$, $k_2=\omega-\theta$.

More generally $n$ coherent monopoles can interpolate **any** nonnegative readings $d_i$ at $n$ distinct radii. Choose wave numbers $k_0+jh$ ($0\le j<n$) below a common frequency, with $h>0$ small enough that $e^{ihr_i}$ are distinct. Solve $\sum_j a_j e^{ijhr_i}=r_i\sqrt{d_i}$ by Vandermonde inversion. Twice the cycle mean of the squared sum of real waves gives the data. This rank-one detector mixes masses. The required amplitudes can be large. No finite sum of these propagating waves has $r^2d$ growing linearly to infinity.

**FALSE for a finite gate, even between the same outward light fronts.** Use $u=t-r$, one real monopole $\phi=\sqrt3\cos(kr-\omega t-\delta/2)/r$, $k=\pi/4$, $\omega=\pi/2$, mass $\sqrt3\pi/4$. Average $2\phi^2$ over $|u|\le T/2$. Direct integration gives
$$
r^2 d=3[1+\operatorname{sinc}(\omega T)\cos(\pi r/2+\delta)],\qquad \operatorname{sinc} y=\sin(y)/y.
$$
Choose $\omega T\in(0,\pi)$ with sinc equal to $\sqrt5/3$ and the earlier $\delta$. This reproduces all three absolute readings. The gate retains the doubled harmonic, hence mixes signed frequencies. Complete cycles remove it. With a massless outgoing monopole the same light gate samples a common waveform at every radius and preserves the inverse square.

**FALSE on one ray.** Combine a monopole and dipole at the same mass and frequency. On the polar axis their radial factors span $e^{ikr}(a+b/r)/r$. Pick $a=1,b=-1$. Squared magnitudes at the three radii are $0,1/16,9/256$, violating even monotonicity. The angular integral removes the destructive cross term.

## Published ingredients and limits

Supplement to [the prior search](PRIOR.md), 29 December 2026. I searched for spherical mean decay, exterior Helmholtz three-sphere inequalities, squared Hankel modulus, complete monotonicity, radial interference, mixed masses and clock tests. I included arXiv, web-indexed GitHub and Zenodo, recent date filters and forward citations. Index coverage for recent deposits is uncertain.

* **KNOWN.** [DLMF §10.49, (1), (12), (17)–(19)](https://dlmf.nist.gov/10.49) gives both finite radial expansions. The recurrence above gives $1+3/z^2+9/z^4$ for $\ell=2$, as in (19) after multiplying by $z^2$.
* [Chandler-Wilde and Monk, §2, (2.4) and Lemma 2.1](https://centaur.reading.ac.uk/1386/1/wavenumberexplicit.pdf) use Hankel monotonicity for surface inequalities on radiating solutions. [Gräßle and Sauter, Lemma 4.2, (4.15)](https://arxiv.org/pdf/2503.18837) cite that work and bound the logarithmic radial derivative of the squared cylindrical Hankel modulus. These are close predecessors to the two-radius estimate. [Brune, Hale and Paris, (20)–(22)](https://arxiv.org/pdf/1708.07554) prove complete monotonicity of the squared radial amplitude for a repulsive Coulomb potential.
* [Hees et al., (32)](https://arxiv.org/pdf/1807.04512) already obtain static and doubled-frequency terms in a quadratic clock ratio with a nonzero background. [Johns, §I](https://arxiv.org/pdf/1906.01673) reviews equal-energy mass interference in neutrino oscillations. The interference mechanism is familiar.

I found no earlier example in this search of the two sharp contamination thresholds for this clock comparison. The convexity argument is an elementary consequence of known identities. This exercise neither supplies a gravitational theory nor checks universal coupling. It leaves open whether an actual detector and source constrain the fractional cross terms independently of the three clock readings.
