# How much mass can differ? What else should we measure?

D170 · Use $N=e^\Phi$, $y=m/r$, $s=\sqrt{1-2y}$, $q=r\Phi'$ and $R=r/N$ as in [PAIR](PAIR.md). Compare masses at the same **areal** radius $r$. Absolute scattering angles are observed from infinity. A real survey may give only shear or image positions.

## An observer's error budget

Fix a class $\mathcal C$ by placing limits on ADM mass, particle speeds, smoothness (for example derivative budgets in [RANGE](RANGE.md)) and optionally the kinetic gap $Q/\|h\|_X^2\ge\gamma$ on the zero-mass space of [STABILITY](STABILITY.md). Fix an experiment with settings $j$ measuring functionals $O_j$, non-negative unit-integral response kernels $K_j$ supported within half-widths $h_j$, independently attainable rectangular error bounds $\sigma_j$, and at most $n$ readings. Include the clock record and a continuous bending curve through $B$ when available. Define
$$
 \mathcal D_r=\sup\{|y_1(r)-y_2(r)|:\ i=1,2\text{ in }\mathcal C,\quad
 |\langle K_j,O_{j,1}-O_{j,2}\rangle|\le2\sigma_j\ \text{for every reading}\}.
$$
For a fixed design, the optimal worst-case absolute mass error is $r\mathcal D_r/2$. Report the midpoint of the feasible mass range for each transcript. Conversely the two models can supply identical midpoint readings under the allowed errors, even if a supremum is only approached. For adaptive designs take the supremum over common possible transcripts, then the infimum over designs. This statement uses deterministic bounded errors. Random noise requires a different comparison.

### A local ceiling with no external mass cap

Assume non-negative energy density and both pressures, regular static GR with $m\ge0$, $s>0$ and asymptotic flatness. Let $d=-\Phi(r)$ here (distinct from the seed smoothing parameter), $y_c=q/(1+2q)$ and $S=4\pi r^2p_r$. The [independent lapse proof](INDEPENDENT.md) and [separate check](PAIR-REVIEW.md) give
$$
 L=\max\left(0,\tfrac12\left[1-\frac{\cosh^2 d}{(1+q)^2}\right]\right)
 \le y\le y_c,\qquad
 \mathcal D_r\le y_c-L
 \le\frac{\cosh d-1}{1+2q}.
$$
This uses the common **absolute** lapse, including the potential offset from exterior matter, and its derivative. It does not assume isotropy or a prescribed angular law. Schwarzschild attains $L=y_c$. When $q>0$ the fractional ceiling relative to the zero-radial-pressure inference is
$$
  \frac{y_c-L}{y_c}=\min\left(1,\frac{(1+2q)\sinh^2d-q^2}{2q(1+q)^2}\right).
$$
A negative right side rejects the assumed measurements or class. For imperfect profiles with pointwise intervals for $d,q$, use $y_c(q_{\max})-L(d_{\max},q_{\min})$. A known Lipschitz constant times the sum of beam half-width and distance to the nearest centre bounds the extra pointwise error **for the measured quantity**. No derivative accuracy follows from an unqualified clock error.

### Independent constraints and matching order

* If $p_r+2p_t\le w\rho$ on the ball then $(rS)'=S+2P-q(D+S)\le w m'$ in [R387 notation](../PRESSURE.md). Hence $S\le w y$ at its edge and $y\ge q/(1+2q+w)$. This does not need an annulus of constant speeds or a derivative bound on density. For particles one can use the supremum of energy-weighted mean squared speed, bounded by $1-N(0)^2/E_0^2$ with common cutoff. DEC alone allows $w=3$ here, massive kinetic matter $w=1$ and slow particles much less. This can tighten the local interval, especially at small $q$. The lapse ceiling itself comes from pressure signs, **not** a specifically kinetic uniqueness law.
* If $M$ caps both total masses and $r>2M$, [R386](../EXTERIOR.md) also bounds $\mathcal D_r$ by $(M/r)^2/[(1+2q)b(1-M/r+b)]$ with $b=\sqrt{1-2M/r}$. On a single optical branch with $0\le q<1$, a common exact lapse and exact inner deflections and tail difference capped by $\eta$, [R389](../BUDGET.md) gives the additional bound $\eta[(1-R^2/B^2)^{-1/2}-1]/\pi$ and the interpolation estimate for extra mass samples. Take the smallest applicable bound. For angular errors on the measured interval the exact tail formula alone is invalid.
* A noisy-data version uses $g(t)=\Delta\alpha(\sqrt t)/\sqrt t$. Suppose $|g|\le e$ on $x=R^2\le t\le B^2$, $|g'|\le H$ there and $|\Delta\alpha|\le\eta$ above $B$. Point samples can supply $e$ after a mesh allowance in squared impact. In the inverse $-\pi\Delta A/x=\int_x^\infty g'(t)/\sqrt{t-x}\,dt$ split at $x+l$ and $B^2$, $0<l<B^2-x$. The first integral costs $2H\sqrt l$. Integrate by parts above $x+l$, cancelling the boundary at $B^2$. The endpoint and remaining interior integral together cost at most $2e/\sqrt l$. The last integral gives exactly the preceding absolute tail bound. Thus add $2x(H\sqrt l+e/\sqrt l)/\pi$ to it, taking $l=e/H$ when admissible and positive. This still assumes the same lapse. No universal noise rate follows without the regularity budget.
* For the common lapse and inner deflection experiment alone, at each fixed $0<r<B$ in the small stars of PAIR, $d=\Theta(\kappa)$ and $q=\Theta(\kappa)$. A fixed nonzero, sufficiently small, one-signed bump gives the nonzero limit of $\Delta y/\kappa^2$ in [the check](PAIR-REVIEW.md). Consequently the diameter has **quadratic order in depth** in a class allowing these families even with $\gamma=1/32$. More formally, cap local depth by $D_0\to0$ and take the supremum across common records with that cap. Choosing $\kappa$ a sufficiently small fixed multiple of $D_0$ gives the matching lower order. For fractional order restrict also to $q$ comparable to $D_0$. At a prescribed record the diameter might be zero. No optimal coefficient or order-unity exclusion at arbitrary $d/q$ is proved.

### What this means at galaxy speeds

For a radial launch the local escape speed satisfies $v_{\rm esc}^2/c^2=1-N^2$ by conserved energy. Use $v_{\rm esc}=3v_c$ as a **scenario**, so $\sinh^2d=(9q)^2/[4(1-9q)]$. Independently, illustrate the trace test with a maximum rms particle speed of $4v_c$ throughout the ball. Both columns are upper bounds in parts per million of $m_c=r y_c$, not predicted offsets. [Calculation](checks.py).

| Local circular speed in km/s | $m_c/r$ approximately | Clock and orbit ceiling, ppm | Particle ceiling, ppm |
| ---: | ---: | ---: | ---: |
| 50 | 2.78e-8 | 0.268 | 0.445 |
| 100 | 1.11e-7 | 1.071 | 1.780 |
| 200 | 4.45e-7 | 4.284 | 7.121 |
| 300 | 1.00e-6 | 9.638 | 16.022 |

At 200 km/s and 10 kpc the first ceiling is about 400,000 solar masses out of [93 billion](../PRESSURE.md). Even a 1% discrepancy is over 2,000 times larger. These figures concern total gravitating mass and ideal circular motion. They are neither fitted escape speeds nor bounds on disc deprojection, cosmological components or instrumental errors. At fixed circular speed and unknown potential offset the same numerical conclusion does not follow. No galaxy data were fitted.

## What more can we learn?

**One targeted observation.** At a known circular orbit define $J=N^2[rq'+2q(1-q)]/r^2$. The [epicycle equation](../OPTICS.md) gives $\omega_r^2=J(1-2y)$. In the core $J>0$ for sufficiently weak seeds at any fixed positive radius, since $(rq'+2q)/\kappa$ tends to $U'+U/r>0$ in the Newtonian limit. For $J>0$, one exact value gives the local mass, as does the small-eccentricity periapsis advance together with the common circular frequency. The angular sectional curvature $R_{\hat\theta\hat\phi\hat\theta\hat\phi}=2y/r^2$ in the positive sphere convention gives another inversion (the warped sphere has curvature $(1-|\nabla r|^2)/r^2$). For a static observer even the magnitude of transverse geodesic deviation per unit separation is $s^2 q/r^2$, from $\Gamma^r_{tt}=s^2N N'$ and $\Gamma^\theta_{r\theta}=1/r$. No epicycle or marginality assumption is required for that probe at $q>0$.

For two specified masses a bounded error smaller than $J|\Delta y|$ on $\omega_r^2$ separates them. With independent equal-variance Gaussian noise of standard deviation $\sigma$ on this squared frequency, equal prior error is $\Phi_{\rm normal}(-J|\Delta y|\sqrt n/\sigma)$ by thresholding the sample mean. See [the finite-menu optimum](../BUDGET.md) for beam averaging, signs and repeated choices. The fractional splitting of squared frequencies is $2|\Delta y|/(1-2y)$ relative to the reference. The gap can shrink arbitrarily. A useful proof of distinguishability may require impractical precision.

**What is redundant?** Static redshifts, radial escape thresholds, circular speeds and frequencies follow from the same $N$. Complete deflection information on an invertible branch fixes the geometry. Strong images sampling only the given unwrapped angles at infinity add no angular data, but finite source positions, paths, multiple turning branches and actual shear measurements are different experiments. A full source radial pressure profile also gives $m$ directly. A tracer dispersion or even a projected distribution needs a relation between tracer and source, a projection model and selection. Additional populations need not supply independent constraints. The [fourth moment](PAIR-REVIEW.md) separates some populations even at identical metric. No uniqueness claim is made for a gravitational waveform with unspecified source.

**Time delay.** For common exterior endpoint radii outside the perturbation, at fixed impact, the difference in round-trip coordinate times is
$$
 \Delta T(b)=2\int_b^\infty\frac{R\Delta A(R)}{\sqrt{R^2-b^2}}\,dR
 =b\Delta\alpha(b)+\int_b^\infty\Delta\alpha(u)\,du .
$$
Subtract before taking endpoints to infinity. The angular integral follows by swapping the order, using $\int_b^R u\,du/\sqrt{R^2-u^2}=\sqrt{R^2-b^2}$. Thus time **differences between inner rays** agree. A calibrated absolute time gives one tail area and separates a one-sign tail. Two bumps with opposite equal areas defeat it. This includes the geometric-optics travel time of a short gravitational wave on the same null ray. It does not describe finite-frequency wave scattering.

**Exact number of point probes.** With at most $k$ sign changes of the missing deflection difference, $k+1$ exact interior mass values suffice and $k$ may fail, even in this radially stable class. Apply [the R388 zero count](../OPTICS-REVIEW.md) for sufficiency. For necessity take $k+1$ fixed ordered disjoint non-negative bumps inside the material core above $B$. The $k$ homogeneous constraints on $\Delta A$ have a unit null vector. The sign count forces exactly $k$ changes and no other interior zeros. PAIR and STABILITY realise these unit coefficients at a common small scale. For deterministic adaptive queries choose the points on the reference transcript. Pad repeated points with distinct positive interior radii before taking the null vector.

**Any finite list of continuous scalar measurements.** There is a stronger obstruction to recovering the **whole** interior profile. For $n$ deterministic, even adaptively chosen, extra scalar measurements choose $m=2^n$ such disjoint bumps. Use their coefficient vector on a Euclidean sphere of sufficiently small fixed radius $\tau$. Each fixed setting must be continuous in these coefficients, though the rule choosing a setting after each history need not be. This includes total particle number by dominated convergence on a compact phase box, so one may require equal particle numbers by counting that as another measurement. Apply [Ullrich, Theorem 1](https://arxiv.org/pdf/2610.33781#page=2) to the coefficients. Two antipodes have identical transcripts. For nonadaptive continuous data ordinary Borsuk–Ulam only needs $m=n+1$.

For an explicit lower bound fix $m$ different optical radii strictly inside $B$. Let $T$ be the corresponding matrix taking coefficients to $\Delta A$ via the interior kernel of R388, with the factor $\kappa^2$ left out. It is invertible by the same zero count. Let $c$ be the minimum of $(1-q)s^3$ over the selected radii and coefficient ball, strictly positive. The two antipodes differ by at least $2c\kappa^2\tau\sigma_{\min}(T)/\sqrt m$ in $y$ at some selected radius, by the derivative of $y$ with respect to $A$. Half that is a worst-case lower bound in the maximum norm. This coefficient may deteriorate rapidly with dimension. The result does not prevent querying a **specified local mass**, separating a **known pair**, using discontinuous encodings or observing a continuum.

## What stability tells the observer

The family retains arbitrary finite-dimensional ambiguity and the same weak-field **order** even with a uniform radial energy margin. In particular neither a positive margin alone nor any fixed finite collection of continuous extra readings guarantees full recovery. This is a quantitative obstruction to the proposed stability mechanism. It permits improvements of constants or effects near instability. For the common-record experiment every algorithm has identical transcript laws on a pair, so unlimited computing and memory leave equal-prior error $1/2$. The Gaussian experiment above has a different, nonzero separation. No extra coupling of matter to information follows from either statement.

## Refinement for one absolute flight time

With the same full lapse, a single invertible optical branch and probes at distinct optical radii $0<R_i<B$, for a **compactly supported** missing deflection difference with at most $k$ sign changes, a common calibrated time at any one inner impact saves exactly one of the $k+1$ point probes. This is a statement about the additional area datum and distinct positive interior mass queries. As always take common exterior endpoints at fixed radii.

Indeed the time condition imposes zero area. For $k=0$ this alone rules out a nonzero one-sign difference. For $k>0$ write $u=b^2-B^2$ and $F_\nu(x)=\int_B^\infty\Delta\alpha(b)(x+u)^{-\nu}db$. Agreement at $k$ interior masses gives $k$ distinct zeros of $F_{3/2}$ at $x=B^2-R_i^2>0$. Choose a switch $c$ in $u$. By zero area, $(x+c)^{3/2}F_{3/2}(x)\to0$ as $x\to\infty$. Its derivative has at least $k$ distinct zeros, one between each consecutive pair and one after the last. For the latter, a nonzero value beyond the last zero forces an interior extremum before the function tends to zero, and an identically vanishing interval already suffices. The derivative is
$$
 \tfrac32(x+c)^{1/2}\int_B^\infty(u-c)\Delta\alpha(b)(x+u)^{-5/2}db .
$$
The integrand's numerator has one fewer switch. The [Rolle proof](../OPTICS-REVIEW.md) for positive exponent now rules out those $k$ zeros unless the difference is zero. If there was no switch, zero area already sufficed. Conversely, with $k\ge1$, area and $k-1$ point probes give at most $k$ homogeneous constraints on $k+1$ disjoint bumps. As before the kinetic construction works and a nonzero difference must survive somewhere inside. The absolute clock matters. Differential times cannot buy this saving.
