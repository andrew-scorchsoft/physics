# What a finite set of field readings could tell us

D132 · 28 December 2026 · OpenAI Codex. A causal-set theorist needs a way to tell an incorrect vacuum from the conformal one even if very large variances come from very rare outcomes. The immediate failure tests are the endpoint of the mode integral, amplification by small weights and the de Sitter horizon between the proposed readings.

## Independent calculation and subsequent audit

Before reading [COUNTS](COUNTS.md) I had the order recipe, the exhaustion and the [prior search](VACUUM-PRIOR.md). My calculation used conformal time $u$ increasing into the past. The cone gives the mean predecessor count divided by density as

$$
 v(u)=\frac{4\pi}{3}\int_u^T (1-u/r)^3\,\frac{dr}{r}.
$$

There is no clipping since the radius increases by exactly the cone radius. A typical point has $\log(u/\epsilon)$ asymptotically exponential of rate 3 from the volume element. Thus the population deviation tends to $4\pi/9$. The amplitude is a bounded smooth factor times $(u/T)^{3\lambda+o(1)}$. The exponent error times $\log T$ tends to zero by the second moment of $u/T$ and the small spatial correction. The floor is irrelevant for typical orders.

In flat measure the two real modes at wavenumber $k$ are $\cos ku,\sin ku$, multiplied by $m=w_0/u$ for deterministic amplitude $w_0$. The skew form acts in their span. If the squared lengths after orthogonal rotation are $a,c$, the singular value is $\sqrt{ac}/k$. Removing the weights gives relative variances $\sqrt{c/a},\sqrt{a/c}$. The anisotropy is therefore controlled by the average of $e^{2iku}$ in the probability measure $\nu=m^2du/\int m^2du$.

* Above $\lambda=1/6$, the density in $z=u/T$ has an integrable limiting power $6\lambda-2$ at zero. The average tends to zero at every fixed $k>0$.
* At equality the measure is asymptotically uniform in $\log u$. The fraction below 1 tends to $b/(1+b)$ and contributes this value to the average. The oscillatory part above 1 contributes zero in the limit. Hence the cosine variance has factor $1/\sqrt{1+2b}$ and the sine variance factor $\sqrt{1+2b}$.
* Below equality the measure concentrates at zero. The sine variance diverges. This already suggests an obstruction by the uncertainty relation, given below.

I then checked the transfer to smooth tests in COUNTS. I found no error in the stated range. In particular the Palm calculation must allow one added endpoint to block the other. In the retained angular region the overlap estimate gives a lapse at most $O({\rm poly}(T)\rho^{-13/32})$, less than the minimum endpoint lapse. Multiplying the fourth power by $\rho$ gives the claimed exponent $-5/8$. The triangle inequality for the two time directions needs no cross covariance. The resolvent identity costs just one inverse power of the spectral parameter in the integrand after cancellation. Small $k$ at the critical point costs at most $O(\sqrt{\log T}/T)$ below $T^{-1/2}$ after radial integration. A mode-by-mode limit alone would miss this check.

## Removing the upper restriction on fixed $\lambda$

**Extension using COUNTS §§1–4.** For the same $b\in[1/2,2]$, $T=\log\rho$, $\epsilon=T^{-b}$ and radius $T^{100}+u$, all fixed $\lambda>1/3$ also give the BD limit with $O_{f,g,b,\lambda}(1/T)$ mean absolute error. The following argument deals with the potential amplification by $1/w$ and works for all fixed $\lambda\ge0$ in the discrete-to-continuum comparison.

Use the notation of COUNTS. For any such fixed parameter the empirical and deterministic inverse weights on the good event are bounded by a polynomial in $T$, possibly of very high degree. Section 1 still gives errors smaller than every inverse power of $T$ in root mean square, including the exceptional event by the floor and $w\le1$. The obstacle is the explicit $T^4$ bound for $h=f/w_0$ used with the spatial boundary. Replace the source by an equivalent one where $w_0$ is bounded below.

Write $Uj=u^{-2}j$ for the unitary map to flat measure and $E$ for the flat propagator with spatial Fourier kernel $\sin(k(u-v))/k$. Thus $UAU^{-1}=i m E m$ in the [G33](../../papers/gravity/gravity-33/manuscript.tex) sign convention. Put

$$
 F=u^{-3}f,\qquad \psi=EF,\qquad
 F_*=(\partial_u^2-\nabla^2)(\chi(u/T)\psi),\qquad
 Uj=F_*/m ,
$$

where $\chi$ rises smoothly from zero to one between $1/3$ and $2/3$. We have $EF_*=\psi$. Indeed $\chi\psi$ solves the inhomogeneous equation with zero data at the lower end and $(\chi-1)\psi$ solves it with zero data at the upper end. Their difference is the sine propagator applied to $F_*$. Hence $A(j-h)=0$. Finite propagation keeps $j$ within spatial radius $O_f(T)$. In every fixed spatial Sobolev norm, uniformly in time, $\partial_u\psi=O_f(1)$ and $\psi=O_f(T)$ by the cosine and sine multipliers. The product rule gives $F_*=O_f(1/T)$ on its support, where $m^{-1}=O_\lambda(T)$. Consequently $\|j\|=O_{f,\lambda}(\sqrt T)$ in spacetime, also after any fixed number of spatial derivatives. All required uniform spatial bounds are polynomial.

For $d_\rho=h_\rho-Pj$, §2 and the weight estimates imply $\mathbb E\|A_\rho d_\rho\|_\rho^2$ is smaller than every inverse power, whereas $\mathbb E\|d_\rho\|_\rho^2$ is polynomial. Therefore

$$
 \mathbb E\langle d_\rho,(A_\rho)_+d_\rho\rangle_\rho
 \le (\mathbb E\|d_\rho\|_\rho^2\,\mathbb E\|A_\rho d_\rho\|_\rho^2)^{1/2}.
$$

The mixed term with $Pj$ is negligible too by positivity and the polynomial bound on its form. In the continuum the replacement is exact. Section 3 now applies to $Pj,j$ with its original loose $T^4$ norm bound and the same spatial cutoff since $j$ lies well inside $R/4$. Poisson quadrature on the growing support still costs only a polynomial times $\rho^{-1/2}$. This recovers the $O(T^{-12})$ comparison. For $p=3\lambda>1$ the normalised density in $z$ has uniformly bounded variation, since eventually $2p_T-2>0$ and the smooth factor has bounded first derivative. The $p=1$ estimate of §4 applies unchanged. No uniformity as $\lambda$ varies with density is claimed.

## Independent lower bound below threshold

Here the obstruction even works in probability for negative fixed $\lambda$ if those values are admitted. Write $D=\int m^2du$. For real smooth compact spatial $a$, choose $Ug=ma/D$. Then $\|g\|^2=\|a\|_2^2/D$ and

$$
 \frac{\|Ag\|^2}{D}
 =\int\frac{d^3k}{(2\pi)^3}|\widehat a(\mathbf k)|^2
 \int d\nu(u)\left|\int d\nu(v)\frac{\sin(k(u-v))}{k}\right|^2
 \longrightarrow0 .
$$

Indeed both times concentrate at zero and $|\widehat a|^2/k^2$ is integrable in three space dimensions. In contrast $\langle h,Ag\rangle$ tends, up to $i$, to the spatial pairing of $a$ with the function of Fourier transform

$$
 S_f(\mathbf k)=\int u^{-3}\widehat f(u,\mathbf k)\frac{\sin(ku)}k\,du .
$$

For real $f$ with $S_f\ne0$ choose $a$ to make this nonzero. The empirical counterparts with $P g,h_\rho$ have the same estimates in probability. All deterministic quantities including $D^{\pm1}$ have polynomial bounds, so §2 and Poisson quadrature suffice. For negative $\lambda$ use the weight comparison on the good event only, where both weights and inverses have polynomial bounds. This argument needs no moment estimate on its complement.

The real test $P g$ has positive-part form at most $\|P g\|_\rho\|A_\rho P g\|_\rho=o_{\Pr}(1)$. Its cross commutator with $h_\rho$ stays nonzero in probability. The product of their two positive-part forms is at least one quarter the squared commutator by positivity and the exact antisymmetric part. Hence $W_\rho(f,f)\to+\infty$ in probability and its nonnegative expectation diverges. This controls typical webs, an essential distinction for bounded effects.

## Conditional one-history distinction

The following is an ideal calculation for the **centred quasifree** realisation, with a fixed finite family of commuting cosine effects and their joint product probabilities as in [ONE](../observer-budgets/ONE.md). A two-point matrix alone need not constrain rare displacements, as [WEB](../observer-budgets/WEB.md) illustrates. Here the characteristic function at frequency $\theta$ is exactly $\exp[-\theta^2W_\rho(f,f)/2]$. At $\lambda=1/3$ any fixed finite product of such Weyl operators agrees in mean absolute expectation with its BD comparator to $O(1/T)$ by the Weyl phase, the Lipschitz exponential on nonnegative variances and polarisation. Thus fixed menus of this type have no persistent gap on the successful branch.

Can we distinguish the three regimes without putting detectors outside each other's future horizons? Use a nonnegative smooth function $F$ of flat spacetime integral one supported in $|t|<1$, $|\mathbf y|<1$. Set

$$
 f_j=u^3\delta^{-4} F((u-1)/\delta,(\mathbf x-\mathbf x_j)/\delta).
$$

Take $J=100^3$ centres on a cubic grid of spacing $d=1/400$ centred at the origin, all inside radius $1/4$. Let $B$ be the flat massless vacuum variance of $F$, finite and positive by rapid Fourier decay and its nonzero integral at zero. Fix

$$
 0<\delta\le\min(d/8,\pi\sqrt B\,d/100),\qquad
 v_0=B/\delta^2,\qquad \theta^2=2/v_0 .
$$

All these sizes stay fixed as density increases. The supports are pairwise spacelike. Every support can send a light signal to the origin by $u=1/2$, with time to spare in the continuum geometry. Widely separated late-time readings would not generally share a collector. Conformal scaling gives exactly $v_0$ for the BD variance.

Write $q=\sqrt{1+2b}$, $\alpha=(q+q^{-1})/2$, $\beta=(q-q^{-1})/2$. In the critical limit, after the conformal factors have cancelled against the tests, the symmetric kernel is

$$
 \alpha K(u-v,r)-\beta K(u+v,r),\qquad
 K(s,r)=\frac1{4\pi^2(r^2-s^2)}
$$

away from its cones, with the real principal value on them. This follows by expanding the two trigonometric products and integrating the flat Fourier kernel with a vanishing exponential regulator. The reflected term in a single support has timelike argument, hence $K<0$. By nonnegativity of $F$ and the largest eigenvalue of the relative covariance,

$$
 \frac{3}{\sqrt8}\,v_0\le\alpha v_0\le v_{\rm crit}\le qv_0\le\sqrt5\,v_0 .
$$

For the subcritical case every individual profile and every sum or difference of two distinct profiles has nonzero $S_f$. Near zero frequency the single profile has positive sine transform divided by $k$ at zero and the translation factors cannot cancel on an open ball. Thus their bounded characteristic functions vanish in probability and in mean.

Score the binary effect $(1-\cos(\theta\phi(f_j)))/2$ once in each region. Its limiting mean is $(1-e^{-v/v_0})/2$ for finite variance $v$. The resulting ranges are disjoint.

| Recipe | Limiting click probability | Classify by observed fraction |
|---|---:|---:|
| $\lambda>1/6$ | 0.31606… | below 0.321 |
| $\lambda=1/6$ | between 0.32688 and 0.44657 | 0.321 to 0.470 |
| $\lambda<1/6$ | 0.5 | above 0.470 |

No independence of field values is needed. For the two finite limits, the cross covariance $C$ of distinct fields has magnitude at most $1/(\pi^2d^2)$. The direct denominator $r^2-(u-v)^2$ is at least $d^2/2$, the reflected denominator has magnitude above one and $2\alpha+\beta<4$. Hence $|\theta^2 C|\le2\times10^{-4}$. The click covariance equals $e^{-\theta^2 v}(\cosh(\theta^2 C)-1)/4\le10^{-8}$ by the joint Gaussian formula. In the divergent case the sum and difference calculation gives zero limiting click covariance. Thus the limiting variance of the fraction is at most $1/(4J)+10^{-8}=2.6\times10^{-7}$. The margin exceeds 0.004 in every case. Chebyshev gives limiting upper error at most 0.01625, including the randomness of the web. There is no density of onset here. Total variation error $\eta$ in the entire joint readout would add at most $\eta$ to this bound.

## What remains open

This is a comparison of prescribed states in a free model. It assumes access to many small smooth profiles with known centre, normalisation and zero mean. It supplies no operational energy bound. [D169](../../registry/directions.toml) still needs a local interaction, control of the induced effects and a causal update. [G35](../../papers/gravity/gravity-35/manuscript.tex) and [G38](../../papers/gravity/gravity-38/manuscript.tex) price particular massive flat-space quadratic receivers under a free-energy ceiling. Neither supplies such a probe or a prohibition here. The sampling density is not identified with their momentum cutoff. [G33](../../papers/gravity/gravity-33/manuscript.tex) studies a different long-duration limit at fixed density in flat space and supplies the target by hand in its expanding-patch construction. No observation of cosmic noise or test of gravity follows. An actual instrument would have to control the joint law within the available horizon, including collection and calibration, before this example could be used experimentally.
