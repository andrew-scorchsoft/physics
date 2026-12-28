# One density for a whole class of time profiles

D115 · 27 December 2026 · [Test plan](PLAN114.md) · [Search](PRIOR115.md) · [Population scan](SCAN105.md)

**Claim conditional on the earlier G21 estimates.** Fix the five ordinary poses of [SCAN105](SCAN105.md) at $R=4$, the cube windows, a common spatial cutoff flat near the hulls, and a logarithmic band with fixed comparison constants. Absorb the multiplier into $F=bH$ so the intensity on the hulls is
$$
 \rho\{1+4F(t-2)(z^2-y^2)/X\}.
$$
For fixed $\delta>0$ and $M<\infty$ take odd real $F$ supported in $|s|\le 3/2-\delta$, with
$$
 \max_{0\le j\le 37}\|F^{(j)}\|_\infty\le M.
$$
It suffices that these are weak derivatives on the real line, using the continuous representative. In particular the class can include limits of smooth functions in the uniform norm with the displayed common derivative bounds. Put $a_j=\int s^j F^2$. Then the two population estimators in SCAN105 (2) satisfy simultaneously
$$
 \sup_F |a_{j,X}-a_j|\le C X^{-1/2}\qquad(j=0,2)
$$
for all sufficiently large $X$ in the band. The constant and onset depend on the fixed data above. The derivative count is a sufficient budget with slack. This claim concerns the true signed inverse. It supplies no numerical value for $C$ or the onset.

If $a_0\ge E>0$, then eventually $a_{0,X}\ge E/2$ uniformly and
$$
 \sup_F |a_{2,X}/a_{0,X}-a_2/a_0|
 \le (2/E)\left[1+(3/2-\delta)^2\right]C X^{-1/2}.
$$
The two estimators have a common positive scalar factor, so their ratio uses only the five population variances. No measured homogeneous divisor is needed in that ratio. The claim for moments themselves uses the population calibration.

## 1. A finite regularity budget for the diamond

First take $F$ smooth and allow a gap margin $\delta/2$. Keep all cutoffs, boosts, windows and poses fixed. Write $g$ for the compact extension of $4F(t-2)(z^2-y^2)$ in rescaled boosted variables in [BULK §2](BULK.md). Its $H^{37}(\mathbb R^4)$ norm is bounded uniformly by the derivative budget and fixed support. Thus
$$
 \int (1+|\xi|)^{34}|\widehat g(\xi)|\,d\xi\le C
$$
by Cauchy–Schwarz, since $2(37-34)>4$. In the smooth symmetric extension of the diamond average there, a tip derivative of the linear phase costs $O(1+|\xi|)$, and a derivative on the scalar argument $r(t)^2\xi^\top M(w)\xi$ costs $O((1+|\xi|)^2)$ on the compact tip set. The continued cosine average and each of its first 17 derivatives are bounded on the whole real axis. Thus derivatives through order 17 of the cut-off average $A$ are bounded by the preceding integral even at the null boundary. The two cutoffs ensure a common compact support in eight variables. A second Cauchy–Schwarz estimate using $2(17-12)>8$ gives
$$
 \int (1+|\eta|+|\theta|)^{12}
       |\widehat A(\eta,\theta)|\,d\eta\,d\theta\le C. \tag{1}
$$
The same bound holds for the Fourier measure of the diagonal $q$ by pushing forward under $(\eta,\theta)\mapsto\eta+\theta$. Products use convolution and the submultiplicative weight. In particular the cost for $A^n$ is at most $C^n$, without taking $n$ derivatives of the time profile. Constants in the multiplier $1+q/X$ use an atom at frequency zero. Fixed real powers of this multiplier have uniformly summable binomial series in this norm for large $X$.

## 2. Where the earlier inverse estimates spend derivatives

The following audit uses the existing homogeneous bounds unchanged. Frequencies below are those of the **coefficients** in (1), in rescaled variables. All costs are powers of one plus the sum of the relevant frequency lengths.

* [QUADRUPOLE §§1–3](QUADRUPOLE.md) uses the exact diagonal cancellation and moves a modulation through the homogeneous inverse at cost two powers, equation (2). Its largest scaled Sobolev order needed for the fields is five. An output shift therefore costs at most seven powers and an input shift five, or twelve together even if counted separately. The terminal single changed edge uses two frequency powers of the backward field, already bounded by order five via Cauchy–Schwarz. A further multiplication on that field costs at most two powers of the *new* coefficient. The time decomposition in that terminal estimate is summed with exponential damping. Multi-mark and atom estimates use the absolute radial envelope and bounded coefficients. The exponential in the number of marks does not involve derivatives of that order.
* [COLUMNS §§1–4](COLUMNS.md) uses a conjugated modulation of cost two on $L^2$, or $5/2$ with the spatial weight. An ordinary modulation costs at most $1/2$ with that weight. Three simultaneous scaled translation derivatives suffice in (7)–(8). These derivatives hit ordinary input fields or multiply the separated phases by powers of their **total** frequency. The weight for a sum is bounded by the product of the weights on the factors. One can thus allow three extra powers on every factor, independent of the length of the product. The translated-column series uses no derivative of a cone indicator. In particular one can integrate the absolute Fourier coefficients before taking the supremum in the starting point.
* In [EVEN91 §4](EVEN91.md) freezing the degree-one and degree-two column terms uses the commutator in COLUMNS (2), costing three powers, or the bound on a modulation difference costing one. Only a single difference is taken at a time by telescoping. The conjugated modulation to its left in a different operator factor has its own Fourier weight. A starting derivative adds one power. These estimates and the unexpanded geometric tail all fit within (1). The profile occurs separately in each factor and the exponential constants are absorbed for $1/X$ sufficiently small. This also proves uniformity for the reversed calculation.

These uses occur in separate bounds. For example, translated derivatives of endpoints in COLUMNS use the ordinary operator on the differentiated input or the differentiated operator on a lower derivative of the input. They do not apply the freezing commutator to a fifth-order Sobolev estimate. The radial coefficients, spatial frequency cutoff estimates and operator bounds without the inserted smooth factors are independent of $F$.

## 3. From the signed reduction to the uniform rate

In [RESPONSE §§2–3](RESPONSE.md) choose the extra damping $a/X$ once using the uniform visit bound of §2 above. The prefix and terminal sums then have the same polynomial losses in $X$ for every member of the class. The lower bound for the homogeneous variance in [LOCATION](LOCATION.md) is profile-independent. Relative errors in the reduction are therefore smaller than any fixed inverse power as in EVEN91 §2. The restriction to central orders and end depths at most $Lh$, $h=(\log X)^3$, uses a common majorant mass **bound** $1+C/X$ and a common exponential moment bound, with each individual displacement majorant taken for that profile. No integral of a supremum over profiles is needed. The fixed gap puts both ends in the homogeneous region uniformly.

The projected partial-sum estimates of EVEN91 §3 are homogeneous apart from the numerical bounds on inserted masses. Sections 4–6 use §2 above, a uniform lower bound on the relative intensity, and the bounded first derivatives of $g$ in the comparison to the line. The zero line integral holds exactly in both orientations by oddness about the time centre. The neighbourhood of the aperture is fixed by the common cutoff. In particular the single exceptional insertion gains the same $O((\sqrt X+h)/X)$ after sign averaging. The zero-line form of EVEN91 §9 requires no new coefficient estimate.

For the rate, use the exact longitudinal ends in [SCAN105](SCAN105.md), rather than a limiting longitudinal profile. In the Taylor expansion there, the error in the sum of profile values is bounded by $C(1+(\mathcal M+h)^2/X)$ with $\mathcal M$ the centred step maximum. This uses only two bounded derivatives of the physical field and a bounded Riemann error on the line. The remaining factors in its equation (3) use bounded first derivatives. The replacement of transverse endpoint factors uses only the fixed window and the homogeneous estimates. The mixed term involving the affine end displacement cancels by permutation and reflection for every profile. Riemann errors for products of segment gradients and the kernels $\min(a,c)$ and $\min(a,c)-ac$ are uniformly $O(1/n)$ by the same two derivatives. The estimates replacing empirical step moments by their limits have no profile dependence. All the resulting scaled errors are bounded by a common $C X^{-1/2}$, including $h^2/X$ for large $X$. Finally [TURN103](TURN103.md) and SCAN105 use algebra, integration by parts and fixed nonzero divisors in the two linear forms. This gives the asserted uniform rate for smooth profiles. The ratio bound follows by subtraction using $0\le a_2/a_0\le(3/2-\delta)^2$.

## 4. Closure and the role of compactness

For weak derivatives as stated, convolve with an even smooth compactly supported approximate identity of radius below $\delta/2$. This preserves oddness and the derivative budget and converges uniformly. For a fixed sufficiently large finite apparatus the exact population variance is continuous in the uniform norm of the profile. Indeed, condition on a finite count in an enclosing box. Only the intensity weights in the configuration integrals change. On $m$ points there are at most $2^m$ ordered chains and the nominal step weights have a common finite bound. Each squared reading is thus at most exponential in $m$ up to a fixed constant, summable against the factorial count bound for bounded intensities. Dominated convergence proves continuity. The ordinary moments converge directly. Pass to the limit in the uniform moment bounds before taking a ratio. No energy floor is needed during mollification.

This class with a closed energy condition is compact in the uniform norm by equicontinuity and closure. For closure one may test the derivative inequalities distributionally against smooth functions of compact support and use $L^1$ duality. Compactness alone would not have implied the rate. The finite derivative audit is what prevents the constants from following increasingly fine oscillations. It permits searching for a finite certified setting without knowing the onset. It leaves open how small a regularity budget suffices and whether an explicit onset is computationally useful.
