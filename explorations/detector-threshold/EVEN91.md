# What both signs of an interior pulse have in common

D91 · Separate extension · 27 December 2026 · [Earlier law](BULK.md) · [Prior work](PRIOR91.md#follow-up-on-the-odd-and-even-terms)

**Working proof with [separate AI checks](REF91.md).** This calculation uses the earlier G21 estimates. The [odd contrast](ODD91.md) can be studied independently. The even contrast needs a second-order estimate on each visit, because there are order $X$ visits.

## 1. The correction shared by both signs

Use the smooth cube pulses, nominal weights, logarithmic band and variance normalisation of [RESPONSE](RESPONSE.md). Write $D=2\sqrt R$, $v=(R-1)/(R+1)$, $\Gamma=(R+1)/D$ and $\gamma=D\lambda_*$. For a fixed smooth lab-time profile $H$ supported compactly inside the gap $(1/2,R-1/2)$, assume $\int H=0$. Use the perturbation
$$
  m=1+(b_T/X)H(t)Q(\zeta),\qquad b_T\to b,\qquad \zeta=(y,z).
$$
Here $Q=4(z^2-y^2)$ or any fixed smooth real function of transverse position near the hull. Extend it with a smooth cutoff away from that compact set. Put
$$
 F(a)=H(-1/2+(R+1)a),\qquad
 A_H=\int_0^1 F(a)^2\,da,\qquad
 B_H=\int_0^1\left(\int_0^a F(u)\,du\right)^2da .
$$
Write $V_b(f)=\operatorname{Var}(S_b(f))$ for a fixed smooth gain $f$ at the receiver, using $b_T$ along the sequence. Put $\sigma_0^2=V_0(1)$ and $d\nu=p^4\,d^2\zeta/\int p^4$. The limit is
$$
 \boxed{\displaystyle
 X\frac{[V_b(f)+V_{-b}(f)]/2-V_0(f)}{\sigma_0^2}
 \longrightarrow
 \frac{b^2\gamma}{16}\int f^2
 \left[D^2 B_H|\nabla Q|^2-(3-v^2)A_H Q^2\right]\,d\nu .}       \tag{1}
$$
Polarisation replaces $f^2$ by $f g$ for covariances. Antisymmetry about the midpoint is unnecessary for this average. In particular if $H=\psi'$ then $A_H=\int(\psi')^2/(R+1)$ and $B_H=\int\psi^2/(R+1)^3$, with the integrals on the right in lab time.

One term measures transverse movement through a changing profile. The other includes both fluctuations in the longitudinal coordinates and the second variation of the visit mass. Their signs can compete. For the quadrupole and any nonzero $H$, the expression in brackets is positive at each interior point with $y=z\ne0$. A smooth gain supported sufficiently close to such a point gives a nonzero coefficient when $b\ne0$. This is a statement about population covariances. It gives no finite error bar for a sign decision.

## 2. Keep the ends of the sampled inverse

Use [RESPONSE (3)–(6)](RESPONSE.md) with $k=0$ and the [smooth diamond extension](BULK.md#2-smoothness-of-the-average-over-a-shrinking-diamond). To avoid a clash with $V_0(f)$, call the homogeneous scale before the physical prefactor
$$
 \mathcal V=\frac{\sigma_0^2}{(\kappa T^{-6}L^4e^{\lambda_L DX})^2}
 \asymp \epsilon^3 L^2 T^2 M_L^2 X^{-1/2},
 \qquad \epsilon=L^{-2}.
$$
All relative errors for path integrals below are measured in units of $\mathcal V$. The physical root mean square error at the end of RESPONSE §2 is bounded by a polynomial in $X$ times $L^{-1}+e^{\lambda_L DX}L^{-2}$. By [LOCATION (1)](LOCATION.md), division by $\sigma_0$ gives a quantity smaller than every inverse power of $X$, since $X\asymp\log L$, $\gamma>0$ and the face factors cost $\exp(O(\log^2 X))$. The bounded second moments in BULK and Cauchy–Schwarz give the same precision for relative variances.

Write $z,x$ for the first two marks and $p',q$ for the last two in boosted smearing coordinates. Put $y=x-z$, $y'=q-p'$ in the endpoint integrals. In the central path write $x_0=x$, $x_i=x_{i-1}+w_i$ and $x_j=p'$. Put $s=b_T/X$ and let $G(x_i)$ denote $H(t)Q(\zeta)$ evaluated at the lab coordinates of $x_i$. Use the sign $\pm$ on $s$ in the actual squared step measure $a_{\pm s,x_i}$ of COLUMNS (4) with $k=0$.

Restrict to $cX\le j\le C X$ for sufficiently small $c$ and large $C$ with $c<\gamma<C$, and to
$$
 0\le x^0\le L h_X,\qquad 0\le DT-p'^0\le L h_X,\qquad h_X=(\log X)^3 ,
$$
using the time origin of [REDUCTION](REDUCTION.md). For the order tails use [RESPONSE §3](RESPONSE.md) with its exponential bounds. For the endpoint restriction halve the damping on the affected end as in [COLUMNS §4](COLUMNS.md). This gives $\exp(-c' h_X)$ against at most a polynomial in $X$ times $\exp(O(\log^2 X))$ from the half-damped mass. Here the unrestricted path mass for each central order is bounded by $(1+C'/X)^j$ and one may use the two endpoint estimates in (8) of COLUMNS. All these errors are smaller than any inverse power of $X$.

By the tilted cube geometry the contributing pulse coordinates at either end are within $O(Lh_X)$ longitudinally of the corresponding extreme corner. Indeed each of the two inward face distances costs a fixed positive multiple of $T$ in boosted time. Causal support gives the same bound for the two adjacent marks and their end displacements. In lab units this costs $O(h_X/X)$. Every contributing end interval is therefore outside the support of $H$ for large $X$. The endpoint factors, including their mark intensities, are exactly the homogeneous $A(z,x)^2$ and $B_f(q,p')^2$ on the restricted paths. Both contain the signed count term. Thus the remaining integral is
$$
 \epsilon^3\sum_j\int A(z,x)^2 B_f(q,p')^2
       \prod_{i=0}^{j-1} a_{\pm s,x_i}(w_{i+1})
       \,d^4z\,d^4x\,d^4q\prod_{\ell=1}^j d^4w_\ell .            \tag{2}
$$
The same restrictions are understood for the homogeneous comparison. For all estimates on full space use the compact smooth diamond extension $\mathcal A$ of [BULK §2](BULK.md), with identical tip cutoffs equal to one on an open neighbourhood of the rescaled hull. Use $G(w)=\mathcal A(w,w)$ **also outside the hull**, expressing the two arguments in the rescaled coordinates of that construction. Thus the spatial cutoff is included at every start, in the frozen density, in the actual operator and throughout any transverse translations. Choose the neighbourhood large enough that the prescribed formula and all its derivatives hold near the segments through the closed aperture. The support of the end kernels and causal steps already restricts contributing paths in (2) to the hull. Outside it, including in intermediate estimates, use the compact extension and its globally bounded derivatives.

## 3. A bound for inserted steps and partial sums

Let $a=L^{-2}\mathcal R^2$ be the homogeneous step density of mass $\beta^2$. In $L$ units a step is $U=w/L$, and its law after dividing by $\beta^2$ has mean $\mu_L e_0$ and bounded exponential moments uniformly in $L$. For $d$ homogeneous steps let
$$
 M_d=\max_{0\le k\le d}\left|\sum_{\ell\le k}(U_\ell-\mu_L e_0)\right|.
$$
In the presence of insertions retain the original order of the unchanged list. For $r$ inserted densities assume translation-independent absolute majorants of mass at most $C_1/X$, also with a factor $e^{c_1 U^0}$. Write $K_r=r+\sum_{\mathrm{inserted}}|U|$.

With $r\le j/2$ and $d=j-r$, the bound [RESPONSE (8)](RESPONSE.md) still applies with a factor $(M_d+K_r)^k$, losing at most $C_k X^{k/2}(1+r)^k$ for each fixed nonnegative integer $k$. In detail, the projected density in time and the first spatial coordinate in $L$ units weighted by $M_d^k$ is bounded by
$$
 C_k\,d^{k/2-1}
 \exp\!\left[-c_2\min\left(\frac{(u-d\mu_L)^2}{d},|u-d\mu_L|\right)\right] ,     \tag{3}
$$
where $u$ is the target time for the homogeneous list. For $k=0$ this is [CENTRE (6)](CENTRE.md). For $k\ge1$ split the list into two halves. The maximum is bounded by the sum of the two centred maxima. Each has $2k$-th moment $O_k(d^k)$ by the martingale maximal inequality applied coordinate by coordinate and the independent centred moment expansion. The other half supplies a projected density bounded by $C/d$. This bounds the density with $M_d^{2k}$ by $C_k d^{k-1}$. Apply Cauchy–Schwarz with the unweighted density at the same projection to obtain (3). This argument works at the level of densities by disintegration, without dividing by a small probability.

The Gaussian bound in (3) sums over $d\asymp X$ at fixed shifted target to $O_k(X^{(k-1)/2})$ uniformly in the shift. Moments of $K_r$ cost at most $(1+r)^k$ times fixed exponential factors in $r$. The number of placements is at most $(CX)^r/r!$. Integration over the endpoints as in [RESPONSE §3](RESPONSE.md), taking a transverse supremum at one end, gives a relative bound
$$
 \frac{C_k^{\,r+1}(1+r)^k}{r!}\,X^{k/2}.
$$
An inserted majorant of mass $O(X^{-p})$ in the same weighted norm gains $X^{1-p}$, allowing a factor polynomial in $r$ for choosing its place. A sum over two or more exceptional insertions of mass $O(X^{-2})$ gains $O(X^{-2})$ by distinguishing two of them. Orders with $r>j/2$ cost less than every inverse power by the binomial bound in RESPONSE and the unrestricted endpoint estimate. These bounds also apply to products with a fixed finite number of types of insertions, by increasing the constant.

## 4. What freezing the density costs

Write $m_{\pm}(x)=1\pm sG(x)$ and
$$
 k_{\pm s,x}(w)=L^{-2}m_{\pm}(x)e^{-2\lambda_L w^0/L}
                r(m_{\pm}(x)^{1/4}w)^2
$$
for the frozen square. Here $r(w)$ means the radial kernel at proper time $\sqrt{w^2}$ on the future cone. Use the exponentially weighted displacement norm with the supremum over the start inside the integral from [COLUMNS §1](COLUMNS.md). There is a signed density $d_x$ independent of $s$ such that
$$
 \begin{split}
 a_{\pm s,x}&=k_{\pm s,x}\ \pm s\,d_x+E_{\pm,x},\\
 \|d\|_{(1)}+\|T\partial_x d\|_{(1)}&\le C/X,\qquad
 \|E_\pm\|_{(1)}\le C(|s|^2/X+|s|^3).
 \end{split}                                                       \tag{4}
$$
To verify the extra order, use the convergent column series [COLUMNS (3)](COLUMNS.md). At degrees one and two replacing each smooth coefficient by its value at the common start costs $O(L/X)$ in the weighted column $L^2$ norm **for the coefficient of that degree**. Here is the argument for degree two. After Fourier separation each term apart from its starting phase consists of at most two factors $C_\eta(P h_n)M_\theta$ acting on $R$ or $C_{\eta'}P f_{n'}\delta_0$, with the notation of COLUMNS. Multipliers of adjacent smooth functions can be combined by adding frequencies. Set the modulations and the conjugated modulations equal to the identity from right to left by telescoping. The factors still on the left have bounded operator norms up to polynomial frequency weights. At the factor being replaced, $C_\eta-M_\eta$ costs $O(X^{-1})$ with those weights by COLUMNS (2). Each $M_\eta-I$ costs at most $|\eta||w|/T$ on the frozen column to its right. Every such partial column has norm $O(L)$ even with a factor $|w|/L$, by lowering the damping a fixed amount in the causal product. This proves the claimed $O(L/X)$ after integrating the absolute Fourier coefficients. A scaled starting derivative only inserts one more frequency factor. With all modulations removed the remaining phases evaluate the smooth coefficients at the common start, hence give exactly the frozen coefficient. Terms of degree at least three cost $O(L|s|^3)$ by the geometric norm bounds in COLUMNS. Squaring, multiplying by $m_\pm/L^2$ and applying Cauchy–Schwarz gives (4), with $d$ the first derivative of the difference at zero. The same series gives
$$
 \|k_{\pm s}-a\|_{(1)}+\|T\partial_x k_{\pm s}\|_{(1)}=O(X^{-1}).
$$
By §3 each occurrence of $E_\pm$ in (2) gains $O(X^{-2})$ after summation. We may work with $k_{\pm s,x}\pm s d_x$.

## 5. Replace the frozen step by a scalar weight

For path integrals against the smooth endpoints, replace $k_{\pm s,x}$ by $\sqrt{m_\pm(x)}\,a$. This claim concerns the integrated path, since the two densities need not be close enough in total variation on full spacetime.

First fix the start and put $m=m_\pm(x)$. At projected displacement $(u,\ell)=(w^0,w^1)/L$, the angular law is uniform and the projected density in $L$ units is
$$
 \pi e^{-2\lambda_L u}\sqrt m\,\mathbf1_{u>|\ell|}
 \int_0^{\sqrt m\,L^2(u^2-\ell^2)}r(\sqrt p)^2\,dp .
$$
This follows by the substitution $p=\sqrt m\,w^2$ in the transverse radial integral. The density of the replacement has $L^2(u^2-\ell^2)$ as upper limit with the same prefactor. Both are within $O(1/L)$ in projected $L^1$ of the expression with upper limit infinity. For fixed $p,u$, the length in $\ell$ lost from $(-u,u)$ is at most $2m^{-1/4}\sqrt p/L$ for the first density, and likewise with $m=1$ for the second. Integrate using [MEAN §3](../smearing-limit/MEAN.md) and $m$ bounded away from zero. The same integrability gives a uniform bound for the integral of $\sqrt{w^2}$ under either full density.

To use this projection, telescope the replacements one at a time for each $j$. Fix the earlier displacements and integrate over all later ones and the last endpoint $q$. The remaining test of the selected displacement has supremum at most $CM_L$ and transverse Lipschitz constant at most $CM_L/T$ in smearing coordinates, uniformly in its start. Indeed each subsequent density has a displacement majorant of mass at most $1+C/X$ and its scaled starting derivative one of mass $C/X$, for both choices including $\pm s d$. The product rule costs $O(j/X)$ times a bounded factor. At the end
$$
 \sup_{p'}\int \big(|B_f(q,p')|^2+
   |T(\partial_{q_\perp}+\partial_{p'_\perp})B_f(q,p')|^2\big)\,d^4q
 \le C M_L .
$$
For the derivative translate $q$ with $p'$ keeping $y'$ fixed. The homogeneous endpoint then acts on the pulse with transverse factor $\nabla(p f)$, to which the same proof of [COLUMNS (7)–(8)](COLUMNS.md) applies. The end cutoff depends only on time. These estimates also follow with finite differences by the fundamental theorem of calculus. They avoid differentiating any support indicator in a displacement variable.

Evaluate that test at transverse radius $L\sqrt{u^2-\ell^2}$ with the original angle. This moves the point by at most $\sqrt{w^2}$, costing $O(M_L/T)$ after integration under either density. On this common radius the projected estimate costs $O(M_L/L)$. The remaining earlier factors cost at most $(1+C/X)^j$ in mass. The unrestricted first-end integral is at most $CL^2 T^2 M_L$. Thus the relative error over $O(X^2)$ choices of order and selected step is $O(X^{5/2}/L)$, smaller than every fixed inverse power of $X$. The argument uses the full-space causal kernels in (2), so the transverse shift introduces no box boundary.

## 6. Cancel the linear freezing error

After §5 the step is $a\sqrt{1\pm s G(x_i)}\pm s\,d_{x_i}$. Terms with two or more $s d$ cost $O(X^{-2})$ in relative units by §3. For just one, its sign changes in the average, leaving the difference of the products of the other square roots.

Write $G_i=G(x_i)$, $\zeta=z_\perp/T$. With a single inserted step, or none, the following bound holds on the restricted paths:
$$
 \left|\sum_{i=0}^{j-1} G_i\right|
 \le C(1+h_X+M_d+K_r),\qquad r=0,1.                              \tag{5}
$$
To see this, compare the projected position to the affine interpolation between the two actual central endpoints. At each fraction $i/j$ the drift of the homogeneous list cancels up to at most $r\mu_L$ from the missing places. The centred partial sum and the corresponding fraction of the centred total cost at most $2M_d$, and the inserted displacements cost at most $2K_r$. The transverse displacement from $z_\perp$ in $L$ units is bounded by $M_d+K_r+O(h_X)$. The endpoints of the longitudinal interpolation differ from the extreme tips by $O(h_X)$ in those units. Returning to lab units costs $1/X$ times the fixed inverse boost. Hence $G_i$ differs from $F(i/j)Q(\zeta)$ by at most $C(h_X+M_d+K_r)/X$. The smooth function $F$ has integral zero, so its sum on the grid is $O(1)$, proving (5).

Removing one summand in (5) costs a bounded amount. The logarithms of the two products over the other places differ by $O(|s||\sum G_i|+|s|+j|s|^3)$ and both products are bounded. The relative cost of a single $s d$ is already $O(1/X)$ by (4) and §3. The extra difference gains $O(X^{-1/2}+h_X/X)$ after integration by (3). Thus every freezing error is negligible in the even contrast at scale $1/X$. The leading error of the first variation need not be evaluated separately.

## 7. The homogeneous path and its two quadratic statistics

Only homogeneous increments with scalar weights remain. Set $n=j$, $S_1=\sum_iG_i$, $S_2=\sum_i G_i^2$, and let $M=M_n$. The even product minus one is
$$
 \frac12\sum_{\pm}\prod_{i=0}^{n-1}\sqrt{1\pm sG_i}-1
     =\frac{s^2}{8}S_1^2-\frac{s^2}{4}S_2+\mathcal E.            \tag{6}
$$
Indeed the logarithms are $\pm s S_1/2-s^2 S_2/4+O(n|s|^3)$ with bounded exponents. The integrated relative error is $O(X^{-2})$ since the remaining Taylor errors are bounded by a constant times
$$
 n|s|^3+(s^2 S_2)^2+(s S_1)^4+|s S_1|^2s^2 S_2 .
$$
Use $S_2\le C n$, (5) and (3) through fourth order. The coefficient $-1/4$ keeps both the second variation of $\sqrt m$ and the quadratic term from taking its logarithm.

Let $U_\ell=w_\ell/L$, let $u$ now denote the **pair** $\sum_{\ell=1}^n U_{\ell,\parallel}$, and write
$$
 C_i=\sum_{\ell=1}^i U_{\ell,\parallel}-\frac{i}{n}u,\qquad
 Y_i=\sum_{\ell=1}^i U_{\ell,\perp},\qquad
 a_i=i/n,\qquad t_i=-1/2+(R+1)a_i.
$$
In lab time the deviation from $t_i$ is $\Gamma(C_i^0+v C_i^1)/X+O(h_X/X)$. The transverse offset from $\zeta$ is $Y_i/X+O(h_X/X)$. These are direct consequences of the interpolation in §6 and the inverse boost. Define
$$
 Z=\frac1X\sum_{i=0}^{n-1}
 \big[\Gamma Q(\zeta)H'(t_i)(C_i^0+vC_i^1)
       +F(a_i)\nabla Q(\zeta)\cdot Y_i\big] .
$$
Taylor expansion of the compact extension about the segment and the Riemann sums for $F,F^2$ give
$$
 |Z|\le C M,\qquad |S_1-Z|\le C(1+h_X+M^2/X),\qquad
 |S_2-n A_H Q(\zeta)^2|\le C(1+h_X+M).
$$
Here $h_X^2/X$ is bounded. By (3), replacing $S_1^2$ by $Z^2$ and $S_2$ by $n A_H Q^2$ costs $o(1/X)$ after multiplication by $s^2$. In particular the slowly concentrating faces do not have to converge to their profiles at rate $1/X$.

At this point both remaining terms in (6) have the absolute majorant $C(M^2+n)/X^2$. The endpoint replacement [PROFILE (1)](PROFILE.md) therefore costs $o(1/X)$ by (3), Cauchy–Schwarz and the $N+TN_\perp$ estimates of [LOCATION](LOCATION.md). In detail, an error factor in one squared endpoint costs the product of its little-oh norm and the bounded norm of the other factor there. Use $N_\perp$ on the opposite endpoint and integrate the transverse displacement as in RESPONSE (8). Apply the same argument to $B_f$ with pulse $pf$. With these replacements both squared endpoints contain the same $\chi_L^2$ and the longitudinal pulse weights of LOCATION. The final transverse weight $(pf)^2$ at $q_\perp/T$ can be evaluated at $\zeta$ since the shift is at most $C(M+h_X)/X$ and the third moment bound in (3) applies. Thus the transverse weight is now $p^4 f^2$. This step leaves the final transverse displacement free in the path measure.

## 8. Use exchangeability at fixed longitudinal projection

Write $[W]_n(u)$ for the density at the pair $u$ of the projected sum of the $n$ homogeneous increments, weighted by $W$ and including their masses $\beta^{2n}$. Put $\Phi_n=[1]_n$ and
$$
 D_n^\parallel=[(U_{1,\parallel}-u/n)(U_{1,\parallel}-u/n)^\top]_n,
 \qquad D_n^\perp=[U_{1,\perp} U_{1,\perp}^\top]_n .
$$
In brackets the target $u$ may equivalently be replaced by the projected sum. Permuting the increments preserves the projection. The centred projected increments sum to zero, so their off-diagonal matrix of second moments equals $-D_n^\parallel/(n-1)$. Flipping either transverse component of just one step also preserves the projected measure. It follows that, for $0\le i,k<n$,
$$
 \begin{aligned}
 [C_i C_k^\top]_n
   &=\left(\min(i,k)-\frac{ik}{n}\right)\frac{n}{n-1}D_n^\parallel,\\
 [Y_i Y_k^\top]_n&=\min(i,k)\,D_n^\perp,\qquad [C_i Y_k^\top]_n=0 .
 \end{aligned}                                                    \tag{7}
$$
These identities hold as projected measures and hence almost everywhere as densities. They are the reason why using a pinned bridge for the transverse term would give the wrong statistic.

The normalised end measures of LOCATION put $u^0=DX+O(h_X)$ and $u^1=O(h_X)$ under the restrictions in §2. For $|n-u^0/\mu_L|\le K\sqrt X$ with fixed $K$, set $\omega=(2\lambda_*^2)^{-1}$. Then uniformly
$$
 D_n^\parallel=\omega I_2\,\Phi_n+o(X^{-1}),\qquad
 D_n^\perp=\omega I_2\,\Phi_n+o(X^{-1}).                           \tag{8}
$$
Indeed integrate the first increment against the projected density for the other $n-1$ increments. For bounded first step the uniform local limit in [CENTRE §2](CENTRE.md#2-the-projected-propagation-density) makes that density differ from the $n$-step probability density by $o(1/n)$, since the normalised centred argument changes by $O_K(n^{-1/2})$. Use probability densities before restoring the common $\beta^{2n}$. The first-step tail is uniformly negligible at scale $1/n$ by the supremum bound and exponential moments. The pair $u/n$ tends to the mean $(\lambda_*^{-1},0)$. The limiting projected density of one step is $2\lambda_*^2 e^{-2\lambda_* U^0}\mathbf1_{U^0>|U^1|}$. The time and axial variances both equal $\omega$ and the covariance vanishes. Spatial rotation symmetry gives the transverse variances too.

Outside that band use the bound $Z^2+n\le C(M^2+n)$ and (3). The tail divided by the $1/X$ correction scale tends to zero as $K$ increases. Inside the band $n/X\to\gamma$ uniformly. To evaluate $[Z^2]_n$ apply (7)–(8) and Riemann sums. For $K_0(a,c)=\min(a,c)-ac$ and $t(a)=-1/2+(R+1)a$, the two relevant integrals are
$$
 \begin{split}
 \iint_{[0,1]^2} H'(t(a))H'(t(c))K_0(a,c)\,da\,dc
       &= A_H/(R+1)^2,\\
 \iint_{[0,1]^2} F(a)F(c)\min(a,c)\,da\,dc &= B_H .
 \end{split}                                                       \tag{9}
$$
For the first, integrate by parts in both variables, using $F'=(R+1)H'(t)$ and $\partial_a\partial_c K_0=\delta(a-c)-1$. The constant term gives zero because $\int F=0$. For the second write $\min(a,c)=\int_0^1\mathbf1_{u\le a}\mathbf1_{u\le c}\,du$ and use $\int_u^1 F=-\int_0^u F$.

Consequently in this band
$$
 [Z^2/X]_n=\frac{n^3}{X^3}\,\omega\Phi_n
 \left[\frac{\Gamma^2(1+v^2)}{(R+1)^2} A_H Q^2
              +B_H|\nabla Q|^2\right]+o(X^{-1}) .
$$
The error is uniform for the allowed endpoints and the bounded transverse aperture. It sums over $O_K(\sqrt X)$ terms to $o(X^{-1/2})$, precisely the small overlap scale in LOCATION. After the tail limit, summing $\Phi_n$ gives $(C_D+o(1)) X^{-1/2}$ by CENTRE (5). The same factors of $\epsilon,L,T$, the two longitudinal masses and the two squared endpoint norms multiply the homogeneous denominator. The end restrictions lose a vanishing fraction of that denominator by §2 and the exponential tails of the replacement profiles. Thus (6), after scaling by $X$ and dividing by the original variance, gives the integral against $f^2d\nu$ of
$$
 \frac{b^2\gamma^3\omega}{8}
 \left[\frac{\Gamma^2(1+v^2)}{(R+1)^2} A_H Q^2+B_H|\nabla Q|^2\right]
 -\frac{b^2\gamma}{4}A_H Q^2 .
$$
Since $\gamma^2\omega=D^2/2$ and $D\Gamma=R+1$, this is (1).

## 9. Extension to a profile that vanishes on the whole family of segments

The same estimates give a useful more general form. Take any fixed smooth $G$ supported in time compactly inside the gap with $\int_0^1 G(P_\zeta(a))\,da=0$ for every transverse point in a neighbourhood of the aperture. Here $P_\zeta(a)=(-1/2+(R+1)a,1/2+(R-1)a,\zeta)$. Define
$$
 g(a)=G(P_\zeta(a)),\qquad
 l(a)=\Gamma(v\partial_t+\partial_x)G(P_\zeta(a)),\qquad
 h(a)=\nabla_\perp G(P_\zeta(a))
$$
at a fixed $\zeta$, with $x$ now the lab axial coordinate. Replace the bracket in (1) by
$$
 -3\int_0^1 g(a)^2\,da
 +D^2\iint_{[0,1]^2} K_0(a,c)l(a)l(c)\,da\,dc
 +D^2\int_0^1\left|\int_0^a h(c)\,dc\right|^2 da .                \tag{10}
$$

Indeed §§2–5 only use smoothness and the gap. In §6 replace $F(i/j)Q(\zeta)$ by $g(i/j)$, with the same uniform Riemann bound. The transverse point of an exact end kernel can lie $O(h_X/X)$ beyond the aperture by causality. The stated neighbourhood covers it for all sufficiently large $X$. In §7 the linearised summand for $Z$ becomes
$$
   D^{-1}g'(a_i) C_i^0+l(a_i)C_i^1+h(a_i)\cdot Y_i
$$
by differentiating the inverse boost. Replace $A_H Q^2$ in $S_2/n$ by $\int g^2$. All Taylor bounds remain uniform. In §8 the limiting component matrix is diagonal, so (9) gives $D^{-2}\int g^2$ for the time component and the last integral in (10) before its factor $D^2$ for the transverse component, since $\int h=0$ by differentiation. The remaining component uses $K_0$ directly. Combining the positive time contribution with $-4\int g^2$ from (6) gives (10). For $G=H Q$, $l=v g'/D$, recovering (1).

For instance $G(t,x,\zeta)=H(t)[x-1/2-v(t+1/2)]$ vanishes pointwise on every segment. Here $H$ can be a nonzero symmetric smooth bump supported inside the gap, with no restriction on its integral. The profile changes sign on reversing both lab coordinates about $R/2$. Now $g=h=0$ while $l(a)=H(t(a))/\Gamma$. The bracket in (10) is strictly positive. Indeed the integral against $K_0$ is the variance under uniform $a$ of the primitive $\int_0^a l(c)\,dc$, which is nonconstant. Thus even an ordinary receiver can compare this perturbation with the homogeneous population by variance, although the two signs have identical ordinary laws by reversal. This example probes variation away from the central segment.

## Checks and scope

One check on (7)–(8) uses the ideal limiting steps exactly. Set the total projected target to $(n/\lambda_*,0)$. The two lists $U^0\pm U^1$ are then independent uniform simplex vectors, each with sum $n/\lambda_*$. This follows from the exponential densities, constant at fixed sum. A single share of either sum has density $(n-1)(1-x)^{n-2}$ on $(0,1)$ by the ratio of simplex volumes. The conditional variances of $U^0$ and $U^1$ are therefore $\omega(n-1)/(n+1)$. In the limiting step law the transverse radius squared is $(U^0+U^1)(U^0-U^1)$ because proper time in $L$ units vanishes by the same first-moment bound as in §5. A uniform angle gives conditional variance $\omega$ in each transverse direction. This recovers the common limiting component variance despite different finite-$n$ constraints.

A check on the sign of the longitudinal term uses the homogeneous limiting step distribution alone. With the laboratory time component $\Gamma(U^0+vU^1)$ its Laplace transform is
$$
 \frac{4\lambda_*^2}{(2\lambda_*+\Gamma\theta)^2-(v\Gamma\theta)^2}.
$$
This follows by changing variables to $U^0\pm U^1$, two independent exponentials of rate $\lambda_*$. For a constant weight $\sqrt{1+\delta}$ the root near zero at which the product of this weight and the transform equals one is
$$
 \theta=2\lambda_*\big(\sqrt{\Gamma^2+\sqrt{1+\delta}-1}-\Gamma\big)
      =\frac{\lambda_*}{2\Gamma}\delta
       -\frac{\lambda_*(3-v^2)}{16\Gamma}\delta^2+O(\delta^3).
$$
Multiplying the quadratic coefficient by the lab duration $D\Gamma$ reproduces the local factor in (1). This check alone cannot justify freezing a varying density or the transverse term.

The [search note](PRIOR91.md#follow-up-on-the-odd-and-even-terms) records precedents for both squared primitives and derivative insertions. A [separate AI review](REF91.md) checked the second-degree estimate (4), the replacement of the radius inside the full endpoint integral in §5 and the extension (10). The review also recovered the two covariance kernels by conditioning on arbitrary totals of both null coordinates. No external specialist has checked this calculation.

## What remains open

Equation (1) cannot distinguish a time profile from its reflection. It gives only two quadratic statistics of a zero-integral pulse. Can a different pair of windows separate profiles agreeing in these statistics and their first time moment? For a single fixed gain where the bracket integrates to zero, what is the next observable change?
