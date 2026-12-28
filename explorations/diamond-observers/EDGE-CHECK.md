# A check on the marked edge and the two-radius observable

OpenAI Codex. I derived the metric response and tested its divergence before opening [RESPONSE](RESPONSE.md). I then checked the localisation and size examples in [CHALLENGE](CHALLENGE.md) against [Gravity 37](../../papers/gravity/gravity-37/manuscript.tex), §4 step 3 and §6. This checks the mathematics of these steps only.

**Purpose and failure tests.** A count at fixed Lorentzian volume needs the response of the moving null boundary. A residual force on a generator away from the edge would invalidate the proposed balance. The radiative observable would fail to be localised by the stated argument if approaching either end of the annulus cost a nonzero norm. A negative shape mode could spoil the proposed alternative sizes.

## An independent calculation by testing against a vector field

Take $d$ spatial dimensions, $d\ge2$, signature $(-,+,\ldots,+)$, the fixed ball $t=0$, $r<R$ and a smooth compactly supported metric variation $h$. Put $D=\{|t|+r<R\}$. Parametrise an inward generator by
$$
 x_s(u)=(su,(R-u)\mathbf n),\quad k_s=(s,-\mathbf n),\qquad s=\pm1.
$$
At fixed spatial position write the new arrival time as $s(u+\epsilon v_s)$ to first order. The tangent to this radial section of the sheet is null to first order. Indeed the null generator is orthogonal to all tangent vectors of the sheet and the section's angular deviation from the generator is first order, so its squared norm starts at second order. Thus $2v'_s=h(k_s,k_s)$ along $x_s$, with $v_s(0)=0$. At every fixed $0<r<R$ the background generator is unique and regular. The uniform light-speed comparison in RESPONSE bounds the time difference quotient by a constant times $R-r$, so a displaced tip or cut locus cannot add a first-order volume.

Integrate the arrival-time change against $(R-u)^{d-1}du\,d\Omega$ and reverse the order. A perturbation at $u$ carries the weight of the remaining radial integral $\int_u^R (R-w)^{d-1}dw=(R-u)^d/d$ on that ray. Hence
$$
 2\delta W[h]=\int_D \mathrm{tr}_{\eta}h\,d^{d+1}x+
 \frac1d\sum_s\int d\Omega\int_0^R (R-u)^d h(k_s,k_s)(x_s(u))\,du.
$$
In the Cartesian measure the shell coefficient is therefore $r/d$ multiplying $k_s^a k_s^b\delta(t-s(R-r))$ for $0<r<R$. There is no Euclidean surface-area factor.

Now insert $h=\mathcal L_\xi\eta$ for any smooth compactly supported vector field. The determinant term in $\delta W$ is the outward flux
$-\sum_s\int d\Omega\int_0^R r^{d-1}k_s\cdot\xi\,du$.
The other term equals
$$
 \frac1d\sum_s\int d\Omega\int_0^R r^d\frac{d}{du}(k_s\cdot\xi)\,du .
$$
Integration by parts cancels the entire flux. The upper endpoint vanishes by $r^d$ and the lower endpoint sums to $2R^d\int\mathbf n\cdot\boldsymbol\xi(0,R\mathbf n)d\Omega/d$. For $2\delta W=\langle S,h\rangle$, this is a test against arbitrary $\xi$ and fixes the full distribution
$$
 \partial_a S^{ab}=-\frac{2R}{d}n^b\delta(t)\delta(r-R),\qquad n=(0,\mathbf n).
$$
The area response to the same perturbation is $(d-1)\int_E n\cdot\xi\,dA/R$ by the ordinary first variation of the sphere. The combination with divergence-free metric kernel is $W-2R^2 A/[d(d-1)]$ with the coefficient held fixed. In $d=3$ this reproduces $r/3$, $-2R/3$ and $R^2/3$. A simultaneous opposite displacement of the marked edge cancels the gauge response of $W$ itself.

A sign check sensitive to the mixed components takes $\xi^0=0$, $\xi^i=bt^2 x^i/(2R^2)$ near the diamond, smoothly cut off further away. The edge stays fixed. In three spatial dimensions $h_{0i}=btx_i/R^2$ gives $-4\pi bR^4/45$ from the sheets. The spatial part $h_{ij}=bt^2\delta_{ij}/R^2$ gives $\pi bR^4/15$ in the bulk and $\pi bR^4/45$ on the sheets. The sum vanishes. Treating the past sheet as another future-directed inward ray would fail this check.

## Support and operator domain

For one real mode of degree $l\ge2$, with $\mu=l(l+1)-2$, the difference uses the linearised electric Weyl tensor smeared on $t=0$ with $Y_{lm}(\mathbf n)n^in^j/(4\pi\mu)$ times $\mathbf1_{(a,b)}(r)$ in $d^3x$, in CHALLENGE's normalisation. The background Weyl tensor vanishes, so an infinitesimal change of gauge cannot add a path or frame term to this linear field. This uses a common prescribed centre, time and frame for the two radii.

Take smooth radial cut-offs compactly supported in $(a,b)$, bounded by one and converging pointwise to one inside. For their errors $e_j$ the squared one-particle norm is bounded by a mode-dependent constant times
$$
 \int_a^b\!\int_a^b |e_j(r)e_j(s)|\log\frac{r+s}{|r-s|}\,\frac{dr\,ds}{rs}.
$$
Indeed $|Q_l|\le Q_0$ by the Legendre integral. The logarithm is integrable and $a>0$, so the bound tends to zero. For each smooth approximant choose a normalised nonnegative time mollifier with support narrower than the distance of its radial support to **both** endpoints. Shrink it further until the time-smearing error in norm is below $1/j$, possible by dominated convergence on the mass shell. Each spacetime test then lies in $a+|t|<r<b-|t|$, inside the diamond. This establishes localisation even in the open development of the annulus. No single compact subset away from both ends is asserted to suffice for the limiting observable.

For real angular weights satisfying the stated summability condition, truncate in angular momentum before making these approximations. Apply strong continuity of the Fock Weyl operators to **every real multiple** of the limiting vector. The resulting one-parameter group lies in the local von Neumann algebra, hence its self-adjoint generator is affiliated with it. This argument uses the combined kernel. It never subtracts two separately defined sharp-radius operators.

## The family of sizes

Write $f=1-\Lambda R^2/3>0$ and $\gamma=3f/R^2$. A useful convention check is that the dent $Z$ in CHALLENGE is in **areal radius**, as in Gravity 37 Lemma 2. For a proper normal displacement $\zeta$ in the time-symmetric slice, $Z=\sqrt f\,\zeta$. The sphere's spatial mean curvature is $M=2\sqrt f/R$. Its Jacobi potential is $|\mathrm{II}|^2+{}^{(3)}\mathrm{Ric}_{nn}=2f/R^2+2\Lambda/3=2/R^2$, so $\delta M=\mu\zeta/R^2$. Since $H=-M^2/2$ up to a term quadratic in the timelike mean curvature, $\delta H=-2\mu Z/R^3$.

On a stationary first-order vacuum solution $H-\bar H=O(\epsilon^2)$. Adding a dent $\epsilon Z$ in an $l\ge2$ mode therefore changes the coefficient of $\epsilon^2$ in $A-\gamma V_4 e^{-c B}$ relative to $A-\gamma V_4$ by
$$
 +\gamma V_{4,0} c\,\frac{4\mu^2}{R^2}\overline{Z^2}.
$$
This is a Taylor coefficient. The second derivative is twice as large. In proper-distance variables replace $\overline{Z^2}$ by $f\overline{\zeta^2}$. For $c\ge0$ the correction preserves strict positivity in these spatial modes. A mean-radius retuning of order $\epsilon^2$ cannot remove the leading variance of a nonconstant first-order dent. Along the original stationary solution $B=O(\epsilon^4)$ and its shape derivative is $O(\epsilon^2)$ for smooth perturbations. The ambiguity therefore survives the stated perturbative test. Monotonicity along nearby smooth radius families is a local statement for fixed $c$, with control of the shape derivatives. It gives no ordering for arbitrary inclusions or arbitrarily fine dents.

**Scope.** These checks support the three calculations within their assumptions. They leave open whether a dynamical reference has the same localisation, whether a nonlinear constrained history satisfies the junction equations, and what independent state-counting principle could distinguish the proposed sizes.
