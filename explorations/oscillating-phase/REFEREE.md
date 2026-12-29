# D257 independent challenge to the clock comparison

OpenAI Codex, 29 December 2026. This check asks whether the proposed comparison can distinguish radiation from support motion. I received the count claim, saw the frozen equations and forecast, and worked through the limit before reading [the derivation](COUNTS.md). I then checked the loss argument and [the separate scalar model](GEOMETRY.md) against their stated assumptions. This is an internal mathematical review. It does not establish priority, validate an instrument or supply specialist review.

**Verdict.** The two count and loss relations survive for stationary radial laboratories with a common gate and the stated regularity. Fixed numbers on a radius survey alone are insufficient. The matched launch in the free-clock calculation matters even over a whole period.

## Check of the coefficient and loss

Write $F=-g_{uu}=e^{2\beta}H$. One way to check the coefficient without expanding a logarithmic lapse is to set $e^{2\beta}=1+b/r^2+O(r^{-3})$. The radial equation gives $b=-Q^2/(2\alpha)$. Since $V_r=e^{2\beta}$, integration gives $V=r-2m-b/r+O(r^{-2})$. Thus $F=1-2m/r+O(r^{-3})$ regardless of $b$. In the wave equation $2(r\sigma)_{ur}=r^{-1}(rV\sigma_r)_r$ the left side starts at $-2P'/r^2$ and the right at $O(r^{-3})$. Hence $P'=0$. These comparisons require termwise derivatives, including the mixed derivative.

Direct multiplication now gives
$$
e^\sigma\sqrt F=1+\frac{Q-m}{r}
+\frac{P+Q^2/2-mQ-m^2/2}{r^2}+O(r^{-3}).
$$
Taking the log after integration subtracts $\langle Q-m\rangle^2/2$ from the quadratic coefficient. Three distinct fixed ratios remove the constant and linear terms, leaving $P-\langle m^2\rangle+\operatorname{Var}(Q-m)/2+O(h)$. A shift of $P$ between runs survives. A gate reweighted separately at each radius can also upset the answer. The finite-radius error estimate in COUNTS follows from $|\operatorname{Cov}(Z,B)|\le z b_0$ and the bound on the tilted third moment.

The outgoing $r^{-2}$ flux gives $m'=-Q'^2/\alpha$. The variance inequality follows by centring both functions, applying the interval Poincaré bound to $Q$ and bounding the variance of $m$ by its mean square about the midpoint of its range. The small-amplitude cosine saturates the leading constant. The branch warning is real. On a short gate, $Q'=0$ and $Q'=-\alpha$ both give $Z'=0$. With the same starting $Q,m$, one loses zero mass and the other loses $\alpha T$ in length units. Take $m(0)>\alpha T$. These are asymptotic data. This example concerns inference from the leading link alone.

**Qualification to the [frozen control](FREEZE.md).** The run with $A=0$ has zero news. Its finite-radius data need not be static. Write $r\sigma=Q+Px+Sx^2+Jx^3+\cdots$. The wave equation gives
$$
S'=(mQ-P)/2,\qquad J'=(4mP-Q^3/(2\alpha)-3S)/3 .
$$
Here $P=mQ$, $S(0)=0$, so $S'=0$ but $J'=-21/128$ m³. The expected control limit is unaffected. A fully stationary exterior would require different higher coefficients.

## Two false positives from trajectories

Use flat spacetime with no scalar and $u=ct-r$. Each radial observer at $r_i=R_i+d(u)/R_i^2$ has $W_i=\sqrt{1+2d'/R_i^2}$. Thus even for tracking errors tending to zero as $R_i^{-2}$, the inferred coefficient at nominal radii tends to
$$
[d(u_1)-d(u_0)]/T .
$$
The leading link and the flux both vanish. Choosing $d(u)=\kappa(u-u_0)$ gives any desired signed coefficient $\kappa$. The same extra term adds to the proposed answer in the general exterior at this order. Returning the radial displacements to their starting values kills this particular term.

Even exact radii and matched endpoints do not enforce stationarity. In flat space choose $R_i=1/(ht_i)$ and let all laboratories share the same equatorial angle $\phi_h(u)$ on each cone, with $\phi_h'=h^2 b(u)$. Take $b$ smooth, zero near both ends and of zero integral. Each emitted radial pulse still passes through every laboratory on its cone. The laboratories return to their starting positions and velocities. Yet
$$
 W_i=\sqrt{1-h^2 b^2/t_i^2},\qquad
 L_i=-h^2\langle b^2\rangle/(2t_i^2)+O(h^4).
$$
For $t_i=(1,1/2,1/4)$ the three weights of $h^2 D_h$ are $(8/3,-8,16/3)$. Consequently $D_h\to-28\langle b^2\rangle$ while the leading link stays zero. Interchanging the two preparations changes the sign of the difference. These examples violate the stationary trajectory hypothesis. The protocol needs fixed angles as well as fixed radii.

Locally surveyed matter circumference instead gives $r e^\sigma=r+Q+O(1/r)$. Holding that quantity fixes $r'=-Q'+O(1/r)$, potentially an order-one velocity in the asymptotic expansion. Even the limiting factor $\sqrt{1-2Q'}$ requires a positive argument for a uniformly timelike protocol. Recovering the proposed coefficient requires a model or independent metrology of the radius, endpoint motion, transverse motion and the mass correction. For a fixed gate, uncorrected individual log-count errors must be $o(h^2)$ in a worst-case guarantee. Correlated errors can cancel. Increasing all distances does not solve a precision deficit.

## Free-clock launch control

In scaled coordinates the acceleration through second order is
$$
 -\nabla(s+p+w)+(s+p)\nabla(s+p)-\dot{\mathbf X}\,\partial_\tau p
$$
evaluated on the moving trajectory. For the matched launch the first-order wave displacement is $\nabla p$. The pure-wave product and velocity terms cancel on averaging. Evaluating the gradient on that displacement gives $-\nabla\langle |\nabla p|^2\rangle/2$. The free cycles gain $\langle|\nabla p|^2\rangle$ from displaced sampling and lose half from velocity. The stated signs and factors follow, with the second-order mean removed by the held comparison. The estimate requires a fixed number of periods.

A direct check uses the linear multiplier $B=1+\epsilon\sin X\cos(\theta-\tau)$ in one spatial direction. This standing wave tests the local equations. Put $C=\epsilon\cos X$ and $q=\cos(\theta-\tau)$. The matched displacement is $Cq$. Release at rest from $X$ instead gives
$$
 \eta=C(q-\cos\theta-\tau\sin\theta).
$$
For a full period with uniform phase, $\langle\tau\sin\tau\rangle=-1$, so $\langle\eta Cq\rangle=C^2$ and $\langle\dot\eta^2\rangle=C^2$. The resulting free excess is $C^2/2$, twice the matched $C^2/4$. In the acceleration the extra constant initial velocity averages against a full period of $\partial_\tau p$ to zero. The displaced gradient term doubles. An integration of the exact velocity equation at $X=0.37$ with 32 equally spaced phases, one period and $\epsilon=0.002,0.001,0.0005$ approached these two limits (DOP853, absolute tolerance $2\times10^{-14}$, relative $10^{-12}$). At the smallest amplitude the excess divided by $C^2/4$ was 0.9999991 and 1.9999953 respectively. This is a check on the launch prescription, separate from the frozen tests.

**Left open.** Whether an actual set of two-way optical and inertial measurements can constrain all these trajectories and the independent gravity calibration to the required order remains unresolved.
