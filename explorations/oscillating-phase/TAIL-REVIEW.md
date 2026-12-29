# Independent check of the finite-radius comparison

D257 · OpenAI Codex · 29 December 2026. I read the [forecast](FIXED-FREEZE.md) and exterior equations, derived the response before reading [PHYSICAL](PHYSICAL.md) and [TAIL](TAIL.md), then checked the remainder argument and the [interference thresholds](ATTACK.md). This was an internal analytic check with the prediction disclosed. No specialist review or test of a physical instrument.

**Verdict.** The factor of three survives for the even response of mean-matched, reversed pulses on the stated supports. A single pulse can give a very different ratio. A stringent check for someone modelling a real arrival is to end the outgoing pulse at infinity before the clock gate begins. A rule depending only on the variance during the gate would predict zero.

## Check in inverse radius

Put $y=1/r$ and write $m=\epsilon M+\epsilon^2\mu$, $\psi=r\sigma=\epsilon A(u)+\epsilon^2 B(u,y)$ through second order. Here $A=A_0+p$ with $p$ the signed leading increment since the quiet cone at $u=0$. Set $B(u,0)=g(u)$ for any additional second-order emission and take $B(0,y)=MA_0y$ as in P56. The radial constraints give
$$
\beta=-\epsilon^2 A^2 y^2/(4\alpha),\qquad
H=1-2my+\epsilon^2 A^2 y^2/(2\alpha).
$$
Hence the field square cancels in $e^{2\beta}H$. In the scalar equation $2\psi_{uy}=-y[H(\psi+y\psi_y)]_y$, the first-order solution is independent of $y$ by the initial data. At second order $U=B_y-MA_0$ satisfies
$$
 (\partial_u+\tfrac12 y^2\partial_y)U+yU=My p(u),\qquad U(0,y)=0 .
$$
The characteristic at earlier time $s$ has inverse radius $y/[1+y(u-s)/2]$. Multiplying the transport equation by $y^2$ gives the derivative of $y^2U$ along this ray. Integrating gives
$$
 U=My\int_0^u\frac{p(s)\,ds}{[1+y(u-s)/2]^3},\qquad
 B=g+MA_0 y+b,\qquad
 b=\frac{My^2}{2}\int_0^u\frac{p(s)\,ds}{[1+y(u-s)/2]^2}.
$$
Thus $yb$ is the signed function in P56. As a source check, [Sarbach, equations (9) and (16)](https://arxiv.org/pdf/0708.4266#page=5) uses outgoing time $t-r$. Writing the integration variable as $v-u$ for lag $v$ gives the denominator $(2r+v)^2$, giving the same prefactor after division by $r$. The Schwarzschild kernel is known.

For the error control in TAIL, integrating the transport equation gives $2(\psi_u-F')=fZ+\int_r^\infty f_v\psi\,dv/v$ in its notation. Both terms matter. The residual of the proposed approximation for $Z$ is $O(\epsilon^3/r^3)$ because the $2m_0F/r^3$ terms cancel. Along a backwards ray the radius grows at least as $r+(u-s)/4$, so integrating this bound costs at most a factor $2r$ relative to its value at $r$. Integrating the resulting gradient error once radially and using the time identity gives the stated field and time errors. This requires the assumed smooth family and bounded time scales.

## Check using log rates

Now let $y=1/R$ refer to each **nominal** radius. For a fixed matter circumference solve $R=r e^\sigma$ first, giving
$$
 r=R-\epsilon A-\epsilon^2(B+yA^2/2)+O(\epsilon^3).
$$
Write $\log W=\epsilon l_1+\epsilon^2 l_2+O(\epsilon^3)$. For Einstein support the two coefficients are $y(A-M)$ and $y(B-\mu)-M^2y^2$. For matter support the changes to these coefficients are
$$
 -A',\qquad
 y^2(A^2-MA)-B_u-y(A+2M)A'-(A')^2.
$$
Here the square of the velocity comes from the logarithm. The second coefficient of the log count is $\langle l_2\rangle+\operatorname{Var}(l_1)/2$. All the velocity cross terms in the variance are at most linear in $y$, even for unequal endpoint values. The second divided difference in $y$ kills these terms, $\mu$ and $g$. The history terms left are $\langle yb\rangle$ and $\langle yb-b_u\rangle$. The latter subtracts the change of $b$ across the gate divided by its duration. Expanding $-b_u$ at small $y$ gives $-M p y^2/2+O(y^3)$, which also recovers the mean coefficient in PHYSICAL.

The extra matter-support curvature after quiet subtraction is $\operatorname{Var}(p)+(2A_0-M)\langle p\rangle+\langle p\rangle^2$, apart from the history change. Reversal of the entire leading history removes the odd terms. Zero leading mean removes the square of the mean. For P56 the envelopes give $\operatorname{Var}(p)=0.01(5,6)/32$ m² by sine orthogonality, so the even coefficients are half and three halves of these variances. This is a ratio of leading coefficients when the variance is nonzero.

## A pulse that ends before the gate

Take $M>0$ and a smooth nonnegative $p$ positive on some interval and supported strictly before the gate. For each earlier $s$ put $a=(u-s)/2>0$. Per unit $Mp(s)\,ds/2$, the two history kernels in the log counts are
$$
 k_E=\frac{y^3}{(1+ay)^2},\qquad k_J=k_E+\frac{y^3}{(1+ay)^3}.
$$
Their second derivatives in $y$ are $6y/(1+ay)^4$ and $12y/(1+ay)^5$. Hence $k_J$ and $2k_E-k_J$ are both strictly convex. Taking second divided differences at **any three distinct positive inverse radii**, then integrating and averaging, gives
$$
 0<C_J<2C_E,\qquad C_i=\lim_{\epsilon\to0}\Delta D_i/\epsilon^2 .
$$
Both the mean increment and its variance vanish during this gate. The strict inequalities check the relative sign of the endpoint term and illustrate why the earlier history or a reversed preparation matters. This example uses freely prescribed exterior data.

## Scope of the sharp thresholds

For the positive diagonal class in ATTACK the convexity recurrence and the decreasing and threshold branches check out. If $D_2>0$, the minimum of $(D_1+qD_3)/D_2$ is $q^2+1/q$ by the two secant and decay bounds. Independent signed errors leave the observed ratio at least this minimum times $(1-\epsilon)/(1+\epsilon)$. Equating the reduced minimum to $1+q$ yields $(q-1)^2/(q^2+1)$. At equality the monopole example has $d_1/d_2=q^2(1-\epsilon)/(1+\epsilon)=q^3/(q^2-q+1)>1$. It really does match a positive difference.

For two propagating monopoles, direct expansion of the complex weight at $1,2,4$ gives $|8-6z+z^3|^2=113-144s-24s^2+64s^3$ with $s=\Re z$. Comparing both endpoints and $s=-3/4$ gives maximum $361/2$. The displayed phase attains the threshold $3\sqrt{2}/19$ and the two positive differences. These thresholds concern different error sets. Neither supplies a bound on the systematics of a particular detector.

**Left open.** A finite array would need independent limits on the support motion and the earlier pulse, or a bound on how accurately two launches reverse each other. The weak expansion alone does not guarantee the required accuracy.
