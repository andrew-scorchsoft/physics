# Locating the centre to vanishing additive error

This refinement uses the [signed reduction](REDUCTION.md), the [projected renewal estimate](CENTRE.md) and the [endpoint limit](PROFILE.md). It keeps the transverse correlations of the two pulses. Multiplying two independent transverse averages would give a different answer.

## Statement

Use $T,L,X,D,\lambda_L,\lambda_*,\gamma$ as in the [transition theorem](README.md). Write $V=(R-1)/(R+1)$, $G=(1-V^2)^{-1/2}$ and use the two positive constants $a_0=\lambda_*G$, $a_1=\lambda_*GV$. Define

$$
 I(a,X)=\int_0^1 e^{-2\log^2(d(1-d))-2aXd}\,dd,\quad
 p(\zeta)=\prod_{j=2,3}\exp[-\log^2(1/4-\zeta_j^2)]
$$

on the transverse unit square, with $p=0$ outside. Let $\chi_L(y)$ be the visit plus single-count kernel at constant incoming field one. With $C_0=1/(\kappa\lambda_*^2)$ set

$$
 m=\lim_{L\to\infty} L^{-2}\|\chi_L\|_2^2,\qquad
 C_D=\sqrt{\frac{\lambda_*^3}{\pi D}},\qquad
 K=\kappa C_0^2 m \left(C_D\int_{\mathbb R^2}p^4\right)^{1/2}.
$$

The [profile calculation](PROFILE.md) expresses $m$ (there called $\mu_A$) by a fixed positive integral independent of $T$ and $L$. Uniformly on compact positive bands of $X/\log T$,

$$
 \sigma_T(X)=(1+o(1))\frac{K e^{\gamma X}}{T X^{9/4}}
                  I(a_0,X) I(a_1,X). \tag{1}
$$

In particular put $x=\log T/\gamma$. Then the unit standard deviation crossing obeys

$$
 X_*(T)=x+\frac{\tfrac94\log x-\log[K I(a_0,x)I(a_1,x)]}{\gamma}+o(1). \tag{2}
$$

No numerical value of the integral $m$ is assumed. The error here is asymptotic. It provides no upper bound on the density required to achieve a specified accuracy.

## A relative estimate for the central path sum

Use coordinates $(z_\parallel,z_\perp)$ where the first pair contains time and longitudinal position. Let $J_*,W_*$ denote the tilted profiles, and write
$M_L=T^2 I(\lambda_L G,X) I(\lambda_L GV,X)$ for the squared longitudinal mass. The factor $T^2$ uses the unit determinant of the boost. Write $A_y(z)=A(z,z+y)$ and $B_{y'}(q)=B(q,q-y')$, with spatial signs reversed in the time-reversed kernel if necessary. These kernels are rotationally symmetric for constant input. For an endpoint function $U_y(z)$ put

$$
 N(U)^2=\int |U_y(z)|^2\,dy\,dz,\qquad
 N_\perp(U)^2=\int \sup_{z_\perp}|U_y(z)|^2\,dy\,dz_\parallel .
$$

By [the endpoint limit](PROFILE.md), applied also to the first two scaled transverse derivatives, and scaled two-dimensional Sobolev embedding,

$$
 \begin{aligned}
 A_y(z)&=C_0 J_*(z)\chi_L(y)+E_y(z),\\
 N(E)+T N_\perp(E)&=o(LT\sqrt{M_L}),\qquad
 N(A)+T N_\perp(A)=O(LT\sqrt{M_L}).
 \end{aligned}
$$

The reversed bounds hold for $B$. Both endpoints can be treated on full space, since all contributing positions in the exact and replacement integrals are between the two supports.

In the four-point integral of [REDUCTION (2)](REDUCTION.md), write the central displacement as $d=q-z-y-y'$. The part with $d^0<DT/2$ is negligible at every fixed polynomial precision in $X$ on the scale $L^{-2}X^{3/2}M_L^2$ for $\mathbb E F^2$. This follows from the time-tail estimate in [CENTRE](CENTRE.md), also for the replacements. For the latter, if an end uses time at least $DT/4$, either its tilted pulse depth or its step time is at least $DT/8$. The pulse is then exponentially suppressed in $X$ or the squared kernel has exponentially small tail by the damped radial envelope. Use the global projected bound there. The three-mark term, with zero central displacement, is negligible by the fixed-order estimate in [REDUCTION](REDUCTION.md).

On $d^0\ge DT/2$, the integral of $v(d)$ over $d_\perp$ is $O(X^{-1/2})$. Thus for any two endpoint factors $U,V'$ the four-point integral with those factors squared, including $\epsilon^4$, is at most

$$
 C\epsilon^4 X^{-1/2} N_\perp(U)^2 N(V')^2.
$$

This follows by taking the supremum over $z_\perp$ and integrating the central kernel in that variable first. The symmetric bound is available too. By the triangle inequality in this weighted $L^2$ norm the replacements cost $o(1)$ in relative units of the square root of $L^{-2} X^{3/2}M_L^2$. No pointwise approximation of a possibly vanishing signed kernel is required.

After replacement, integrate over $z_\perp,q_\perp$. The transverse factor for fixed $d_\parallel,y,y'$ is

$$
 T^2\int v(d)\,P\big((d_\perp+y_\perp+y'_\perp)/T\big)\,d^2 d_\perp,
 \qquad P(b)=\int p(\zeta)^2p(\zeta+b)^2\,d^2\zeta .
$$

Normalise both squared longitudinal profiles by $M_L$ and both squared steps by $\|\chi_L\|_2^2$. In this deterministic product measure the longitudinal deviations from the extreme ends are $O(L\log X)$ with probability tending to one, and step times divided by $L$ are tight. Thus $d^0/(LX)\to D$ and $d^1/(L\sqrt X)\to0$ in probability. By the projected local limit and transverse tightness in [CENTRE](CENTRE.md), the displayed factor divided by $T^2 X^{-1/2}$ tends to $C_D P(0)$ in probability. Indeed the transverse displacement divided by $T=LX$ is negligible since its scale is $L\sqrt X$. Use continuity of $P$, and the uniform projected bound on this time range to pass to the expectation. The indicator of $d^0\ge DT/2$ tends to one.

We obtain

$$
 \mathbb E F^2\sim
 \epsilon^4 C_0^4 (mL^2)^2 M_L^2 T^2 X^{-1/2} C_D\int p^4.
$$

This is a positive multiple, to relative error $o(1)$, of $L^{-2}X^{3/2}M_L^2$. Restore $\kappa T^{-6} L^4 e^{\lambda_L DX}$ in standard deviation. Since $X|\lambda_L-\lambda_*|=o(1)$, replacing $\lambda_L$ by $\lambda_*$ in the tilt and both face factors costs $1+o(1)$ uniformly, even before integration. This proves (1).

## Inverting the formula

The [saddle estimate](PROFILE.md) gives $\log I(a,x)=-2(\log x-\log\log x)^2+O(\log x)$. Hence the proposed shift in (2) is $O(\log^2 x)$. On the mass of a face integral, $d=O(\log x/x)$ with probability tending to one. Changing $x$ by $O(\log^2 x)$ changes the integrand there by a factor $1+o(1)$. Apply the same concentration at both arguments, on one common interval $d\le C\log x/x$, to control both tails relatively. The power of $x$ changes by $1+o(1)$ too. Thus on substituting the proposed centre plus any fixed $s$ in (1), the standard deviation tends to $e^{\gamma s}$. Strict monotonicity traps the exact centre between the proposed centre plus or minus any positive constant, proving (2).

