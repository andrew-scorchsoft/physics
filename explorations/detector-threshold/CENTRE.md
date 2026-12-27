# Predicting the crossing to bounded error

D52 · 27 December 2026 · Deterministic variance estimates

Use the boosted coordinates, the damping rate $\lambda_L$ and the kernels $A,B,\mathcal R,v$ of [the reduction](REDUCTION.md). We work throughout with $X=T/L\asymp\log T$ and $w=\log X$. Two effects could spoil an estimate based on the peak of a tilted pulse. A changed count could cancel the visit there, and integrating over all transverse separations could overestimate how much of the receiver is reached. We bound both effects.

Write a position as $(z_\parallel,z_\perp)$, with time and the first spatial coordinate in $z_\parallel$. Factor the tilted source in smearing units as

$$
 J_*(z)=e^{-\lambda_L t_z/L}J_T(z)
       =j_L(z_\parallel)\,f_\perp(z_\perp/T),\qquad
 M_L=\int_{\mathbb R^2}j_L(s)^2\,d^2s .
$$

Here $f_\perp$ is the product of the two unchanged transverse factors of [the pulse](../finite-detectors/FIXED.md). The tilted receiver $W_*$ is the reflection of $J_*$ through the midpoint between the two extreme positions. In particular $\|J_*\|_2^2=\|W_*\|_2^2=T^2 M_L\|f_\perp\|_2^2$.

We prove, with upper and lower constants independent of $L$ in each fixed band,

$$
 \mathbb EF^2\asymp L^{-2}X^{3/2}M_L^2 . \tag{1}
$$

## 1. The two longitudinal factors

Let $\beta_0=(R-1)/(R+1)$, $\Gamma=(1-\beta_0^2)^{-1/2}$ and put
$a_0=\lambda_*\Gamma$, $a_1=\lambda_*\Gamma\beta_0$. For inward depths $d_0,d_1$ from the early time face and the positive first spatial face in laboratory window units, $t_z=\Gamma T(d_0+\beta_0d_1)$ and $d^2z_\parallel=T^2\,dd_0\,dd_1$. The same depths apply at the other end by reflection. Define $p_i>0$ by

$$
 p_i e^{p_i}=a_i X/2,\qquad
 d_i^*=e^{-p_i}=\frac{2p_i}{a_i X},\qquad
 m_X=\exp\!\left[-\sum_{i=0}^1(p_i^2+2p_i)\right].
$$

Both $p_i=w-\log w+O(1)$. We have

$$
 M_L\sim L^2 m_X^2
 \prod_{i=0}^1 \frac{2p_i}{a_i}\sqrt{\frac{\pi}{2p_i}}
 \asymp L^2 w m_X^2 . \tag{2}
$$

Indeed $(\lambda_L-\lambda_*)X=o(1)$, so the replacement of $\lambda_L$ by $\lambda_*$ changes the profile by a uniform factor $1+o(1)$ on its support. Each factor is then $\exp[-\log^2(d(1-d))-a_i Xd]$ on $0<d<1$. Replacing $d(1-d)$ by $d$ gives an upper bound. With $d=d_i^* x$, the excess of the resulting cost above its minimum $p_i^2+2p_i$ is exactly

$$
 (\log x)^2+2p_i(x-1-\log x).
$$

On $[1/2,2]$, $x-1-\log x$ is comparable to $(x-1)^2$. Outside, it is bounded below by a positive constant on the left and a positive multiple of $x$ on the right. The omitted cost is $O(p_i d_i^*)=o(1)$ on $[1/2,2]$. Thus in the square integral the variable $y=\sqrt{p_i}(x-1)$ has limiting integrand $e^{-2y^2}$ after removing the squared maximum. The bounds give integrable domination on the central region and negligible tails. Multiplying the two integrals proves (2). In particular the longitudinal profile $j_L$ is bounded by $C m_X$, and on

$$
 |d_i-d_i^*|\le C_0\sqrt w/X\qquad (i=0,1)
 \tag{3}
$$

it is at least $c(C_0)m_X$ for each fixed $C_0$. These intervals capture arbitrarily close to the full squared mass as $C_0$ increases. Each has width of order $L\sqrt w$ in smearing units.

## 2. The projected propagation density

Integrate over the two transverse coordinates, writing
$v_\parallel(t,\xi)=\int_{\mathbb R^2}v(t,\xi,z_\perp)\,d^2z_\perp$. We will use

$$
 \sup v_\parallel\le C(\log L)^2,\qquad
 \sup_{\xi} v_\parallel(t,\xi)\le C X^{-1/2}
       \quad (DT/2\le t\le DT). \tag{4}
$$

In fact whenever $t/(LX)\to D$ and $\xi/(L\sqrt X)\to0$,

$$
 \sqrt X\,v_\parallel(t,\xi)\longrightarrow
 C_D=\frac1{\sqrt{2\pi D\mu\nu}}
     =\sqrt{\frac{\lambda_*^3}{\pi D}},
 \qquad \mu=\lambda_*^{-1},\quad \nu=(2\lambda_*^2)^{-1}. \tag{5}
$$

In this limit the integral over $|z_\perp|>K L\sqrt X$, multiplied by $\sqrt X$, tends to zero in the successive sense of a limsup as $L\to\infty$ followed by $K\to\infty$.

To prove this let $a=\mathcal R^2$, $\delta=(\log L)^{-2}$ and give $U=y/L$ the step law with density $\epsilon a(y)/(1-\delta)$ in $y$. The density of $U_\parallel$ is

$$
 f_L(u,b)=\frac{\pi e^{-2\lambda_L u}}{1-\delta}
 \mathbf1_{u>|b|}\int_0^{u^2-b^2} L^2\,r(L\sqrt s)^2\,ds.
$$

This follows by integrating the transverse radius. Since $\pi\int_0^\infty r(\sqrt s)^2\,ds=2\lambda_*^2$, we have $f_L\le C e^{-c u}\mathbf1_{u>|b|}$ and $f_L$ tends in $L^1$ with every fixed moment to
$2\lambda_*^2 e^{-2\lambda_*u}\mathbf1_{u>|b|}$.
The limiting time mean is $\mu$, the longitudinal spatial variance is $\nu$, and the two coordinates have zero covariance. Write $\mu_L$ for the actual time mean. With convolution now in two dimensions,

$$
 v_\parallel(t,\xi)=
 \sum_{n\ge1}(1-\delta)^n f_L^{*n}(t/L,\xi/L).
$$

The factors $\epsilon^{-1}$ and $L^{-2}$ cancel. Bounded density gives the first bound in (4).

For completeness, $\|f_L^{*n}\|_\infty\le C/n$ and the density of the centred sum divided by $\sqrt n$ tends uniformly to the centred normal density with limiting covariance as $n,L\to\infty$. Indeed the characteristic functions have a uniform Gaussian bound on their modulus near zero by positive limiting covariance and bounded third moments. Away from zero their moduli are bounded by $\theta<1$ for large $L$, by $L^1$ convergence, decay at infinity of the limiting transform and absolute continuity. Their squared integrals are uniformly bounded by Plancherel. In Fourier inversion after rescaling, the outer contribution is bounded by $C n\theta^{n-2}$. On the inner region the centred Taylor expansion gives pointwise convergence with Gaussian domination. This proves both assertions, using the density bound for small $n$.

At $u=t/L$ the following estimate holds uniformly in $b$ with $d=|u-n\mu_L|$,

$$
 f_L^{*n}(u,b)\le \frac Cn
       \exp[-c\min(d^2/n,d)] . \tag{6}
$$

For $n\ge2$ split the steps into two groups of nearly equal sizes. One time sum deviates by at least $d/2$. Use the supremum density of the other group and the exponential tail bound for that deviation. The latter follows by applying the exponential Markov inequality with parameter of magnitude $c_1\min(d/n,1)$ and the appropriate sign, since the log moment generating function of the centred time is uniformly $O(s^2)$ for small $s$. The bound for $n=1$ follows directly. For $u\asymp X$ the terms outside $u/(2\mu_L)\le n\le 2u/\mu_L$ sum to $O(e^{-c'X})$. Inside this range (6) gives a Gaussian bound in $(n-u/\mu_L)/\sqrt X$ times $C/X$, proving (4).

For (5) put $n_0=u/\mu_L$. In the range $|n-n_0|\le H\sqrt{n_0}$ for fixed $H$, the weights $(1-\delta)^n$ tend uniformly to one. If $\varphi$ is the limiting two-dimensional normal density above, the local limit gives
$\sqrt{n_0}\,v_\parallel$ on this range as a Riemann sum tending to
$\int_{-H}^H\varphi(-\mu s,0)\,ds$. The tails are uniformly negligible as $H\to\infty$ by (6). The full integral equals $1/(\mu\sqrt{2\pi\nu})$, giving (5).

For the transverse assertion use the same tail bound and fix $H$. For each remaining $n$ one of the two groups must have transverse displacement greater than $K\sqrt X/2$ in $U$ units. This costs probability at most $C n/(K^2 X)$ by symmetry and bounded second moments. Bound the projected density of the other group by $C/n$. Summing over the $O_H(\sqrt X)$ choices gives at most $C_H/(K^2\sqrt X)$ before multiplication by $\sqrt X$. Taking $K$ large, then $H$ large, proves the assertion.

## 3. Upper bound with the transverse integration retained

Put $A_y(z)=A(z,z+y)$, $B_{y'}(q)=B(q,q-y')$. Use the full-space formulas for these kernels before restricting any of their arguments to the box. For a family $G_y(z)$ write

$$
 \mathcal U_T(G)^2=
 \sum_{|\alpha|\le2}T^{2|\alpha|}
 \int_{\mathbb R^4\times\mathbb R^4}
 |\partial_{z_\perp}^\alpha G_y(z)|^2\,d^4z\,d^4y .
$$

We claim

$$
 \mathcal U_T(A)^2+\mathcal U_T(B)^2\le C L^2 T^2 M_L. \tag{7}
$$

The two terms of $A$ have ordinary $L^2$ norm bounded by $C L\|h_J\|_2$ since $\|\mathcal R\|_2\le L$ and $\|B_1\|\le C L$ by [COUNTS (1)](../typical-smearing/COUNTS.md). In addition $\|h_J\|_2\le C\|J_*\|_2$ by the damped $L^1$ bound on $\mathcal R$. Translating $z$ and $z+y$ together translates only the input, so the same estimate holds with each scaled transverse derivative on both sides. This follows first for difference quotients and then for weak derivatives in $L^2$. The derivatives act only on $f_\perp$ in the scaled coordinates. Reversing time proves (7) also for $B$.

In two transverse dimensions the Sobolev inequality after dilation gives

$$
 \int d^4y\,d^2z_\parallel\,
 \mathop{\rm ess\,sup}_{z_\perp}|G_y(z)|^2
 \le C T^{-2}\mathcal U_T(G)^2.
$$

Consider the term with $v$ in [REDUCTION (2)](REDUCTION.md), first on $DT/2\le t_p-t_x\le DT$. At fixed $y=x-z$, $y'=q-p$, $z_\parallel$ and $q$, take this supremum for $A_y$ and integrate $v(q-z-y-y')$ over $z_\perp$. Removing spatial constraints only enlarges the bound. Equation (4) therefore bounds the contribution by

$$
 C\epsilon^4 X^{-1/2} T^{-2}\mathcal U_T(A)^2\|B\|_2^2
 \le C L^{-2} X^{3/2} M_L^2 . \tag{8}
$$

The first inequality also applies with arbitrary replacement families on this region. Either end can supply the transverse supremum.

On the rest of the causal region, $t_x+(DT-t_p)>DT/2$. Write $A',B'$ for the same kernels evaluated with damping rate $\lambda_L/2$ throughout both ends. The complete factors telescope, so

$$
 A(z,x)^2 B(q,p)^2
 =e^{-\lambda_L(t_x+DT-t_p)/L} A'(z,x)^2 B'(q,p)^2
 \le e^{-cX} A'(z,x)^2 B'(q,p)^2 .
$$

Use (8) with $X^{-1/2}$ replaced by $C(\log L)^2$ from (4). The norms in (7) now have squared bound $C L^2 T^4$ by discarding the pulse damping in the input norms. Hence the cost is at most $C e^{-cX}L^2 X^6(\log L)^2$, negligible in (1) by (2).

The order-three term of REDUCTION (2) has $x=p$ and the same exponential gain. For the half-rate kernels the squared envelopes of [GAUSSIAN §2](GAUSSIAN.md) have integrals at most $L^{2+o(1)}$ at either end, since $\lambda_L/2$ stays in a compact positive interval. Integrate $z,q$ first and bound the volume of $p$ by $O(T^4)$. This gives at most $C e^{-cX}\epsilon^3 T^4 L^{4+o(1)}$, again negligible. This proves the upper half of (1).

## 4. A lower bound near the actual maxima

For $z$ use (3) with $C_0=1$ and $|z_\perp|\le T/8$. Select $q$ independently in the reflected longitudinal intervals, with $|q_\perp-z_\perp|\le L\sqrt X$. Both transverse positions stay in the interior of their pulses. We have

$$
 \|h_J\|_\infty+\|h_W\|_\infty\le C m_X,\qquad
 h_J(z),\,h_W(q)\ge c m_X . \tag{9}
$$

The upper bound follows from $\|\mathcal R\|_1\le C L^2$ and §1. For the lower bound use the [translated test estimate](../smearing-limit/MEAN.md#4-bounds-on-a-fixed-apparatus) as in [LOWER §2](LOWER.md). In laboratory window coordinates $z_{\rm lab}/T$,

$$
 h_J(z)=L^{-2}e^{-\lambda_L t_z/L}
 \left[\frac{T^2}{\kappa}(G_0*J)(z_{\rm lab}/T)+O(1+\log T)\right].
$$

At all radii up to $1/X$ on that past light cone the tilted pulse is bounded below by $c m_X$ by (3) with a larger fixed constant. The boost changes time differences by at most a fixed multiple of $T/X=L$ in smearing units, so using the tilt at $z$ instead costs only a constant. Integrating the radial weight $s\,ds$ gives the lower bound, since $L^{-2}T^2/X^2=1$ and the error is $o(m_X)$. Reflect to treat $q$.

Fix a positive proper-time band $[s_0,s_1]$ on which $|r|\ge r_0>0$ as in [LOWER §3](LOWER.md). For $y=x-z$ and $y'=q-p$ use this band with boosted times in $[U_0 L,2 U_0 L]$ for a large constant $U_0$ fixed below. For $z\prec b\preceq x$, put $t=t_b-t_z$. The direct changed edge obeys

$$
 \left|\int_{u\prec z} h_J(u)e^{-\lambda_L(t_b-t_u)/L}
           k'(V(b-u))\,d^4u\right|
 \le C m_X e^{-\lambda_L t/L} L/t .
$$

Indeed the absolute one-mark bound [D49 (4)](../smearing-limit/PROOF.md) uses only the inner time damping to produce $C L/t$, leaving the outer exponential intact. For the propagated term the damping combines to $e^{-\lambda_L y^0/L}$. The boundedness of $r$ and the cap integral $\int_{z\prec b\prec x}t^{-1}d^4b\le C/y^0$ from LOWER §3 apply in the boosted frame. Thus the entire count correction is bounded by $C m_X e^{-\lambda_L y^0/L}/U_0$ with $C$ independent of $U_0$. The visit has magnitude at least $c r_0 m_X e^{-\lambda_L y^0/L}$ by (9). Fix $U_0$ large enough to leave at least half the visit at both ends. This proves $|A(z,x)|,|B(q,p)|\ge c(U_0)m_X$ on the selected region.

Here $p-x$ has time $DT+O(Lw)$, first spatial component $O(Lw)$ and transverse size $O(L\sqrt X)$. In particular $x\prec p$ for large $L$ and all the selected points lie in the causal hull. The four-dimensional [local limit proof in POINT §2](../typical-smearing/POINT.md#2-the-comparison-process-and-its-size) applies uniformly to every $n$ within $\sqrt X$ of $(t_p-t_x)/(L\mu_L)$. Indeed the displacement after centring and division by $L\sqrt n$ stays in a compact set. Each term contributes at least $c\,\epsilon^{-1}(1-\delta)^n L^{-4}n^{-2}$ to $v$, hence

$$
 v(p-x)\ge c L^{-2} X^{-3/2}.
$$

The two longitudinal regions have combined measure comparable to $L^4 w^2$, and the transverse pair has measure comparable to $T^2 L^2 X$. Each step set has measure comparable to $L^2$ by the shell measure in LOWER §3. Consequently the term with $v$ alone is at least

$$
 c\,\epsilon^4\, (L^4 w^2)(T^2 L^2 X)\,L^4\,m_X^4\, L^{-2} X^{-3/2}
 = c L^2 X^{3/2} w^2 m_X^4 .
$$

Equation (2) now gives the lower half of (1).

## 5. Consequence for the crossing

Write $\gamma=D\lambda_*$. The [reduction](REDUCTION.md) has relative error $o(1)$ in root mean square at the scale in (1). Therefore

$$
 \begin{aligned}
 \log\sigma_T(X)
 &=\gamma X-\log T-\frac{17}{4}\log X+\log(M_L/L^2)+O(1)\\
 &=\gamma X-\log T-H(X)+O(1),\\
 H(X)&=2\sum_{i=0}^1(p_i^2+2p_i)+\frac{17}{4}\log X-\log\log X .
 \end{aligned} \tag{10}
$$

Indeed the standard deviation is comparable to $T^{-6}L^3 e^{\gamma X}X^{3/4}M_L$. At the [unique unit crossing](README.md), set $X_0=(\log T)/\gamma$. We get $X_*-X_0=O((\log X_0)^2)$. Since $p_i'=p_i/[X(1+p_i)]$, we have $H'(X)=O((\log X)/X)$, so $H(X_*)=H(X_0)+o(1)$. Thus

$$
 X_*(T)=X_0+\frac{H(X_0)}{\gamma}+O(1).
$$

A bounded error can still shift the limiting variance by a constant factor. To remove that uncertainty one needs the coefficient of (1), including the interference of the visits and the changed counts over the full range of step lengths.
