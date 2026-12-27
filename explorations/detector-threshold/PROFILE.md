# The signed endpoint profile and the mass of the tilted pulse

Use the [boost and scales of the reduction](REDUCTION.md), including $X=T/L\asymp\log L$, $D=2\sqrt R$ and $\lambda_L=\lambda_*+O((\log L)^{-2})$. Write $J_*(z)=e^{-\lambda_L z^0/L}J_T(z)$ and $W_*(q)=e^{-\lambda_L(DT-q^0)/L}W_T(q)$. All spacetime norms in this note use the full boosted space in smearing units.

Let $D_\xi,K_\xi$ be the direct and propagated multipliers of [COUNTS §2](../typical-smearing/COUNTS.md), with damping $\lambda_L$ and $R$ there denoted by $\mathcal R$ here. Put

$$
 \chi_{L,\xi}=\mathcal R+D_\xi+K_\xi,\qquad
 \chi_L=\chi_{L,0},\qquad C=\frac{1}{\kappa\lambda_*^2}.
$$

We will show that $L^{-2}\int\chi_L^2\to\mu_A\in(0,\infty)$ and, for each transverse multi-index $|\alpha|\le2$,

$$
 \left\|(T\partial_{z_\perp})^\alpha
   [ A(z,z+y)-C J_*(z)\chi_L(y)]\right\|_{L^2(d^4z\,d^4y)}
     =o(L\|J_*\|_2). \tag{1}
$$

The derivative keeps the step $y$ fixed. Reflection gives the same estimate for $B(q,q-y)$ with $W_*(q)$. Two possible failures need checking. A count change could cancel the visit in the limit. Also, the original pulse narrows under the tilt, so replacing a multiplier by its value at zero needs a bound on the frequencies of the **tilted** pulse.

## 1. Fixed step variables and the limiting squared mass

Take $s=y^2>0$, $u=y^0/L>0$ and spatial direction $\omega$. Here $s$ is squared proper time, so the regular kernel is $r(\sqrt s)$. For $s<L^2u^2$ let $Y=(\sqrt s,\mathbf0)$ and let $U_L$ carry $Y$ to $y$ by a boost along axis 1 followed by a rotation onto $\omega$. In these rest coordinates put $a^\pm=a^0\pm a^1$. Then

$$
 h_L(a)=\frac{(U_La)^0}{L}
 =\frac{u a^0+\sqrt{u^2-s/L^2}\,a^1}{\sqrt s}
 \ \longrightarrow\ h(a)=\frac{u}{\sqrt s}a^+,
 \qquad h_L(a)\ge \frac{u}{2\sqrt s}a^+\quad(a\succ0).
$$

Define, with $V(c)=\pi(c^2)^2/24$,

$$
 \begin{aligned}
 Q_{L,\xi}(b)
   &=\int_{a\succ0} e^{-\lambda_L h_L(a)-i\xi\cdot U_L a}
                        k'(V(a+b))\,d^4a,\\
 Q(b)&=\int_{a\succ0} e^{-\lambda_* h(a)} k'(V(a+b))\,d^4a,\\
 \chi_\infty(u,s)
   &=e^{-\lambda_*u}
    \left[r(\sqrt s)+Q(Y)
       +\int_{0\prec b\prec Y}r\!\left(\sqrt{(Y-b)^2}\right)Q(b)\,d^4b\right].
 \end{aligned} \tag{2}
$$

The dot in the Fourier phase is Euclidean. The same formula as the last line with $\lambda_L,Q_{L,\xi}$ in place of $\lambda_*,Q$ equals $\chi_{L,\xi}(y)$ exactly. Indeed the earlier part of the changed edge is $U_La$, its later part $U_Lb$, and the propagation after it runs through $U_L(Y-b)$. The last two time weights combine to $e^{-\lambda_Lu}$. For the direct term $b=Y$. All volume Jacobians here are one.

We verify absolute domination in (2) at fixed $u,s$. Write $\langle\ ,\ \rangle$ for the Minkowski product with positive time square. For future $a,b$ the Gaussian bound on $k'$ gives

$$
 e^{-\lambda_L h_L(a)}|k'(V(a+b))|
 \ \lesssim\ \exp[-c a^2-\langle P_b,a\rangle],\qquad
 P_b=2c b+c'\frac{u}{\sqrt s}(1,-1,0,0)
$$

with positive constants independent of $u,s,L$. This follows from $(a+b)^2\ge a^2+2\langle a,b\rangle$ and $e^{-c_1 x^2}\lesssim e^{-cx}$ for $x\ge0$. The same bound applies in the limit. For timelike $b\succ0$, integrate in the rest frame of $P_b$. At time $t$ the radial measure after angular integration is at most $2\pi t\,d(a^2)$. Thus the absolute integral over $a$ is bounded by

$$
 \mathrm{const}\int_0^\infty t e^{-t\sqrt{P_b^2}}\,dt
 \ \lesssim\ \frac1{b^2+(u/\sqrt s)b^+}
 \ \le\ \frac{\sqrt s}{u b^+}.
$$

The last bound integrates on $0\prec b\prec Y$ since $0<b^\pm<\sqrt s$ and the transverse area is at most $\pi b^+b^-$. The kernel $r$ is bounded. This also bounds the direct term at $b=Y$. Consequently, uniformly on any compact positive $s$-interval, the two count terms together **inside** the brackets in (2) are $O(1/u)$. On some such interval $|r(\sqrt s)|$ is bounded away from zero by continuity and [the mean moment](../smearing-limit/MEAN.md#3-how-fast-the-regular-part-falls). Taking $u$ sufficiently large proves noncancellation on a positive-measure set.

For any sequence $L|\xi|\to0$, we have $\xi\cdot U_La\to0$ at fixed $u,s,a,\omega$, since $\|U_L\|\le 2Lu/\sqrt s$. Dominated convergence now gives $\chi_{L,\xi}(y)\to\chi_\infty(u,s)$. To integrate over all steps use the signed bounds of [COUNTS (2)](../typical-smearing/COUNTS.md#2-a-single-count-change-at-high-incoming-frequency). Uniformly in real $\xi$ they give

$$
 |\chi_{L,\xi}(y)|\lesssim
 e^{-cu}\left[(1+s)^{-1}+e^{-cs^2}\min(u^{-1},s^{-1})\right].
$$

The square is integrable against $u\,du\,ds$ since $\int_0^\infty\min(u^{-2},s^{-2})\,ds=2/u$. The measure $L^{-2}d^4y$ is $\tfrac12\sqrt{(u^2-s/L^2)_+}\,du\,ds\,d\omega$ on the future cone, extending the integrand by zero outside its range. Therefore

$$
 \begin{aligned}
 \mu_A&=\lim_{L\to\infty}L^{-2}\int\chi_L(y)^2\,d^4y
   =2\pi\int_0^\infty\!\!\int_0^\infty u\,\chi_\infty(u,s)^2\,ds\,du
    \in(0,\infty),\\
 \sup_\xi L^{-1}\|\chi_{L,\xi}\|_2&=O(1),\qquad
 L^{-1}\|\chi_{L,\xi}-\chi_L\|_2\longrightarrow0
      \quad\text{whenever }L|\xi|\to0 .
 \end{aligned} \tag{3}
$$

In particular the measures $L^{-2}\chi_L^2\,d^4y$ have uniformly exponentially small tails in $u$. The absolute estimate in the step rest frame suffices for pointwise convergence, while the signed estimate controls the large-$s$ integral.

## 2. The two longitudinal faces

Let $\nu=(R-1)/(R+1)$ and $\Gamma=(1-\nu^2)^{-1/2}$. Write $d_0,d_1$ for the inward distances from the early time face and the right spatial face of the source in laboratory window units. Thus

$$
 (z^0,z^1)=T\Gamma(d_0+\nu d_1,-d_1-\nu d_0),\qquad
 a_0=\lambda_L\Gamma,\quad a_1=\lambda_L\Gamma\nu .
$$

Both $a_i$ stay in a compact positive interval. Put $p(\zeta)=\prod_{j=2,3}\exp[-\log^2(1/4-\zeta_j^2)]$ on the transverse square $|\zeta_j|<1/2$, extended by zero. With $f_i(d)=\exp[-\log^2(d(1-d))-a_i X d]$ on $(0,1)$, zero elsewhere, the [fixed pulse](../finite-detectors/FIXED.md) gives

$$
 J_*(z)=j_L(z^0,z^1)p(z_\perp/T),\qquad j_L=f_0(d_0)f_1(d_1).
$$

The absolute longitudinal Jacobian is $T^2$. In particular the longitudinal squared mass $M_L$ and full squared norm are

$$
 M_L=\int j_L^2\,dz^0\,dz^1=T^2 I_0 I_1,\qquad
 I_i=\int_0^1 f_i(d)^2\,dd,\qquad
 \|J_*\|_2^2=T^2 M_L\int_{\mathbb R^2}p^2 .
$$

For $v_i=W(a_i X/2)$, where $W$ denotes the positive real Lambert function, we obtain

$$
 I_i=(1+o(1))\sqrt{\frac{\pi}{2(1+v_i)}}\,
          e^{-2v_i^2-5v_i},\qquad
 M_L=(1+o(1))\frac{\pi T^2\,e^{-2(v_0^2+v_1^2)-5(v_0+v_1)}}
                    {2\sqrt{(1+v_0)(1+v_1)}} . \tag{4}
$$

One may use $\lambda_*$ in the $a_i$ in (4), since changing $\lambda_L$ by $O((\log L)^{-2})$ changes the exponent of the original integrand by $O(X/(\log L)^2)=o(1)$ uniformly.

Here is a derivation with the Jacobian kept in the amplitude of the [known logarithmic saddle](PRIOR.md#how-far-can-endpoint-asymptotics-go). Take one face and omit the index. Write $d=e^{-x}$, $x=v+y$, so $2aX e^{-v}=4v$ and $v\sim\log X$. After removing $e^{-2v^2-5v}$ from $I$, the remaining integral is over $y>-v$ with integrand

$$
 \exp[-y-2y^2-4v(e^{-y}-1+y)-\Delta(v+y)],
 \qquad \Delta(x)=2[(x-\log(1-e^{-x}))^2-x^2]\ge0 .
$$

At fixed $z=2\sqrt{1+v}\,y$ this tends to $e^{-z^2/2}$ since $\Delta(x)\to0$ at infinity. The bound $e^{-y}-1+y\ge c\min(y^2,|y|)$ gives domination by a constant times $e^{-c'\min(z^2,|z|)}$, even with any fixed factor $(1+|y|)^m e^{m|y|}$ for $m\ge0$, using $e^{-2y^2}$ to absorb that factor. Integrating gives (4).

In the probability measure $f_i^2\,dd/I_i$, this also gives $d_i/e^{-v_i}\to1$ in probability. Thus under $j_L^2\,dz^0\,dz^1/M_L$ the longitudinal position has size $O(L\log X)$ with probability tending to one. Outside $|(z^0,z^1)|\le LX^\delta$, for any fixed $\delta>0$, the mass fraction is smaller than any inverse power of $X$, by the tilt $e^{-cX^\delta}$ and (4). Reflection gives the same bounds relative to $(DT,0)$ at the receiver.

## 3. The frequencies seen by the endpoint

For the derivative of one tilted face write $f=e^{-H}$ on $(0,1)$ and integrate by parts. Flatness removes both boundary terms and gives

$$
 \int_0^1 |f'|^2\,dd=\tfrac12\int_0^1 H'' f^2\,dd .
$$

For $d\le1/2$, direct differentiation gives $|H''|\lesssim(1+x)e^{2x}$ with $x=-\log d$. For $d>1/2$ the integral of $|H''| f^2$ is $O(e^{-aX})$ by the tilt and integrability of the untilted product. The domination with extra factors in §2 therefore yields

$$
 \frac{\|f'\|_2^2}{\|f\|_2^2}
 \lesssim (1+v)e^{2v}=O(X^2/\log X).
$$

Let $G_\alpha=(T\partial_{z_\perp})^\alpha J_*$. The fixed longitudinal boost and the smooth transverse factor give

$$
 \|G_\alpha\|_2\lesssim\|J_*\|_2,\qquad
 L\|\nabla G_\alpha\|_2\lesssim
 [(\log X)^{-1/2}+X^{-1}]\|J_*\|_2 .
$$

Here $\nabla$ includes time. By Plancherel, outside $L|\xi|\le(\log X)^{-1/4}$ the squared Fourier mass of each $G_\alpha$ is $o(\|J_*\|_2^2)$.

For the smoothed input $h_J$ the multiplier on $J_*$ is

$$
 m_L(\xi)=L^{-2}(1+\widehat{\mathcal R}(\xi)),\qquad
 m_L(0)\longrightarrow\frac{4\pi}{\lambda_*^2}\int_0^\infty \tau r(\tau)\,d\tau=C .
$$

Indeed the radial measure at proper time $\tau$ is $4\pi\tau\sqrt{t^2-\tau^2}\,d\tau\,dt$ for $t>\tau$. Rescale $t=Lu$ and use [the absolute moment and normalisation](../smearing-limit/MEAN.md#3-how-fast-the-regular-part-falls). The same integral in absolute value, also with one extra factor $t/L$, gives $\sup_\xi|m_L(\xi)|=O(1)$ and $|m_L(\xi)-m_L(0)|\lesssim L|\xi|$.

Finally the Fourier transform in $z$ at fixed $y$ of $A(z,z+y)$ is $\widehat J_*(\xi)m_L(\xi)\chi_{L,\xi}(y)$ by [the two endpoint kernels](REDUCTION.md#the-two-endpoint-kernels). The multiplier difference $m_L(\xi)\chi_{L,\xi}-C\chi_L$ has $L^2(d^4y)$ norm $O(L)$ everywhere and $o(L)$ uniformly in the shrinking frequency region above, by the sequential limit (3). Multiplying by $\widehat G_\alpha$ and integrating the square proves (1). This estimate keeps the interference of the visit and both count terms in the constant $\mu_A$.
