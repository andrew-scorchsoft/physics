# The two smooth ends retain the growing fluctuation

D52 · 27 December 2026 · Lower bound for the leading kernels

Use the [fixed pulses](../finite-detectors/FIXED.md) and the [six-layer kernel](../smearing-limit/MEAN.md). Put $T=1/h$, $L=\epsilon^{-1/2}$ and $X=T/L$. We take $L\to\infty$ with $X\asymp\log L$. All four-dimensional integration variables below are in smearing units. We write laboratory coordinates divided by $T$ explicitly when describing the pulse.

The extreme points of interest in physical laboratory coordinates are
$P_*=(-1/2,1/2,0,0)$ and $Q_*=(R+1/2,R-1/2,0,0)$. Boost along the first spatial axis with velocity $(R-1)/(R+1)$ and translate so that these points become $0$ and $(D,\mathbf 0)$, $D=2\sqrt R$. Write $t_y$ for boosted time in smearing units. The two supports lie between $0$ and $DT$ in this time. The boost has fixed coefficients and preserves four-volume.

## 1. The bound to be shown

Use the [point comparison](../typical-smearing/POINT.md) in this frame. With $\Lambda=\log L$, put

$$
 a(y)=e^{-2\lambda_L t_y/L}r(y)^2,\qquad
 \epsilon\int a=1-\Lambda^{-2},\qquad
 v=\sum_{j\ge1}\epsilon^{j-1}a^{*j}.
$$

Here and below time in a displacement is a difference of boosted times. The numbers $\lambda_L$ stay in a compact positive interval. Set $P_0=I+r*$ and $H_0=P_0 J_T$, with $J_T$ the source in smearing units. To make the possible cancellation explicit, write the first two marks as $z\prec x$ and put

$$
 \begin{aligned}
 C_z(b)&=\mathbf1_{z\prec b}\int_{u\prec z}
       H_0(u) k'(V(b-u))\,d^4u,\\
 A(z,x)&=L^{-2} e^{-\lambda_L t_x/L}
       \left[H_0(z)r(x-z)+(P_0 C_z)(x)\right].
 \end{aligned}
$$

The first term visits $z$. The second changes the count on an edge that spans $z$, with the identity in $P_0$ allowing that edge to end at $x$. Here $V(y)=\pi(y^2)^2/24$ and $k(V)=e^{-V}\sum_{j=0}^5 b_j V^j/j!$. Define $B(q,p)$ by reversing the construction at the receiver, using $p\prec q$, the advanced mean of $W_T$ and the damping $e^{-\lambda_L(DT-t_p)/L}$. These are the [two endpoint kernels](REDUCTION.md#the-two-endpoint-kernels) with the exponential factors multiplied through.

Write $w=\log X$ and $g=w-\log w$. We show

$$
 \mathbb E F^2\ \ge\ \epsilon^4\int A(z,x)^2 v(p-x) B(q,p)^2\,
      d^4z\,d^4x\,d^4p\,d^4q
 \ \ge\ L^2\exp[-8g^2-Cw]. \tag{1}
$$

For the first inequality apply the compensated Poisson isometry to the [leading field](REDUCTION.md#the-two-endpoint-kernels). Its intermediate field $H$ has zero mean, so

$$
 \mathbb E H(x)^2=\epsilon\int A(z,x)^2\,d^4z+\epsilon(a*\mathbb E H^2)(x),
 \qquad
 \mathbb E F^2=\epsilon^2\int B(q,p)^2\mathbb E H(p)^2\,d^4p\,d^4q .
$$

Iterate the first identity and keep all terms with at least one intervening step. The spacetime box contains every intermediate point between the source and receiver by causality, so the intervening convolutions sum to $\epsilon v$. No sign assumption on the full kernels $A$ and $B$ enters (1).

## 2. Choose marks near two faces at once

Fix a small positive constant $c$ to be chosen below and put $d=cw/X$. In physical laboratory coordinates take

$$
 z/T=(-1/2+\alpha,1/2-\eta,y_2,y_3),\qquad
 d\le\alpha\le2d,\quad 3d\le\eta\le4d,\quad
 |y_2|,|y_3|\le d .
$$

Here $z/T$ denotes the laboratory position before boosting and translating. At $q$ use the image of this box under the reflection $y\mapsto (R,R,0,0)-y$. Each box has volume comparable to $(dT)^4$ in smearing units.

We need a bound on the earlier field relative to its value at $z$. Write $\tau$ for the laboratory time from $u$ to $z$ in smearing units. For $u\preceq z$ we claim

$$
 H_0(z)\ge C_1 T^2 (d/w)^2 J_T(z),\qquad
 |H_0(u)|\le C_2 H_0(z)e^{-C_3\tau/(cL)}. \tag{2}
$$

The positive constants here can be taken independent of $c$ for each fixed $0<c\le1$ once $L$ is sufficiently large depending on $c$.

To check this, put $b(s)=\exp[-\log^2(s(1-s))]$ for inward depth $s$. The logarithmic derivative
$2\log(1/[s(1-s)])(1-2s)/[s(1-s)]$ decreases near zero. At $2d$ and $3d$ its values differ by at least $C_4 w/d$ for large $L$, since $\log(1/d)/w\to1$. Consequently for $0\le a<\alpha$,

$$
 b(\alpha-a)b(\eta+a)\le b(\alpha)b(\eta)e^{-C_4 aw/d}.
$$

This controls the largest possible improvement of the spatial factor under a causal displacement into the past. The transverse factors at $z$ are bounded below, and all transverse factors are bounded above.

By the [translated test estimate](../smearing-limit/MEAN.md#4-bounds-on-a-fixed-apparatus), uniformly on the bounded physical region of interest,

$$
 H_0(u)=\frac{T^2}{\kappa}(G_0*J)(u/T)+O(1+\log T).
$$

Use laboratory coordinates in this formula. At radius $s$ on the past light cone of $u$ the time loss from $z$ is $a=\tau/T+s$, and the displacement along the first spatial axis has magnitude at most $a$. For $a\ge\alpha$ the pulse vanishes. Integrating the preceding bound with radial weight $s\,ds$ gives an upper bound on the continuum term of
$C T^2 J_T(z)(d/w)^2 e^{-C_4\tau/(cL)}$. Conversely at $z$ all directions with $0\le s\le d/w$ retain at least a constant fraction of $J_T(z)$, since the two logarithmic derivatives have magnitude $O(w/d)$ throughout these displacements. This gives the lower bound for the continuum term.

Finally $J_T(z)\ge\exp[-2g^2-O_c(w)]$, because $\log(1/d)=g-\log c$ and both depths are fixed multiples of $d$. For $\tau\le 2dT$ the exponential in (2) costs at worst $e^{-O(w)}$, so even the reduced bound dominates the translated test error. For larger $\tau$ the field vanishes. This proves (2).

## 3. A count change cannot cancel the visit on the chosen steps

Fix a closed proper-time interval $[s_0,s_1]\subset(0,\infty)$ on which $|r|\ge r_0>0$. Such a band exists by continuity and [the mean moment](../smearing-limit/MEAN.md#3-how-fast-the-regular-part-falls). Choose $x-z$ in this band with boosted time in $[L,2L]$. The laboratory time $E$ of this displacement is comparable to $L$, with constants depending only on $R$. The set of steps has four-volume comparable to $L^2$ by the radial measure $s\sqrt{t^2-s^2}\,ds\,dt\,d\Omega$.

For $z\prec b\preceq x$, let $t$ be the laboratory time of $b-z$. From (2) and the Gaussian bound on $k'$,

$$
 |C_z(b)|\le C H_0(z)\, cL/t. \tag{3}
$$

Indeed put $y=z-u$, $s=y^2$ and let $\theta$ be the spatial angle from $y$ to $b-z$. Then $(y+b-z)^2$ is at least $s$ and at least $\tau t(1-\cos\theta)$. The absolute edge profile is bounded by $C\exp[-C_5 s-C_5\tau t(1-\cos\theta)]$. Integrating the angle costs at most $C/(\tau t)$, the radial measure is at most $\tau\,ds/2$, and the remaining integral in $\tau$ costs $C cL$ by (2).

For the identity in $P_0$ take $t=E$ in (3). For the convolution use boundedness of $r$ and

$$
 \int_{z\prec b\prec x} t^{-1}\,d^4b\le C/E.
$$

In fact, in the spatial direction of the full step, the null coordinate of $b-z$ lies in $[0,C/E]$ by monotonicity. Its spatial slice is inside a cap of the radius-$t$ ball of height at most $C/E$, with volume at most $Ct/E^2$. Integrate this bound in $t$ up to $E$. We have kept the integral in absolute value before squaring, which avoids a logarithmic loss at the tip.

It follows that $|(P_0 C_z)(x)|\le C c H_0(z)$ with $C$ independent of $c$. Now fix $c$ so small that $C c\le r_0/2$, also imposing the reversed inequality at the receiver. Since $t_x\le O_R(dT)+2L$, (2) gives

$$
 |A(z,x)|\ge \exp[-2g^2-O(w)] .
$$

Reflection gives $|B(q,p)|\ge\exp[-2g^2-O(w)]$ when $q-p$ is in the same step set.

## 4. Join the two ends

Throughout this product of four integration regions the boosted displacement $p-x$ has time $DT+O(Lw)$ and spatial norm $O(Lw)$. The [local limit estimate for the point field](../typical-smearing/POINT.md#2-the-comparison-process-and-its-size) gives

$$
 v(p-x)\ge C_6 L^{-2}X^{-2}.
$$

Explicitly, take the law of the rescaled step $U=y/L$ with density $\epsilon a(y)/(1-\Lambda^{-2})$ in $y$. Choose $n$ nearest to $(t_p-t_x)/(L\mathbb E U^0)$. Then $n\asymp X\asymp\Lambda$ and $w=o(\sqrt n)$. Thus the displacement centred and divided by $L\sqrt n$ stays in a compact set. The uniform local limit proof there applies as $n,L\to\infty$, giving a density at least $C L^{-4}n^{-2}$ for the sum in smearing units. The corresponding term in $v$ multiplies this by $\epsilon^{-1}(1-\Lambda^{-2})^n$, as required.

The volumes from the two outer boxes and the two step sets give at least $C(dT)^8 L^4$. Multiplying by $\epsilon^4=L^{-8}$ and the last lower bound leaves $C L^2 (cw)^8 X^{-2}$. The two squared endpoint bounds now give (1). This estimate concerns the leading field. To draw a conclusion about the signed detector one must still control the other kernels and the law of the fluctuation.
