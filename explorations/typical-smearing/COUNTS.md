# How much can the count terms change a point response?

D51 · 27 December 2026 · Operator estimates in smearing units

The simple upper bound in [D49](../smearing-limit/PROOF.md) gives the same power of the duration for a visited point and for an inserted point which changes a count. A point source lets us improve the comparison. After a visit most of the squared mass of the response sits at high spatial frequencies. Changing a count on the next edge has much less effect there. Two or more count changes in the same edge also cost less because two thin diamonds rarely overlap much.

## 1. Notation and statements

Use the weighted recursion of [D49 §3](../smearing-limit/PROOF.md). Set $L=\epsilon^{-1/2}\ge2$ and use damping $e^{-\lambda t/L}$ where $\lambda$ ranges in a fixed compact subinterval of $(0,\infty)$. All constants below can depend on this subinterval. Use $R(a)=e^{-\lambda a^0/L}r(a)$, $P=I+R*$, $V(a)=\pi(a^2)^2/24$ on the future cone and

$$
 g_m(a)=\mathbf1_{a\succ0} e^{-\lambda a^0/L} k^{(m)}(V(a)).
$$

The regular part $r$ and step $k$ are those in [D49](../smearing-limit/MEAN.md). The proof needs $|r(a)|\le C(1+\sqrt{a^2})^{-5}$, $|k^{(m)}(V)|\le C^{m+1}e^{-cV}$ and the vanishing moment $\int_0^\infty p^2 k'(\pi p^2/24)\,dp=0$.

We take norms over the full spacetime of the output and over all inserted marks, ordered by time within each group. Old mark coordinates travel along as extra parameters and are also integrated in $L^2$. For an ordinary incoming density $H$ put

$$
 B_m H(x;z_1,\ldots,z_m)
 =P_v\left[\int H(u)g_m(v-u)\prod_{j=1}^m\mathbf1_{u\prec z_j\prec v}\,d^4u\right]\!(x) .
$$

Here $P_v$ acts on the $v$ variable. Write $A_m$ for the corresponding kernel with a unit atom at $u=0$. An atom from a preceding visit at $y$ has instead the translate of $A_m$ multiplied by the incoming value $H(y)$. The ordinary output of a visit is $V_1H(x;y)=R(x-y)H(y)$. All these definitions exclude the factors $\epsilon^{1/2}=L^{-1}$ per mark in the square root of the Poisson isometry.

Let $\Pi_{\le q}$ be the projection to spatial Fourier frequencies of Euclidean length at most $q$, acting on the ordinary density coordinate only. Use $\Lambda=\log(2L)$. We claim

$$
\begin{aligned}
 \|B_1\|&\le CL,\\
 \|B_1\Pi_{>q}\|&\le C(L\Lambda/q)^{1/2},\\
 \|\Pi_{\le q} B_1\|&\le C(qL)^{1/2}\Lambda,\qquad
 \|\Pi_{\le q}R\|_2\le C(qL)^{1/2},\\
 \|B_m\|&\le C^m L\Lambda\quad (m\ge2),\\
 \|A_m\|_2&\le C^m L\Lambda\quad (m\ge1).
\end{aligned}\tag{1}
$$

All operator norms in (1) are $L^2$ to $L^2$. The estimates hold on the full space with no intermediate time cuts. This convention matters for the spatial and temporal Fourier arguments. Causal support of each stage already puts earlier marks before later groups. At the end one can restrict outputs to a time interval or a spatial region.

## 2. A single count change at high incoming frequency

Write $X=x-z$, $a=z-u$, $b=v-z$ and Fourier transform in $z$ at fixed $X$, with real Euclidean frequency $\xi=(\xi_0,\boldsymbol\xi)$. The multiplier on $\widehat H(\xi)$ is the sum of

$$
 D_\xi(X)=\int_{a\succ0} e^{-i\xi\cdot a}g_1(a+X)\,d^4a\ \mathbf1_{X\succ0},
 \qquad K_\xi(X)=(R*D_\xi)(X).
$$

The first line of (1) is [D49 §3](../smearing-limit/PROOF.md), including its [interior lemma](../smearing-limit/INTERIOR.md). In particular, with $\mu=\sqrt{X^2}$, $v=X^0$, for $X\succ0$ we have the pointwise bounds

$$
 |D_\xi(X)|\le C e^{-c v/L-c\mu^4}\min(L/v,1/\mu^2),\qquad
 |K_\xi(X)|\le C e^{-c v/L}\min(\mu,\mu^{-2}).\tag{2}
$$

To improve them away from small incoming frequencies, use the rest frame of $X$. Let $M$ be the spatial length of the transformed Fourier covector in this frame. At rest-frame time $t$ and spatial radius $d$ of $a$, the spherical average $Q$ of $\exp(-\lambda a^0_{\rm lab}/L-i\xi\cdot a_{\rm lab})$ satisfies

$$
 |Q|\le \min(1,C/(dM)).
$$

Indeed write the exponent as $-\alpha t+\mathbf u\cdot\mathbf a$ and use $\Re\alpha\ge|\Re\mathbf u|$, $|\Im\mathbf u|=M$. For $|\Re\mathbf u|\ge M/2$ the absolute spherical integral already has this bound by integrating a real exponential. Otherwise in the formula $Q=e^{-\alpha t}\sinh(\beta d)/(\beta d)$ one has $|\beta|^2=|\mathbf u\cdot\mathbf u|\ge3M^2/4$ and $|\Re\beta|\le\Re\alpha$. The formula and the latter inequality are proved in [the interior lemma](../smearing-limit/INTERIOR.md).

For $D_\xi$ use $s=a^2$ and $d=\sqrt{t^2-s}$. The measure after angular integration is $2\pi d\,dt\,ds$, so

$$
 |D_\xi(X)|\le \frac{C e^{-\lambda v/L}}M
 \int_0^\infty dt\int_0^{t^2} e^{-c(s+\mu^2+2\mu t)^2}\,ds
 \le \frac{C e^{-c v/L-c\mu^4}}{\mu M} .\tag{3}
$$

For $K_\xi$, use the variables of [the interior lemma §2](../smearing-limit/INTERIOR.md). Put $c_0=(X-b)^2$, $D=(\mu^2-c_0)/\mu$, $\sigma=b^2$, $p=(a+b)^2$ and $A=tD/(2t+D)^2$. The measure after integrating the relative angle is a constant times $\mu^{-1}dc_0\,dt\,dp\,ds\,d\sigma$. On the allowed $s,\sigma$ region we have

$$
 \int \frac{ds\,d\sigma}{\sqrt{t^2-s}}\le C A p^2/t.
$$

For $t\ge D$ use $s\le p$, $\sigma\le Dp/t$ and $\int_0^{\min(t^2,p)}(t^2-s)^{-1/2}ds\le 2p/t$. The $\sigma$ bound follows from the smaller null component of $b$ being at most $p/t$ and the larger at most $D$. For $t<D$ and $p\ge c_1 tD$ with a small fixed $c_1>0$, use $\sigma\le p$ and the bound $2t$ on the $s$ integral. Finally, for $t<D$, $p<c_1tD$, the larger null component of $b$ is at least $D-p/t$, so $s\le 2tp/(D-p/t)$ by the lower endpoint of $p$. This is at most $t^2/2$ for small enough $c_1$, and $\sigma\le p$ suffices again. Integrating $A/t$ in $t$ costs a constant independent of $D$. Thus the spherical estimate gives

$$
 |K_\xi(X)|\le\frac{C e^{-c v/L}}{\mu M}\int_0^{\mu^2}|r(\sqrt{c_0})|\,dc_0
 \le \frac{C e^{-c v/L}\min(\mu^2,1)}{\mu M} .\tag{4}
$$

Write $k_0=|\boldsymbol\xi|>0$ and $u$ for the cosine between $\boldsymbol\xi$ and $\mathbf X$. The parallel component alone gives $\mu M\ge|v k_0 u+|\mathbf X|\xi_0|$. At fixed $v,\mu$ the direction of $\mathbf X$ is integrated uniformly, so combine (2) with (3) or (4) via

$$
 \int_{-1}^1\min\big(B^2,C_0^2/|v k_0u+d_0|^2\big)\,du
 \le 4BC_0/(v k_0).
$$

The spatial radial measure is at most $C v\,d(\mu^2)$. For (3) the remaining integral in $\mu^2$ is bounded by $C[1+\log(1+L/v)]$ using the Gaussian factor and $\min(L/v,1/\mu^2)$. For (4) it is at most $C\log(2+v)$ using $\min(\mu,\mu^{-2})\min(\mu^2,1)$ and $\mu\le v$. Time integration against $e^{-c v/L}$ proves $\|D_\xi+K_\xi\|_2^2\le CL\Lambda/k_0$, as required.

## 3. Low outgoing frequency

At fixed $v$ each multiplier in (2) is bounded by a radial envelope $e^{-c v/L}F_v(\mu^2)$ with

$$
 \int_0^{v^2} F_v(s)\,ds\le C\log(2+L+v).
$$

For the direct term use $\int_0^{v^2}\min(L/v,1/s)\,ds\le1+\log_+(Lv)$. For $R$ the corresponding integral is bounded by a constant. To estimate squared spatial mass below $q$, majorise the frequency indicator by a Gaussian. Its convolution kernel is $Cq^3 e^{-c q^2|\mathbf X-\mathbf X'|^2}$. At radii $r_1,r_2$ its angular integral is at most $C q/(r_1r_2)$ by integrating the relative cosine. The remaining radial factors $r_i\,dr_i$ are half the respective squared proper time measures. Thus integrating in $v$ gives the low-frequency estimates in (1). In the coordinates $(z,X)$ a spatial projection in the output at fixed $z$ is precisely the same projection in $X$.

## 4. Two marks in one edge, or a changed edge after an atom

We give the estimates with the signs discarded. We use three elementary bounds.

**Overlap of outgoing propagators.** For future displacements $b,b'$ from the first mark, with $q=|\mathbf b-\mathbf b'|$,

$$
 \int |R(X-b)R(X-b')|\,d^4X
 \le C L\min(L,1/q).\tag{5}
$$

The first bound follows by Cauchy–Schwarz. For the second fix $X^0$ and use the two squared proper times as radial and angular coordinates around $\mathbf b$. The spatial measure is $\pi/(2q)$ times the product of the two differentials. Integrate the two absolute profiles, then integrate the time exponential from $\max(b^0,b'^0)$ to infinity.

**Overlap of diamonds.** For two diamonds containing zero in their closures use their total displacements $w,w'$, times $t,t'$, squares $s,s'$ and the cosine $u$ between their spatial directions. As in [D49 §4](../smearing-limit/PROOF.md), their common volume is at most

$$
 C s^2 \min\left(1,\frac{s'}{tt'(1-u)}\right).\tag{6}
$$

Indeed use the null coordinate along the first direction, the two transverse coordinates and time. Their available widths are at most $s/t$, $O(\sqrt s)$ in each transverse direction, and $s'/[t'(1-u)]$, respectively. This also covers two diamonds with the same initial tip.

**Where the far endpoint can be.** For $w\succ0$ and $b$ integrated uniformly in $(0,w)$ with unnormalised Lebesgue measure, the density of $|\mathbf b|$ is at most $C s^2/t$. If $|\mathbf w|<t/2$ this follows from the spatial ball and time bounds. Otherwise use $b^2$ and $(w-b)^2$ in the rest frame of $w$. At fixed squares the radius there is $B$, and the measure is $B/(4\sqrt s)$ times the two squared differentials and solid angle. Boosting back to the lab gives $b^0$ uniform on an interval of length $2|\mathbf w|B/\sqrt s$. Changing from $b^0$ to $|\mathbf b|$ at fixed square has inverse derivative at most one. Integrate both squares up to $s$ to obtain the bound.

For **$B_m$ with $m\ge2$**, the identity part of $P$ costs at most $C^m L$ by the first-mark estimate [D49 (4)](../smearing-limit/PROOF.md). For the propagated part pin $z_1=z$ and use $a=z-u_{\rm start}$, $b=v-z$, $w=a+b$, $X=x-z$. On squaring, use Cauchy–Schwarz in $z$ and old marks for the two inputs. The $m-1$ remaining ordered marks cost at most the common volume of $(-a,b),(-a',b')$ to power $m-1$, divided by $(m-1)!$. Retain one power for (6), bounding the others by $[V(w)V(w')]^{(m-2)/2}$. The factorial absorbs them into the Gaussian profiles, with a factor $C^{2m}$.

In (5) use $q\ge\big||\mathbf b|-|\mathbf b'|\big|$. At fixed $w,w'$ integrate over $b,b'$ in their diamonds using the radial density estimate for the longer one. The result is at most

$$
 C s^2(s')^2 L\,\frac{\log(2+L\max(t,t'))}{\max(t,t')}.
$$

The bound in (6) is independent of $b,b'$. After angular integration it is at most
$C s^2 s'[1+\log_+(tt'/s')]/(tt')$. This cancels both radial time factors from $d^4w\,d^4w'$. The Gaussian moments in $s,s'$ absorb all powers and $|\log s'|$ near zero. The remaining integral is bounded by

$$
 C^{2m} L\int_0^\infty\!\!\int_0^\infty
 e^{-c(t+t')/L}
 \frac{\log(2+L\max(t,t'))\log(2+t+t')}{\max(t,t')}\,dt\,dt'
 \le C^{2m} L^2\Lambda^2 .
$$

For **$A_m$ with $m\ge1$** the direct part costs at most $C^m L$ by integrating the marks at fixed endpoint. In the propagated part take $w,w'$ to be the displacements of the ends of the two changed edges from their common starting atom. Use (6) on one of the $m$ marks, absorbing the rest as before. This time (5) is bounded by $C L\min(L,1/|\sqrt{t^2-s}-\sqrt{(t')^2-s'}|)$. The angular integral cancels the radial time factors as above. At fixed $s,s'$ the remaining time integral, excluding the prefactor $L$, is at most

$$
 C\int_{\sqrt{s}}^\infty\!\!dt\int_{\sqrt{s'}}^\infty\!\!dt'\,
 e^{-c(t+t')/L}
 (1+\log(2+t+t')+|\log s'|)
 \min\left(L,\frac1{|\sqrt{t^2-s}-\sqrt{(t')^2-s'}|}\right)
 \le C L\Lambda(\Lambda+|\log s'|).
$$

To see this, absorb $\log(2+t+t')$ by $C\Lambda$ while halving the damping rate. In the inner integral change from $t'$ to its spatial radius with inverse derivative at most one. Distances up to $L$ cost $O(\Lambda)$ and larger distances cost a constant by the time damping. Integrate $t$ with the remaining damping. The same Gaussian moments now finish (1).

## 5. Point source, every order of the variance

Fix a point source at zero and a prescribed ordinary output $x\succ0$. Let $F(0,x)$ be the G13 point chain response, including the direct edge, divided by $\epsilon$. Thus $F(0,x)$ in this note equals $F(x)/\epsilon$ in [POINT](POINT.md), which uses the raw reading. At density $1/\epsilon$ its mean is $r(x)$. Write

$$
 H_n(x;z_1,\ldots,z_n)=
 e^{-\lambda x^0/L}\epsilon^{-n/2}
 \mathbb E\Delta_{z_1}\cdots\Delta_{z_n} F(0,x)
$$

on time-ordered marks, so squared $L^2$ norms in the marks are exactly the variance contributions for $n\ge1$. Put $H_0=R$. Write $H_n^{\rm v}$ for the terms visiting all marks. Set $\beta=\|R\|_2/L$. Then

$$
 \|H_n^{\rm v}\|_2=L\beta^{n+1},\quad
 \frac{\|H_n-H_n^{\rm v}\|_2}{L\beta^{n+1}}
 \le C\frac{(n+1)\Lambda^2}{L}\exp(C n\Lambda^2/L).\tag{7}
$$

These norms integrate the output over **all** spacetime as well as the marks. The error bound is for large enough $L$ and is uniform in $\lambda$ as specified above. In particular $\beta$ is bounded away from zero and infinity by the cone measure and nonvanishing of $r$ on a proper-time band.

To see how an ordinary visit helps, use a seminorm $Z$ given by the $L^2$ norm after spatial Fourier transformation in the output coordinate with the multiplier $\min(1,(L|\boldsymbol\xi|)^{-1/2})$. Equations (1)–(4) imply

$$
 \|B_1 H\|_2\le C L\sqrt\Lambda\, Z(H),\qquad
 Z(B_1 H)\le C\Lambda^{3/2}\|H\|_2,\qquad Z(R)\le C\sqrt\Lambda .
$$

For the first assertion use the pointwise squared multiplier bound $\min(CL^2,CL\Lambda/|\boldsymbol\xi|)$ before integrating. For the others use (1) below $L^{-1}$, on dyadic shells up to $L$, and use the full norm with multiplier at most $L^{-1}$ above $L$. Also $Z(V_1 H)=Z(R)\|H\|_2$ by translation.

Use bars for operators with their mark factors included, so $\bar V=L^{-1}V_1$, $\bar B_m=L^{-m}B_m$, $\bar A_m=L^{-m}A_m$. A visit followed by a changed edge starting at that visit contributes the operator $\bar C_m$ sending $H$ to the translated $\bar A_m$ times $L^{-1}H(y)$, with $y$ also integrated as a mark. In particular $\|\bar C_m\|=L^{-1}\|\bar A_m\|_2$. Thus

$$
 \|\bar V\|=\beta,\quad \|\bar B_1\|\le C,\quad
 \|\bar B_1\bar V\|\le C\Lambda/L,\quad
 \|\bar B_1^2\|\le C\Lambda^2/L,\quad
 \|\bar B_1 R\|_2\le C\Lambda.
$$

The full-space operator estimates are applied to the actual causal composition. With no intermediate restriction the support already imposes ordering between groups, including when some intermediate vertices coincide.

By [D49 §2](../smearing-limit/PROOF.md) with fixed endpoints, omitting a sampled endpoint factor at each end and normalising as above, the exact decomposition for $n\ge1$ is

$$
 H_n=\bar V H_{n-1}
 +\sum_{m=1}^n\bar B_m H_{n-m}
 +\sum_{m=1}^{n-1}\bar C_m H_{n-m-1}
 +\bar A_n .
$$

The last term uses the source atom directly. Each visited mark supplies one extra edge in place of an ordinary chain integration, and each change in a count supplies one factor $\epsilon$ on its edge. In either case multiplication by $\epsilon^{-1/2}$ in $H_n$ leaves $L^{-1}$ per mark. The all-visited term is $\bar V^n R$, with exactly the norm in (7).

Expand just the term $\bar B_1 H_{n-1}$ once more by this same decomposition if $n\ge2$. For $h_n=\|H_n\|_2$ and $e_n=\|H_n-H_n^{\rm v}\|_2$ we obtain

$$
 h_n\le\beta h_{n-1}+b_n+\sum_{j=2}^n d_j h_{n-j},\qquad
 e_n\le\beta e_{n-1}+b_n+\sum_{j=2}^n d_j h_{n-j}.
$$

Here $b_1=\|\bar B_1R\|_2+\|\bar A_1\|_2$, and for $n\ge2$ take $b_n=\|\bar A_n\|_2+\|\bar B_1\bar A_{n-1}\|_2$. For $d_j$ take the sum of norms of $\bar B_j,\bar C_{j-1}$, together with $\bar B_1\bar V,\bar B_1^2$ for $j=2$ or $\bar B_1\bar B_{j-1},\bar B_1\bar C_{j-2}$ for $j\ge3$. By (1) and the preceding estimates,

$$
 b_n\le C^n\Lambda L^{-\max(n-2,0)},\qquad
 d_j\le C^j\Lambda^2 L^{-\max(j-2,1)}.
$$

In particular $\sum b_n/(L\beta^{n+1})\le C\Lambda/L$ and $\sum d_j/\beta^j\le C\Lambda^2/L$. After division by $L\beta^{n+1}$, the previous maximum of the normalised $h_j$ is multiplied at each step by at most $1+C\Lambda^2/L$, plus the normalised $b_n$. Thus $h_n/(L\beta^{n+1})\le(1+C\Lambda/L)\exp(C n\Lambda^2/L)$. Summing the inequality for $e_n$ with $e_0=0$ proves (7).

This comparison preserves the exponential rate of the all-visited norms through orders $n=o(L/\log^2 L)$. It does not by itself transfer a probability estimate from a norm integrated over outputs to any specified pair of points.

## 6. Weighted sum over all orders

There is no sampled source or receiver quadrature in (7). The starting contact is the atom at zero that gives $\bar A_n$ when the next edge changes a count. At the far end the identity in $P$ allows a changed edge to **end at the prescribed receiver**. If the final mark is a visit, $\bar V$ uses $R$ because that visit and the prescribed receiver are distinct almost everywhere in the integration. The zero-edge diagonal contact at the source is excluded from the point response. In particular no Dirac mass is squared.

Choose $\lambda$ by $\beta^2=1-\delta$, for example $\delta=(\log L)^{-2}$. This is possible uniquely for large $L$ in a fixed compact positive interval. Indeed $\beta^2$ is continuous and strictly decreasing in $\lambda$, and at any fixed $\lambda>0$,

$$
 \beta^2=\frac{4\pi}{L^2}\int_0^\infty e^{-2\lambda t/L}\,dt
 \int_0^t s\sqrt{t^2-s^2}\,|r(s)|^2\,ds
 \longrightarrow \frac{\pi}{\lambda^2}\int_0^\infty s|r(s)|^2\,ds
$$

by rescaling $t$ and dominated convergence. Here $s$ denotes proper time.

Let $F^{\rm v}$ have kernels given by the all-visited terms, using the **same** compensated Poisson process. Explicitly, it is the solution obtained by iterating

$$
 F^{\rm v}(x)=r(x)+\epsilon\int_{0\prec z\prec x}
 r(x-z) F^{\rm v}(z)\,\widetilde N(dz),
 \qquad \widetilde N(dz)=N(dz)-\epsilon^{-1}d^4z .
$$

In the damped norm the series converges by the geometric sum in (7). For $\delta\to0$ with $L\delta/\Lambda^2\to\infty$, the Poisson isometry and (7) yield

$$
 \begin{aligned}
 \mathbb E\|e^{-\lambda t/L}F^{\rm v}\|_2^2
 &=L^2(1-\delta)/\delta,\\
 \mathbb E\|e^{-\lambda t/L}(F-F^{\rm v})\|_2^2
 &\le C\Lambda^4/\delta^3 .
 \end{aligned}
$$

Indeed $(1-\delta)^n e^{2Cn\Lambda^2/L}\le e^{-n\delta/2}$ eventually, and $\sum_{n\ge0}(n+1)^2e^{-n\delta/2}=O(\delta^{-3})$. One may first apply the isometry on bounded subsets and then use monotone convergence. This proves a relative root mean square bound $C\Lambda^2/(L\delta)$ in this norm, including the stated logarithmic choice.
