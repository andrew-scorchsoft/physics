# D95 · The mass left at infinite delay

Use [Gravity 29](../follow-up/absorption/manuscript.tex), its [statement](../follow-up/absorption/claim.tex), [equations and construction](../follow-up/absorption/proof.tex) and units $r_h=1$. Consider solutions smooth through every finite time in that class. Define final gain $M_\infty=\lim_{v\to\infty} M(v)$ using the outer marginal tube. The limit exists by monotonicity and the incident energy bound. No completeness of null infinity, global interior or rate of settlement of the whole metric is asserted.

**Theorem.** At each prescribed incident energy $E>0$, the infimum of $d^2 M_\infty/E$ tends to $4\pi^2$ for stopped incident flux and $16\pi^2$ for a returning radiation field. This also gives the same asymptotic minimum at any delays with $ds\to\infty$, including unbounded delays, by squeezing between final mass and the reading at $\min(s,1)$. Competitors with finite-time readings need only exist to that reading. The lower bound follows from G29. The issue is a uniform upper construction.

## Switch data

Use the G29 tuned profiles with $g_0$ smooth supported strictly inside $(0,1)$ and the mean correction also compactly supported there. These are dense for both endpoint Dirichlet problems. Let $t=v-d$, $A=d^{-3/2}$, constants allowed to depend on this fixed profile family and $E$. At $t=0$ the data satisfy
$$
M_0=O(d^{-2}),\quad
|\psi_0(r)|\le C A\min(r^2,d^2),\quad
\sup_{[1,L]}|\tau_0|=O_L(A),\qquad \psi=r\phi .
$$
Indeed just before the switch of width $d^{-3}$ the inverse estimates give $|\phi(1)|=O(A/d)$ and $|\tau|\lesssim A\min(r,d^2/r)$. Integrate from 1 or infinity. On the switch $L_{\rm out}\psi=f-\int_r^\infty c_\xi\phi\,d\xi=O(d^{-1/2})$ by G29, with $L_{\rm out}=\partial_t+c\partial_r$. Bounded speed and the $\tau$ transport preserve the displayed bounds. The switch leaves the limiting cost $d^2M_0\to\int|g_0'|^2/2$ unchanged. Hereafter $f=0$.

Take any large **fixed** $K$ depending at least on $E$, then $d$ sufficiently large depending on $K$. On each smooth interval $[0,T]$ bootstrap
$$
 X^2=M(T)-M_0\le d^{-2}.
$$
All estimates are uniform in $T$. Write $\|\cdot\|$ for time $L^2(0,T)$. Constants in $O_K$ may depend on $K$, whereas constants without this subscript are uniform for large $K$.

## From the tube out to any fixed radius

Use the radial energy calculation in G29 with initial data now subtracted. Extend $\theta,D$ inside the tube by their tube values and $c\tau$ by zero **for this calculation only**. Put $U=\|\theta/\sqrt D\|$, $V=\|c\tau/\sqrt D\|$ at each radius. Then
$$
U^2-V^2=2[\mu(T,\max(r,R(T)))-\mu(0,\max(r,R(0)))],
\qquad (U^2)'\le2UV/r.
$$
The initial mass is $M_0+O_L(A^2)$ on the extended strip $1\le r\le L$ by radial quadrature. Thus $V^2\le U^2+C_L A^2$. Starting with $U(1)^2=2X^2$ and applying Gronwall to $U^2+C_L A^2$ gives
$$
 U(r)\le r\sqrt{2}X+O_L(A),\quad
 \mu(t,\max(r,R(t)))\le M_0+O_L(d^{-2}).
$$
The latter uses the identity also on shorter intervals. In particular $\|\theta(K)\|\le K\sqrt2 X+O_K(A)$, and the mass excess tends uniformly to zero out to $L=K^2$.

## Separating the outgoing packet

On $r\ge K$ use the actual solution's coefficients. Here $\mu\le E$, $1-D\lesssim 1/r$ by the radial mass and lapse equations, $c=1/2+O(1/r)$, and $0\le c_r\lesssim r^{-2}$. Write $m=1/2+\mu$ here for total mass and
$$
P=L_{\rm out}\psi=\theta+c\phi=-\int_r^\infty D(t,y)m(t,y)y^{-3}\psi(t,y)\,dy .
$$
Transport of initial data alone contributes $W(t,r)=\psi_0(y)$ if the backwards ray hits $t=0$ at $y\ge K$, zero otherwise. For rays $r(t,y)$ from $y$ the Jacobian $J=\partial_y r=\exp\int c_r\,dt$ is between 1 and $1+C/y$. At a fixed terminal radius the absolute arrival-time derivative with respect to $y$ is $J/c$. Consequently
$$
\|W(\cdot,r)\|\lesssim A\min(r^{5/2},d^2\sqrt r),\qquad
\int_K^\infty r^{-3}\|W(\cdot,r)\|dr\lesssim d^{-1}.
$$
Define
$$
 p_0(t)=-\int_K^\infty \frac{m(t,r(t,y))J(t,y)}{r(t,y)^3}\,\psi_0(y)\,dy .
$$
Omitting $D$ costs $O(1/(Kd))$ in time norm by the preceding estimate and the lapse bound. We have $\|p_0\|\lesssim 1/d$ and
$$
 \sup|p_0|+\operatorname{Var}_{[0,T]}p_0\lesssim A(1+\log d).
$$
Indeed $m$ and $J$ are nonnegative bounded nondecreasing along each ray, while $r^{-3}$ decreases. The product has total variation at most $C y^{-3}$, so integrate against $|\psi_0(y)|$.

Let $Z=\sup_{r\ge K}\|P(\cdot,r)\|$. Transport from radius $K$ or initial time and Minkowski's inequality give
$$
 \|\psi(\cdot,r)-W(\cdot,r)\|\le (1+C/K)K\|\phi(\cdot,K)\|+C(r-K)Z .
$$
Indeed the Jacobian from crossing time at $y$ to crossing time at $r\ge y$ is $c(t_y,y)\exp(\int_{t_y}^{t_r}c_r\,dt)/c(t_r,r)=1+O(1/y)$ by differentiating the ray flow. Use only rays that crossed $y$ during the slab. Integrate $P/c$ in radius along them. All norms are finite on each smooth finite slab by compactified regularity.

By the interior estimate at $K^2$ and the global mass bound,
$$
 \int_K^\infty \sup_t (Dm)(t,r)\, r^{-3}dr
 \le \frac{1+O(1/K)}{4K^2}
$$
for sufficiently large $d$. Integrating the term $C(r-K)Z$ costs $O(Z/K)$. Hence
$$
 Z\le C/d+\frac{1+C/K}{4K}\|\phi(K)\|+CZ/K .
$$
The identity $\phi(K)=(P(K)-\theta(K))/c(K)$ gives $Z\le C(d^{-1}+X)+O_K(A)$, absorbing $O(Z/K)$. Repeating at $K$ with the initial contribution removed gives, for $b(t)=2p_0(t)$,
$$
 \|P(K)-c(K)b\|\le
 \frac{1+C/K}{2K}\|\theta(K)\|+\frac{C}{Kd}+O_K(A)
 \le (1/2+C/K)\sqrt2 X+C/(Kd)+O_K(A).
$$
The factor $1/2$ uses the initial mass in the kernel, the fixed-radius transfer and the asymptotic speed. Replacing the mass everywhere by the full incident budget would lose the contraction.

## Charging only the changing part

At $K$ put $w=\phi-b$, $h=c/D=1/2-(1/2+\mu)/K$, $F'(\mu)=1/h$. The flux law and $K\phi_t=\theta-c\tau$ give
$$
d\{F(\mu)+Kw^2/2\}
=\frac{(P-cb)^2-c^2(\tau+w)^2}{2c}\,dt-Kw\,db.
$$
This also holds for continuous bounded variation $b$. Here $F'\ge2$ and $\mu(t,K)\ge M(t)$. Initially $\mu(0,K)=M_0+O_K(A^2)$ and $|w(0)|\lesssim_K A(1+\log d)$. Apply the identity up to every intermediate time. With $W_*=\sup|w|$ at $K$ this gives
$$
 2X^2 \le (1+C/K)\|P-cb\|^2 + O_K(A^2\log^2 d)+ O_K(W_* A\log d).
$$
The same upper bound applies to $KW_*^2/2$ by taking a time of maximum instead. Thus $W_*=O_K(d^{-1})$ under the bootstrap and the last two terms are $o_K(d^{-2})$. Taking square roots now gives
$$
 X\le (1/2+C/K)X+C/(Kd)+o_K(d^{-1}).
$$
Choose $K$ sufficiently large then $d$ sufficiently large. This strictly improves the bootstrap. Once continuation is justified let $T$ tend to infinity, then $d$ and finally $K$ tend to infinity. This proves $M_\infty-M_0=o(d^{-2})$.

## Continuation

On the bootstrap interval additionally assume $D\ge1/2$ (initially strict by G29). Inside $R$, monotonicity of $D\mu$ gives $\mu\le 2M$. Out to any fixed large $L$ the radial estimate bounds $\mu=O_L(d^{-2})$. Along a backwards outgoing ray ending there the radius stays in $[1,L]$ since $c(1)\le0$ and $c(L)>0$. By $c_r\ge D/(2L^2)$ the integrating factor in the $\tau$ equation and $L_{\rm out}\mu=\theta^2/(2D)$ give $|\tau|\le O_L(A)+\sqrt{2L^2\mu}=O_L(d^{-1})$. Thus $-\log D\le O_L(d^{-2})+C/L$ by the far mass bound. This improves the second bootstrap. On $r\ge L$, the radial integral gives bounded $\phi$ and $\theta$ by Cauchy–Schwarz with $\int_L^\infty\tau^2dr\lesssim E$. Transport of $r\tau$ as in G29 bounds it on each finite time interval. The G29 outflow restart at $1$ therefore continues for all finite times. The usual profile approximation gives the claimed infima.

## Derivative constraints

The [inverse estimate](tailproof.md) gives a switch lasting one time unit. The [referee's final two paragraphs](reftail.md) prove the required uniform forward bridge and the compactness argument at zero delay. In particular $|\psi|\le CA\min(r^3/d,d^2)$ at its start. If $q$ bounds $|L_{\rm out}\psi|$ at elapsed time $u$, then $q(u)\le CA+C\int_0^u q$ by radial integration against $O(r^{-3})$ after transporting this initial bound. Thus the switch adds $O(A^2)$ mass and gives precisely the switch data above.

* Every fixed ceiling $\int |f'|^2\le B$ with $B>0$ allows the same final and $ds\to\infty$ minima.
* For a fixed ceiling on $d^2\int|f'|^2/\int|f|^2$, strictly above $\pi^2$ (returning case $4\pi^2$), these same minima hold **even at zero and every intermediate delay**. Indeed the scaled incident fields are then bounded in $H^1_0$, so the G29 transfer at switch-off imposes $G(1)=0$. Approximate the appropriate Dirichlet mode by compact profiles within the strict budget. At or below the threshold smooth compact pulses are impossible.

The final mass of each individual waveform relative to its linear version remains open (D92). The [independent sublinear-delay calculation](tailproof.md) also records a direct estimate before the slow part is subtracted.
