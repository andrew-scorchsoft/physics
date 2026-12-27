# D95 · Fixed unscaled derivative budget at short delays

Independent question-only check, 27 December 2026. I started with G29, the derivative and settlement notes, the dead ends and the pre-existing literature review. I checked the active branch list. The following is a further focused search before the derivation.

## Literature

I searched the web, including arXiv, indexed GitHub and Zenodo items and the last few weeks, for Schwarzschild finite-time absorption, wave packets, nonlinear scalar mass gain, fixed incident energy, bandwidth and minimum finite-horizon cost. For the variational counterpart I searched for endpoint trace bounds, half-line Gagliardo–Nirenberg, point interactions, Modica–Mortola boundary energies and terminal penalties in control.

* [De Cesare and Oliveri, §IV, (4.1)–(4.2)](https://arxiv.org/pdf/2305.04970#page=6) give the low-frequency second-order mass formula, and immediately define final mass by the large-time limit. Their approximation does not control a rapid terminal cutoff of an otherwise slow packet.
* [Guzmán and Lora-Clavijo, §§IV–V](https://arxiv.org/pdf/1201.3598#page=5) compare nonlinear absorption for selected wave numbers, amplitudes and widths in a numerical initial-value study.
* [Boni and Carlone, (9)](https://arxiv.org/pdf/2211.12062#page=5) explicitly state the half-line sharp constant 2 in the multiplicative trace estimate. [Holmer and Liu, Proposition 1.3 and §3](https://arxiv.org/pdf/1510.03491#page=5) give the full-line trace estimate and equality profiles. Even reflection supplies the half-line version.

I found no earlier example of this fixed-energy short-delay optimisation in these searches. The trace inequality is known.

## Failure tests selected before deriving the law

Could a thin, oscillatory precursor evade the terminal cost? Could the limit count its energy twice, once in the slow profile and once as a terminal layer? Does smooth compact support spoil equality in a trace bound, or does exact energy and return tuning breach a saturated derivative ceiling? A further possible obstruction is the use of inverse derivative estimates away from the special case of a vanishing terminal profile.

## Law

Use G29's exterior, time and length units, require smooth incident $f$ supported strictly in $(0,d)$, $\frac12\int f^2=E>0$ exactly, and $\int |f'|^2\le B$ with $0<B<\infty$ fixed. Use only delays $s\ge0$ with $ds\to\gamma<\infty$. Let $u\in H^1(0,1)$ be real, $u(0)=0$, $\int u^2=1$, and in the returning case $\int u=0$. Then
$$
 \lim d^2\inf M(d+s)/E
 =\min_u \left\{4\int |u'|^2+\gamma u(1)^2+\frac{E}{2B}u(1)^4\right\}.
$$
The assumptions concern the stopped class, including at $s=0$. Allowing the input to continue through the readout would remove the terminal zero of $f$ used below. The direct method yields the minimum.

## Lower bound

Use G29's estimates for any sequence of bounded scaled gain. In their notation $G_d\to G=\sqrt{8E}\,u$ uniformly and weakly in $H^1$ along a subsequence. Set $c=G(1)/2$. For the last part of the input introduce
$$
 x=d(d-v),\qquad h_d(x)=\sqrt d\,f(d-x/d),\quad 0\le x\le d^2 .
$$
We have $h_d(0)=0$ and $\int |h_d'|^2\le B$ exactly. By diagonal local uniform and weak $H^1$ convergence, a subsequence gives $h(0)=0$, $\int_0^\infty |h'|^2\le B$. On every fixed $[0,L]$ the uniform G29 transfer gives
$$
 \sqrt d\,a_R(d-x/d)=h_d(x)-c+o(1).
$$
For fixed $\epsilon>0$, $L<\infty$, separate the time intervals $[0,d(1-\epsilon)]$, $[d-L/d,d]$ and $[d,d+s]$. They have disjoint interiors for sufficiently large $d$. Apply weak lower semicontinuity on the first, uniform transfer on the second and G29's lag estimate on the third, always using $D\le1$. Then
$$
 \liminf d^2 M(d+s)\ge
 \tfrac12\int_0^{1-\epsilon}|G'|^2+
 \tfrac12\int_0^L|h-c|^2+\tfrac12\gamma c^2.
$$
Send $\epsilon\downarrow0$ and $L\to\infty$. Thus $z=h-c\in H^1(0,\infty)$, $z(0)=-c$. Integrating $(z^2)'$ to a sequence of points with $z\to0$ gives $c^2\le 2\|z\|_2\|z'\|_2$, so $\int z^2\ge c^4/(4B)$. This charges the extra $c^4/(8B)$ in scaled mass. Oscillation, an earlier precursor or additional variation on intermediate scales cannot evade this bound. No bound on a derivative of the transfer error is used.

## Recovery with exact tuning

Fix a smooth $G=\sqrt{8E}\,u$ vanishing near the origin. Use G29's inverse family $G_{t,b}=t(G+b\beta)$ for the fixed interior mean correction $\int\beta=1$, setting $b=0$ without return. Write $f_i$ for its inverse input. Uniformly on the fixed parameter rectangle, the original inverse bounds suffice to show $|f_i'|\le C A$, $A=d^{-3/2}$, even when $G(1)\ne0$.

Indeed $|\theta|+|\tau|\le CA\min(r,d)$ follows by integrating the radial equation from the inner sphere with $|\tau|\le CA\min(r,d^2/r)$. Thus $|\phi_v|\le CA$ and $|\mu_v|\le CA^2\min(r,d)^2$. Integrate by parts in $(\log D)_v=-\int_r^\infty \tau\tau_v/y\,dy$ using $\tau_v=-(c_{\rm geo}\tau)_r-\theta/r$, where $c_{\rm geo}$ is the G29 ray speed. The boundary term is $O(\tau(r)^2/r)$ and the remaining integral is bounded by $C\int_r^\infty (\tau^2+|\tau\theta|)y^{-2}\,dy$, both $O(A^2d)$. Hence $\int_1^\infty |(c_{{\rm geo},r})_v|\,dr=O(A^2d)$ since $c_{{\rm geo},r}=D(1/2+\mu)/r^2$. Differentiating $f_i=a+c_{\rm geo}(1)\phi(1)+\int c_{{\rm geo},r}\phi$ now gives the result, since $\sup |\phi|=O(Ad)$ and $|c_{{\rm geo},v}(1)|=O(A^2d)$ by $c_{\rm geo}(1)=-D(1)m$. Consequently $\int |f_i'|^2=O(d^{-2})$.

For $c\ne0$, take $0<B_*<B$ and $\eta=2B_*/c^2$. The deficit profile $e^{-\eta x}$ has squared derivative integral $\eta/2$ and squared integral $1/(2\eta)$. Approximate it in $H^1(0,\infty)$ by smooth $p$ identically 1 near zero and zero near and after a fixed $L$. Blending with 1 over a shrinking initial interval costs $O(\delta)$ in squared derivative error on length $\delta$ since the mismatch is $O(\delta)$. Truncation at infinity costs exponentially little. Take the approximation sufficiently close that $c^2\int|p'|^2<B$. For $c=0$ take any such fixed $p$.

Use $f=(1-p(d(d-v)))f_i$ to $d$, zero thereafter, switching to forward evolution at $v_0=d-L/d$. The transition changes $I(d)$ by $O_L(d^{-2})$ and $J(d)/\sqrt d$ by $O_L(d^{-2})$, uniformly. Thus the same opposite face signs as in G29 permit exact energy and return tuning with $t\to1$ and $b\to0$. The constraint need only hold at the tuned pair. There $\sqrt d f_i(d-x/d)\to c$ uniformly on $[0,L]$. The derivative of the prefactor therefore costs $c^2\int|p'|^2+o(1)$ in squared norm, while the other derivative term is $o(1)$ in norm. This gives strict admissibility for large $d$.

G29's finite forward continuation estimate uses only $|f|=O(d^{-1/2})$ and applies through the entire switch and lag. Its $N_0$ estimate gives $\sup|\phi|=O(d^{-1/2})$ and $D=1-o(1)$. The initial compact-radius estimate and transport over $O_L(d^{-1})$ give $\sqrt d\phi=G(1)+o(1)$ on fixed compact radii. The $O(r^{-2})$ kernel tail and $\int_R^\infty c_{{\rm geo},r}=1/2$ give $\sqrt d\,a_R=-cp(x)+o(1)$ on the switch and $-c+o(1)$ on the lag. The limiting scaled mass is
$$
 \tfrac12\int_0^1 |G'|^2 + \tfrac12 c^2\int_0^\infty p^2 + \tfrac12\gamma c^2.
$$
Send the profile error to zero, $B_*\uparrow B$ and then approximate general $H^1$ profiles by smooth ones preserving the initial zero, any mean constraint and the norm as in G29. Division by $E$ gives the claimed coefficients.

## Scalar evaluation and checks

Write $\lambda(q)$ for G29's unit-norm quadratic minimum at penalty $q\ge0$ and $y(q)=u_q(1)^2$ for its ground mode. The mode is unique up to sign. With $\lambda=4k^2$, use $\sin kt$ in the free case. With return, solving $-u''=k^2u+\text{constant}$ under the two conditions at zero and on the mean gives the one-dimensional span of
$$
(k-\sin k)\sin kt-(1-\cos k)(1-\cos kt),
$$
since $k-\sin k>0$. Impose $4u'(1)+qu(1)=0$. In the free case the smallest positive root solves $4k\cos k+q\sin k=0$. With return it solves
$$
4k(k\cos k-\sin k)+q[k\sin k+2(\cos k-1)]=0.
$$
At $q=0$ this reproduces the two G29 modes. Each finite penalty gives a strict improvement over the Dirichlet minimum, since a Dirichlet ground mode would have to satisfy the natural boundary condition too, yet its terminal derivative is nonzero. Thus $y(q)>0$. Continuity follows by compactness and simplicity. Comparing two minima at each other's penalty proves $y$ nonincreasing. There is a unique $q$ solving $q=\gamma+(E/B)y(q)$. Completing the square in $u(1)^2$ gives the desired value
$$
 \lambda(q)-\frac{B}{2E}(q-\gamma)^2 ,
$$
attained in the limiting problem precisely by $\pm u_q$. It lies strictly between the unconstrained G29 and Dirichlet values for finite positive $B$ and finite $\gamma$. The first inequality follows from $y(\gamma)>0$ and attainment. For the second, evaluate at $u_q$ and use $\lambda(q)$ below the Dirichlet value. Compactness recovers the Dirichlet value as $B\downarrow0$ and a test at $u_\gamma$ recovers G29 as $B\uparrow\infty$. A linear ramp of width $c^2/B$ costs $c^4/(6B)$ in scaled mass, a factor $4/3$ over the exponential, so it gives an incorrect sharp coefficient.

I repeated the search using the resulting nonlinear Robin and quartic endpoint form, rapid cutoff and bandwidth, and references to De Cesare and Oliveri. [The earlier fixed-Schwarzschild study, §§II–IV and (13)–(14)](https://arxiv.org/pdf/1107.3173#page=3) fits a specific packet family numerically. Its extrapolation in width concerns that family. I found no earlier example of the short-delay law in these searches. I have not reviewed other branches' proofs of the same claim.

## Necessary switch shape

For any sequence attaining the limiting minimum choose the overall sign so $G_d(1)\ge0$, giving $G(1)>0$ in the limit. The uniqueness just shown and compactness then force the same $G$ on every subsequence. All inequalities in the lower bound are equalities in the limit. Since $c\ne0$, equality in the trace estimate requires $h-c=-c\exp(-2Bx/c^2)$ and $\int |h'|^2=B$. In particular $h_d$ converges locally uniformly to $c(1-\exp(-2Bx/c^2))$. Extend $h_d'$ by zero beyond $d^2$. Local weak convergence and the global norm bound give global weak $L^2$ convergence by density. The norm bound and saturation now force strong convergence. Thus the proportion of the derivative budget spent in the last $L/d$ tends to $1-\exp(-4BL/c^2)$ for each fixed $L>0$. This concerns the incident waveform and is not an independent astrophysical prediction.
