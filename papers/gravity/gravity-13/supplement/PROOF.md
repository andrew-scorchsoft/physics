# How small can the smearing be and still recover the pulse?

D49 · 27 December 2026 · Upper bound

## 1. The measurement and the bound

Take the two [fixed windows](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/finite-detectors/FIXED.md) in four-dimensional Minkowski space. Keep $R\ge4$ fixed. The proof here works for any two fixed, time-separated smooth compact source and detector functions $J,W$. Translate the apparatus into a time slab of fixed width $D$ starting at zero. Sprinkle once with density $\rho=\ell^{-4}$. Put

$$
 h=\ell_k,\qquad T=D/h,\qquad \epsilon=(\ell/h)^4\le1,\qquad x=\sqrt\epsilon\,T=D\ell^2/h^3 .
$$

Use the exact $b_j$ and $\kappa$ from [MEAN §1](MEAN.md), setting $b_j=0$ for $j>5$. An edge from $u$ to $v$ with $n$ sprinkled points strictly between them has the deterministic weight

$$
 U_\epsilon(n)=\epsilon\,\mathbb E[b_{\mathrm{Bin}(n,\epsilon)}].
$$

The binomial here specifies a number. We do not draw a fresh subsample on any edge. Sum over all nonempty future chains of sampled points and put

$$
 S=\frac{\kappa h^2}{\rho}
 \sum_{j\ge1}\sum_{p_1\prec\cdots\prec p_j}
 J(p_1)W(p_j)\prod_{i=1}^{j-1}U_\epsilon(N(p_i,p_{i+1})) .
$$

The single-vertex term vanishes for these windows. All counts and all vertices use the **same** Poisson process. The target is $S_0=\langle W,G_0*J\rangle$, with $G_0(t,\mathbf y)=\delta(t-|\mathbf y|)/(4\pi|\mathbf y|)$.

**Theorem.** There are fixed positive constants $C,K$ such that, for $T$ sufficiently large and $\epsilon$ sufficiently small,

$$
 |\mathbb E S-S_0|\le Ch^2,\qquad
 \sqrt{\operatorname{Var} S}\le C e^{Kx}
 \left(\frac{x\log(2T)}T+\frac{x^2\sqrt{\log(2T)}}{T}\right). \tag{1}
$$

The first estimate is [MEAN §4](MEAN.md). With $h\to0$, the second gives convergence in mean square, hence in probability, whenever $x\le c_*\log T$ eventually for a sufficiently small fixed $c_*>0$. Indeed choose $Kc_*<1$. In particular **every fixed positive multiple** of $h=(D\ell^2)^{1/3}$ works. The constants in (1) have not been optimised.

The proof has two steps. Inside the inverse, the cost of a marked point in the root mean square is at most a constant times a time scale $L$. An exponential weight lets us choose $L$ shorter than $T$. At the detector the last group of points costs less, by a power of $T$. This saving pays for removing the weight.

## 2. Exact expansion with inserted points

Change all coordinates to units of $h$, so $J_h(u)=J(hu)$, $W_h(u)=W(hu)$ and density is $1/\epsilon$. Write $S=\kappa h^6Y$, where $Y$ is the dimensionless chain sum including a prefactor $\epsilon$. For a future displacement $a$ set

$$
 V(a)=\pi(a^2)^2/24,\qquad k(V)=e^{-V}\sum_{j=0}^5 b_j V^j/j!,\qquad
 f(a)=k(V(a)),\qquad r=f+f*f+\cdots .
$$

Use $a^2=(a^0)^2-|\mathbf a|^2$ and set causal kernels to zero elsewhere. Write $P=I+r*$, with $I$ the identity. We have $|k^{(m)}(V)|\le C^{m+1}e^{-\gamma V}$ for some $\gamma>0$ by the product rule, and $|r(a)|\le C(1+\sqrt{a^2})^{-5}$ by [MEAN §3](MEAN.md).

Let $\Delta_z$ insert a point at $z$ and subtract the previous value. For distinct marks put $F_n=\epsilon^{-n}\mathbb E\Delta_{z_1}\cdots\Delta_{z_n}Y$. The [Poisson isometry, Theorem 1.1](https://arxiv.org/abs/0909.3205), also used in [G13](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/papers/gravity/gravity-13/noise.tex), gives

$$
 \operatorname{Var}Y=\sum_{n\ge1}\epsilon^n
 \int_{z_1^0<\cdots<z_n^0}|F_n|^2\,d^4z_1\cdots d^4z_n . \tag{2}
$$

Symmetry cancels the factorial. At any fixed parameters, only a bounded causal hull contributes. The sum is square integrable since a configuration with $N$ relevant points has at most $2^N$ chains and bounded weights on each edge, and Poisson counts have all exponential moments.

Each mark must either be a visited vertex or lie inside one edge interval. Otherwise the mixed difference cancels. An edge with $m$ unvisited marks in its interior contributes $\epsilon^{1+m} k^{(m)}(V)$ after averaging, by differentiating the Poisson mean with respect to the mean count $V/\epsilon$. The edge intervals of a chain are disjoint and contain no other chain vertices. If there are $s$ visited marks and $j$ ordinary vertices, the initial factor $\epsilon$, the $s+j-1$ edge factors, the $n-s$ count differences and the $j$ Poisson integrations give exactly $\epsilon^n$. This is the endpoint-sampled form of G13's thinning calculation. After division by $\epsilon^n$ no density parameter remains.

The marks are ordered by lab time. Each visited vertex gives a singleton. Each edge with changed count gives one consecutive block of $m\ge1$ marks, all inside the same open interval, with no required causal order among them. Different blocks are ordered by the chain. The following rules sum all intervening ordinary chains, including the possibility that successive changed edges share a vertex.

* Start with an ordinary density $H=PJ_h$ of chain ends. A possible extra point mass will be denoted by $a_0\delta_y$.
* **Visit** $z$. Replace the state by $H(z)\delta_z$ plus the ordinary density $H(z)r(\,\cdot-z)$. A previous point mass cannot coincide with a new visit. Its propagation to distinct vertices is already in $H$.
* **Change one count by $m$ insertions.** For $d\nu(u)=H(u)d^4u+a_0\delta_y(du)$ form

$$
 B(v)=\int_{\{u\prec z_i\prec v\ \text{for all marks in this block}\}}
 k^{(m)}(V(v-u))\,d\nu(u).
$$

  The new state is the ordinary density $PB$. The identity in $P$ permits $v$ itself to start another changed edge, be the next visited mark or be measured.
* Finish by pairing the state, including any point mass, with $W_h$.

These rules follow by splitting each chain at its visits and changed edges. The split is unique. In particular, a visit followed immediately by a changed edge starting **at** that visit takes the point mass. The ordinary part accounts for one or more intervening steps. Local absolute convergence justifies regrouping at fixed $T,n$.

Expand the two choices after each visit. Combine a visit using its point mass for the next changed edge with that edge into one operation. Every nonterminal operation then takes an ordinary density to an ordinary density. There are at most $C^n$ patterns, by compositions of the ordered marks and a bounded number of choices per part. We use the triangle inequality between patterns. Within one changed edge we keep the time order of its marks, which supplies essential factorials below.

## 3. A bound for every intermediate operation

For $1\le L\le T$ multiply the density at time $t$ by $e^{-t/L}$. Thus every transition by a displacement $d$ carries $e^{-d^0/L}$. Norms of an ordinary density include the $L^2$ integral over its position and all marks so far. The new marks are integrated once each. Keep the density on the lab slab, extending inputs by zero. One may bound the output on the full space first and then restrict it. Causality already orders old and new blocks and keeps all intermediate vertices within the slab whenever both ends are. In particular there is no extra angular cutoff in the estimates below.

For a future kernel $A$ write $A_L(d)=e^{-d^0/L} A(d)$. The spatial volume element at fixed time $t$ is bounded after angular integration by $2\pi t\,d(d^2)$. Thus

$$
 \|r_L\|_1\le C L^2,\qquad \|r_L\|_2\le C L .
$$

The same holds for the causal envelope $E(d)=\exp[-\gamma'(d^2)^2]$ with fixed sufficiently small $\gamma'>0$. The initial weighted norm is at most $C T^4$ since $\|J_h\|_2\le CT^2$. A visit followed by ordinary propagation costs $\|r_L\|_2\le CL$, by integrating first in the new output and then in the visit position.

**A visit followed by a changed edge starting there.** For this combined operation integrate the $m$ ordered interior marks for a fixed edge displacement $d$. Their contribution to the norm is $V(d)^{m/2}/\sqrt{m!}$. With the derivative bound this is absorbed into $C^m E(d)$, by the exponential series. By Minkowski's integral inequality in the position of the far end relative to the visit, the cost is at most

$$
 C^m\|E_L+|r_L|*E_L\|_2\le C^m L^2\le C^m L^{m+1}. \tag{3}
$$

For the middle inequality use the following elementary shell calculation. The convolution of two future shells $\mathbf1_{d^0>0}\delta(d^2-c)$ and $\mathbf1_{b^0>0}\delta(b^2-\sigma)$ at $X=d+b$ is at most $\pi/2$. In the rest frame of $X$ it is $\pi B/\mu$ with $\mu=\sqrt{X^2}$ and $B$ the spatial radius of $b$ there, at most $\mu/2$. This follows from $d^4b=B\,dc\,d\sigma\,d\Omega/(4\mu)$ on the allowed domain. Both radial profiles are integrable in squared proper time. Their convolution is therefore bounded, and the damping gives $L^2$ norm $O(L^2)$ on the future cone.

**A changed edge starting at an ordinary vertex.** Fix the first mark $z$, write $a=z-u$, $b=v-z$, $X$ for the displacement from $z$ to the output. For the other $m-1$ ordered marks Minkowski gives a factor at most $V(a+b)^{(m-1)/2}/\sqrt{(m-1)!}$, again absorbed into $C^m E(a+b)$. More explicitly, use coordinates relative to $z$ for the remaining marks. At fixed $X,a,b$ the $L^2$ norm in $z$ and the old marks of the incoming weighted density at $z-a$ is its original norm. Integrate in $a,b$ before taking the $L^2_X$ norm. This bounds the operator cost by

$$
 C^m\|(I+|r_L|*)Q_L\|_2,\qquad
 Q_L(b)=\mathbf1_{b\succ0} e^{-b^0/L}
 \int_{a\succ0} e^{-a^0/L} E(a+b)\,d^4a .
$$

For $v=b^0$, $\sigma=b^2$ we have

$$
 Q_L(b)\le C e^{-v/L-\gamma''\sigma^2}
 \min(L/v,1/\sigma),\qquad \|Q_L\|_2\le CL . \tag{4}
$$

Indeed, at $a^0=t$, $a^2=s$ we have $(a+b)^2\ge s+\sigma+t\sigma/v$. If $|\mathbf b|\ge v/2$, integrating the relative cosine using $(a+b)^2$ cancels the spatial radius of $a$ in the measure and costs $C/v$. Integrate the Gaussian tail, then $s$ and $t$, to get $C e^{-\gamma''\sigma^2}\min(L,v/\sigma)/v$ before the outer damping. If $|\mathbf b|<v/2$ use $(a+b)^2\ge s+\sigma+tv$ and the radial measure bounded by $Ct\,dt\,ds$. This costs $C e^{-\gamma''\sigma^2}\min(L^2,v^{-2})$, also sufficient. For the norm use $\int_0^\infty\min(L/v,1/\sigma)^2d\sigma=2L/v$.

The propagated term satisfies $\||r_L|*Q_L\|_2\le CL^2$. In the shell calculation of (3), include $1/b^0$ from (4). Write $t=X^0$, $q=|\mathbf X|$. The boosted time $b^0$ is uniform in angle between $(tu-qB)/\mu$ and $(tu+qB)/\mu$, where $u\ge B$ is its rest-frame time in the frame of $X$. Integrating this reciprocal against the shell measure gives at most

$$
 \frac{\pi}{2q}\log\frac{t+q}{t-q}.
$$

The bound uses the limit at $q=0$. After integrating the profiles, multiply by $CL e^{-t/L}$. On squaring, the factor $q^{-2}$ cancels the radial Jacobian and $\int_0^1\log^2((1+y)/(1-y))\,dy$ is finite. This proves the asserted norm bound, enough for $m\ge2$.

For $m=1$ the direct term already costs $CL$ by (4). Keep the signs in the propagated term. It is exactly [the interior Fourier estimate](INTERIOR.md), with $g(p)=k'(\pi p^2/24)$. Its moment vanishes because $\int_0^\infty k(\pi p^2/24)\,dp=0$ by $P(1/2)=0$ in MEAN §2 (there $P$ denotes a moment polynomial). This gives $CL$ also for the propagated term, uniformly for every incoming density. Applying the estimate at fixed old marks and integrating proves the required bound.

In summary a prefix involving $j$ marks and ending in an ordinary density has **unweighted** norm on the slab at most

$$
 C T^4 e^{T/L}(C L)^j . \tag{5}
$$

Only the final removal of the weight costs the exponential. The separate propagation estimate for $m=1$ prevents a loss of one factor of $L$ per isolated count change.

## 4. Stop at the detector

Write $\psi=P^*W_h$ for the full backward mean field. On the relevant slab it is supported in a region of diameter $O(T)$ and bounded by $CT^2$, by the same cone integrals as before. The smooth profile $T^{-2}\psi(T\,\cdot)$ has bounded derivatives through order five on every fixed compact region, uniformly in $T$. Move the derivatives onto the rescaled test in the convolution, integrating over time differences of order at most $T$. Multiply in scaled coordinates by a smooth compact cutoff equal to one on the relevant region. This gives uniformly bounded $H^5$ and hence a uniformly bounded Fourier $L^1$ norm with weight $1+|q|^2$ by Cauchy–Schwarz in four dimensions. No sharp lower-time cutoff is imposed on $\psi$. Incoming fields vanish before the slab, and $\psi$ vanishes after it.

Use (5) up to, but excluding, the last operation. We now bound the cost of that operation **without damping**, as a multiplier of the incoming norm. Use $T^2$ as the common unit for this cost. It cancels with the initial $T^4$ in (5) and $h^6=D^6/T^6$ in the observable.

* **Last visit.** Include both its point mass and its propagation. The output at $z$ is $H(z)\psi(z)$, so the cost in these units is $C$.
* **Last changed edge with one mark, ordinary input.** The cost is at most $C\log(2T)$ by [the receiver estimate](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/smearing-limit/TERMINAL.md) applied to $\psi/T^2$. Its time cutoff is automatic from the two supports.
* **Visit followed by a final changed edge starting there, $m\ge1$ interior marks.** Integrate over the far endpoint after taking the norm over ordered interior marks as in (3). The remaining integral of $E$ over time at most $T$ is at most $CT^2$. This alone would cost $C^m T^2$. Save a power by keeping **one** interior mark fixed relative to the visit, then integrating over the far endpoint. More precisely let $b$ be the displacement to this first mark. Minkowski in the other $m-1$ marks leaves an integral bounded by $C^m\int_{a\succ0,\ a^0\le T} E(a+b)\,d^4a$ with $b^0\le T$. Its $L^2_b$ norm is bounded by $C^m T$ by (4) with $L=T$ (both dampings are bounded below). The visit position integrates the square of $H$. The cost is therefore $C^m T$.

**At least two marks in the last changed edge, ordinary input.** This is where the second point being in the same interval helps. Keep the first mark at $z$, and put $I=(-a,b)$ relative to it, with $w=a+b$, $t=w^0\le T$, $s=w^2$ and spatial direction $\mathbf n$. On squaring, the $m-1$ remaining marks contribute at most $|I\cap I'|^{m-1}/(m-1)!$ for two copies of the integration variables, dropping only the condition of coming after the first mark. Retain one power of the overlap. Bound the other $m-2$ powers by $[V(w)V(w')]^{(m-2)/2}$. Together with the factorial these are absorbed into the two Gaussian envelopes at cost $C^{2m}$, decreasing the fixed exponent in $E$ if needed. Bound $\psi$ by $CT^2$ and integrate $|H(z-a)H(z-a')|$ in $z$ and old marks by Cauchy–Schwarz. The **square** of the cost in the stated units is at most

$$
 C^{2m}\int_{t,t'\le T} E(w)E(w')\,|I\cap I'|\,d^4a\,d^4b\,d^4a'\,d^4b' . \tag{6}
$$

Both diamonds contain zero. In $I$ the null coordinate $u=y^0-\mathbf n\cdot\mathbf y$ lies in an interval of width $t-|\mathbf w|\le s/t$. The projection transverse to $\mathbf n$ lies in a disk of radius $\sqrt s/2$ by boosting from the rest frame of $w$. At fixed $u$ and transverse coordinates, the second null coordinate $y^0-\mathbf n'\cdot\mathbf y$ varies with slope $1-\mathbf n\cdot\mathbf n'$ as a function of $y^0$. The Jacobian in these coordinates is one. Thus, also using $|I|=\pi s^2/24$,

$$
 |I\cap I'|\le C s^2\min\left(1,\frac{s'}{tt'(1-\mathbf n\cdot\mathbf n')}\right).
$$

At fixed $w,w'$ integrate the choices of $a,a'$ at cost $V(w)V(w')$. The directions in this upper bound are isotropic. The integral of $\min(1,A/u)$ on $0<u<2$ is at most $C A(1+\log_+(1/A))$. Since the radial measures are bounded by $Ct\,dt\,ds$ and $Ct'\,dt'\,ds'$, (6) is at most $C^{2m}T^2\log(2T)$ after integrating the Gaussian moments (including $|\log s'|$ near zero). This gives a cost $C^m T\sqrt{\log(2T)}$.

## 5. Sum without a fixed-order truncation

Take the square root in (2) and bound by the sum of norms over orders and patterns. Each mark now carries $\sqrt\epsilon$. The number of choices in any prefix of length $j$ is absorbed in $C^j$. All constants below are independent of $L,T,\epsilon$. The prefixes from (5) cost a geometric series $\sum_{j\ge0}(C L\sqrt\epsilon)^j$ besides the common factors. For the final operation the costs just proved, including its own marks, sum to at most

$$
 C\left[
 \sqrt\epsilon\log(2T)
 +T\sqrt\epsilon\sum_{m\ge1}(C\sqrt\epsilon)^m
 +T\sqrt{\log(2T)}\sum_{m\ge2}(C\sqrt\epsilon)^m
 \right].
$$

Choose $L^{-1}=T^{-1}+K\sqrt\epsilon$ with $K$ sufficiently large. Then $1\le L\le T$ for small enough $\epsilon$ and large enough $T$, the prefix ratio is at most $1/2$, and the common penalty in (5) is $e^{1+Kx}$. Restoring $\kappa h^6$ proves (1).

This establishes a sufficient regime for the entire sampled inverse. The [lower bound](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/smearing-limit/LOWER.md) gives a large-constant obstruction in mean square for the specific fixed pulses. Neither calculation turns a divergent second moment into a statement about a typical reading.
