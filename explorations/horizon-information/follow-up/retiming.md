# D83 · A retimed encounter at the minimum of the original lapse

**Claim for review.** In the single angular theory of [Gravity 27 v1, §2](https://github.com/andrew-scorchsoft/physics/blob/8bd36e0bfee858949c279d3076d26aa6f3859f31/explorations/horizon-information/manuscripts/pulses/body.tex) with an allowed smooth continuation (take the exact inverse-square tail), there is a sequence of smooth one-exterior preparations with incident energy tending to zero for which at the marked radius $b=1/2$,
$$
 -(\nabla\chi)^2\ \ge c_* \epsilon^{p-1}\to\infty,\qquad
 1/2<p<1 .
$$
Here $p$ is a fixed exponent, unrelated to the radial cutoff function of v1. Take $\epsilon\downarrow0$ and then choose $j$ sufficiently large at each step so $\lambda^2=2e^{-j\pi}$ and $\lambda=o(\epsilon)$. The two smooth pulses of fixed shape and width are prescribed in $\theta=rL\phi$ on the **moving marginal tube** $R(v)$ using advanced time normalised at infinity. Their sizes are $\epsilon,\epsilon^p$ and their separation is comparable to $1/\epsilon$, much shorter than $1/\lambda$. The actual incoming radiation is prepared from one past null infinity and may have a tail between those pulses. Its peak derivative tends to zero. We do not infer two disjoint supports at infinity, an instability of a fixed solution, a detector kick or collapse from a regular centre.

## 1. Inverse preparation from one exterior

Use the variables, normalisation and equations of v1. Set $c=-B$, $X=-\tau=-r\phi_r$, $\theta=rL\phi$, so $L=\partial_v-B\partial_r$. In particular
$$
 \theta_r=B\tau/r+Dr F_\chi/2,\quad
 LX=B_r X+\theta/r-Dr F_\chi/2,\qquad
 -(\nabla\chi)^2=2X\theta/(Dr^2).
$$
Below we first take the auxiliary limit $\lambda=0$, in which $F_\chi=0$ and $q=q_0$. This is a limiting equation, not a finite member of the theory. Choose $a(v)=\theta(v,R(v))$ smooth, nonnegative, consisting of an early bump supported in $(0,1)$ and possibly a later translate of another fixed bump of width two with positive value at its midpoint. The data start from zero on the cone $v=0$.

We explain why this prescription generates an incoming waveform. Integrate $(\log D)_r=X^2/(2r)$ from infinity and $(rB)_r=D(q-1)/2$ and $\theta_r$ from $R$, starting at $B=0$ and $\theta=a$. Evolve
$$
 R'=a^2/[D(v,R)(1-q_0(R))],\qquad R(0)=r_h,\qquad M=R f(R)/2 .
$$
The static continuation is chosen with $q_0$ decreasing for $r\ge r_h$ and $q_0(r_h)<1$. Thus $R$ is non-decreasing and $M'=a^2/(2D(v,R))$ since $\mu_r(R)=0$. Evolve $X$ by transport, recover $\phi$ by $\phi_r=-X/r$ with zero limit at infinity, and read off $\mathcal I'=\theta(v,\infty)$. At the physical outer end nothing else is specified. Equivalently the ordinary forward equations integrate $\theta$ and the mass from infinity with this $\mathcal I'$ and $I=\tfrac12\int(\mathcal I')^2$.

For detail on existence, put $x=1/r$, $U=\tau/x$ on $0\le x\le1/b$. The compact transport of the [fixed-load argument](absorption/proof.tex) has the extra term $Dr^2F_\chi/2$ on its right. The $D$ equation is unchanged, $\theta_x=cU-Dr^3 F_\chi/2$, and $c_x$ is obtained from $(rc)_r=D(1-q)/2$. Near infinity $q_0=O(x^2)$ with an exact smooth tail and $F_\chi=0$. In particular
$$
 (D\mu)_x=-D\,\delta q/(2x^2)-fDU^2/4,\qquad
 c_x=D(f_x/2-\mu)+D\,\delta q/(2x)
$$
with $f$ the static lapse and $\delta q=q-q_{\rm bg}$. Thus the quadratures are smooth and locally Lipschitz on bounded balls, and spatial derivatives of order $k\ge1$ of $c,c_x,D,\theta$ require at most order $k-1$ of $U$. The term involving $F_\chi$ depends on $\phi$ by quadrature as well. The finite-slab iteration of the fixed-load argument applies with the inner edge moved slightly below $b$ for local existence at a tangent point. More explicitly at $\lambda=0$ every frozen iterate has $B(b)\ge0$ by the comparison below (or use $b-\delta$ where the unperturbed edge is strictly outward initially). At strictly positive outflow use the original interval. Sup bounds on $U,R$ on each finite slab suffice for continuation. The recovered field obeys $rL\phi=\theta$ by radial differentiation and equality at infinity for $L\phi$ and $\theta/r$. For the remaining mass equation the residual $\mu_v-Q$ with $Q=(\theta^2-B^2\tau^2)/(2D)$ obeys $(\mu_v-Q)_r=-\tau^2(\mu_v-Q)/(2r)$ by substitution, using $q_\phi=r^2F_\chi$. It vanishes at $R$. The angular map solves its equation and the Bianchi argument is as in the fixed-load construction. Forward uniqueness also follows by subtracting the two transports along the actual outflow characteristics, using the quadratures with common radiation and Gronwall. No freely set interior wave is used.

### Exterior cost

For $v\le C_0/\epsilon$ with any fixed $C_0$ (including a fixed extra width for the second bump), the construction exists and has $I=o(1)$. Here and below constants may depend on $C_0$ and the shapes. Bootstrap $I$ below the small constant of v1. Its two exterior lemmas give $R-r_h=O(M)$, $1-D_s=O(I)$ and $X^2\lesssim M$ on $[r_s,R]$. Here $D_s=D(v,r_s)$, $M=\mu(v,R)$ and $R$ is the moving marginal radius. Since $M'=a^2/(2D(v,R))$, $M=O(\epsilon^2)$ before the second bump and $O(\epsilon^{2p})$ thereafter. The exterior sign $c_r\ge0$ follows from the non-increasing continuation of $q_0$ outside $r_h$ as in v1 §6. Thus
$$
 |\mathcal I'|\le |a|+(2r_h)^{-1}\int_0^v |a| .
$$
This follows by the positive comparison for $r\phi$ in [v1](https://github.com/andrew-scorchsoft/physics/blob/8bd36e0bfee858949c279d3076d26aa6f3859f31/explorations/horizon-information/manuscripts/pulses/positive.tex). It gives $O(\epsilon)$ before and $O(\epsilon^p)$ after the second onset. Hence $I\lesssim \epsilon^{2p-1}=o(1)$, improving the bootstrap. On the first bump a fixed amount of $\int a^2/\epsilon^2$ yields $M(1)\gtrsim\epsilon^2$ by the tube formula. Exterior continuation is legitimate: the same comparison bounds $\phi$ outside $R$, then $\theta=a+\int_R^r c_\xi\phi\,d\xi-c\phi$ is bounded there. On $[r_s,R]$ use the redshift estimates and radial integral. Transport of $r\tau$ gives finite bounds for each fixed $\epsilon$.

## 2. Positive transport inside

On $[b,r_h]$, $B\ge0$ follows first on $[r_s,r_h]$ by the static sign and $\mu\ge0$, and then on the collar from
$$
 B(r)\ge D_s\left((r-b)^2/2+\mu_s/r\right),\qquad \mu_s=\mu(v,r_s)\ge M .
$$
Indeed integrate $(rB)_r$ inwards, using $D\le D_s$ and $q_0-1\ge0$. The sign on the outer part follows directly by integrating $(rB)_r$ backwards from $R$ through $r_h$ (where $q_0<1$), then using $(D\mu)_r=fD\tau^2/4\le0$ below $r_h$. This also works for frozen iterates with $R\ge r_h$. Importantly the scalar integral has a positive kernel on **both** sides:
$$
 \theta(v,r)=a(v)+\int_{\min(r,R)}^{\max(r,R)} |B| X\,d\xi/\xi,\qquad LX=B_r X+\theta/r .
$$
For the actual smooth coefficients these linear equations preserve $X\ge0$ by positive iteration along past characteristics. On a finite slab the integral operator for $X$ in sup norm is bounded by a constant times the time integral of that norm, since $r^{-1}|\log(r/R)|$ is bounded. This proves positivity without asserting an independent boundary sign at $r_h$. Also $\phi\ge0$ by integration from infinity.

All finite slabs permitted by the exterior estimates extend down to $b$. Indeed $B,B_r$ are bounded on $[b,R]$ by integrating the constraint from $R$ and using $0<D\le1$. Thus the positive integral system bounds $X$ on each finite slab by Gronwall, with constants allowed to grow with slab length. We now obtain the stronger uniform estimates needed for amplification.

Write $e=\epsilon$ before the second onset, $e=\epsilon^p$ afterwards. At $r_h$ the integral correction $\theta_h-a=O(M^{5/2})$ since $X=O(\sqrt M)$, $B=O(M)$ and $R-r_h=O(M)$. Thus $\int_0^v\theta_h\,dt\lesssim e$ even over $C_0/\epsilon$. At fixed $r\le r_h$,
$$
 r\partial_v\phi=\theta-BX,\qquad
 \int_0^v BX\,dt\le\int_0^v\theta\,dt .
$$
Integrate the positive formula for $\theta$ down from $r_h$ and apply Gronwall in radius. It gives
$$
 \int_0^v\theta(t,r)\,dt\le (r_h/r)\int_0^v\theta_h\,dt,\quad
 0\le\phi\lesssim e,\quad \int_b^{r_h} X(v,\xi)\,d\xi\lesssim e .
$$
Since $\theta$ is non-increasing in radius up to $r_h$, the same time integral bound up to a constant holds along any ray within the collar. Pointwise there $\theta\le a+C e$ by the $X$ integral and the edge estimate.

## 3. How the returning derivative grows

Put $y=r-b$, $H=y^2$. On the collar $q_0-1=(rH)'\ge0$ and $B\ge D H/2$. Consequently
$$
 B_r/B=\frac{D(q_0-1)}{2rB}-\frac1r\le H'/H,\qquad L(HX)\le H\theta/r .
$$
Use $X_s=O(\sqrt M)$ at entry and the time integral just obtained. Before the late pulse this yields $HX\lesssim\epsilon$ for every $y>0$. On any cone truncated at $y\ge\epsilon$,
$$
 \int_r^{r_s} X^2\,d\xi\lesssim\epsilon^2/y^2,\qquad
 \int_r^{r_s} H X^2\,d\xi\lesssim\epsilon^2 .
$$
These follow by taking one pointwise factor out of the integral of $X$. Inward radial Gronwall in $-\mu_r=(H+2\mu/r)X^2/4$ gives $\mu\lesssim\epsilon^2$ there, since $\mu_s\lesssim M$. Also $D$ is bounded below there, by its quadrature, and $B\asymp y^2+\epsilon^2$ after time 1. The precise loss in logarithmic gain is integrable:
$$
 0\le H'/H-B_r/B
 =\frac{q_0-1}{rH}\,\frac{2\mu/r}{H+2\mu/r}
 \lesssim \epsilon^2/y^3 .
$$
Follow the outgoing ray from $r_s$ at time 1. There $X\gtrsim\epsilon$ by integrating $LX=B_r X+\theta/r$ back to time zero, since $\theta\ge a$ everywhere and the finite segment has uniformly bounded radius and $B_r$. Along the ray $X$ grows by at least $\exp(\int B_r\,dv)$, which equals $\exp(\int_{r}^{r_s} B_r/B\,d\xi)$ evaluated along the path. Thus at $y=\epsilon$,
$$
 X\gtrsim\epsilon^{-1},\qquad v_1\asymp 1/\epsilon .
$$
The ray travels on to $b$ in at most $C/\epsilon$ by the lower speed bound $B\gtrsim y^2+\epsilon^2$, and $X$ retains the lower order as $B_r/B\ge-1/r$. These time estimates only require $D_s\ge1/2$ and $M(1)\gtrsim\epsilon^2$ for the upper travel time. Their constants are independent of the provisional time horizon, so take $C_0$ large enough in the exterior estimates. Denote this first-only arrival by $v_b$.

## 4. Timing the second pulse

Start the late bump at $\sigma\in[v_1,v_b]$ with midpoint $\sigma+1$. On the following unit interval, at every $y>0$,
$$
 X\lesssim\epsilon/y^2+\epsilon^p .
$$
Indeed trace back for at most one time unit. Use the pre-bump bound at a larger radius or the redshift bound at entry, bounded $B_r$ and $\theta=O(\epsilon^p)$. Thus $\int_b^{r_s} HX^2\,dr\lesssim\epsilon^{2p}$ from the $L^1$ estimate. This time there is no need for an unweighted $X^2$ estimate or a lower bound on the interior lapse. The identity
$$
 (D\mu)_r=-DH X^2/4
$$
implies $B=DH/2+D\mu/r\lesssim y^2+\epsilon^{2p}$. With start $v_1$ the ray can move only $o(\epsilon)$ by the midpoint, hence stays above $b$. With start $v_b$ it has already reached $b$ at onset. First hitting times vary continuously: $B(b)\gtrsim\epsilon^2$ after the early pulse by the lower bound, the solution depends continuously on the translated smooth data and the crossing is transverse. One can extend the speed continuously and positively just below $b$ for this hitting-time argument. Thus for some $\sigma$ the ray reaches $b$ at the midpoint. Throughout the last unit interval it retains $X\gtrsim1/\epsilon$ by the same logarithmic lower bound. At the midpoint $\theta\ge a\gtrsim\epsilon^p$ and $D\le1$. This proves the asserted estimate in the auxiliary limit.

## 5. Returning to a single physical action

For each fixed $\epsilon$ keep the selected timing and observe at $(v,r)=(\sigma+1,b)$. On this finite slab the coefficients of the shifted equations depend smoothly on $\lambda^2$ near zero and $r_h$ varies by the simple-root condition. The compact transport proof gives continuous dependence up to the edge. In the collar the frozen outflow sign for positive $\lambda$ can also be obtained by extending the initial solve slightly below $b$, then using continuity at each strictly outward edge. To avoid any uniformity issue at early tangency, extend the limiting solution to $b-\delta$ for this fixed finite time: $B(b-\delta)>0$ follows at $\lambda=0$ by integrating $(rB)_r$ below $b$ where $q_0-1<0$ for small $\delta$. Bounded $B,B_r$ and the same positive equations prevent loss of regularity there. Now use strict outflow and continuous dependence on that larger compact domain, then restrict to $r\ge b$. This only needs a finite-slab neighbourhood, possibly very small. Choose $j$ so large that the strict gradient lower bound survives with half its constant and the incident cost estimates hold with doubled constants. The ray from the same entry sphere and time may shift slightly. The bound concerns the mark at $b$.

The exterior problem extends independently beyond the sample. Use the same exterior construction over an additional interval of order $1/\epsilon$, letting the late bump finish. This is possible since the potential vanishes above $r_s$. The incident primitive is then $O(\epsilon^{p-1})$ by the derivative estimate. Multiply it by a smooth cutoff after the sample, with transition length $1/\epsilon$. The extra peak derivative is $O(\epsilon^p)$ and the cost remains $O(\epsilon^{2p-1})$. Forward uniqueness keeps the earlier solution. These are smooth compact radiation data. We require no control of the subsequent interior.

**Remaining test.** How well can two separately supported packets at infinity reproduce the construction? What survives a fixed bound on all incident frequencies, or an average of the invariant over a laboratory of fixed physical size? Retiming here uses the computed spacetime and gives no prescription for learning the interior state from an exterior detector.
