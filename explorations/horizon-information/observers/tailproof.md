## A budget on the incoming derivative

Use the G29 notation with initial radius one. Keep the smooth inverse family there, now with $g$ identically zero near both ends. All constants are uniform on fixed compact smooth families and $A=C_g d^{-3/2}$, with $|a|+d|a'|\le A$.

On the inverse slab one has the stronger estimates
$$
 |\tau+a(r+1)|\le C A r^2/d,\quad
 |\phi_v-a|\le C A\min(r/d,1),\quad
 f'=a/2+O(A\log d/d).
$$
Indeed set $c_0=(1-1/r)/2$. The radial estimates give $\mu\le C(d^{-2}+A^2r^3)$ and $\mu=O(1)$, hence $|c-c_0|+r|c_r-c_0'|\le C/d$ everywhere. Write
$$
 P_c h=(L+c_r)h-r^{-1}\int_1^r c(\xi)h(\xi)/\xi\,d\xi .
$$
Then $P_c\tau=-a/r$. At frozen $a$ the exact stationary comparison for $c_0$ is $\tau_*=-a(r+1)$ and $\theta_*=ra+c_0\tau_*$. Substitution now gives $|P_c(\tau-\tau_*)|\le CAr/d$. For the positive comparison operator (absolute value on the integral coefficient) the result on $r^2$ is at least $r/4-O(r/d)$ since $2rc_0+r^2c_0'=r-1/2$ and the integral is at most $r/4+O(r/d)$. Characteristic comparison as in G29, starting with zero difference, proves the first estimate. Subtract the two radial quadratures for $\theta$, use $r\phi_v=\theta-c\tau$, then use $|\theta|+|\tau|\le CA\min(r,d)$ for $r>d$.

Differentiate $f=a+\phi(1)/2+\int_1^\infty c_r(\phi-\phi(1))\,dr$. The differentiated field term costs $O(A\log d/d)$ by the preceding estimates. In the integral for $(\log D)_v$ use $\tau_v=-(c\tau)_r-\theta/r$ and integrate by parts. Its magnitude is bounded by
$$
 C\left(\tau(r)^2/r+\int_r^\infty(\tau^2+|\theta\tau|)/\xi^2\,d\xi\right)\le CA^2d.
$$
Since $|\mu_v|\le CA^2\min(r,d)^2$, the differentiated coefficient term costs at most
$$
 CA^3\int_1^\infty [d+\min(r,d)^2]\min(r,d)r^{-2}\,dr=O(A/d).
$$
This proves the derivative estimate. On the last fixed fraction of the interval where $g=0$, $|\phi(1)|=O(A/d)$ and $|\tau|\le CAr^2/d$, hence $|\phi|\le CA\min(r^2/d,d)$ and $|f|\le CA$ by the original quadrature.

Switch smoothly over one fixed time unit by multiplying this computed input by a fixed translated cutoff, vanishing before $d$. The squared derivative cost on the switch is $O(A^2)$. The energy and return tuning in G29 is unchanged to leading order. In particular
$$
 d^2\int_0^d |f'|^2/\int_0^d |f|^2 \to \int_0^1 |g'|^2/\int_0^1 |g|^2 .
$$
Thus any fixed positive unscaled budget on the squared derivative, and any scaled quotient ceiling strictly greater than the corresponding Dirichlet minimum, leaves the G29 fixed-positive-lag optimum unchanged. At or below the scaled minimum there are no admissible smooth compact pulses by strict Poincaré. Without the mean constraint the scaled minimum is $\pi^2$, with it $4\pi^2$.

## A growing lag

For $s\le\eta\log d$ on the same family use the weighted estimates in G29 with $0<\alpha<1$. At the switch $N_\alpha\le CA d^{1-\alpha}$. Under $m\le1$, $D\ge1/2$, the characteristic estimate is $N_\alpha\le C e^{C_\alpha(1+s)} A d^{1-\alpha}$, with $C_\alpha$ independent of $d$. For $\alpha>1/2$ take $\eta>0$ so small that $C_\alpha\eta<\alpha-1/2$. Then $\theta$ on fixed compact radii is $O(d^{-1-\epsilon})$ for some $\epsilon>0$. The same bound times $O(1+s)$ holds for $\tau$ there, by positive $c_r$ and transport from data $O(A/d)$ on fixed radii. Backwards rays ending in a fixed compact region stay in its enlargement by a fixed amount since $c\ge0$ above the bounded tube. The radial tail bound from G29 and the mass ODE close both bootstraps, and the continuation criterion holds on this finite slab. The switch and lag thus cost $o(d^{-2})$. Monotonicity transfers the fixed-lag lower bound. In particular every $s=o(\log d)$ bounded below by a positive constant is covered.

## Stronger result for every sublinear lag

Let time zero here be the start of the unit switch. Use a fixed large radius $B$ depending only on the fixed energy, with $M_0$ the initial marginal gain at this switch. Write $T=1+s=o(d)$, and on each partial slab put
$$X^2=2\sup_t(\mu(t,B)-M_0).$$
For each fixed $K>B$, the initial $\phi,\tau$ on $[1,K]$ are $O_K(A/d)$, by the improved inverse bounds. Hence $\mu(0,r)-M_0=O_K(A^2/d^2)$ there, in the exterior. Bootstrap $X\le d^{-1}$ and $D\ge1/2$, with the tube inside $B$ and $m\le1/16$. Write $o_B(1)$ for an error made small by fixing $B$ large then $d$ sufficiently large.

At every $r\ge B$, $D=1+O_E(1/B)$, $c=1/2+O_E(1/B)$, by the exterior mass bound and the radial integrals. On $[R,B]$ extend $\theta,D,c\tau$ below the tube as in G29. The radial time norms $H(r)=\|\theta/\sqrt D\|_2$, $N(r)=\|c\tau/\sqrt D\|_2$ taken over the partial slab satisfy
$$H(1)\le X,\quad H^2-N^2\ge-O_B(A^2/d^2),\quad (H^2)'\le2HN/r.$$
For the middle relation the mass difference uses endpoint values at $\max(r,R(t))$. Applying Gronwall to $H^2+C_B A^2/d^2$ gives $H(B)\le B(X+C_B A/d)$. The same argument on $[1,K]$ shows $\mu(t,r)=o(1)$ uniformly on every fixed exterior compact. These bounds hold on all shorter slabs.

For $r\ge B$ set $\psi=r\phi$, $p=L\psi=f-\int_r^\infty c_\xi\psi/\xi\,d\xi$, $P=\sup_{r\ge B}\|p(r)\|_2$. Along an outgoing ray ending at $(t,r)$, let $t_\xi$ be its time at radius $\xi$ when it crosses that sphere. Then
$$\partial_t t_\xi=c(t,r)c(t_\xi,\xi)^{-1}\exp(-\int_{t_\xi}^t c_r\,dt')=1+O_E(1/B)$$
by differentiating the flow and using $c_r\le C_E/r^2$. Consequently transport and Minkowski give
$$\|\psi(r)\|_2\le C A\sqrt T\min(r^3/d,d^2)+(1+O_E(1/B))B\|\phi(B)\|_2+C r P.$$
For the initial term use $|\phi(0,r)|\le CA r^2/d$ up to $d$ and $|\phi(0,r)|\le CA d^2/r$ beyond it by integrating $\tau/r$ from infinity. The bound on the initial $\psi$ is increasing. Integrating the transport bound against $c_r/r$ and using $\|f\|_2=O(A)$ gives
$$P\le C_E A\sqrt T+\frac{1+o_B(1)}{4B}\|\phi(B)\|_2+C_E P/B.$$
Indeed $\int_B^\infty \sup_t(c_r/r)dr\le(1+o_B(1))/(4B^2)$ by splitting at $K\gg B$ and using compact mass smallness. Since $c\phi=p-\theta$, this yields $P\le(1/2+o_B(1))X+C_B A\sqrt T$.

At $B$ write $h=c/D=(1-(1+2\mu)/B)/2$ and choose $F'(\mu)=1/h$. The exact energy identity is
$$\partial_t(F(\mu)+B\phi^2/2)= [p^2-c^2(\tau+\phi)^2]/(2c).$$
This follows by expansion using $B\phi_v=\theta-c\tau$. Integration up to the time of the largest mass gives $X^2\le(1+O_E(1/B))P^2+O_B(A^2/d^2)$. Hence $X\le C_B A\sqrt T=o(d^{-1})$.

To close the remaining bootstraps, at $r\le B$ one has $\|\theta(1)\|_2\le X+C_B d^{-2}\sqrt T\sup_{r\le B}|\tau|$ using $R-1=O(d^{-2})$. Bootstrap also $\sup_{r\le B}|\tau|\le1$. On rays ending in $[1,B]$, $c_r\ge1/(4B^2)$ and $\int\theta^2/D\,dt=2\Delta\mu$ by $L\mu$. Outside the tube $\mu=O_B(d^{-2})$ and inside $m=O_B(d^{-2})$ by its ODE and the preceding estimate. Thus transport with damping gives $|\tau|=O_B(1/d)$ uniformly, closing the bootstrap together with the exterior tail bound for $D$. The same quadratures and transport as G29 ensure continuation on every finite slab. In particular $M(T)-M_0=O_B(A^2 T)$ for $T=o(d)$. All initial and switch estimates are uniform in the smooth tuning family.

For longer slabs, replace the estimate for $m$ by the radial identity $(D\mu)_r\ge0$, giving $m\le M/D(1)$. For a variable shift $b(t)$ the energy identity replaces $\phi$ by $\phi-b$, $p$ by $p-cb$ and adds $-B(\phi-b)b'$ on the right.
