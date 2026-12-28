# A uniform angular estimate on the orbits that carry the change

D180 · [Pair](../kinetic/PAIR.md) · [Orbit precedents](PRIOR-ORBITS.md) · [Kinetic precedents](PRIOR-KINETIC.md)

Use time at infinity, unit particle mass and canonical covariant spatial momenta $p$. Write $E=N\sqrt{1+\gamma^{ij}p_i p_j}$, $T=\{\cdot,E\}$ with $\{x_i,p_j\}=\delta_{ij}$. Put $J=|x\times p|$, $L=J^2$, $j=J/\sqrt{\kappa}$, $\mathcal R=\{\cdot,J\}$. Angular momentum agrees with that in the pair construction in either areal or isotropic canonical coordinates. $\mathcal R$ rotates position and momentum together about their plane normal at unit angular speed.

Fix the bump and **any** core $0<B<C<r_1<r_*$ as in the pair construction for degree two. For any prescribed finite band $2\le l\le m$ we will instead choose the core sufficiently small depending on $m$, then fix $B,C$ and the bump. Choose $d,\kappa$ and the scaled amplitude $\epsilon$ sufficiently small. Only energies $E\le N(r_1)$ can have $F_L\ne0$. All these orbits stay in the core. Both stars have the same $N$, and $1\le s^{-1}=1+O(\kappa r^2)$ uniformly there.

## 1. Compare two chords

Let $a=r^2$, $e=(E-N(0))/\kappa$, $P(a)=(E^2/N(a)^2-1)/\kappa$. The energies $e$ stay bounded. As $\kappa,d\to0$, $P$ converges in $C^2$ uniformly at those energies to $2(e-V(a))$, $V=1-Y_*$, by core convergence in the pair proof. For the limit, with $U$ the scaled enclosed mass and $\rho_*=c_*Y_*^{5/2}$,
$$
 P'=-U/r^3,\quad P''=(3U/r^3-4\pi\rho_*)/(2a),\quad
 (aP)''=-(U/r^3+4\pi\rho_*)/2 .
$$
The density strictly decreases, including strictly negative derivative in $a$ at zero since $V'(0)=2\pi\rho_*(0)/3$. The averaged density $3\int_0^1 t^2\rho_*(at^2)\,dt$ has central derivative $3/5$ of the local derivative. Thus $-P',P'',-(aP)''$ have positive lower and finite upper bounds on the closed core, persisting at small nonzero parameters.

For noncircular $j>0$ the allowed interval has endpoints $u<v$, $uP(u)=vP(v)=j^2$ by strict concavity and the endpoint signs. The chord of $P$ is $b(u+v-a)$, $b=j^2/(uv)=-P[u,v]$. Subtracting it gives
$$
 aP(a)-j^2=(a-u)(v-a)G(a),\qquad G=b-aP[u,v,a].
$$
Brackets denote divided differences. The second divided difference is half the second derivative somewhere between the extrema of its arguments by interpolation and Rolle's theorem. Thus $P[u,v,a]$, $b$ and $G=-(aP)[u,v,a]$ are bounded above and strictly below by positive constants uniformly even as the roots coalesce.

The radial orthonormal momentum squared is $\kappa(aP-j^2)/a$. Divide $d\phi/d\tau=J/a$ and $dt/d\tau=E/N^2$ by $dr/d\tau=s\,p_{\hat r}$ on the outgoing leg and double. With $d\nu=da/\sqrt{(a-u)(v-a)}$,
$$
 \Theta=j\int_u^v\frac{W(a)}a\,d\nu,\qquad
 \sqrt\kappa\,T_r=\int_u^v\frac E{N^2}W(a)\,d\nu,\qquad
 W=\frac1{s\sqrt G}.
$$
The weight integrates to $\pi$ and the integral of $1/a$ is $\pi/\sqrt{uv}$ by the cosine substitution. Replacing $W$ by $1/\sqrt b$ therefore gives exactly $\pi$ in the angle integral. Since $b-G$ is comparable to $a$, so is $W-1/\sqrt b$. Consequently
$$
 c j\le\Theta-\pi\le C_1 j,\qquad c\le\sqrt\kappa\,T_r\le C_1 .
$$
This includes approach to the radial, circular and central limits. An exactly harmonic Newtonian core would have constant $G=b$, $s=1$ and zero splitting.

For degree two we also need $\Theta\le2\pi-\delta$. The preceding bound suffices for small $j$. For $j\ge j_0>0$ the radii are bounded away from zero since $P$ is bounded. In $y=1/r$ the limiting $P$ has second derivative $-8\pi r^4\rho_*$, uniformly negative there. Thus the second derivative of $P-j^2y^2$ is at most $-2(j^2+c_0)$ for a fixed $c_0>0$ at small parameters. Comparison with the parabola with the same zeros $y_-,y_+$ gives
$$
 \Theta=2j\int_{y_-}^{y_+}\frac{dy}{s\sqrt{P-j^2y^2}}
 \le(1+O(\kappa))\,2\pi j/\sqrt{j^2+c_0}.
$$
Indeed the radicand dominates $(j^2+c_0)(y-y_-)(y_+-y)$. Since $j$ is bounded this proves the claim.

## 2. Which small divisors enter?

On regular core orbits use radial phase $\theta=2\pi t_{\rm since\ peri}/T_r$ modulo $2\pi$, and the frame with first axis radial and third along angular momentum. Subtract from its in-plane angle the periodic part of the advance (actual advance since periapsis minus $\Theta\theta/(2\pi)$). In these variables
$$
 T=\Omega_r\partial_\theta+\Omega_\phi\mathcal R,\qquad
 \Omega_r=2\pi/T_r,\quad \Omega_\phi=\Theta/T_r .
$$
At fixed $E,J$ the measure is a constant times uniform radial phase times Haar measure on the frame. Rotations act transitively on the frame at each phase, and Hamiltonian invariance translates the phase. The change just made is right rotation of the frame, preserving Haar measure. Disintegration is regular away from the radial and circular sets of zero six-dimensional volume.

By the rotation matrix decomposition of $L^2(SO(3))$, simultaneous rotation degree $l$ on the left has right rotation weights $|k|\le l$ (both parities allowed). With radial Fourier index $n\in\mathbb Z$ the frequencies are $\omega=n\Omega_r+k\Omega_\phi$. For $|k|\le2$ and $2n+k\ne0$, $|\omega|\ge c\Omega_r$ by $1/2<\Theta/(2\pi)\le1-\delta/(2\pi)$. For a larger finite band choose $r_1$ so small that $m|\Theta/(2\pi)-1/2|<1/4$, possible since $j\le\sqrt b\,r_1^2$ and the angle comparison constants work on every smaller core (take parameters small after fixing the bump). This gives the same separation for $2n+k\ne0$. If $2n+k=0$ and $k\ne0$, then $|\omega|\ge c\sqrt\kappa |k|j$. Thus
$$
 K_{nk}=\frac{2Jk}{\omega}
$$
is uniformly bounded in either case. Put $K_{00}=0$, and use $K=0$ outside the core energy range. This real self-adjoint multiplier preserves real functions, commutes with $T$ and the weights depending on $E,J$, and implements $KT=2J\mathcal R$ on core energies.

## 3. The sign needed for the dynamics

Write $D=-F_E$, $S=D-F_L K$ on occupied phase space. On the correction region $\kappa^{3/2}D\ge c$ and $\kappa^{3/2}|F_L|\le C|\epsilon|$ by the scaled two-pressure inversion. Outside, $S=D$. Thus
$$
 (1-C|\epsilon|)D\le S\le(1+C|\epsilon|)D,\qquad
 \{b_1,F\}=-S T b_1
$$
for a Hamiltonian perturbation $b_1$ in the selected degrees, initially smooth. This includes the zero harmonic where both sides vanish. It is the bounded version of the familiar Fourier energy ratio, with the free zero-frequency part assigned the original weight. On $L^2(dx\,dp/D)$, $A=S/D$ is bounded, positive, boundedly invertible and commutes with the skew-adjoint generator $T$ of the complete measure-preserving characteristic group. Smooth interior tests are dense and form a core by time convolution along the flow (approximate the input in norm before convolution, then let the time mollifier narrow).

The linear kinetic equation for $h=\delta f$ is therefore $\dot h=-Th-STb_1$. This alone cannot certify stability. The [constrained field energy](FIELD.md) must also have the right size. The result allows planes and angular momenta to change. It gives no bound uniform in $m$ for a fixed anisotropic star.
