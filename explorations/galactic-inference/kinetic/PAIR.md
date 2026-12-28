# Two smooth collisionless spheres with the same clock and lens records

D170 · 28 December 2026 · [Search and credit](SEARCH.md) · [Radial stability](STABILITY.md)

## Statement

**PROVED under the stated measurement and stability definitions.** In massive Einstein–Vlasov with unit rest mass, $G=c=1$, there are regular, static, asymptotically flat spherical equilibria with smooth non-negative compactly supported phase densities and strictly negative energy derivative in occupied phase space. Two can have identical normalised lapse at **every** areal radius, identical ADM mass and identical unwrapped absolute deflections from infinity to infinity for every $0<b\le B$, yet different Misner–Sharp masses at **every** $0<R<B$. Here $R=r/N$ and $N$ is the lapse. We can prescribe any finite $B>0$ by rescaling the sphere. The aperture lies strictly inside the material optical radius.

They are stable against the supported spherical **linearised** perturbations of finite kinetic norm specified in [the energy estimate](STABILITY.md). This is a collective, time-uniform bound. [D180](../quadrupole/README.md) adds selected non-spherical linear tests. Unrestricted and nonlinear stability are open. The solutions use different initial populations. We do not claim one evolves into the other or that either can form by a specified process.

We can realise any fixed smooth exterior deflection bump, including combinations in any fixed finite-dimensional family, multiplied by a sufficiently small amplitude of order $\kappa^2$, where $\kappa$ is log cutoff-to-central lapse ratio. The allowable coefficient can depend strongly on the shapes and their distance from the material edge.

## 1. A compact smooth seed with a controlled limit

Use the [metric and field equations](../PRESSURE.md), $N=e^\Phi$, $s^2=1-2m/r=e^{-2\lambda}$. In a static orthonormal frame write $v$ for spatial momentum per unit rest mass, $w=v_r$, $H=(1+|v|^2)^{1/2}$. The future mass-shell measure is $d^3v/H$ (integrate $2\delta(-(p^0)^2+1+|v|^2)$ over positive $p^0$). Hence
$$
 \rho=\int H f\,d^3v,\quad p_r=\int w^2 f\,d^3v/H,\quad
 p_t=\tfrac12\int (|v|^2-w^2) f\,d^3v/H .
$$
Particle number uses $\int f\,d^3v$ times proper spatial volume. The two conserved quantities we use are $E=NH$ and **squared** specific angular momentum $L=r^2(|v|^2-w^2)$. Every smooth $F(E,L)$ solves the static transport equation since the massive characteristics are geodesics. This is a sufficient ansatz. Disconnected orbit components need not share populations. No converse Jeans theorem is needed.

Put $N=E_0 e^{-\kappa Y}$, $m=\kappa U$, $v=\sqrt\kappa\,u$ and
$$
 f_0=\kappa^{-1/2}\psi_d(t),\quad t=(1-E/E_0)/\kappa,\qquad
 \psi_d(t)=\frac{e^{\kappa t}-1}{\kappa}e^{-d/t}\quad(t>0),
$$
zero otherwise, for small $\kappa,d>0$. At $\kappa=0$ use the limit of each quotient. On bounded $Y$, the occupied scaled velocities have $|u|^2<(e^{2\kappa Y}-1)/\kappa$ when $Y>0$. Thus $D=\rho/\kappa=\int H\psi_d\,d^3u$ and $P=p_r/\kappa^2=\int u_r^2\psi_d\,d^3u/H$ depend only on $Y$. The exact equations are
$$
 U'=4\pi r^2 D,\qquad
 Y'=-\frac{U+4\pi\kappa r^3P}{r^2(1-2\kappa U/r)},\qquad Y(0)=1,\quad U(0)=0 .
$$
As $(\kappa,d)\to0$, $D\to D_*(Y)=\int(Y-|u|^2/2)_+\,d^3u=c_* Y_+^{5/2}$, $c_*=4\pi 2^{5/2}/15$. Both moments are uniformly Lipschitz on bounded intervals. Indeed $\psi_d'$ is bounded there since $(d/t)e^{-d/t}$ is bounded. Dominated convergence and equicontinuity give uniform convergence. On compact positive $Y$ intervals convergence holds with every fixed number of derivatives. Change variable from $|u|$ to $t$, then $t=T z$, $T=(1-e^{-\kappa Y})/\kappa$, $0<z<1$. Here $|u|^2=e^{2\kappa Y}(T-t)[2-\kappa(t+T)]$. Derivatives in $Y$ hit smooth factors or powers of $d/(Tz)$ times the exponential, integrably bounded at both ends. At fixed positive $d$ the extension through $Y=0$ is smooth and flat.

Set $a=r^2$, $V=U/r^3=4\pi\int_0^1 h^2D(Y(ah^2))\,dh$, viewing $Y$ as a function of $a$. Then $dY/da=-(V+4\pi\kappa P)/(2-4\kappa aV)$. On bounded sets away from zero denominator the right side is Lipschitz in the preceding profile in sup norm. Picard iteration on a short interval and continuation (or Gronwall on successive intervals) give existence, uniqueness and continuous dependence through the centre. Differentiating the average inductively gives smoothness and convergence in $a$ on every compact positive-density core.

The limiting Lane–Emden profile crosses zero transversely at a finite radius $r_*$. Indeed if positive forever, $U\ge4\pi c_*r^3Y^{5/2}/3$ gives $Y=O(r^{-4/3})$ by integrating $-Y'\ge(4\pi c_*/3)rY^{5/2}$. But $-Y'=U/r^2$ and $U$ increasing give $Y\ge U(r_0)/r$ beyond any fixed $r_0>0$. At the crossing $Y'=-U/r^2<0$. Continue the limit a little into vacuum. On that closed interval boundedness and $2\kappa U/r=O(\kappa)$ persist by the preceding continuous dependence, so the perturbed solution has a first transverse zero $r_s\to r_*$. Match there to Schwarzschild with $M=\kappa U(r_s)$, $E_0=\sqrt{1-2M/r_s}$. Thus $N\to1$ at infinity, with no particles beyond the surface, no layer, $0<q=r\Phi'<1$ off the centre and $N<1$ at finite radius. This crossing argument matters because a theorem requiring a power-law edge does not automatically cover our flat edge.

## 2. Prescribe the optics before changing the particles

Fix $0<B<C<r_*$ with a strict margin. For $h\in C_c^\infty((B,C))$ define $g(t)=h(\sqrt t)/\sqrt t$. With $A=[(1-q)s]^{-1}$ set
$$
 \Delta A(R)=-\frac{\epsilon\kappa^2 R^2}{\pi}
 \int_0^\infty g'(R^2+z)\frac{dz}{\sqrt z},\qquad
 \widetilde m=\frac r2\left[1-\{(1-q)(A+\Delta A)\}^{-2}\right].
$$
Use the same $N$. The [double Abel integral in R388](../OPTICS.md) gives exactly $\Delta\alpha=\epsilon\kappa^2h$. For $h\ge0$ nonzero and $\epsilon>0$, $\Delta A<0$ throughout $0<R<B$ and hence $\widetilde m<m$ there. Reversing the sign reverses the ordering. This replaces the seed of R388. Its original nonzero-density exterior with $p_r=0$ cannot come from a smooth positive distribution since the plane $w=0$ has measure zero.

Let $J=(\widetilde m-m)/(\kappa^2 r^3)$. The inverse shows that $J$ is smooth in $a$, vanishes outside $R<C$ and is $O(|\epsilon|)$ in any fixed finite derivative norm uniformly for small $\kappa,d$ (translate derivatives onto $g$, and use the common positive core). The exact required differences are
$$
 4\pi\Delta\rho/\kappa^2=3J+2aJ_a,\quad
 4\pi\Delta p_r/\kappa^2=-(1+2q)J,\quad
 \Delta p_t-\Delta p_r=a\,\partial_a\Delta p_r+\tfrac q2(\Delta\rho+\Delta p_r).
$$
The last relation is conservation. In particular the anisotropy difference divided by $a$ stays regular at zero. At first order replace $\Delta m/r$ with $(1-q)s^3\Delta A$. Retaining the nonlinear mass formula costs no extra moment constraint.

## 3. Invert two pressures on a strictly occupied energy interval

Set $N_c=N(0)$,
$$
 x=\frac{N^2-N_c^2}{\kappa},\quad z=\frac{E^2-N_c^2}{\kappa},\quad \ell=L/\kappa .
$$
Thus $z-x=N^2|u|^2$, $x_a=N^2 q/(\kappa a)$ is bounded below by a positive constant on the core including the centre (use $U/r^3$), and $a(x)$ is uniformly smooth there. Choose an areal radius $r_1$ between $C$ and $r_*$ with fixed slack, and set $x_1=x(r_1)$. Seek a signed correction
$$
 \Delta F=\kappa^{-1/2}\sum_j\ell^j f_j(z),\qquad f_j=0\quad(z\ge x_1).
$$
For a term $j=0,1,\ldots$, integrate first in the cosine of the velocity angle against the radial direction. The radial angular factor is $2\pi\,\mathrm B(3/2,j+1)$, the transverse one is $j+1$ times as large. Using $H=E/N$ gives its radial pressure divided by $\kappa^2$ as
$$
 W_j(a)=c_j\, a^j N^{-2j-4}\int_x^{x_1}(z-x)^{j+3/2}
 \frac{f_j(z)}{\sqrt{N_c^2+\kappa z}}\,dz,\qquad c_j=\pi\,\mathrm B(3/2,j+1).
$$
For example $c_0=2\pi/3$ and $c_1=4\pi/15$. To fit both pressures take only
$$
 W_1=(\Delta p_t-\Delta p_r)/\kappa^2,\qquad
 W_0=(2\Delta p_r-\Delta p_t)/\kappa^2.
$$
Define $V_j(x)=W_j N^{2j+4}/(c_j a^j)$ with the regular limits. Both $V_j$ are smooth, $O(|\epsilon|)$ with their derivatives and zero near $x_1$. An explicit solution for $0\le z<x_1$ is
$$
 f_j(z)=\frac{\sqrt{N_c^2+\kappa z}\,(-1)^{j+3}}{\sqrt\pi\,\Gamma(j+5/2)}
 \int_z^{x_1}\frac{V_j^{(j+3)}(x)}{\sqrt{x-z}}\,dx .
$$
Indeed the right integral of order $\beta$ has kernel $(x-z)^{\beta-1}/\Gamma(\beta)$. Two such integrals add their orders by Fubini and the beta identity. Composing the orders $j+5/2$ and $1/2$ integrates the signed derivative exactly $j+3$ times. All upper endpoint terms vanish. Translation onto the smooth compact upper edge shows $f_j$ and its derivatives through any fixed order are $O(|\epsilon|)$ up to $z=0$. Smoothness on phase space only requires the one-sided jet there since $z\ge0$ and $a,|x_{\rm space}\times v|^2$ are smooth Cartesian invariants.

The corrected distribution has the required pressures. Its transport equation implies the same radial conservation equation as the metric stress, since this equation involves $\Phi'$ but no radial metric derivative. Subtracting the two leaves $\Phi'(\rho_{\rm particles}-\rho_{\rm metric})=0$. Use strict positivity off the centre and continuity at zero. This proves **all** field equations, including the angular one. It explains why a seemingly independent density constraint has disappeared.

## 4. Positivity and the boundary

On the correction support $E\le N(r_1)$, so $t\ge (1-e^{-\kappa Y(r_1)})/\kappa$ is uniformly positive, and $|u|$, $r$ and $\ell$ have uniform upper bounds. Both $\psi_d(t)$ and $\psi'_d(t)$ have positive lower bounds there. Since $\partial_E z=2E/\kappa$, small enough fixed $|\epsilon|$ preserves both $\sqrt\kappa F>0$ and $-\kappa^{3/2} F_E>0$ there. Elsewhere the seed is unchanged. A smooth cutoff in $\ell$ equal to one on the entire accessible correction region can be used if defining the functions for unrealised large angular momenta. The physical distribution is smooth also at the energy cutoff, where it vanishes to every order. All particles are timelike and bound below the escape energy. There is no imposed confining wall or external force.

For the stability limit, $\kappa^{3/2}(-F_E)$ is uniformly bounded and converges almost everywhere to $\mathbf1_{\{|u|^2<2Y_*(r)\}}$ as $(\kappa,d,\epsilon)\to0$ by the preceding estimates. Here $\epsilon$ is the scaled optical coefficient. Thus [the linear energy argument](STABILITY.md), which calls $-F_E$ its weight $D$, applies simultaneously to the seed and its perturbation. Choose the three parameters positive and inside that neighbourhood. For fixed sufficiently small $d,\epsilon$ they work for all sufficiently small $\kappa$. Constants are uniform over bounded coefficients in any fixed finite list of smooth bumps. There is no uniform assertion over arbitrarily oscillatory tails.

Finally $r\mapsto l r$, $m\mapsto l m$, $F(E,L)\mapsto l^{-2}F(E,L/l^2)$ for $l>0$ preserves the equations, scales times and optical lengths by $l$ and keeps the particle rest mass fixed. Perturbations rescale in the same way and both quadratic terms in the stability estimate acquire the same factor. This sets the physical aperture. The assertion does not cover an aperture already enclosing the whole fixed star.
