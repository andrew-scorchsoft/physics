# An independent construction and a local upper bound

D170. A stellar dynamics inversion must account for which stresses can come from one non-negative distribution. The test here is whether positivity at the energy edge, smoothness at the centre or a pressure bound rules out a tail of the [optical transform](../OPTICS.md). This calculation starts from that transform and the [field equations](../PRESSURE.md), independently of any proposed kinetic solution. See the [prior screen](PRIOR-INVERSE.md) for the inversion precedents.

**Equilibrium claim.** Smooth, compactly supported static solutions of the unit-rest-mass Einstein–Vlasov system can have identical normalised lapse everywhere and identical deflection for $0<b\le B$ but distinct interior masses. The largest possible **order** of the gap in $m/r$ at fixed positive interior radius is quadratic in the weak logarithmic lapse depth. Along the examples the fractional mass gap is of first order in that depth. No optimal constant or stability conclusion is claimed here.

## A pressure ceiling from the lapse alone

Write $s=\sqrt{1-2y}$, $y=m/r$, $D=m'$, $S=4\pi r^2p_r$, $P=4\pi r^2p_t$, $q=r\Phi'=(y+S)/s^2$. Take $s>0$, $y,D,S,P\ge0$, $s\to1$, $\Phi\to0$ at infinity. These assumptions hold for the regular isolated kinetic spheres below. The equations give
$$
 r(\log s-\Phi)'=-(D+S)/s^2,\qquad
 r[s(1+q)]'=2P/s-sq^2 .
$$
The latter is the angular identity in [the exterior comparison](../EXTERIOR.md). Hence $s\ge e^\Phi$. Put $H=s(1+q)-\cosh\Phi$. Then
$$
 r(e^\Phi H)'=e^\Phi\left[2P/s+q(s-e^\Phi)\right]\ge0.
$$
If $H>0$ somewhere, $e^\Phi H$ remains bounded below by a positive number on the entire tail. Since $0<e^\Phi\le1$ and $q\ge H$, this contradicts the finite lapse limit. Consequently
$$
 0\le S\le s\cosh\Phi-\tfrac12(1+s^2)\le\cosh\Phi-1 .
$$
The last inequality follows by maximising over $0<s\le1$. The middle bound gives exactly zero in a Schwarzschild exterior. At fixed lapse, $(1+2q)\Delta y=-\Delta S$, so
$$
 |\Delta y|\le\frac{\cosh\Phi-1}{1+2q}.
$$
This is $O(d^2)$ for $d=-\Phi$ at the measurement radius. No bound on the local density or independent ADM mass cap entered. One can retain the stronger lower bound $y\ge [1-\cosh^2\Phi/(1+q)^2]/2$ when $q$ is known.

## A smooth reference family with a fixed interior scale

Let $\epsilon>0$ be small. Initially leave time unnormalised and write $z=e^{2\phi}=1-2\epsilon Y$, $Y(0)=1$. In the orthonormal frame let $v$ be spatial momentum, $v_T$ its tangential part, $E=\sqrt{z(1+|v|^2)}$, $L=r^2|v_T|^2$ and
$$
 t=(1-E^2)/(2\epsilon),\qquad
 f=\epsilon^{-1/2} a(t),\qquad
 a(t)=t e^{-\delta/t}\ \ (t>0),\quad a(t)=0\ \ (t\le0).
$$
We fix $\delta>0$ sufficiently small below. Both $E$ and $L$ are geodesic constants. With $u=v/\sqrt\epsilon$, $t=Y-z|u|^2/2$. Thus $\rho=\epsilon F(Y)$ and $p_r=p_t=\epsilon^2 G(Y)$ where
$$
 F=\int a(t)\sqrt{1+\epsilon|u|^2}\,d^3u,\qquad
 G=\int \frac{a(t)u_r^2}{\sqrt{1+\epsilon|u|^2}}\,d^3u .
$$
The dependence on $\epsilon,\delta$ is suppressed. Set $X=r^2$ and $m=\epsilon r^3 M(X)$. The two independent metric equations become
$$
 M(X)=4\pi\int_0^1 F(Y(Xw^2))w^2\,dw,\qquad
 Y_X=-\frac{z(M+4\pi\epsilon G)}{2(1-2\epsilon XM)} .
$$

At $\epsilon=\delta=0$ the limiting density is $F=c(Y_+)^{5/2}$ for $c>0$, by rescaling $u$. In $r$ the limiting equation is $(r^2Y')'=-4\pi r^2 F$. To see that the first zero is finite, suppose $Y>0$ forever. Then $Y$ decreases to zero, since a positive limit would force at least a linear growth of $-Y'$. Monotonicity gives $-Y'\ge c_1rY^{5/2}$, so $Y=O(r^{-4/3})$. But $-r^2Y'$ stays above a positive constant beyond any fixed positive radius. Integrating to infinity gives $Y\ge c_2/r$, a contradiction. The enclosed mass makes the zero transverse.

For clarity, this crossing persists under smoothing. On any bounded range about this trajectory $z$ stays bounded away from zero for small $\epsilon$, and all momentum integrals use a common bounded ball. The functions $a$ converge uniformly to $t_+$ there as $\delta\downarrow0$ and have Lipschitz constant at most one. Thus $F,G$ converge uniformly with common Lipschitz bounds. The integral equation for $Y$ obtained by integrating $Y_X$ has a right side for the derivative Lipschitz in $\sup_{0\le U\le X}|Y_1(U)-Y_2(U)|$, on a bounded interval extending a little beyond the zero with the denominator bounded away from zero. Short-interval contraction and the integral Gronwall inequality give existence and uniform convergence there (continue inside a fixed tube about the limit). The derivative converges by the displayed equation. Choose $\delta>0$ small and fixed, then let $\epsilon\downarrow0$. For this fixed smoothing, differentiation under the integrals and induction in the equations give uniform bounds for every fixed number of $X$ derivatives, including at zero. In particular $-Y_X$ is bounded away from zero throughout any fixed closed interior core, since $M$ is.

At the first zero $r_s$ the source turns off to all orders. Continue by vacuum with $m=m_s=m(r_s)$ and $z=(1-2m_s/r)/(1-2m_s/r_s)$. Then $z_\infty=(1-2m_s/r_s)^{-1}$, $\Phi=\tfrac12\log(z/z_\infty)$ and the normalised cutoff energy is $1/\sqrt{z_\infty}<1$. On a fixed interior core $-\Phi=\Theta(\epsilon)$ and $y=\Theta(\epsilon)$ at each fixed $r>0$. Globally $q=O(\epsilon)$, with $q>0$ off the centre. These estimates also ensure a single optical turning branch.

## Prescribing the two pressure components

Choose $0<B<C$ strictly inside a fixed reference core, with slack for all small $\epsilon$. Take a smooth nonzero $h\ge0$ compactly supported in $(B,C)$. Use the right inverse in [OPTICS.md](../OPTICS.md) for $\Delta\alpha=\lambda\epsilon^2 h$, keeping the normalised lapse fixed. Here $\lambda$ is a small constant independent of $\epsilon$. The inverse changes $A=[(1-q)s]^{-1}$ by $\lambda\epsilon^2R^2$ times a smooth function of $R^2$, zero for $R\ge C$, where $R=r e^{-\Phi}$. The algebraic recovery of $y$ then gives
$$
 \Delta y=\lambda\epsilon^2 X J(X)
$$
with uniformly bounded derivatives of $J$ to every fixed order, supported in $r\le C$ because $\Phi\le0$. At fixed $0<r<B$ and small $\epsilon$, the coefficient of $\lambda\epsilon^2$ tends to
$$
 -\frac{r^2}{\pi}\int_B^\infty\frac{h(b)}{(b^2-r^2)^{3/2}}\,db<0 .
$$
In particular the nonzero gap survives on a fixed scale. The intended stress changes follow from the field equations,
$$
 \Delta\rho=\frac{(r\Delta y)'}{4\pi r^2},\qquad
 \Delta p_r=-\frac{(1+2q)\Delta y}{4\pi r^2},\qquad
 \Delta p_t-\Delta p_r=\frac r2(\Delta p_r)'+\frac q2(\Delta\rho+\Delta p_r).
$$
All three are smooth in $X$ of order $O(|\lambda|\epsilon^2)$ in each fixed derivative norm. The last difference has an extra factor of $X$ because $q/X$ is smooth. Hence define smooth functions of $Y$ by
$$
 U_0=(2\Delta p_r-\Delta p_t)/\epsilon^2,\qquad
 U_1=(\Delta p_t-\Delta p_r)/(\epsilon^2 X).
$$
The inverse $X(Y)$ has uniformly bounded derivatives on the core. Extend $U_j$ by zero towards $Y=0$. Both vanish for $Y\le a_*$ with $a_*>0$ independent of $\epsilon$, and are $O(|\lambda|)$ in every fixed derivative norm on $[0,1]$.

## Exact kinetic inversion and positivity

Add to $f$ the signed expression
$$
 \Delta f=\epsilon^{-1/2}\sum_{j=0,1}(L/\epsilon)^j a_j(t).
$$
For each summand angular integration gives tangential pressure per direction $(j+1)$ times radial pressure. Indeed the radial angular weight is $2\pi\int_{-1}^1 \xi^2(1-\xi^2)^j\,d\xi$ and the tangential one is $\pi\int_{-1}^1(1-\xi^2)^{j+1}d\xi$. The radial integral uses $|u|^2=2(Y-t)/z$ and $1+\epsilon|u|^2=(1-2\epsilon t)/z$. The resulting radial pressure divided by $\epsilon^2 X^j$ is
$$
 C_j z^{-j-2}\int_0^Y(Y-t)^{j+3/2}\frac{a_j(t)}{\sqrt{1-2\epsilon t}}\,dt,\qquad
 C_j=2^{j+3/2}2\pi\,\mathrm B(3/2,j+1).
$$
We require this to equal $U_j$. Put $V_j=z^{j+2}U_j/C_j$ and set
$$
 a_j(t)=\frac{\sqrt{1-2\epsilon t}}{\Gamma(1/2)\Gamma(j+5/2)}
 \frac{d^{j+3}}{dt^{j+3}}\int_0^t\frac{V_j(w)}{\sqrt{t-w}}\,dw
$$
for $0<t\le1$, zero for $t\le0$. To check the right inverse, write $K_\nu V(t)=\int_0^t(t-w)^{\nu-1}V(w)\,dw$. The beta integral gives $K_\mu K_\nu=\mathrm B(\mu,\nu) K_{\mu+\nu}$. Derivatives commute with these integrals for functions vanishing near zero. Now $\partial^{j+3}K_{j+3}=(j+2)!$ times the identity, giving exactly the stated normalisation. The same commutation bounds $a_j$ and $a_j'$ by $O(|\lambda|)$ uniformly and gives smoothness, with $a_j=0$ for $t\le a_*$.

Only $t\le1$ occurs. On the physical phase space with $t>0$, $r\le r_s$ and $L/\epsilon\le 2r_s^2/(1-2\epsilon)$ uniformly. The reference $a$ and $a'$ have positive minima on $[a_*,1]$. Therefore one nonzero sufficiently small $|\lambda|$ works for the whole family. The new distribution is non-negative and decreases strictly with energy at fixed $L$ wherever occupied. If a definition on unattained invariant values is wanted, smoothly saturate $L/\epsilon$ above its uniform physical bound. For $t>1$ the core equations extend to a small interval of negative $X$ by the same integral equation, since $Xw^2$ lies between $X$ and zero. The optical inverse divided by $R^2$ also extends there by its tail integral. Continue the coefficients a little past $1$ this way and taper the corrections to zero, retaining the positivity margin. This leaves the physical distribution unchanged. Smoothness in Cartesian phase coordinates at the centre follows from dependence on $r^2$, $|v|^2$ and $|x\times v|^2$ in the regular spherical momentum frame.

Finally the changed metric has the same $E,L$ expressions in orthonormal momenta. Thus the distribution solves static Vlasov and its moments obey radial conservation. The constructed pressures coincide with the intended ones, so subtracting the two conservation laws gives $q(\rho_{\rm kinetic}-\rho_{\rm intended})=0$. Since $q>0$ for $r>0$, the density agrees there and by continuity at zero. All Einstein equations follow. The exteriors, total gravitational masses and lapse normalisations agree. No equality of particle numbers is assumed.

**Scope.** This establishes the attainable order for equilibria. The numerical coefficient of the best possible bound at fixed aperture remains open here. Energy monotonicity by itself supplies no proof of collective stability for the angular-momentum-dependent distribution.
