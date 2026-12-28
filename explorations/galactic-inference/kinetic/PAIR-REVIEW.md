# D170 · Checks on the pressure inverse and its kernel

Stellar inversions need to distinguish a missing lens measurement from a population that leaves the entire metric unchanged. I tested [the construction](PAIR.md) for a hidden density constraint, loss of positivity and an angular correction living only on inaccessible orbits.

## Density, edge and size of the lens ambiguity

Integrating the density directly for term $j$ gives
$$
 \rho_j=(2j+3)c_j\kappa\, a^j N^{-2j-4}
 \int_x^{x_1}(z-x)^{j+1/2}\sqrt{N_c^2+\kappa z}\,f_j(z)\,dz .
$$
The angular beta factor gains $2j+3$ on removing the radial cosine squared. Differentiating the radial pressure $p_j=\kappa^2W_j$ with $rx'=2N^2q/\kappa$ gives $rp_j'-2jp_j=-q(\rho_j+p_j)$ exactly. Thus fitting both pressures automatically fits density where $q>0$, with continuity fixing the centre. In the inverse, the two integral orders sum to $j+3$ and the translated integrand vanishes near its upper end. No boundary term appears at $z=0$.

The transverse zero of the limiting star, uniform Lipschitz estimates and the fixed gap between $r_1$ and the edge keep the correction inside a region with positive seed and slope in scaled variables. In particular the correction to $\kappa^{3/2}(-F_E)$ is $-2E\sum_j\ell^jf'_j(z)$, uniformly small even for $j=2$. [Stability](STABILITY.md) uses joint convergence as the shape coefficient, smoothing and depth vanish. One may then fix two sufficiently small coefficients and vary the depth. The result concerns supported spherical perturbations of finite kinetic norm.

I recovered [the lapse ceiling](INDEPENDENT.md) by differentiating $2Ns(1+q)-1-N^2$ with respect to $\log r$. The result is $4NP/s+2Nq(s-N)\ge0$. A positive value anywhere would keep $q$ bounded below away from zero to infinity. Hence $s(1+q)\le\cosh\Phi$. Together with $S\ge0$ this confines $y$ to
$$
 \frac{1-\cosh^2\Phi/(1+q)^2}{2}\le y\le \frac q{1+2q}.
$$
The interval width is $(\sinh^2\Phi-q^2/(1+2q))/(2(1+q)^2)$. The simpler bound in that note follows directly from $S\le s\cosh\Phi-(1+s^2)/2$. In the stable family $-\Phi=\kappa Y-\log E_0=\Theta(\kappa)$ at fixed $0<r<B$. The Abel inverse and $dy/dA=(1-q)s^3\to1$ give
$$
 \lim_{\kappa\to0}\frac{\Delta y}{\epsilon\kappa^2}
 =-\frac{r^2}{\pi}\int_B^\infty\frac{h(b)}{(b^2-r^2)^{3/2}}\,db .
$$
This is strictly negative for a nonzero non-negative bump. The quadratic order is attained. Sign-changing bumps can have interior zeros. The bump must lie outside the aperture but inside the chosen material core, and the amplitude bound depends on its derivatives.

## Isotropic pressure and angular dependence

Take $(W_0,W_1,W_2)=(1,-2,1)b(x)$ for a small nonzero smooth bump supported strictly in $(0,x_1)$. The sums with weights $1$ and $j+1$ both vanish. The density check above fixes the metric. Dividing by $a^j$ is harmless on this support. The inverse can extend to $z=0$ even though the prescribed moments avoid the centre. Since $W_2$ is nonzero, $f_2(z)\ne0$ for some $0<z<x_1$. At $0<x<z$ the realised $\ell$ range contains the whole interval $[0,a(z-x)/N^2]$. The quadratic polynomial cannot be constant there.

There is even a measurable distinction in principle. For the fourth Legendre polynomial $P_4$, the change in $\int |v|^4 P_4(w/|v|)F\,d^3v/H$ is
$$
 \frac{16\pi \kappa^3a^2}{315N^{10}}\int_x^{x_1}
 (z-x)^{9/2}\frac{f_2(z)}{\sqrt{N_c^2+\kappa z}}\,dz .
$$
Only $j=2$ contributes, since $P_4$ annihilates lower powers and $\int_{-1}^1P_4(\xi)(1-\xi^2)^2d\xi=16/315$. If this vanished at every radius, another half integral followed by six derivatives would force $f_2=0$.

**Verdict.** The necessity direction of [Gauy and Ramos-Caro, §III.B, Proposition 1](https://arxiv.org/pdf/1707.08666#page=5) is **FALSE** at $k=1$ for physical Einstein–Vlasov equilibria. Their (24)–(25) impose equality after integration over energy. The next step imposes it separately at each energy. In their isotropic radius $u$ use $d\log u=dr/(rs)$, $A=N^2$, $Bu^2=r^2$, $m=1$ and their angular momentum magnitude $\sqrt L$. The shell equation (14d) gives $\mathcal P^u_+=|w|/\sqrt B$ and $L_m^2=Bu^2(E^2/A-1)$, consistent with the lower limit in (18). The $A^2$ printed in (16) conflicts with these two equations. The check uses the physical shell. The power law still suffices to give the stated pressure ratio. The counterexample does not challenge particular models using that implication. This is a check of the preprint's general statement, without a priority claim.
