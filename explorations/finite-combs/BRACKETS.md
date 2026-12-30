# D298 · A Dirichlet and Neumann proof of the grain bound

This gives an independent proof of the bound in [GRAINS.md](GRAINS.md).
See [SHARPNESS.md](SHARPNESS.md) for the limiting configurations.

Let each of two nonzero sources $A,B$ be a sum of finitely many bounded
signed densities $\rho_i$ in balls of radii $a_i$. Each $\int\rho_i=0$.
Suppose the concentric balls $D_i$ of radii $R_i=\lambda a_i$, $\lambda>1$,
have pairwise disjoint interiors, including pairs within either body.
Write $u_f$ for the decaying solution of $-\Delta u_f=f$ on $\mathbb R^3$
and put $E(f,g)=\int f u_g$, $E(f)=E(f,f)$. The kernel is
$1/(4\pi |x-y|)$. A common positive factor cancels from the ratio. We show

$$
\frac{|E(A,B)|}{\sqrt{E(A)E(B)}}\le \frac{3}{2\lambda^3+1}.
$$

## 1. Separate the balls by varying the potential

For $f=\sum_i f_i$, where each $f_i$ is any real multiple of $\rho_i$,
integration by parts and completion of the square give

$$
E(f)=\sup_{v\in\dot H^1(\mathbb R^3)}
\left(2\int f v-\int |\nabla v|^2\right).
$$

Indeed the expression equals $E(f)-\int|\nabla(v-u_f)|^2$. On $D_i$
define $E_D(f_i)$ and $E_N(f_i)$ by the same supremum with both integrals
over $D_i$ and tests in $H^1_0(D_i)$ and $H^1(D_i)$ respectively. The
maximisers solve the Poisson equation with zero boundary value or zero
normal derivative. Neutrality makes the Neumann functional independent
of additive constants. In either case the maximum equals the integral
of $f_i$ times the local solution, by testing its weak equation with itself.

Zero extension of the Dirichlet tests gives admissible global tests.
Conversely, discarding the gradient cost outside the balls and allowing
independent tests on their interiors can only raise the supremum. Thus

$$
\sum_i E_D(f_i)\le E(f)\le\sum_i E_N(f_i).
$$

## 2. Compute the boundary corrections for one ball

Centre the ball at the origin and suppress the index. Denote its source
by $g$, its radii by $a,R$ and its free potential by $u$. In real spherical
harmonics orthonormal on the unit sphere, the exterior expansion is

$$
u(r,\omega)=\sum_{\ell\ge1,m} b_{\ell m} r^{-\ell-1}Y_{\ell m}(\omega).
$$

Neutrality removes the constant angular mode. Green's identity on any
sphere of radius greater than $a$, with the regular solid harmonic
$h_{\ell m}=r^\ell Y_{\ell m}$, gives

$$
\int g h_{\ell m}
=\int_{\partial B_r}(u\,\partial_r h_{\ell m}-h_{\ell m}\,\partial_r u)
=(2\ell+1)b_{\ell m}.
$$

Set $S_{\ell m}=(2\ell+1)b_{\ell m}^2 a^{-2\ell-1}$. Then
$\sum_{\ell,m} S_{\ell m}\le E(g)$. To see this, replace $u$ inside
radius $a$ by the harmonic function with the same trace. This lowers
or preserves the gradient energy since the difference has zero trace
and is gradient-orthogonal to the replacement. For each mode, integration
by parts gives interior energy $\ell b_{\ell m}^2 a^{-2\ell-1}$ and
exterior energy $(\ell+1)b_{\ell m}^2 a^{-2\ell-1}$. Orthogonality adds
these contributions. Equivalently one can perform the replacement at
radius $s>a$ and let $s$ decrease to $a$.

The local solutions add regular harmonics to $u$. To cancel its value
at $R$ the coefficient of $h_{\ell m}$ is $-b_{\ell m}R^{-2\ell-1}$.
To cancel its radial derivative the coefficient is
$(\ell+1)b_{\ell m}R^{-2\ell-1}/\ell$. Multiplying by $g$ and integrating
using the moment identity gives

$$
\begin{aligned}
E_D(g)&=E(g)-\sum_{\ell,m}\lambda^{-2\ell-1}S_{\ell m},\\
E_N(g)&=E(g)+\sum_{\ell,m}\frac{\ell+1}{\ell}
                      \lambda^{-2\ell-1}S_{\ell m}.
\end{aligned}
$$

Since $\ell\ge1$, every power is at most $q=\lambda^{-3}$ and every
Neumann multiplier $(\ell+1)/\ell$ is at most two. The variational
bounds therefore imply, for all choices of the real multiples,

$$
(1-q)\sum_i E(f_i)\le E(f)\le(1+2q)\sum_i E(f_i).
$$

## 3. Pass to the two bodies

Rescale each body by a positive constant so its own sum of individual
grain energies is one. This preserves the requested ratio. Applying the
last inequality to $f=sA+tB$ bounds the eigenvalues $m\le M$ of the
two-body energy Gram matrix $H$ between $1-q$ and $1+2q$, since the
individual energies now sum to $s^2+t^2$. By the determinant identity
and $H_{11}H_{22}\le (M+m)^2/4$,

$$
\frac{H_{12}^2}{H_{11}H_{22}}
=1-\frac{mM}{H_{11}H_{22}}
\le \left(\frac{M-m}{M+m}\right)^2
\le \left(\frac{3q}{2+q}\right)^2.
$$

Taking square roots gives the stated bound. It rules out a ratio above
$1/\sqrt 2$ whenever $\lambda\ge ((3\sqrt 2-1)/2)^{1/3}\simeq 1.17477928$.
