# D165 · independent derivation

A radial reconstruction with a finite error budget could tell someone checking the linearised field equation how many ball radii are worth measuring. A free integration constant, an unrecoverable endpoint, or slower half-integer rates would defeat a uniform bound. Check the constant and endpoints first.

Take the metric $z^{-2}[(1+\lambda a(z))dz^2+\eta_{ij}dx^i dx^j]$ with $a$ zero near $z=0$, mostly plus signature, $x=z^2$ and $E=G-d(d-1)g/2$. Put $f(x)=z^{-d-2}\delta E_{\hat t\hat t}$, with $\operatorname{Lip} f\le L$ on $[0,1]$, $L>0$. Let $e_N$ be the minimax sup error over these radial perturbations, given $N\ge1$ deterministic, possibly adaptive queries for $\delta A(R)$ at $0<R\le1$, each with absolute error at most $\varepsilon$.

**PROVED.** For fixed $d\ge2$,

$$
e_N\asymp_d L\min\left\{1,\max\left\{N^{-1},(\varepsilon/L)^{2/(d+5)}\right\}\right\}.
$$

## From the metric to the data

For $B=1+\lambda a(z)$ the static spatial slice has proper radial distance $dr=\sqrt B\,dz/z$ and warp factor $e^U=1/z$. Its scalar curvature is $-(d-1)(2U''+dU'^2)$, where $U'=-B^{-1/2}$. The time-symmetric constraint gives $2E_{\hat t\hat t}=(d-1)(d-d/B-zB_z/B^2)$. Hence

$$
f(x)=\frac{d-1}{2z^{d+2}}(d\,a-za_z)=-(d-1)q'(x),\qquad q(x)=z^{-d}a(z).
$$

Vanishing of $a$ near zero fixes $q(0)=f(0)=0$. Conversely every smooth $f$ vanishing there gives an admissible perturbation by integration.

The hemisphere $\rho^2+z^2=R^2$ is stationary at fixed anchor. Its area element is $R\rho^{d-3}z^{1-d}dz\,d\Omega$, with fractional variation $a\rho^2/(2R^2)$. Thus with $\omega=|S^{d-2}|$, $p=(d-1)/2$, $x=R^2$,

$$
\delta A(R)=\frac{\omega}{4R}\int_0^x(x-u)^p q(u)\,du
=-\frac{c_d}{R} I^\alpha f(x),\qquad
\alpha=p+2,\quad c_d=\frac{\omega\Gamma(p+1)}{4(d-1)}.
$$

Here $I^s$ is convolution from zero with $K_s(t)=t^{s-1}/\Gamma(s)$ for $t>0$ and zero otherwise, and $I^0$ is the identity. This agrees with [Jokela et al., §3, (3.28)](https://arxiv.org/pdf/2504.07016) upon changing variables. As a normalisation check, $a=z^{d+2}$ (testing the integral outside the collar class) gives $\omega R^{d+2}/[(d+1)(d+3)]$ both ways.

## Achievability

Set $m=\lceil\alpha\rceil$, $b=m-\alpha\in\{0,1/2\}$. Sample $R_j=\sqrt{j/N}$ for $1\le j\le N$. Multiplying by $-R_j/c_d$ gives samples of $F=I^\alpha f$ with errors $\le\varepsilon/c_d$, plus $F(0)=0$ for free. For $N\ge m$, interpolate on each mesh cell using $m+1$ consecutive nodes containing its endpoints. The resulting piecewise polynomial $P$ satisfies

$$
\|P-F\|_\infty\le C_d(\varepsilon+LN^{-\alpha-1}).
$$

Indeed $F=I^{\alpha+1} f'$ by integration and $\|f'\|_\infty\le L$, so $F^{(m)}=I^{1-b} f'$ is $(1-b)$-Hölder with seminorm $\le C_dL$ (integrate the absolute kernel difference over the old interval and the kernel over the new one). The degree-$m$ Taylor remainder on each stencil is therefore $O_d(LN^{-m-1+b})$. Interpolation reproduces the polynomial and has bounded sup norm by rescaling each stencil.

Extend by zero to the left. With $\nabla_h v(x)=v(x)-v(x-h)$ use $h^{-m}\nabla_h^m I^bP$. Applied to $F$, this averages $f(x-t_1-\cdots-t_m)$ over $[0,h]^m$, by the integral semigroup and repeated integration. The bias is $\le mLh$ even at zero, since the extension is Lipschitz. For $b=0$ the operator norm is $\le2^mh^{-m}$. For $b=1/2$,

$$
\|\nabla_h^m K_b\|_1\le 2^{m-1}\|\nabla_h K_b\|_1=2^m h^b/\Gamma(1+b).
$$

Indeed the first difference has positive mass $h^b/\Gamma(1+b)$ on $(0,h)$ and equal negative mass afterwards by monotonicity and translation. The error is thus $O_d(Lh+h^{-\alpha}(\varepsilon+LN^{-\alpha-1}))$. Take $h=\max\{N^{-1},(\varepsilon/L)^{1/(\alpha+1)}\}$. Return zero if $h\ge1$ or $N<m$, since $\|f\|_\infty\le L$.

## Necessity

Use a fixed nonzero smooth bump supported inside $(0,1)$ with derivative bounded by one. Rescale to width $w$ and multiply by $Lw$. In $[1-w,1]$ for $w\le1/2$ its area signal is zero at smaller squared radii and bounded everywhere by $C_dLw^{\alpha+1}$, since $1/R\le\sqrt2$ where the signal is nonzero. Choose $w=c\min\{1,(\varepsilon/L)^{1/(\alpha+1)}\}$ for sufficiently small $c=c(d)$ when $\varepsilon>0$. Admissible errors can hide either sign behind an all-zero transcript.

For the separate sampling bound, follow the algorithm on zero replies. Place $N+1$ disjoint bumps of width $1/[2(N+1)]$ in $[1/2,1]$. The queried linear functionals have a common kernel vector on their span. Normalise its largest absolute coefficient to one. The derivative bound survives by disjointness and the sup norm is $\gtrsim L/N$. Both signs give the same adaptive transcript even without noise. In each pair the larger error is at least half the separation.

These are off-shell tests of one component. No CFT realisability follows. The continuum first-law argument in [Faulkner et al., §4](https://arxiv.org/pdf/1312.7856) has a different scope. What remains open here is whether a comparable finite-data guarantee survives dependence on the boundary coordinates.
