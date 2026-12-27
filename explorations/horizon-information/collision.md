# Two smooth pulses with gravity switched on

**D70 · An interior experiment.** In the [angular theory](hedgehog.md), place two smooth scalar pulses on a trapped spacelike slice. Give each an initial amplitude $\varepsilon$ and arrange that their leading edges meet at $r=b$. Evolve the scalar and metric together. On the overlap of their central portions the invariant squared gradient and the excess spherical mass satisfy
$$
 -(\nabla\chi)^2\asymp \frac{\varepsilon^2}{\lambda^2},
 \qquad
 m-m_{\rm bg}(r)\asymp \varepsilon^2+\frac{\varepsilon^4}{\lambda^2}.
$$
The comparison constants work for all sufficiently small positive $\varepsilon,\lambda$, **without an ordering between them**. At $\varepsilon\asymp\lambda$ the squared gradient reaches order one. At $\varepsilon\asymp\sqrt\lambda$ the mass change reaches order one. The centre of the experiment is a freely falling clock in the perturbed solution.

This answers a restricted version of the [one-exterior question](incoming.md). Preparing the pulses separately inside gives exact control of the gap between them. In the one-exterior experiment the early pulse itself has to generate the returning signal and can change the geometry throughout the gap.

## Initial slice and observables

Set $H=1$ and $b=1/2$. Keep $\lambda^2=2e^{-j\pi}$ and $\phi=\chi-j\pi$. Write $a^2=-f$ for the background function of radius. Choose a fixed $r_+>b$ strictly inside the collar of [hedgehog.md](hedgehog.md) and use
$$
 \bar r_\eta=-a^2(\bar r),\qquad \bar r(0)=r_+,\qquad
 \eta_b=\int_b^{r_+}\frac{dz}{a^2(z)}\asymp\lambda^{-1}.
$$
Use future null coordinates $u=\eta-t-\eta_b$, $v=\eta+t-\eta_b$. These labels persist in the evolved solution. Write
$$
 g=-\Omega^2\,du\,dv+r^2d\omega^2,\qquad
 h=a^2(\bar r(\eta)),\qquad p=\log(\Omega^2/h).
$$
Take a nonnegative smooth bump $B$ supported on $[0,w]$, positive in the interior with a central plateau of height one. Fix $w>0$ independently of both parameters. On $\eta=0$ prescribe, with $h_+=a^2(r_+)$,
$$
 \begin{aligned}
 &r=r_+,\qquad r_\eta=-h_+,\qquad p=0,\qquad
 p_\eta=-\frac{r_+}{2h_+}\phi_\eta^2,\\
 &\phi=0,\qquad \phi_\eta=\varepsilon [B(u)+B(v)] .
 \end{aligned}
$$
The spatial metric initially equals the background one. The scalar normal derivative is $\phi_\eta/\sqrt{h_+}$ and $h_+$ has a strictly positive limit. Its peak is comparable to $\varepsilon$ and the integrated initial scalar kinetic energy is comparable to $\varepsilon^2$. All fixed-order unweighted Sobolev norms of the scalar data are $O(\varepsilon)$. The change of extrinsic curvature is $O(\varepsilon^2)$. The separation of the leading edges in initial proper distance is $2\sqrt{h_+}\eta_b$. These prescriptions fix the physical scale and timing.

The comparison at the crossing uses spheres labelled by the two initial points whose future radial null rays intersect there. The spherical (Misner–Sharp) mass and the background mass at the **same areal radius** are
$$
 m=\frac r2\left(1+\frac{4r_u r_v}{\Omega^2}\right),
 \qquad m_{\rm bg}(r)=\frac r2[1+a^2(r)] .
$$
Thus neither the mass excess nor the scalar contraction depends on the parametrisation of the rays.

## Field equations and constraints

Keep the identity angular map. It still solves the map equation, since the coefficient of its angular derivative is constant on each sphere. The shear term still has zero first variation. Put $X=r^{-2}$, $q=r^2F(X,j\pi+\phi)$ and $\ell=\log\Omega^2$. The trace-reversed radial Einstein source is $\phi_a\phi_b+(F-XF_X)g_{ab}$ and the angular Ricci component is $R_{\theta\theta}=q$. The latter equals $1+4(r_u r_v+r r_{uv})/\Omega^2$. Using $R_{uv}=-\ell_{uv}-2r_{uv}/r$ gives the evolution system
$$
 \begin{aligned}
 r_{uv}&=-\frac{r_u r_v}{r}+\frac{\Omega^2}{4r}(q-1),\\
 \ell_{uv}&=-\phi_u\phi_v+\frac{2r_u r_v}{r^2}
              +\frac{\Omega^2}{2r^2}(1-F_X),\\
 \phi_{uv}&=-\frac{r_u\phi_v+r_v\phi_u}{r}-\frac{\Omega^2}{4}F_\chi .
 \end{aligned}
$$
The two null constraints are
$$
 C_i=r_{ii}-\ell_i r_i+\frac r2\phi_i^2=0,\qquad i=u,v .
$$
On the initial line $r_{tt}=r_{\eta t}=0$, so both $r_{ii}=r_{uv}$ agree with the background by the first equation. Since $r_i=-h_+/2$, $p_i=p_\eta/2$ and $\phi_i=\phi_\eta/2$, the prescribed $p_\eta$ satisfies both constraints exactly. Differentiating and substituting the evolution equations gives $\partial_v(r C_u)=\partial_u(r C_v)=0$. Here $q_r=2(q-F_X)/r$ at fixed scalar. Thus the constraints propagate, and $r_i/\Omega^2$ stays negative along each future ray since
$$
 \partial_i\left(-\frac{r_i}{\Omega^2}\right)=\frac{r}{2\Omega^2}\phi_i^2 .
 \tag{1}
$$

## Uniform control up to and through the collision

We use only the future of the initial line within $u,v\le w$. The triangle $u,v\le0$ is exactly the background by uniqueness. In particular $(0,0)$ has radius $b$. Between this triangle and the square $[0,w]^2$ lie two long strips. The important estimate controls a different null derivative on each strip.

Consider $0\le v\le w$, $-2\eta_b-v\le u\le0$. Set
$$
 s=u+2\eta_b,\qquad \eta=(s+v)/2,\qquad
 k(s)=a^2\big(\bar r(\max(0,s/2))\big).
$$
Throughout this strip $h\asymp k$ and $\int_{-w}^{2\eta_b} k(s)\,ds=w h_++2(r_+-b)$. The comparison follows from $|(\log h)_\eta|=|(a^2)'(\bar r)|\le C$ over shifts of at most $w/2$. Just beyond $b$ the background is explicitly
$$
 \bar r=b-\lambda\tan(\lambda(\eta-\eta_b)),\qquad
 h=\lambda^2\sec^2(\lambda(\eta-\eta_b)).
 \tag{2}
$$
In particular the background stays on a fixed compact interval away from zero on the whole domain.

For $Y=(r-\bar r,p,\phi)$ put $S=|Y|+|Y_s|/k+|Y_v|$. As long as $S$ is smaller than a fixed small constant, subtracting the background equations gives
$$
 |Y_{sv}|\le Ck S .
 \tag{3}
$$
Indeed $\bar r_s=\bar r_v=-h/2$, every product of first derivatives has one $s$ derivative, and every undifferentiated source has the factor $h$. All coefficient derivatives needed here are uniformly bounded on the chosen compact range. In particular $W(j\pi+\phi)=\lambda^2[1+O(\phi^2)]$ and $W'(j\pi+\phi)=O(\lambda^2|\phi|)$.

Integrate $Y_v$ in $s$ from $s=-v$. Integrate $Y_s$ and $Y$ in $v$ from $v=\max(0,-s)$, using $Y_v$ for the latter. Starting values come from the initial line, where $k=h_+$, or from the exact triangle. Bound them by $C\varepsilon$ in the same norm. With
$$
 P(s,v)=v+\int_{-w}^s k(z)\,dz,\qquad M=\sup e^{-N P} S ,
$$
these integrals give $M\le C\varepsilon+CM/N$. In the first integral $P_s=k$ absorbs the weight in (3). In the second $k$ cancels upon division by $k$ and $P_v=1$. The third uses $P_v=1$ directly. Choose $N$ large and fixed. Since $P$ is uniformly bounded, $S\le C'\varepsilon$. This argument applies on every truncation by an upper time $\eta$ and closes by continuity.

For clarity, local existence here follows by iterating these same characteristic integrals for the unknowns and their first derivatives. On a short time slab the right sides are locally Lipschitz in these variables and the integration lengths are small. The derivative obtained by differentiating the integral for $Y$ agrees with the separately integrated derivative by the initial compatibility conditions and the common mixed equation. Differentiation of the equations then gives smoothness for smooth data. For each fixed $\lambda>0$ bounded first derivatives and values in the regular coefficient range allow continuation by the same local argument. This proves existence throughout the strip. The other strip follows by interchange.

Apply the weighted estimate again to $(r-\bar r,p)$ alone. The additional forcing is $O(k\varepsilon^2)$ from $\phi_s\phi_v$ and the quadratic variation of $F,F_X$. The starting data are $O(\varepsilon^2)$, so
$$
 |r-\bar r|+|p|+|r_v-\bar r_v|+|p_v|
 + k^{-1}(|r_u-\bar r_u|+|p_u|)\le C\varepsilon^2 .
 \tag{4}
$$
On the square use the same integral argument with $k=1$ and lower sides $u=0$, $v=0$. The sides supply the values and tangential derivatives. One obtains $O(\varepsilon)$ for the scalar and $O(\varepsilon^2)$ for the geometry differences, including first derivatives. Equation (4) also gives the stronger entry estimates
$$
 r_u(0,v)=-h(0,v)/2+O(\lambda^2\varepsilon^2),\qquad
 r_v(u,0)=-h(u,0)/2+O(\lambda^2\varepsilon^2).
 \tag{5}
$$
This is why we can allow $\varepsilon$ much larger than $\lambda$. No estimate within the square divides a general derivative error by $h$ to argue that it is small.

## The transmitted profile

Let $Z_\lambda$ solve the massless scalar equation on the same background with initial data $(0,B(u)+B(v))$ for the field and its $\eta$ derivative. On the strip use the preceding norm for $\phi-\varepsilon Z_\lambda$. Compared with the massless equation on the background, the metric changes in the scalar equation contribute $O(k\varepsilon^3)$ by (4) and the potential contributes $O(k\lambda^2\varepsilon)$. The difference has zero initial data. Thus the norm is $O(\varepsilon(\varepsilon^2+\lambda^2))$, also on the square with $k=1$.

We now take a limit of this **linear** problem to obtain the leading coefficient. On the strip the massless equation reads
$$
 (\bar r Z_{\lambda,v})_s=\tfrac12 h Z_{\lambda,s},\qquad
 (\bar r Z_{\lambda,s})_v=\tfrac12 h Z_{\lambda,v}.
 \tag{6}
$$
Both derivatives start nonnegative and remain so by iteration. On any fixed compact portion in $(s,v)$ the coefficients and solution with first derivatives converge to those for
$$
 \bar r_0(\eta)=b+\frac{r_+-b}{1+(r_+-b)\eta},\qquad
 h_0=(\bar r_0-b)^2 .
$$
Indeed $a^2\to(r-b)^2$ smoothly there, and the integral equations for differences have the same bounded estimate with forcing tending to zero. The limiting solution $Z_0$ uses $Z_0=0$, $Z_{0,s}=Z_{0,v}=B(v)/2$ on $s=-v$ and zero data on $v=0$, $s\ge0$.

Define, for $0\le z\le w$,
$$
 T(z)=\frac{r_+}{2b}B(z)
      +\frac{1}{2b}\int_{-z}^{\infty} h_0((s+z)/2)\,Z_{0,s}(s,z)\,ds .
 \tag{7}
$$
This is the uniform limit of $Z_{\lambda,v}$ at $u=0$, $v=z$. To see this, integrate (6) to $s=2\eta_b$ and use $\bar r\to b$ at that side. For $S>0$ fixed and $2\eta_b>S$, the tail is bounded by
$$
 C\int_S^{2\eta_b} k(s)\,ds=2C[\bar r(S/2)-b].
$$
Here the linear strip estimate bounds $Z_{\lambda,s}$ uniformly. Taking the upper limit as $\lambda\to0$ and then sending $S\to\infty$ makes the bound vanish, and the limiting tail obeys the same estimate. Thus $T$ is continuous and $T\ge r_+ B/(2b)$. On the square the massless mixed derivative is $O(\lambda^2)$ by (2) and (6). Reflection gives the same profile from the other side.

Write $\rho=o_{\lambda\to0}(1)+O(\varepsilon^2)$ for a nonnegative uniform error bound, allowing fixed multiplicative constants and including $\lambda^2$. We have proved on the whole square
$$
 \phi_u=\varepsilon[T(u)+O(\rho)],\qquad
 \phi_v=\varepsilon[T(v)+O(\rho)],\qquad
 -(\nabla\chi)^2=\frac{4\varepsilon^2}{\lambda^2}
 [T(u)T(v)+O(\rho)] .
 \tag{8}
$$

## Focusing, displacement and mass

Set
$$
 I(z)=\int_0^z T(x)^2\,dx,\qquad
 K(z)=\int_0^z(z-x)T(x)^2\,dx .
$$
Integrate (1) in $u$ from the first entry value in (5). Throughout the square $r=b+O(\lambda^2+\varepsilon^2)$ and $\Omega^2=\lambda^2[1+O(\lambda^2+\varepsilon^2)]$. The homogeneous contribution is $h(u,v)/2+O(\lambda^2\varepsilon^2)$ because the ratio of the two conformal factors equals the background ratio times $e^{p(u,v)-p(0,v)}$. By (8) the integral gives
$$
 -r_u=\frac h2+\frac{b\varepsilon^2}{2}I(u)+O(\varepsilon^2\rho),
 \qquad
 -r_v=\frac h2+\frac{b\varepsilon^2}{2}I(v)+O(\varepsilon^2\rho).
 \tag{9}
$$
Integrating from the exact corner $(0,0)$ along two sides of a rectangle yields
$$
 r-\bar r=-\frac{b\varepsilon^2}{2}[K(u)+K(v)]+O(\varepsilon^2\rho).
 \tag{10}
$$
Both radii are at or below $b$ on this square by (1). Hence $a^2(r)-h=(r-\bar r)(r+\bar r-2b)=O(\varepsilon^2(\lambda^2+\varepsilon^2))$. Expanding $4r_u r_v/\Omega^2$ in (9) and subtracting $a^2(r)$ gives
$$
 \boxed{
 m-m_{\rm bg}(r)
 =\frac{b^2\varepsilon^2}{2}[I(u)+I(v)]
 +\frac{b^3\varepsilon^4}{2\lambda^2}I(u)I(v)
 +O\left(\rho\left[\varepsilon^2+\frac{\varepsilon^4}{\lambda^2}\right]\right).
 }
 \tag{11}
$$
In particular the unperturbed term $h$ cancels even if $\varepsilon$ tends to zero very rapidly. The term from $e^{-p}-1$ multiplying that background term is only $O(\lambda^2\varepsilon^2)$.

On the central plateau $T,I,K$ have strictly positive lower bounds. Equations (8) and (11) give the stated comparisons. The squared gradient is also a curvature test. The Ricci scalar is $(\nabla\chi)^2+4F-2XF_X$, so at equal radius the other change in this trace is only $O(\lambda^2\varepsilon^2)$. Along $\lambda\ll\varepsilon\ll\sqrt\lambda$ the excess mass tends to zero while the magnitude of the Ricci scalar diverges. At $\varepsilon=c\sqrt\lambda$ the excess mass tends to $b^3c^4 I(u)I(v)/2$ for fixed $c>0$. The radius displacement relative to the background then has the same order as the radial width $\lambda$ on which $a^2$ varies by order $\lambda^2$.

The equal pulses give an exact reflection $t\mapsto-t$. A radial clock launched normal to the initial slice at $t=0$ remains there by reflection and geodesic uniqueness. It reaches the corner through the unperturbed triangle, then traverses $u=v=z$ with $d\tau=\Omega(z,z)\,dz$. Its proper time across any fixed part of the plateau is comparable to $\lambda$. All these samples are regular for every fixed pair of sufficiently small positive parameters.

## Numerical check

[The nonlinear check](collision_check.py) evolves the initial triangle, a strip using $x=2[r_+-\bar r(s/2)]$ and the crossing square by integral quadrature. Use $r_+=0.52$, choose the smooth cutoff so $G=X$ to this radius, and take unit pulse width. The code obtains the limiting profile through a separate linear wave calculation and checks mass both from the metric and by integrating the flux. At the centre of the plateau, $T(1/2)\simeq0.52008$ and $I(1/2)\simeq0.09504$.

| $j$ | $\varepsilon$ | $-(\nabla\chi)^2$ | Mass excess |
| --- | --- | ---: | ---: |
| 8 | $\lambda$ | 1.082 | $5.92\times10^{-13}$ |
| 8 | $5\sqrt{\lambda}$ | $5.64\times10^6$ | 0.35787 |
| 10 | $5\sqrt{\lambda}$ | $1.27\times10^8$ | 0.35305 |

The predicted limiting mass for the last two runs is 0.35284. Across the eight tests, changing 48 to 96 subdivisions changed the reported observables by less than $7\times10^{-6}$ relatively. This measures resolution sensitivity, not a rigorous rounding bound.

## Prior work and limits

The product in (11) has a familiar origin. [Carballo-Rubio et al., §3.1, equations (3.1)–(3.2)](https://arxiv.org/pdf/1805.02675#page=7) give the Dray–’t Hooft–Redmount formula for crossing thin null shells. Taking the prior metric function to be $-\lambda^2$ and the two mass increments to be $b^2\varepsilon^2 I/2$ reproduces the leading terms here at radius $b$. [Bonanno et al., equations (63)–(66)](https://arxiv.org/pdf/gr-qc/9411050#page=9) already obtain a product of flux integrals in an approximate scalar solution near a charged Cauchy horizon. [Hansen, Khokhlov and Novikov, §V.C](https://arxiv.org/pdf/gr-qc/0501015#page=18) evolve colliding scalar fluxes numerically in a charged interior. [Dafermos, §2, equations (17)–(29)](https://annals.math.princeton.edu/wp-content/uploads/annals-v158-n3-p03.pdf#page=11) gives the spherical mass and characteristic framework for the Einstein–Maxwell–scalar system. We use the kinetic normalisation of the angular action throughout.

The calculation here derives the coefficients and controls the error for smooth pulses of fixed initial width in the coupled angular theory, including their propagation over a conformal time of order $1/\lambda$. It uses a regular crossing in each member of a family with no background inner horizon. It establishes no singularity at fixed $\lambda$, no global stability statement and no collapse scenario. Can a single exterior supply the two fluxes while keeping the gap sufficiently close to the prescribed geometry? How much can the arrival times change before the two pulses miss the region of strongest amplification?
