# A pole-free disc and two noisy shear experiments

**Status.** Written argument for review, conditional on the massless homogeneous shear equation and the geometric hypotheses of [Gravity 12, Sections 5–7](../../papers/gravity/gravity-12/). We use its boundary coefficients and contact convention. No assumption of radial analyticity, linear stability or common action enters the argument.

## What the guarantee means

Let $H=h^{-2}$ be the unknown horizon area density. Suppose $H\le M$ and $q_h\le K_q$ with known $g=C(h)>0$. The default choice is $M=(C_0/3)^{2/3}$. Define

$$
D=3K_q H/g,\qquad D_0=3K_q M/g,\qquad \rho=1/D_0 .
$$

The zero-momentum retarded shear response $3B(\omega)$ has no pole in $|\omega|\le\rho$, including on its continuation below the real axis. The statement concerns this channel and this disc only. A bound on the modulus of a pole is not a bound on its damping rate.

Pick $s>1$ and put $\Omega=\rho/s$. In this note $s$ is a frequency ratio, unrelated to the work setting in Gravity 12. Each experiment uses $n$ readings at positive scales $\Omega x_j$ for $0\le j<n$. Set $e_0=2$ and $e_j=1$ for $j>0$. Let $\delta$ bound the absolute error of each real number $y_j$ below. Errors can be correlated and adversarial. The scales are exact. The estimator is $\widehat H=\sum_j w_j y_j$. In both cases

$$
|\widehat H-H|\le b H + L \delta/\Omega .
$$

Here $U_k$ denotes the Chebyshev polynomial of the second kind. Use either of the following designs.

**Real tones.** Take $n\ge1$, $m=2n-1$ and

$$
x_j=\cos(j\pi/m),\quad y_j=3\,\mathrm{Im}\,B(\Omega x_j),
\quad w_j=\frac{2(-1)^{n-1+j}}{\Omega e_j m x_j^2},
\qquad b=\frac{8}{(s^2-1)U_{m-1}(s)},\quad L=m .
$$

**Laplace probes.** Take $n=m\ge2$ and

$$
x_j=\cos^2(j\pi/(2m)),\quad y_j=-3 B(i\Omega x_j),
\quad w_j=\frac{2(-1)^{m-1+j}}{\Omega e_j x_j},
\qquad b=\frac{8m}{(s-1)U_{m-1}(2s-1)},\quad L=\frac{4m^2-1}{3}.
$$

Use the pressure-subtracted response with $B(0)=0$. A real multiple of $\omega^2$ contributes nothing to either estimate. These scales need freely selectable tones or Laplace values. They are not restricted to a thermal Matsubara grid.

Write $c=L\delta/\Omega$. Intersect $0<H\le M$ with $H\ge(\widehat H-c)/(1+b)$ and, when $b<1$, $H\le(\widehat H+c)/(1-b)$. The original absolute error bound with $b M$ in place of $bH$ is also available for any $b$. An empty intersection rules out the joint assumptions on data and geometry.

At fixed $s$ the identity $U_{m-1}(\cosh t)=\sinh(mt)/\sinh t$ gives exponential decay in the sample count up to a polynomial factor. Put $\epsilon=\delta/(\rho M)$. For example, choose the next admissible $m$ above $\log(1/\epsilon)/t$, with $t=\operatorname{arcosh}(s)$ for real tones and $t=\operatorname{arcosh}(2s-1)$ for Laplace probes. As $\epsilon\downarrow0$ the absolute errors divided by $M$ are respectively

$$
O\big(\epsilon\log(1/\epsilon)\big),\qquad
O\big(\epsilon\log^2(1/\epsilon)\big).
$$

These upper bounds alone do not establish optimality. See [the real-frequency obstruction](LOWER.md) and [the Laplace obstruction](IMAGINARY.md) for the matching lower bounds in the G12 example class. There is no guarantee of an advantage at every finite noise level. The smallest scale tends to zero as $1/n$ for the tones and $1/n^2$ for the Laplace probes. Acquisition time and cost are unbounded in this limit.

## 1. A common disc of analyticity

Write $r=b(z)/h$, $\mathcal A=b(z)^{-2}=H/r^2$, with $z$ the inward optical distance. Here $b(z)$ denotes the radial coordinate, distinct from the bias fraction. By [Gravity 12, Section 7](../../papers/gravity/gravity-12/limits.tex),

$$
\frac{dz}{dr}\le \frac{D}{1-r^3}.
$$

Indeed $f(b)=\int_b^h x^2 C(x)/q(x)\,dx$, $db/dz=qf$, $1\le q\le K_q$ and $C\ge g$. Evaluating at $b=0$ with $C\le C_0$ and $q\ge1$ throughout the interval gives $1\le C_0 h^3/3$.

For positive real $\kappa$ let $a$ be the radial admittance of the decaying wave at $\omega=i\kappa$. It obeys $a'=\kappa(a^2/\mathcal A-\mathcal A)$ and $a(\infty)=H$. Set $u=(a-H)/H$. Integrate towards the boundary to obtain the following map, which also makes sense for complex $\kappa$.

$$
(\mathcal T_\kappa u)(r)=\kappa\int_r^1
   [t^{-2}-t^2-2t^2 u(t)-t^2u(t)^2]\frac{dz}{dt}\,dt .
$$

Work with continuous functions on $0<r<1$ in the complete norm $\|u\|=\sup_r r|u(r)|/(1-r)$. For $|\kappa| D\le1$ the ball $\|u\|\le4$ is invariant. To see this, write $S=1+t+t^2$. After the geometric bound the absolute integrand, including $|\kappa|$, is bounded by

$$
\frac{1+t+17t^2-7t^3}{t^2 S}\le \frac4{t^2},
\qquad
4S-(1+t+17t^2-7t^3)=(1-t)(3+6t-7t^2).
$$

The last quadratic is $2+(1-t)(7t+1)$. Integration gives the required $4(1-r)/r$. For two functions in the ball the difference of the integrands is bounded by

$$
\|u-v\|\,\frac{1}{t^2}\frac{t^2(8-6t)}{S}
\le \frac{25}{27}\frac{\|u-v\|}{t^2}.
$$

Indeed $S-t^2(8-6t)=(5/9-t/3)+(1+6t)(t-2/3)^2\ge2/9$ and $S\le3$.
Thus iteration from zero converges uniformly in norm on $|\kappa|D\le1$. Each iterate is polynomial in $\kappa$. The limit is analytic inside and continuous on the closed disc. For positive real $\kappa$ it gives the physical solution. In fact the variational comparison in Gravity 12 gives $H\le a\le\mathcal A$, so the integrated equation yields

$$
0\le u\le\kappa I/H,\qquad
I=\int_z^\infty(\mathcal A-H^2/\mathcal A)\,dz'
\le\frac{4HD}{3}\frac{1-r}{r}.
$$

The last estimate uses $(1-t^4)/(1-t^3)\le4/3$. This solution belongs to the contraction ball.

Next take the boundary limit. The expansion $b(z)=z+O(z^3)$ ensures $\ell=\lim_{z\downarrow0}(I-1/z)$ exists. Using the definition of the admittance and the shear boundary expansion in [Section 5](../../papers/gravity/gravity-12/spectrum.tex) gives

$$
Y(\kappa)=\lim_{z\downarrow0}(a-\kappa/z)
=-3B(i\kappa)/\kappa
=H+\ell\kappa+E(\kappa),\qquad
E=-\kappa H\int_0^\infty r^2(2u+u^2)\,dz .
$$

The integral on the right converges uniformly on the disc. It provides an analytic continuation by equality on the positive real axis. In particular $E(0)=0$ and $E$ has real Taylor coefficients. No uniform bound on $\ell$ is needed. The norm bound gives

$$
|E|\le |\kappa|D H\int_0^1\frac{8r+16(1-r)}{1+r+r^2}\,dr\le8H.
$$

Here the separate integrals of $r/(1+r+r^2)$ and $(1-r)/(1+r+r^2)$ are less than $1/4$ and $3/8$ respectively, as evaluated in Section 7. This proves the common disc estimate. At the edge of the disc continuity and boundedness exclude poles. Equivalently the original Jost representation is meromorphic locally there, since $\rho\le g h^2/3<g h^2/2$ by Section 5.

## 2. Interpolation, bias and noise

These differentiation rules use classical interpolation. In particular the real rule is the Riesz formula applied to an odd polynomial $p(\sin\theta)$ at $\theta=0$, combining repeated and opposite samples. See [Chu, equation (1)](https://www.imar.ro/journals/Mathematical_Reports/Pdfs/2023/2/3.pdf). [Rivlin](https://doi.org/10.1137/0712053) studies node choice for stable numerical differentiation. The point here is that the radial geometry supplies a common analytic disc and a bound to use with these rules.

For real $\omega$ use $3B(\omega)=i\omega Y(-i\omega)$. The quantity $3\,\mathrm{Im}\,B(\omega)/\omega$ is the even part of $Y$ at $-i\omega$. Thus at $\omega=\Omega x$ it equals $H$ plus a function of $v=x^2$, analytic in $|v|<s^2$, continuous on the closure and bounded in modulus after subtracting $H$ by $8H$. At imaginary frequency the corresponding quantity $-3B(i\Omega x)/(\Omega x)$ is $H+\ell\Omega x$ plus a function of $v=x$ with bound $8H$ on $|v|\le s$.

In either case interpolate the divided data $y_j/(\Omega x_j)$ by a polynomial of degree at most $n-1$ at the positive nodes $v_j$ and evaluate at zero. This preserves $H$ and removes the Laplace linear term from the value at zero since $n\ge2$ there. For the remaining analytic function $F$ the interpolation error is

$$
\frac{1}{2\pi i}\oint_{|v|=R}
       \frac{F(v)}v\frac{P(0)}{P(v)}\,dv,\qquad
P(v)=\prod_{j=0}^{n-1}(v-v_j)
$$

with $R=s^2$ or $s$ respectively. The residue at zero gives the true value and the others subtract the interpolant. Take the limit from smaller circles if needed. Since the nodes are positive, $|P(v)|\ge P(R)$ on the circle. Hence the bias is at most $8H |P(0)|/P(R)$.

Up to nonzero constant factors the nodal polynomials are

$$
P_{\rm real}(v)=(v-1)U_{m-1}(\sqrt v),\qquad
P_{\rm Laplace}(v)=(v-1)U_{m-1}(2v-1).
$$

The first expression is polynomial because $m$ is odd. These formulas follow from $U_{m-1}(\cos\theta)=\sin(m\theta)/\sin\theta$. They give the two displayed bias factors. Substitution into $w_j=-P(0)/(\Omega x_j v_j P'(v_j))$ gives the weights above.

For real data, apply this exact differentiation rule to $T_m(x)=\cos(m\arccos x)$ in place of $3\,\mathrm{Im}\,B(\Omega x)$. Its quotient by $x$ is polynomial of degree $n-1$ in $x^2$. The alternating values $(-1)^j$ align with the signs of the weights up to a global sign. Consequently $\Omega\sum|w_j|=|T_m'(0)|=m$. For Laplace data the formula gives $\Omega\sum|w_j|=2\sum_{k=1}^{m-1}\csc^2(k\pi/(2m))+1=(4m^2-1)/3$. To see the sum identity, logarithmically differentiate the product for $\sin(2mt)$ over shifted sines twice and subtract the $k=0$ term at $t\to0$. This yields the sum $(4m^2-1)/3$ over $1\le k<2m$. Pairing terms gives the displayed norm. Each noise factor is attained for this linear estimator by choosing errors equal to $\delta$ times the weight signs.
