# Can a neutral scalar and a Maxwell field support the radial clocks?

**D63 · 27 December 2026**

No such fields support the [clock metric](radial.md) on **any open interval of its quadratic radial region**. Their combined stress can have more symmetry than either field. We prove a curvature bound that allows for this possibility, then give a solution where the extra symmetry really occurs.

Use the matter action of [Gravity 22, version 2, §§1–2](https://github.com/andrew-scorchsoft/physics/blob/39593aa2714b3b529d42d4238fbc1f64c3855261/papers/gravity/gravity-22/manuscript.tex) in four dimensions, with one real scalar, one source-free Maxwell field and smooth $U,Z$ with $Z>0$.

$$
S=\frac1{16\pi G}\int \sqrt{-g}\left(R-\tfrac12(\nabla\phi)^2-U(\phi)-\tfrac14 Z(\phi)\mathcal F^2\right)d^4x.
$$

We take a spherically symmetric metric of signature $(-+++)$ and initially impose no symmetries on the fields. Gravity 22 studied planar AdS solutions. Its stability argument does not carry over to a spherical black hole.

## 1. A bound on the Ricci scalar

Choose radial null vectors $k,l$ with $k\cdot l=-1$ and an orthonormal angular pair $e_1,e_2$. Write $R_{kl}=\operatorname{Ric}(k,l)$ and similarly for other frame entries. Set $C=\sqrt{R_{kk}R_{ll}}$. Then

$$
\boxed{|R-2U(\phi)|\le 2C.}
$$

**Proof.** Use the normalised one-form $p=d\phi/\sqrt2$ and two-form $M=\sqrt{Z/2}\,\mathcal F$. Einstein's equation gives

$$
R_{ij}=p_i p_j+\tfrac12 U g_{ij}+M_{ih} M_j{}^h-\tfrac14 g_{ij} M_{hn}M^{hn}.
$$

Write $(p_k,p_l,p_A)=(a,b,w_A)$ and $(M_{kl},M_{12},M_{kA},M_{lA})=(m,n,u_A,v_A)$ with $A=1,2$. Thus

$$
R_{kk}=a^2+|u|^2,\quad R_{ll}=b^2+|v|^2,\quad R-2U=-2ab+|w|^2.
$$

The angular Ricci tensor has zero trace-free part. Hence $(ww^\top)^{\rm TF}=(uv^\top+vu^\top)^{\rm TF}$. In two dimensions their operator norms are $|w|^2/2$ and $|u||v|$, respectively (square the matrices). Therefore $|R-2U|\le 2(|ab|+|u||v|)\le 2C$.

**Application.** For the clock metric set $A=1-\alpha^2+d^2$. Both radial null Ricci components vanish, so $a=b=u=v=w=0$. This forces constant $\phi$ and constant $R=2U$. Instead the target has

$$
R_*=\frac{2}{r^2}\left[A-6dHr+6(Hr)^2\right].
$$

It varies on every open radial interval and is strictly positive, since the bracket is at least $1-\alpha^2-d^2/2$. This contradiction precedes any stability test. The particular actions constructed in Gravity 22 even satisfy $U\le-2$ in their units. In those units they require $|R-R_*|+2C\ge R_*+4$ pointwise.

## 2. When rotations must be inherited

Put $P=R_{11}=R_{22}$ and $G_0=R_{kl}$. Wherever

$$
P+G_0>C,
$$

the fields have $w=u=v=0$. The target has $P+G_0=(A-2dHr)/r^2>0$ throughout $0<r\le d/H$. The strict test thus survives sufficiently small changes of curvature on compact subintervals.

**Proof.** Identify each angular vector $y$ with $y_1-i y_2$, so $(y_2,-y_1)$ represents $iy$. The angular trace-free equation and the vanishing mixed Ricci entries give

$$
w^2=2uv,\qquad aw+(m+in)u=0,\qquad bw+(-m+in)v=0.
$$

With $\lambda=m^2+n^2$ we have $G_0=ab+\lambda/2-U/2$ and $P=(|w|^2+\lambda+U)/2$. If $w\ne0$, multiplying the mixed equations gives $2ab=-\lambda$. Thus $P+G_0=|ab|+|u||v|\le C$. If $w=0$ but either $u$ or $v$ is nonzero, the equations force $\lambda=0$ and $P+G_0=ab\le C$.

**A second sufficient condition.** Suppose $U$ has no interval of constancy, as for any nonconstant analytic potential. On an angular patch with $w\ne0$ the same multiplication gives $G_0=-U/2$. The left side is constant over the sphere, whereas $\phi$ takes an open interval of values on the patch. Hence $w=0$ everywhere. On each complete smooth sphere choose $k,l$ from the radial base. Then $|u|^2=R_{kk}-a^2$ and $|v|^2=R_{ll}-b^2$ are constant there. Each angular one-form must vanish somewhere by the hairy ball theorem, so both vanish everywhere.

In either case on an open region with $w=u=v=0$, write $\mathcal F=E\,\mathrm{vol}_2+B r^2\,\mathrm{vol}_{S^2}$ using the radial metric and unit sphere. The equations $d\mathcal F=d(Z{*}\mathcal F)=0$ give $E=Q/(Zr^2)$ and $B=Q_m/r^2$ for constants $Q,Q_m$. Thus the fields inherit rotations. We make no inference about time translations.

## 3. Equality can hide angular dependence

Take a region of the unit Einstein static universe with $0<\chi<\pi$ and

$$
ds^2=-dt^2+d\chi^2+\sin^2\chi\,d\Omega^2,\quad
\phi=2\chi,\quad\mathcal F=\sin\theta\,d\theta\wedge d\varphi,\quad
U=2,\quad Z=4\sin^4(\phi/2).
$$

On any compact subinterval of $0<\chi<\pi$ one can continue $Z$ smoothly and positively beyond the sampled field range. Both Maxwell equations hold directly and $\Box\phi=4\cot\chi=Z'(\phi)\mathcal F^2/4$. Since $Z B^2=4$, the three contributions to the orthonormal radial Ricci entry give $2+1-1=2$. Angular entries give $1+1=2$, and the time entry vanishes. These are exactly the curvatures of the product.

Choose a different polar origin on the three-sphere, away from both poles. Take complete small spheres around that origin inside the allowed region. Their rotations preserve the metric but change $\chi$, hence $\phi$ and the magnetic field. For $k,l=(\partial_t\pm e_r)/\sqrt2$ in this frame, $P+G_0=C=1$ and $|R-2U|=2C$. This shows why neither the strict inequality nor the potential hypothesis can simply be discarded when used alone. The example is local, with no black-hole or stability claim.

## 4. Finite beam and curvature errors

Let $s\in[0,L]$ be affine distance on a radial ray with $k=\partial_s$. For angular diameter distance $D$ with $D(0)=0$, $D'(0)=1$, no caustic and $D(L)=L-\epsilon>0$, the shear-free focusing equation gives $D''=-R_{kk}D/2$. Concavity gives $D(s)\ge s(1-\epsilon/L)$. Integrating twice and restricting to $J=[\delta,L-\delta]$, $0<2\delta<L$, gives

$$
I=\int_J R_{kk}\,ds\le\frac{2\epsilon L}{\delta(L-\delta)(L-\epsilon)}.
$$

Suppose the metric is $-F(s)dv^2+2dv\,ds+r(s)^2d\Omega^2$ near the ray. The other null direction $l=-\partial_v-(F/2)\partial_s$ gives $R_{ll}=F^2R_{kk}/4$ by direct substitution, even through a zero of $F$. Consequently $\int_J|R-2U|\le\|F\|_\infty I$. Also $|d\phi/ds|^2\le2R_{kk}$. Freeze $U$ at any point of $J$ and use Cauchy–Schwarz to obtain

$$
\inf_{c\in\mathbb R}\|R_*-c\|_{L^1(J)}
\le\|R-R_*\|_{L^1(J)}+\|F\|_\infty I+
2\sup|U'|\,|J|\sqrt{2|J|I}.
$$

Here $R_*$ is the prescribed target as a function of the same affine parameter. The suprema cover $J$ and the sampled field range. A fixed nonconstant target gives a positive left side. With both suprema bounded, one cannot send both errors to zero. A shrinking radial range could erase this gap. The test requires curvature information in addition to the beam measurement.

## Checks and scope

[scalar_check.py](scalar_check.py) checks the frame algebra and calculates the Ricci tensors from the two coordinate metrics using SymPy. No specialist review is recorded.

[Smolić, Theorem 1](https://arxiv.org/pdf/1501.04967#page=5) treats a real scalar and [Barjašić, Gulin and Smolić, Theorem II.1](https://arxiv.org/pdf/1705.00628#page=2) treat nonlinear electromagnetism. The issue here is cancellation between their stresses. [Kopiński and Natário, §§1, 3](https://arxiv.org/pdf/1702.04923) discuss electromagnetic fields in an Einstein universe and compensating matter streams. [Boonserm et al., §4](https://arxiv.org/pdf/1910.08008) allow a charged fluid in their Kiselev decomposition. Searches on 27 December 2026 covered symmetry inheritance, Rainich conditions, scalar and electromagnetic sources, Einstein static fields and Kiselev stress, including arXiv and targeted GitHub and Zenodo searches. We make no priority claim.

The argument uses a single real scalar and a Maxwell term quadratic in the field strength. Can a theory with several angular scalars support the clocks while keeping every physical perturbation under control?
