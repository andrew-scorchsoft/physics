# Direct integration of the two endpoint profiles

D58 · NUMERICAL · 27 December 2026

The [signed mass](PROFILE.md#1-fixed-step-variables-and-the-limiting-squared-mass) is about **5.325**. The inner product with the visit alone is about **1.171** in the same measure. The visit has squared norm one, so the squared normalised inner product is about **0.258**. This check uses real space for the count change and the propagation after it. The estimates have no certified error bars.

## Integrating out the boost

Write $s=Y^2$, $t=\lambda_* u$, $c=\pi/24$ and define

$$
 H(l)=\int_l^\infty (z-l)k'(cz^2)\,dz,\qquad
 U(h)=\int_0^h r(\sqrt x)\,dx.
$$

In the integral defining $Q(b)$ in [PROFILE (2)](PROFILE.md), take a null rotation preserving the plus coordinate and setting $b_\perp=0$. With $j=a^+/b^+$, $x=a^2$ and $y=|a_\perp|^2$, the measure after angular integration is $\pi\,dj\,dx\,dy/(2j)$. As
$(a+b)^2=(1+j)b^2+(1+j)x/j+y/j$, integrating $x,y$ gives

$$
 Q(b)=\frac\pi2\int_0^\infty \frac{j}{1+j}
       e^{-tjb^+/\sqrt s} H((1+j)b^2)\,dj.
$$

For the propagation term put $v=b^+/\sqrt s$, $x=b^2/v$ and $h=(Y-b)^2$. The measure becomes $(\pi/2)v\,dv\,dx\,dh$, with $0<v<1$, $0<x<s$ and $0<h<(1-v)(s-x)$. Use $w=vj$ here and $w=j$ in the direct term. This gives

$$
 \chi_\infty=e^{-t}\left[V(s)+\int_0^\infty e^{-tw}
                   \{D(w,s)+P(w,s)\}\,dw\right],
 \quad V(s)=r(\sqrt s),
$$

$$
 \begin{aligned}
 D(w,s)&=\frac\pi2\frac{w}{1+w}H((1+w)s),\\
 P(w,s)&=\frac{\pi^2}{4}\int_0^1\frac{w\,dv}{(v+w)^2}
   \int_0^{(v+w)s}H(y)
     U\left((1-v)\left(s-\frac{y}{v+w}\right)\right)dy .
 \end{aligned}
$$

For a finite quadrature sum in $w$, integrate $t$ exactly. Each product of two terms gets the factor $(2+w+w')^{-2}$, with $w=0$ on a visit. The remaining measure is $2\pi\,ds/\lambda_*^2$. The script prints the six entries of the resulting symmetric matrix in the order $VV,VD,VP,DD,DP,PP$. The sum over the whole matrix gives $m$, and the sum over the visit row gives the inner product.

## Numerical checks and limits

Run [direct_mass.py](direct_mass.py) with Python 3, NumPy and SciPy. The optional flag `--fine` increases the cutoffs and quadrature orders. The calculation uses $\lambda_*=1.259323972$.

* The upper lip of the [mean transform](../smearing-limit/MEAN.md#2-a-stability-check-for-these-exact-numbers) uses the [Bessel connection formulas](https://dlmf.nist.gov/10.27.E9) (10.27.9–10), giving $K_1(iz)=-(\pi/2)(J_1(z)-iY_1(z))$ for $z>0$, truncating the proper time integral at 5. The Bessel integrals for $V$ and $U$ use the spectral density $w_0$ of [MEAN (1)](../smearing-limit/MEAN.md#3-how-fast-the-regular-part-falls) on $10^{-5}<p<625$. For $U(h)$ the integrand is $w_0(p)[J_0(\sqrt{ph})-1]/(2\pi)$. The residual of $\int w_0=-1/\kappa$ is about $-6.6\times10^{-6}$ in both runs.
* Cubic splines interpolate $V,U$ as functions of proper time and $H$ as a function of its argument. For $H$ the script uses $-k(cl^2)/(2c)-l\int_l^\infty k'(cz^2)dz$, with the remaining Gaussian moments given by incomplete gamma recurrence. It cuts the inner integral of $P$ at $y=18$ when its upper limit is larger.
* Gauss–Legendre nodes cover $\log w$ from $-A$ to $A$, and $\log\sqrt s$ from $-A$ to zero followed by unit panels in $\sqrt s$. Here $A=14$ or $18$. For $v=(1-\cos\theta)/2$ the script integrates in $\theta$. The two runs use 48 and 88 angular nodes, and 24 and 36 nodes in $y$.

| Run | Maximum $\sqrt s$ | Visit square | Signed square | Inner product |
|---|---:|---:|---:|---:|
| Standard | 8 | 0.991010 | 5.295023 | 1.156319 |
| Standard | 16 | 0.998885 | 5.321361 | 1.169306 |
| Standard | 24 | 0.999807 | 5.324301 | 1.170778 |
| Fine | 24 | 0.999808 | 5.324318 | 1.170776 |
| Fine | 32 | 0.999957 | 5.324817 | 1.171016 |
| Fine | 48 | 0.999997 | 5.324948 | 1.171080 |

At the last cutoff the direct square is about $3.89144$ and the propagated square about $0.33086$. Their cross term enters twice, each time about $-0.11976$. Ignoring the count change would therefore lose most of the mass. This numerical comparison does not bound the finite-density error of the crossing.
