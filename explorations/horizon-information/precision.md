# A sharp finite-reach test for noisy radial clocks

**D64 · Companion to the [static inverse calculation](rigidity.md)**

A known upper limit on the redshift error and a lower envelope for the drift already bound how much an optical beam can focus. The bound is sharp when the distance between the two cuts in affine parameter is unknown. It controls accumulated focusing, not the curvature at a point.

## What is measured?

Use a static radial receiver, the affine gauge and independent freely receding emitters of the static calculation. Work in units $H=1$. Thus $x$ and the angular diameter distance $D$ below are multiplied by $H$, while $K=\dot z/(1+z)$ is divided by $H$. Assume $F>0$, $F(0)=1$, a positive beam away from its vertex, $D'(0)=1$, and radial null convergence $D''\le0$. Here $\dot z$ tracks the same emitter in reception time. The data may use a different emitter at each distance.

Specify an earlier cut $x_0$ and a later cut $x_1$ with $0<y=D(x_0)<Y=D(x_1)<1$. They are ordered along the line of sight. The affine coordinates of the cuts are **not** supplied. Treat $D$ as a distance label. On the whole interval $0<x\le x_1$ assume

$$
 K\ge(1-e)D,\qquad w(x_1)=1/(1+z(x_1))\ge(1-d)(1-Y),
 \qquad 0\le e,d<1 .
$$

For example, bounds $|D_{\rm obs}/D-1|\le a$, $|K/D_{\rm obs}-1|\le b$ imply $1-e=(1-a)(1-b)$ for $0\le a,b<1$. Bounds in $w$ and $D$ can also be propagated directly. If the absolute distance errors give $0<y\le y_+<Y_-\le Y<1$ and $w(x_1)\ge w_0$, replace $y,Y$ by $y_+,Y_-$ and use $w_0$ in place of $(1-d)(1-Y)$ below. This conservative substitution assumes consistency and the stated lower envelope at intervening distances. Two isolated drift samples alone do not give that envelope.

## Bound and sharpness

Write $a=1-e$, $W=(1-d)(1-Y)$. The best universal lower bound in the displayed model is

$$
\boxed{D'(x_0)>\frac{a(Y^2-y^2)}{1-W^2-a y^2}=:s_*.}
$$

In particular $1-D'(x_0)=\int_0^{x_0}(-D'')\,dx$ measures the accumulated loss of slope. For the interval substitution above, the fraction increases with $Y$ at fixed $W$, increases with $W$, and decreases with $y$ whenever $aY^2<1-W^2$.

The static geodesic identities give $F'=-2K$ and $F=w^2+2wv$ for recession speed $v=dx/dT>0$ at emission. Consequently $2\int_0^{x_1}K\,dx<1-W^2$. Concavity gives $s=D'(x_0)>0$, $D'\le1$ before $x_0$ and $D'\le s$ afterwards. Integrating $2DD'$ on the two intervals gives
$$
a[y^2+(Y^2-y^2)/s]\le 2\int_0^{x_1}K\,dx .
$$
This proves the claim without differentiating the data.

For any $s_*<s<1$, use $D=x$ up to near $y$, then reduce its slope smoothly and monotonically to $s$ over $[y-\eta,y]$. Continue with slope $s$, and take $x_0,x_1$ at distances $y,Y$. Set $K=aD$, $F=1-2\int_0^x K\,dt$, $w=(1-d)(1-D)$, with a smooth taper of $d$ to zero near the vertex if desired. In the limiting broken line the margin $F-w^2$ is positive at $D=y,Y$ and concave in $D$ between them. Before the break $1-aD^2>(1-D)^2$ for $0<D<1$. These strict margins persist through a sufficiently narrow smoothing. Choose an emitter at each cut with $E=(F+w^2)/(2w)$, so $v>0$ and both measured quantities hold. The metric with angular radius $r=D$ has a regular centre, the required radial optical equation and radial null convergence. If a receiver on a positive sphere is preferred, solve $r''=(D''/D)r$ with $r(0)>0$ sufficiently small and $r'(0)=1$. Positivity follows by continuous dependence away from the vertex and linearity near it. This proves sharpness over the specified local class, including relative two-sided bands of the same widths about $K=D,w=1-D$. No field model or full energy condition is imposed.

For $e=d=0$, $y=0.5,Y=0.95$ one obtains $s_*=0.87291$ to five decimal places. At $Y=0.999$ the same test gives $s_*=0.99734$. A nonzero drift error leaves a gap even as $Y$ approaches one. A narrow slope transition can make $-D''/D$ arbitrarily large locally. Recovering that pointwise quantity needs extra regularity.

[Checks](precision_check.py) compare the bound with smooth profiles and an independent linear programme on distances. The application uses a static receiver in a positive-lapse patch. It cannot be applied directly to the two-infalling-clock experiment or be used to assume a known radial metric in the physical wave reconstruction. For the cosmological inverse problem with different hypotheses see [Uzan, Clarkson and Ellis](https://arxiv.org/abs/0801.0068). It remains open here to derive a sharp analogue from finitely many noisy drift readings with a specified interpolation constraint.
