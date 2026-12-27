# When do redshift and distance force the radial geometry?

The [interior example](radial.md) has a static exterior region in which a geodesic observer can watch a source fall towards a black hole. Here is a partial converse for ideal data from a static observer. It describes a different experiment from that with both clocks inside.

## A static inverse problem

Take a spherical static patch on one side of an observer, with metric

$$
ds^2=-F(x)du^2+\frac{dx^2}{F(x)}+r(x)^2d\Omega^2,\quad F(0)=1,\quad F>0,\quad r>0.
$$

The observer is static at zero, so $u$ measures proper time there. The coordinate $x$ increases from observer towards sources. Any regular static radial metric admits this gauge locally by integrating the product of lapse and proper radial distance. At unit received frequency, $x$ is radial null affine distance. Let $D(x)$ be the direct angular diameter distance. Assume the radial null convergence condition and no intervening caustic. Then $D''\le0$, $D(0)=0$, $D'(0)=1$ and $D''/D=r''/r$ away from the vertex, by the Jacobi equation in the [construction](radial.md).

At each $0<x<x_m$ suppose we have a signal from a receding radial geodesic, with redshift $z>0$ and drift $\dot z$ at reception, measured along **that emitter's** sequence of signals. We allow different energies at different distances. Suppose the data obey the flat de Sitter laws for a common $H>0$,

$$
\dot z=H z,\qquad HD=\frac{z}{1+z}.
$$

If the redshift tends to infinity as $x\to x_m$, these data force

$$
D=x,\qquad x_m=1/H,\qquad F=1-H^2x^2,\qquad r=b+s x,\qquad E=1
$$

on the observed interval. They do not fix the angular radius intercept and slope. For the black-hole example $b>0$ and $s=-\alpha$. At a regular de Sitter centre the limiting radius vanishes and $s=1$.

**Proof.** With $T$ the emitter's proper time, an emitter of specific energy $E$ has $v=dx/dT=\sqrt{E^2-F}>0$. Inward travel time adds $\int_0^x ds/F(s)$ to the emission coordinate time. Hence $w=1/(1+z)=E-v$, $K=\dot z/(1+z)=-dw/dT=-F'/2$. This derivative uses a single freely falling emitter at a time. No assumption about a spatial gradient of emitter energies enters.

Set $y=HD=1-w$. Then $F'=-2H^2D$, and the following deficit is nonnegative and non-decreasing.

$$
Q=1-F-y^2=2H^2\int_0^x D(t)(1-D'(t))\,dt\ge0.
$$

The integral follows by differentiation and $D'\le1$. When $y\to1$, $0\le Q\le1-y^2\to0$. Thus $Q$ vanishes everywhere. This gives $D'=1$, then $F$ as claimed, and $r''=0$. The identity $F=2Ew-w^2$ gives $Q=2(1-y)(1-E)$, so $E=1$. If all the emitters have $E\ge1$ this proof already forces the same local form on any finite interval starting at the observer, without the infinite-redshift assumption.

**Finite reach.** Suppose the same exact laws hold to $x_*$, with $y_*=HD(x_*)<1$. For any earlier $x$ with $y<y_*$,

$$
0\le1-D'(x)\le\frac{1-y_*^2}{y_*^2-y^2}.
$$

Indeed $1-D'$ is non-decreasing and $2H^2\int_x^{x_*}D\,dt\ge y_*^2-y^2$ since $D'\le1$. Apply the previous integral bound at $x_*$. This estimate uses exact data to a finite redshift. No noisy reconstruction is claimed.

## A wave obstruction independent of the beam measurement

Take $B=1-H^2x^2$ throughout the static interval with $r(0)=b>0$ and $r$ smooth, positive and regular through $1/H$. Write $U=(Br')'/r$ for the reduced minimally coupled scalar coefficient before multiplication by $B$. Direct differentiation gives

$$
[B(xr'-r)]'=xr(U+2H^2),\qquad
\int_0^{1/H}xr(U+2H^2)\,dx=b.
$$

The right boundary term vanishes and the left one is $-b$. Consequently $U$ cannot equal the de Sitter coefficient $-2H^2$ everywhere, even if the beam requirement or the sign of $r'$ is dropped. This compares local differential operators. Inferring their coefficients from actual signals is a separate inverse problem.

## Context

[Uzan, Clarkson and Ellis](https://arxiv.org/abs/0801.0068) combine distance and redshift drift in cosmological reconstruction. [Serbenta and Korzyński](https://arxiv.org/abs/2111.02880) treat relativistic optics in static spherical geometries. Here the static data are one-directional and idealised, and the converse uses null convergence. One sightline cannot establish full spatial homogeneity.

