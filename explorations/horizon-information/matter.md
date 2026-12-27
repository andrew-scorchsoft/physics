# How long can magnetic matter keep the clocks running?

**D63 · 27 December 2026 · A sharp restriction and a construction**

In [R171](radial.md), two people falling inside a black hole can see the same radial clock readings and light signals as two people in an exponentially expanding universe. The original calculation inferred the required stresses from the metric. Here we specify the matter before choosing a black hole.

The result depends on what surrounds the hole. For the magnetic class below with no vacuum energy the chosen clocks can separate by a factor **less than three** during an exact match. Three is the sharp supremum. With enough positive vacuum energy, **one fixed theory** admits arbitrarily long finite experiments. We give a separate [perturbation test](perturbations.md). An alternative [angular scalar model](hedgehog.md) changes the matter assumptions in the flat case.

## Exactly what is bounded

Use $G=c=1$ and take $H^{-1}$ as the unit of length and time throughout. Thus $r$ here stands for $Hr_{\rm physical}$, $T$ for $HT_{\rm physical}$, and $\lambda=\Lambda/H^2$ for the vacuum contribution. Fix $H$ when comparing solutions. Write $b=d$, $0<\alpha<b$, $\alpha^2+b^2<1$, $A=1-\alpha^2+b^2$. On any sampled interval in the future trapped region $0<r<b-\alpha$ of the exact R171 geometry,

$$
f=\alpha^2-(b-r)^2,\quad
W=8\pi\rho=\frac{A}{r^2}-\frac{4b}{r}+3,\quad
P=8\pi p_\perp=\frac{2b}{r}-3,\quad p_r=-\rho .
$$

These stresses include the vacuum. On the prescribed freely falling worldlines $b-r=\alpha X e^T$ at fixed $X>0$. For one such clock define $N=\Delta T=\log[(b-r_f)/(b-r_i)]$. This also measures the logarithmic growth of separation of neighbouring clocks on the common slices. It does not measure how much information they exchange. The optical comparison uses a separate, minimally coupled test field. The nonlinear electromagnetic field that supports the hole has its own characteristic cones.

## Negative result and sharp boundary

Take a source-free magnetic monopole with classical flux $4\pi Q$, $Q>0$, so $x=|\mathbf B|=Q/r^2$. On the branch connected smoothly to vacuum impose

$$
W(x)=\lambda+h(x),\quad h(0)=h'(0)=0,\quad
v=h'>0,\qquad 0<\kappa=\frac{xv'}v\le1\quad (x>0).
$$

The units of the field are fixed once. For parity-even nonlinear electrodynamics $P=xv-W$ by metric variation, or stress conservation. The positivity tests on $v,\kappa$ are the kinetic and angular propagation tests in the magnetic sector. We give a completion controlling both polarisations below. In particular

$$
P+\lambda=xv-h=\int_0^x t v'(t)\,dt>0.
$$

This already follows from strict convexity, without the upper speed bound. It gives the following limits.

* If $\lambda<1$, then $r_i<2b/(3-\lambda)$, whence
  $N<\log[(3-\lambda)/(1-\lambda)]$. In particular $N<\log 3$ for the flat end. The obstruction persists if only the observed strip must be exact. For any source obeying the **total strong energy condition** on this strip, $P\ge0$ gives the same flat bound, since $\rho+p_r=0$.
* For each **fixed** law there is a stronger bound. On a matched open interval $\kappa=br/(A-2br)\le1$ by differentiating $W$ with respect to $x$. Hence $3br\le A$, so $xv=(W+P)=(A-2br)/r^2\ge b/r>1$. There is a unique $x_1>0$ with $x_1 v(x_1)=1$ by strict increase from zero to infinity. Set $\Delta=1-h(x_1)>0$. Then $P+\lambda>\Delta$, since $xv-h$ increases strictly. In particular
  $N<\log[(3-\lambda+\Delta)/(1-\lambda+\Delta)]$ whenever $\lambda<1+\Delta$. Every individual flat law has a strict gap below $\log 3$. Even at $\lambda=1$, no one fixed law works for unbounded $N$.
* For $\lambda>1$ we construct a single smooth magnetic law for every fixed $\lambda$, with a family of long experiments. The boundary value one is an infimum over theories, excluded for a single fixed theory.

No regularity of the exterior lapse beyond the branch hypothesis enters this obstruction.

**Other clocks.** In a region with $P\ge0$ any timelike path has duration at most

$$
\int_0^{\min(2b/3,b-\alpha)}\frac{dr}{\sqrt{(b-r)^2-\alpha^2}}
=\operatorname{arcosh}(b/\alpha)-\operatorname{arcosh}\max(1,b/(3\alpha))
\le\operatorname{arcosh}3 .
$$

The last expression increases up to $b/\alpha=3$ and decreases thereafter. The first inequality uses decreasing $r$ even for nonradial observers. More generally, drop the exact lapse. On a spherical trapped region along a radial timelike geodesic let $K$ be the radial stretching curvature (one in the exact patch). The warped product identity $R_{uu}=-K-2\ddot r/r$ gives $\ddot r\le-r/2$ if $K\ge1$ and $R_{uu}\ge0$. Since $\dot r<0$, the angle $\arctan(-\sqrt2\dot r/r)$ advances at least $1/\sqrt2$ per unit proper time. This limits even that less specific comparison to less than $\pi/\sqrt2$.

## A smooth extension lemma

Prescribe the high-field part $h_*$ on $x\ge x_0>0$, extending slightly to the left, with $v_*>0$, $0<\kappa_*<1$. The following strict inequalities suffice to attach a Maxwell weak-field law with $h(0)=0$,

$$
\frac12 < \frac{h_*(x_0)}{x_0v_*(x_0)} < 1 .
$$

Choose a smooth $\beta$ equal to one near zero and $\kappa_*$ near $x_0$, with a constant value $t\in(0,1)$ in between. Use flat-ended convex blends confined to two small end intervals. Set

$$
v(x)=v_*(x_0)\exp\left(-\int_x^{x_0}\beta(z)\frac{dz}{z}\right),\qquad
h(x)=\int_0^x v(z)\,dz .
$$

Then $\kappa=\beta$. As the end intervals shrink, $h(x_0)/(x_0v_*(x_0))\to1/(1+t)$ by dominated convergence. Pick two values of $t$ that bracket the desired ratio, then fix the widths small enough and apply continuity in $t$. This matches the value and all derivatives. Near zero $v=kx$ for some fixed $k>0$. Everywhere $v(x)/x$ is non-increasing, so $2h\ge xv$ and the field satisfies the dominant energy condition. Adding nonnegative vacuum energy preserves it.

**Sharp flat examples.** Fix $b=1/2$, $Q=1$, $0<\alpha\le b/3$. Match to a radius $R<2b/3$ just below the limit using $x_0=1/R^2$, $h_*=Ax-4b\sqrt{x}+3$. The ratio approaches one from below as $R\uparrow2b/3$, by $P=2b/R-3>0$. The speed test follows from $3bR<A$. Use the lemma with $\lambda=0$. On the extension $q=r^2W$ decreases strictly since $q'=-2rP<0$. It starts at $A>1$ at the centre and tends to zero with a Maxwell tail. Thus $(rf)'=1-q$ changes sign exactly once, $rf$ starts at zero from below and goes to infinity, giving one simple black-hole horizon outside the match and a finite asymptotically flat mass. We set the central integration constant to zero. Taking endpoints towards $R$ and zero realises the supremum $\log 3$. Taking $\alpha=b/3$ and constant static coordinate $t$ in the trapped region also approaches $\operatorname{arcosh}3$. The flat laws may vary as the cutoff changes.

## One law for arbitrarily long experiments

Given $\lambda>1$, pick $0<j^2<\min(1/2,1/(2\lambda-1))$, $j>0$, and prescribe

$$
h_*=(1+j^2)x-4j\sqrt{x}+3-\lambda .
$$

At $x=1/j^2$ the quantities $xv-h_*$ and $2h_*-xv$ are $\lambda-1$ and $1/j^2+1-2\lambda$, both positive. There $\kappa=j^2/(1-j^2)<1$, and it decreases at higher field. Choose $x_0$ slightly below $1/j^2$ and apply the lemma **once**. Now vary only the classical magnetic charge

$$
Q=1-\alpha^2,\qquad b=j\sqrt Q .
$$

The monopole solves the electromagnetic equations by closure of the area form and of its constitutive dual (a radial two-form). With vanishing central mass constant, integration of $(rf)'=1-r^2W$ gives

$$
f=1-(1+j^2)Q+2j\sqrt Q\,r-r^2=\alpha^2-(b-r)^2
\qquad (r\le\sqrt{Q/x_0}).
$$

For small enough $\alpha>0$, both simple horizons $r_h=b-\alpha$ and $r_c=b+\alpha$ lie in this interval. Beyond $r_c$, $P<0$ and decreases as $r$ increases. Thus $q$ increases from $q(r_c)>1$, keeping $rf$ negative. The far end has the Maxwell plus positive vacuum form. Across the future cosmological horizon the expanding branch reaches spacelike future infinity. Across the future black-hole horizon every causal path heads to smaller $r$ and the spacelike singularity. With respect to that expanding end this is a black hole. The patch has a static region between the two horizons. There is no static infinity at which to normalise $t$.

The R171 argument puts any compact radial experiment inside by taking $\alpha$ small. Indeed one can keep it in $0<b-r<\delta$ for any fixed $\delta>0$ with room to spare, and impose any fixed lower bound on $(b-r)/\alpha$ by translating $X$ first. This observation matters for the [interior estimate](perturbations.md). Each individual falling clock still has a finite lifetime. No flux quantisation or realistic formation process is assumed.

## What action do these magnetic laws define?

We use the standard [self-dual completion of Russo and Townsend](https://arxiv.org/abs/2407.02577), §§1, 4. This step matters. Controlling a purely magnetic background in a theory of a single invariant need not give causality for general fields. Use the field invariants $F=(\mathbf B^2-\mathbf E^2)/2$ and $G=\mathbf E\cdot\mathbf B$ and the action density $(R-2\lambda)/(16\pi)-\mathcal L(F,G)$ with metric volume measure. Set

$$
g(\sigma)=h(\sqrt{2\sigma})/k,\quad
\nu=g'=\frac{v(x)}{kx},\quad x=\sqrt{2\sigma} .
$$

Thus $0<\nu\le1$, $g''\le0$, $g'+2\sigma g''=\nu\kappa>0$ and $g=\sigma$ near zero. Put $U,V=(\sqrt{F^2+G^2}\pm F)/2$ in that order. On the physical branch define

$$
V=(\sigma-U)g'(\sigma)^2,\quad \sigma\ge U,\qquad
\mathcal L=\frac{k}{8\pi}\left[g(\sigma)-\frac{2V}{g'(\sigma)}\right].
$$

The derivative of the right hand side of the implicit equation is at least $\nu^2\kappa>0$. There is a unique finite solution for $0\le V<\lim_{\sigma\to\infty}\sigma\nu^2$, a **finite** upper electric invariant here. Near zero the Maxwell expression removes the square-root ambiguity. This prescription is smooth, generally not analytic. It allows every finite magnetic field. At $G=0,F>0$ differentiation gives

$$
8\pi\mathcal L=h,\quad 8\pi\mathcal L_F=k\nu,\quad
1+2F\mathcal L_{FF}/\mathcal L_F=\kappa,\quad
1-2F\mathcal L_{GG}/\mathcal L_F=\nu^{-2}.
$$

For a direct local check, Legendre transform with displacement normalised by $k/(8\pi)$. With magnetic direction last, the Hessian of the similarly normalised energy in the displacement and magnetic variables has blocks $\mathrm{diag}(1/\nu,1/\nu,\nu)$ and $\mathrm{diag}(\nu,\nu,\nu\kappa)$ with zero mixed block. This follows by inverting the electric response in the parallel and transverse directions. Both blocks are positive, including inside the hole in a local orthonormal frame. They symmetrise the Maxwell curl equations (the constant block curl matrices are symmetric). Positivity persists locally. Harmonic reduction of Einstein's equations adds the usual wave blocks, with metric first derivatives appearing only algebraically in the matter equations after reduction. This is a local hyperbolicity test with constraints imposed. No uniform bound down to the singularity follows. At angle $\theta$ to the field the two squared speeds are $\cos^2\theta+c\sin^2\theta$ for $c=\nu^2,\kappa$, by the transverse plane wave equations.

For a concrete law take $j=1/2$, $x_0=25/9$ and fix the vacuum by the extension instead of prescribing it. Use $W=5x/4-2\sqrt x+3$ above $x_0$, with $\beta=1$ up to 2 and a smooth blend to the target $\kappa$ between 2 and $x_0$. Integrate $v$ and then $W$ backwards. Since $v$ is increasing,
$\lambda=W(0)>W(x_0)-x_0v(x_0)=3-\sqrt{x_0}>1$.
[The check](matter_check.py) uses this choice.

## Precedent, possible use and limits

[Halilsoy, Gurtug and Mazharimousavi](https://arxiv.org/abs/1212.2159), §II.A (21)–(24), already have this local lapse and stress in an electric model. Set their $m=0$, $2k=-A$, $a=b$, $\Lambda=3$ in our units. Our constant 3 in the strong-field expression need not be the actual vacuum term. [Russo and Townsend](https://arxiv.org/abs/2404.09994) give the energy conditions for causal electrodynamics. [De Felice and Tsujikawa](https://arxiv.org/abs/2410.00314) analyse magnetic angular propagation through the interior. We use these ideas to ask how much radial clock data one fixed theory can reproduce. For inverse problems this separates a local fit from an extension to a physical vacuum.

The model makes no prediction for observed black holes. In particular the long-lived member has an exterior cosmological horizon and requires tuning of charge and mass. Even a correct perturbative calculation would leave the existence of suitable collapsing initial data open.
