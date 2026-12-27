# Can clocks inside a black hole imitate an expanding universe?

**D60 · Main construction · 27 December 2026**

**Yes, along one radial line, for any prescribed finite interval.** Below is a family of black holes in four-dimensional Einstein gravity. Pick a finite set of comoving clocks in exponentially expanding space, a time window and direct radial light signals between them. We can place a copy of the entire experiment strictly inside a black hole. The proper times, redshifts, radial radar delays and direct infinitesimal angular diameter distances agree. In the black hole, the spheres of symmetry shrink throughout the experiment.

The order of the quantifiers matters. We choose the spacetime to fit the finite experiment. No single clock in this construction experiences infinite proper time after falling through the horizon. A sideways measurement or a wave equation can distinguish the models. Neither spacetime in this comparison evaporates.

## Assumptions and failure tests

Use $G=c=1$, signature $(-+++)$ and four spacetime dimensions. Compare de Sitter expansion at fixed $H>0$ with an asymptotically flat black hole whose stress tensor is defined by Einstein's equations at zero cosmological constant. We allow anisotropic matter with radial tension. Require the dominant energy condition, a regular future horizon, a genuine black-hole region relative to the chosen asymptotic end and a smooth exterior without a thin shell. Failure of any of these tests would defeat this example.

Matching a two-dimensional metric alone would leave open whether the source trajectories are geodesics, whether actual light travel times and beam areas agree, and whether any of the experiment occurs **inside** the horizon. We check those separately.

## 1. A black hole with a prescribed radial geometry

Choose dimensionless $0<\alpha<d$, $\alpha^2+d^2<1$, set $b=d/H$ and take for $0<r\le b$

$$
ds^2=-f(r)\,dt^2+\frac{dr^2}{f(r)}+r^2d\Omega^2,\qquad
f=\alpha^2-H^2(b-r)^2.
$$

There is a simple future black-hole horizon at $r_h=b-\alpha/H$ with $f'(r_h)=2\alpha H$. Use the ingoing chart $v=t+\int dr/f$ through the zero. The singularity at $r=0$ is outside the regular manifold. We do not propose a nonsingular core or a dynamical formation scenario.

**Matter check.** Write $q=1-f-rf'=2m'(r)$ with $2m=r(1-f)$. Einstein's equations give

$$
8\pi\rho=q/r^2,\qquad p_r=-\rho,\qquad 8\pi p_\perp=-q'/(2r).
$$

The mixed stress tensor in the radial Lorentzian plane is $-\rho$ times the identity. The formula therefore remains valid in an orthonormal frame at and inside the horizon, despite the change in the role of the static coordinate. The dominant energy condition reduces to $2q\ge|rq'|$. With $z=Hr$, $A=1-\alpha^2+d^2$,

$$
q=A-4dz+3z^2,\qquad
2q-zq_z=2A-4dz,\qquad
2q+zq_z=2A-12dz+12z^2 .
$$

On $0\le z\le d$ the minima of these last two expressions are $2(1-\alpha^2-d^2)$ and $2(1-\alpha^2)-d^2$, both positive. The radial null energy condition is saturated. The stress diverges at the singularity. This argument alone gives no matter action or stability guarantee. [D63](matter.md) tests particular field theories and explains where the exterior must change.

**Smooth asymptotically flat extension.** At $r=b$, $q=1-\alpha^2\in(0,1)$ and $|rq'/q|<2$. Just to the right, blend the analytic logarithmic slope $rq'/q$ smoothly to $-2$ by a convex combination with a flat-ended step on $[b,b+\delta]$. Integrate this prescribed logarithmic slope from $b$. Take $\delta$ so small that the original slope stays in $(-2,2)$ and $(1-\alpha^2)(1+\delta/b)^2<1$. Thus $0<q<1$ on the transition and thereafter $q\propto r^{-2}$. Integrating $(rf)'=1-q$ from $f(b)=\alpha^2$ keeps $f>0$, and $m$ tends to a finite positive mass. The continuation is smooth, satisfies the same energy condition, and has $f\to1$ at infinity. It fixes $t$ as time normalised at infinity. We require neither a monotone $f$ nor vacuum outside $b$.

Outgoing radial null rays have $dr/dv=f/2$. Above $r_h$ they escape to future null infinity. Below it even the fastest outward ray has decreasing $r$, and the future singularity is reached at finite advanced time from each strictly interior point. The ingoing chart selects the black-hole branch. A causal path with increasing $v$ obeys $dr/dv\le f/2$, and a future path of constant $v$ goes inward. This proves the event-horizon claim.

## 2. Put the clocks inside

Set $x=(b-r)/\alpha$ and $\tau=\alpha t$ in the static region. The radial metric becomes $-B\,d\tau^2+dx^2/B$ where $B=1-H^2x^2$. This is the static radial metric of de Sitter space. The coordinates

$$
T=\tau+\frac{\log|B|}{2H},\qquad x=X e^{HT}
$$

give a chart smooth through the future horizon. Indeed $dT=\alpha\,dv-dr/(\alpha+H(b-r))$ there. Direct substitution yields

$$
ds^2=-dT^2+e^{2HT}dX^2+(b-\alpha X e^{HT})^2d\Omega^2.
$$

The corresponding de Sitter metric has the **same first two terms**, with last term $(X e^{HT})^2d\Omega^2$ instead. Lines of constant $X$ and angles are timelike geodesics in both since $g_{TT}=-1$ and $g_{Ti}=0$. The black-hole interior is exactly the strip

$$
1 < H X e^{HT} < d/\alpha .
$$

Given a compact rectangle $T_0\le T\le T_1$ and $X_0\le X\le X_1$ containing the radial experiment, translate $X$ by a constant $c$ so $H(X_0+c)e^{HT_0}>1$. With fixed $d=1/2$ choose $\alpha>0$ small enough that $H(X_1+c)e^{HT_1}<d/\alpha$. Translation preserves the radial metric. All the clocks and all the chosen intervening direct rays now lie strictly inside. For a ray towards smaller $X$, the receiver is closer to the outer horizon at a common $T$, even though **both** clocks are falling towards smaller areal radius.

For example take $H=1$, $d=1/2$, $\alpha=1/32$, $1.2\le X\le1.8$, $0\le T\le2$. The largest $HXe^{HT}$ is $1.8e^2<16$. The proper radial separation at common $T$ grows by $e^2$ while the radius of the deeper clock's sphere falls from $0.44375$ to about $0.08437$.

**Lifetime cost.** For each fixed $X>0$ the time from horizon to singularity is

$$
\Delta T=H^{-1}\log(d/\alpha).
$$

At the geodesic static receiver $r=b$ the clock rate relative to infinity is $\alpha$. At fixed $\alpha$ the energy condition at $b$ requires $d^2\le1-\alpha^2$. Consequently this family's sharp supremum for the specified congruence is $H^{-1}\log(\sqrt{1-\alpha^2}/\alpha)$ when $0<\alpha<1/\sqrt2$. Our strict parameter range approaches the endpoint. Long imitations require small $\alpha$. For an arbitrary timelike path inside this same hole $d\tau_{\rm proper}\le -dr/\sqrt{-f}$. Integrating from $r_h$ to zero gives the finite upper bound $H^{-1}\operatorname{arcosh}(d/\alpha)$. Neither result bounds the lifetimes of arbitrary interiors in terms of ADM mass.

## 3. What light reveals

An emitter at $X_e>X_o$ and a receiving clock at $X_o$ obey

$$
e^{-HT_e}=e^{-Hu}+H(X_e-X_o),\qquad
w=\frac{dT_e}{du}=\frac{1}{1+H(X_e-X_o)e^{Hu}}.
$$

Here $u$ is reception proper time and $w$ the frequency ratio. The reverse leg satisfies the same integral with reversed positions. Hence every feasible radial exchange, including a reflected signal, has identical timing. There is no suggestion that a return reaches infinity from inside the hole. An interior receiver $X_o>0$ runs out of time at $u=H^{-1}\log[d/(\alpha H X_o)]$. The limiting frequency ratio is positive for each fixed pair. The exterior geodesic at $X_o=0$ can observe an infinite fading tail from a pre-crossing source. It cannot receive its post-crossing transmissions.

**Transverse size of a narrow light beam.** For an affine radial null pencil normalised to unit frequency at reception, let $l$ be affine distance into the past and $D$ its angular diameter distance before a caustic. The screen is isotropic by rotations about the radial ray, and a rotation of the ray about the centre gives a transverse Jacobi field of length proportional to the areal radius $r$. Thus $D''=(r''/r)D$ with derivatives along $l$, $D(0)=0$, $D'(0)=1$. Equivalently use the Sachs equation and zero radial null Ricci curvature. In the black hole $r$ is affine along radial light rays. In de Sitter space the same focusing term vanishes. Integrating the common FLRW radial metric gives

$$
D=l=\int_{T_e}^{u} e^{H(T-u)}dT=\frac{1-w}{H}.
$$

This is a direct infinitesimal beam, without secondary images or a full-sky lens map. It measures a source's small transverse size, not the area radius of the entire sphere about the black hole.

## 4. Two ways to distinguish the models

**Neighbouring free clocks.** Relative radial acceleration per unit separation is $H^2$ in both. A pair at fixed $X$ separated by a small angle in the black hole instead has

$$
\frac{\partial_T^2 r}{r}=-\frac{\alpha H^2 X e^{HT}}{b-\alpha X e^{HT}}<0
$$

for $X>0$, whereas the corresponding de Sitter answer is $+H^2$. In particular all angular separations of this congruence contract inside. Radial expansion by itself cannot establish isotropic cosmic expansion.

**Waves.** A minimally coupled massless scalar with spherical symmetry has reduced field $\psi=r\phi$. In the static patch, write $dx_*/dx=1/B$. Substitution into the four-dimensional wave equation gives

$$
(-\partial_\tau^2+\partial_{x_*}^2-V)\psi=0,\qquad
V=\frac{B(Br')'}r
$$

where prime here means $d/dx$. For de Sitter $r=x$ gives $V/B=-2H^2$. For the black hole $r=b-\alpha x$ gives $V/B=2\alpha H^2x/(b-\alpha x)>0$ for $0<x<1/H$. The two-dimensional radial metrics agree but the angular areas entering the four-dimensional wave equation differ. Equivalently the invariant coefficient $\Box_{(2)}r/r=(Br')'/r$ has these same opposite signs through the interior, where $\tau$ ceases to be timelike. Comparing these reduced equations is not a calculation of a detector spectrum. The regular de Sitter centre and the static sphere at $b$ also have different boundary conditions.

**A limitation on improving the imitation.** Keep the same static radial geometry on $0\le x\le L<1/H$ with any smooth positive radius $r(x)$, $r(0)>0$ and $r'\le0$. A radial pencil emitted from the vertex at $x=0$ has affine distance $x$ at unit normalisation. Exact matching $D=x$ throughout forces $r''=0$, hence $V(0)=0$ rather than $-2H^2$. Even approximate wave matching with $V/B\le-H^2$ throughout implies $r''/r\le-H^2/B\le-H^2$, since $B'r'\ge0$. Before the first caustic this gives $D(L)\le\sin(HL)/H$. Indeed $D''+H^2D\le0$ and its integral against the nonnegative sine Green function gives the bound. This estimate concerns the static patch with a prescribed radial metric, not an arbitrary time-dependent interior.

## Reproducing the check

[radial_check.py](radial_check.py) substitutes the horizon-regular coordinate change into the metric, checks the energy and wave identities and independently integrates geodesics in advanced coordinates. With $H=1$, $X_e=1.8$, $X_o=1.2$, $T_e=0$ we obtain $u=0.916290732$, $w=0.4$, $D=0.6$ at each of three distinct values of $\alpha$. The code solves for the intersection of a photon with the receiver trajectory and uses their scalar product for the frequency. The analytic result uses the flat-slicing clock coordinates.

## Interpretation and prior work

* The local quadratic lapse is a case of the [generalised Kiselev metric, §4](https://arxiv.org/pdf/1910.08008). The constant, linear and quadratic terms in $1-f$ correspond to indices $-1/3,-2/3,-1$. We test the energy condition on their **sum**. We do not identify separate physical fluids.
* [Jacobson](https://arxiv.org/pdf/0707.3222) explains the equivalence of the reciprocal static gauge, affine areal radius and zero radial null Ricci curvature. The geometric optics ingredients are standard.
* The temperature scale $\kappa/(2\pi\alpha)$ at $b$ for a thermal equilibrium state would be $H/(2\pi)$ in natural units since $\kappa=f'(r_h)/2$. This observation fixes no quantum state. Greybody scattering, field correlations, net flux and backreaction were never assumed equal. The interior clocks end after finite proper time and $T$ is no common time with an evaporation endpoint in a different solution.
* A finite radial imitation is a statement of non-uniqueness for restricted data. This highly specialised stress tensor and unstable static geodesic do not provide evidence that the observed universe is a black-hole interior. No specialist has checked these proofs.

## What remains open

Can a specified, dynamically stable matter theory realise a long radial imitation in a collapse spacetime? For clocks that also measure scalar propagation, what is the sharp trade-off under a bounded departure of the radial geometry from de Sitter? The inequalities above only handle an exact radial metric. See also the [converse and integrated wave obstruction](rigidity.md).
