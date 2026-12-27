# D84. Which matter measurements distinguish the two signs?

Use the conventions of Gravity 28, including $G=1$. A useful identity for $g=-2e^{2s}du\,dv+R^2d\omega^2$ is
$$
 \mathrm{Ric}_{AB}=[1+2 e^{-2s}(R_uR_v+V R^2)]\gamma_{AB},
 \qquad V=R_{uv}/R,
$$
where $\gamma$ is the unit round metric. This is the angular warped-product Ricci formula $1-|\nabla R|^2-R\Box_2R$. The intrinsic record on $u=0$ includes the round metric, the affine parameter and the tangential pullback of the stress tensor. It need not contain the fields themselves.

## The radial massless scalar fails the test

For a spherically symmetric canonical massless scalar and zero cosmological constant, the trace-reversed Einstein equation gives $\mathrm{Ric}_{AB}=0$. If $R_v\ne0$, the identity immediately determines $R_u$ from $s,V,R,R_v$ on the sheet. Even at a stationary cut $R_v=0$, we have $V R^2=-e^{2s}/2\ne0$. Differentiate the identity in $u$ before evaluating on that cut to obtain
$$
 3 V R R_u+R^2 V_u=-e^{2s}s_u.
$$
Thus the exact neighbourhood data of Gravity 28 fix the transverse sign even for an entirely stationary sheet. This uses a transverse derivative of a supplied function and makes no stability assertion. If $R_v$ is nonzero at even one point, $\partial_v R_u=VR$ transports the recovered value along the whole connected sheet without differentiating $V$.

## A connected smooth target with positive kinetic energy

Take Einstein gravity with a wave map to $\mathbb R\times S^2$ with Riemannian metric
$$
 d\chi^2+A(\chi)d\Omega^2,\qquad 8\pi A(\chi)=1+c\cos\chi,\qquad 0<c<1/32 .
$$
In other words the matter Lagrangian is $-[|d\chi|^2+A(\chi)|dn|^2]/2$, with $n$ valued in the unit sphere, spacetime contractions and the standard Einstein term $\mathcal R/(16\pi)$. Take $n$ to be the identity on each round orbit and $\chi$ constant, either $0$ or $\pi$. The identity is harmonic on the unit sphere. Its spacetime equation reduces to the same equation multiplied by $R^{-2}$, since the remaining coefficients are constant around each orbit. The $\chi$ equation holds since $A'=0$ on either branch.

Set $s=0$, $\beta=1/8$, and $R=1-\beta v+t u$. The base Ricci tensor of the full metric is zero since the base is flat and the radius has zero Hessian. Its angular block is $(1-2\beta t)\gamma$. The trace-reversed Einstein equations thus reduce to
$$
 1-2\beta t=8\pi A(\chi).
$$
The two radii have $t=\mp4c$ respectively. These smooth solutions extend across the whole closed unit square into a neighbourhood. Both have $M=0$, $V=0$, $R(0,v)=1-\beta v$ and zero pulled-back stress. In fact $T_{ab}=-(A/R^2)g_{ab}$ on the radial block and $T_{AB}=0$. The positive density equals the magnitude of the radial tension, so the dominant energy condition holds. Both fields have the same angular degree. Spherical symmetry of the map is equivariance under joint spatial and target rotations. The marked sphere at the origin is trapped on one branch and untrapped on the other. The field $\chi$ differs, as do $T_{uv}$ and the angular sectional curvature. None belongs to the stipulated record. There is no assertion about a common exterior, stability of the two constant states, or event horizons.

## Optional extension to all three measurement lower bounds

A different, constrained action realises both the affine examples on arbitrarily small scales and the strictly concave examples of Gravity 28. Use
$$
 \mathcal L_m=-\tfrac12\{\lambda |d\chi|^2+A(\chi)|dn|^2\},
 \qquad 8\pi A(\chi)=1+c e^{-\chi}\sin\chi\quad(\chi\ge -1/2)
$$
with a smooth positive continuation to all real $\chi$, for instance multiply the perturbation by a smooth cutoff between $-1$ and $-1/2$. Keep the preceding fixed $c$. The multiplier $\lambda$ imposes a null-gradient constraint. This is an interacting null dust and angular map, not a positive definite target metric. Varying the three fields gives
$$
 |d\chi|^2=0,\quad \nabla_a(\lambda\nabla^a\chi)=\tfrac12 A'(\chi)|dn|^2,\quad
 \nabla_a(A\nabla^a n)+A|dn|^2n=0
$$
in the unit-vector representation of $n$. Use the same identity map, $\chi=\chi(u)$, $s=0$ and $R=1-\beta v+f(u)$. Then $|dn|^2=2/R^2$ and the last equation holds as before. The full Ricci tensor has only the nonzero candidates $\mathrm{Ric}_{uu}=-2f''/R$ and $\mathrm{Ric}_{AB}=(1-2\beta f')\gamma_{AB}$. Consequently the remaining equations are
$$
 8\pi A(\chi)=1-2\beta f',\qquad
 \lambda\chi'^2=-\frac{f''}{4\pi R},\qquad
 \partial_v(R^2\lambda\chi')=-A'(\chi).
$$
For $f''<0$ and sufficiently small $\|f'\|_\infty$, the first equation gives $\chi$ on the fixed monotone interval around zero. Then $\chi'\ne0$ and the second defines a smooth positive multiplier. The third follows since the left side is $\beta f''/(4\pi\chi')=-A'(\chi)$. The stress is the sum of positive null dust and the preceding angular stress. Its pullback to $u=0$ vanishes. All of these are local exact field solutions. No uniform bound on the multiplier or general well-posedness of the constrained theory is claimed.

For an affine radius take $\chi=\pi/4+n\pi$ for nonnegative integers $n$ and, for example, $\lambda=1$. The critical points give alternating signs and absolute slopes
$$
 |t_n|=\frac{c}{2\sqrt2\beta}e^{-\pi/4-n\pi}.
$$
For small $\delta$ choose the first slope below $\delta/2$ and the following one. Both magnitudes exceed a fixed positive multiple of $\delta$, have opposite signs and sum to at most $\delta$. Thus for every $h\le1$ the two scalar answers differ by at most $2\delta$ even with exact coefficients. This uses the Gravity 28 corner formula, in which the difference is $[f_+(-h)-f_-(-h)] [\phi(-h,0)-\phi(-h,-h)]$. Asymmetry of the two magnitudes does not affect the order or midpoint argument. The same choice of critical points works for the ordinary positive wave-map theory above if one uses this smooth $A$ there too.

For $0<\delta\le\eta$ use $f_\pm=-a\eta u^2\pm a\delta(e^{u/\ell}-1)$ with $\ell=\sqrt{\delta/\eta}$. The slopes at zero are $\pm a\sqrt{\delta\eta}$, the answer discrepancy is at most $4a\delta$, and $-3a\eta\le f''\le-a\eta$. For a minimum size $h_0>0$ and $\eta>0$ use
$$
 f_\pm=-aK\eta u^2\pm a\eta h_0^2 g(u/h_0),
$$
where $g$ vanishes to the left of $-1$, equals its argument near zero, and $K\ge1$ bounds $g,g',g''$ on the negative half-line. Here $-3aK\eta\le f''\le-aK\eta$, the slopes at zero are $\pm a\eta h_0$ and the permitted answers coincide. Choose one sufficiently small $a>0$ for the bounds on radii, slopes and $|M_{uu}|=|f''|/R\le\eta$ as well as the fixed inverse interval for $A$. The other optical coefficient and $V$ vanish exactly. The same compact construction with $h_0$ in the formula replaced by $(\delta/\eta)^{1/(2+\sigma)}$ gives the derivative-budget lower examples since the trace difference factor is then bounded by $h^\sigma$. These are exactly the lower orders from Gravity 28 in one fixed constrained action. The affine case is essential when $\eta=0$. Strict concavity alone cannot supply that case within this family.

## A direct test against an expanding cosmology

The same comparison can join the G24 and G28 experiments. Here the reference really is a patch of de Sitter space. Use a different **single** theory for this pair, Einstein gravity with $\Lambda=3K$, $K=1/2$, and an ordinary wave map into a round two-sphere with fixed $8\pi A=1$. No multiplier or extra field is needed. One map is constant, the other the identity on the orbits. Their degrees differ.

On the unit square of G28 put $q=\beta=1/8$, $w=Kq/2$, and
$$
 e^{2s}=\frac{q}{(1-wuv)^2},\qquad
 R_C=\frac{1+wuv+q(C-K)u/(2\beta)-\beta v}{1-wuv},
 \qquad C=1,0.
$$
The radii stay between $1/2$ and $2$ and the chart extends past the square. Substitution gives base curvature $K$, $\nabla^2 R_C=-K R_C g_2$ and $|\nabla R_C|^2+K R_C^2=C$ (the last expression is constant by differentiation and can be read at the origin). The radial Ricci block is $3K g_2$ and the angular one is $(1-C+3K R_C^2)\gamma$. These are precisely the equations for the two maps, respectively. In the constant case all sectional curvatures equal $K$. Locally one may use the expanding flat slicing of de Sitter with the marked symmetry spheres, since at the target $KR^2<1$ and the increasing and decreasing future derivatives have the standard signs. For example, in the static patch $1-KR^2>0$, the two-dimensional Killing field dual to $dR$ gives the static time, and $T=t+(2\sqrt K)^{-1}\log(1-KR^2)$ gives the expanding flat time.

The same sheet $u=0$ has $R=1-\beta v$ and identical tangential stress. The optics, reduced potential and base metric agree throughout. Yet $R_u(0,0)=1/4$ or $-1/4$ with $R_v=-1/8$. An open patch about the mark thus distinguishes the physical alternatives while preserving the radial match. This compares local patches only. The trapped member need not possess an asymptotically flat exterior. Angular sectional curvature differs by one at the mark. Measuring the map, its degree, or the mixed stress defeats this ambiguity. No identical matter initial data, topological transition or identification of our Universe with a black-hole interior is implied.

## What remains open

The [source comparisons](prior84.md) include the known angular-map and magnetic metrics. The applications concern the joint record. Does one globally regular initial-value problem with identical exterior data admit such local alternatives? Does the sharp noisy lower bound survive with a uniformly regular positive kinetic metric and bounds on the matter fields? The constrained example does not decide this.
