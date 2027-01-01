# Two normal insertions on the top photon source

This checks a potential failure of the displacement derivative in [SOURCE](SOURCE.md). A normal-current pair has a double pole. If one of the four odd marks is caught between the two currents, a shrinking region can have a finite integral, even when the bulk top-to-bottom ratio at separated points is exact. I obtain a finite piece on each side of this replacement and zero difference in a symmetric local prescription. This checks the photon dependence of the pure odd calibration in [D390](../d390/BI-LAMBDA.md) §2. It does not compute the entire nine-puncture vertex.

## At separated positions

Use the highest-weight top source at 1, $W,\bar W$ at $0,\infty$ and four bare currents at $-u_i$. Introduce two NS normal displacements in the same real unit direction at $-a,-b$, $0<a<b$. Sum all DD orders of the four odd marks. Strip the leading angular weight $\prod_i dP(u_i)$ of [SOURCE](SOURCE.md). With $\tilde x^2=8h$ from [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.11),(2.25), the two integrated zero-picture currents contract to
$$h\frac{2\,da\wedge db}{(b-a)^2}.$$
There is one copy in the ordered half-plane. The sign is that of the exponent. Indeed, divided by the common strip length the kernel is $1/(2\sinh^2(s/2))$ in $s=\log(b/a)$, with finite integral $-1$ on $s>0$. This gives the negative mass exponent in (2.26). The normal derivatives cannot contract any other momentum in the indicated chart.

For the one-vertical form leave the $b$ insertion raised, move the changer from $-a$ to $-p$ and keep the other three zero modes on the photon. These latter three are necessary for the degree-three tangent momentum. The $b$ insertion must use $-\eta e^\phi\psi_e/4$, since the $\xi$ difference needs an $\eta$. The corresponding pullback has $da$ and all four $du_i$, with no $db$. Any two vertical replacements on this **ordinary primary** disk consume two more slots supplying $\eta$ and leave at most one matter PCO. They have zero projection here. The same count does not apply to external exceptional states.

For a real normal direction in the first normal plane, let $S$ be the two spin weights with negative sign in that plane. Define
$$R_{a|b}=\left(\frac{1+a}{1+b}\right)^2\frac12
\left[\prod_{i\in S}\frac{u_i-b}{u_i-a}+\prod_{i\notin S}\frac{u_i-b}{u_i-a}\right].$$
The full coefficient of this vertical in units $h$, orientation chosen to replace a removed horizontal patch, is
$$2\frac ba R_{a|b}\left(\frac1{b-a}-\frac1{b-p}\right)da.$$
The opposite move exchanges $a,b$ and reverses the sign for the ordered form. The terms can be traced independently in [SWY](https://arxiv.org/pdf/2602.21281v1) (A.22–29). The two opposite charges of the real fermion give the two products. The spin plus ghost exponent at $-a$ against a bare current is either $-1$ or zero and at $-b$ the opposite. The $a,b$ mutual exponent is zero. The mixed end at 0 supplies $b/a$. At the photon, the bare ghost contributes $(1+b)/(1+a)$, and each of three matter PCOs contributes $(1+a)/(1+b)$. Finally the $\eta\xi$ contraction gives the difference of simple fractions. The magnitude is $8/4$. In the bottom case there is only one matter PCO, so $R_{a|b}$ is replaced by 1. This is a direct highest-degree ghost calculation, including the surviving term missed by a matter-only displacement argument.

For $p$ independent of the odd positions and with independent symmetric principal values,
$$\int R_{a|b}\prod dP(u_i)=1.$$
Indeed the mean of each factor $(u-b)/(u-a)$ is $(1+b)/(1+a)$ by the integral in SOURCE §2. This is a separated-position identity. One cannot simply integrate it up to the triple collision.

## One odd mark caught between or beside the normal currents

Hold the other three marks, mixed ends and photon away from the collision. Set $A=a-u_j$, $B=b-u_j$, $A^2+B^2=\rho^2$, $B>A$. Either ordering of the normal charges contains the $j$ factor exactly once in their sum. Thus the leading $R_{a|b}$ is $(1+B/A)/2$, retaining the pole at $A=0$. Use the outer ring for the moved slot, $\rho\ll |p-u_j|$ in the rescaled local chart, and weight the two choices of which displacement keeps its PCO equally. The ring is the Ramond seam, with one internal PCO on the cap. The resulting oriented angular form is
$$\omega=\frac{A+B}{2(B-A)}(d\log|A|+d\log|B|).$$
The first move gives $(A+B)dA/[A(B-A)]$ before averaging. This is the same local spinor form for each $j$, despite the two possible signs in $S$. Differentiating gives $d\omega=2\,dA\wedge dB/(B-A)^2$, an independent check on both the factor and the relative orientation. On fixed compact spectator configurations the smooth spectator ratios differ from their coincidence limits by $O(|A-B|)$. The simple diagonal factor therefore cancels in their errors. At $A=0$ or $B=0$ the remaining poles are simple, with coefficients uniformly smooth in the rescaled angle. Symmetric principal values give a vanishing error as $\rho\to0$. These statements require a fixed outer ring or its normalised average, and no crossing of another insertion.

For $A=\rho\cos v$, $B=\rho\sin v$, $\pi/4<v<5\pi/4$, the form becomes
$$(-1-1/\sin(2v))\,dv.$$
Its principal value is **$-\pi$**. In the removed half-disc use $X=(B-A)/\sqrt{2}$ and $Y=(B+A)/\sqrt{2}$. In units of its radius the horizontal answer is
$$\operatorname{FP}\int_0^1 2\sqrt{1-X^2}\,dX/X^2=-\pi.$$
Here the subtraction at $X=\delta$ is $2/\delta$. Their difference vanishes. As a second regulator choose an ellipse with semiaxes $r_X,r_Y$ in these coordinates. The horizontal finite part is $-\pi r_Y/r_X$. On the ellipse the radial term of $\omega$ adds $-\frac12(r_X^{-2}-r_Y^{-2})$ times the integral of $2\cos^2 v'/(r_X^{-2}\sin^2 v'+r_Y^{-2}\cos^2 v')$ over $0<v'<\pi$, where $v'=v-\pi/4$. This changes $-\pi$ to precisely $-\pi r_Y/r_X$. In particular the isolated $-\pi$ is **not** a universal shift of the external state.

## Deliberate change of the local assignment

Let $0<q<1$. Use the **moved** slot at $a$ with weight one for $|A|<q|B|$, the moved slot at $b$ with weight one for $|B|<q|A|$, and the symmetric choice otherwise. The moved slot is the one *leaving* its scalar, which fixes the sign. The two unaveraged forms differ by
$$\frac{A+B}{B-A}d\log|A/B|.$$
They have the same pullback on the radial switching lines. Near $A=0$ write $t=A/B$, decreasing from $q$ to $-q$. Relative to the symmetric average the arc adds
$$\frac12\operatorname{PV}\int_q^{-q}\frac{1+t}{1-t}\frac{dt}{t}=-\log\frac{1+q}{1-q}.$$
The other neighbourhood gives the same number. Thus the residual per isolated odd mark is $l(q)=-2\log[(1+q)/(1-q)]$ for **either** radius profile. This is D390's odd-coordinate coefficient, here obtained for a top photon with three additional currents as spectators. On the disjoint single-collision strata the four labels contribute $4l(q)$ to the derivative in $h$, matching the local effect of the pure odd rescaling. A common geometric calibration would remove it. This is a calculation of local forms with prescribed weights. It does not certify arbitrary such weights as a full cyclic string vertex.

The isolated pure $\chi\chi\xi^1$ source vanishes in the reflection-balanced cyclic orbit of [D402 QUARTIC](../d402/QUARTIC.md), where the basic ordered coupling is proportional to $1-2\bar r$ with $\bar r=1/2$. This does not show that every gluing transition to that orbit is absent. In particular neither a common motion of the scale antighost with another shrinking mixed neck nor an arbitrary finite change of the $\chi\theta$ Ramond subcollar has been computed here. These are precisely cases in which an extrapolation from the separated principal values needs more input. No global equality of the two explicit scalar marks to a displaced source, or value of the physical half-order, is inferred.

Run `python -B check_normal_rim.py` for the charge exponents, finite angular integral, primitive and ellipse checks.
## A finite part of the corner left out

An independent review gave the following nonuniform test. In the displayed one-vertical form let $i,j$ be the two indices in $S$, take $a=\delta b$, $p=a/4$, $u_i=at$, $u_j=au$ and hold the other marks away. In the $db\,dt\,du$ orientation the pullback including the two $dP$ factors tends to
$$
 \frac{3}{4\pi^2}\frac{db\,dt\,du}{(1+b)^2\sqrt{tu}(t-1)(u-1)} .
$$
Indeed $2(b/a)[1/(b-a)-1/(b-p)]\to 3/(2b)$, $da=(a/b)db$ and the two measures give $a/(\pi^2\sqrt{tu})$ to leading order. The pair in $S$ contributes $b^2/[2a^2(1+b)^2(t-1)(u-1)]$, whereas the complementary pair is bounded. On $1<b<2$ and $2<t,u<3$ the limit is uniform for separated spectators. Its integral per unit $h$ and spectator measure is
$$
 \frac{1}{8\pi^2}\log^2\!\left(\frac{\sqrt3-1}{\sqrt3+1}\frac{\sqrt2+1}{\sqrt2-1}\right)
 =0.002516920530879234\ldots .
$$
This is a raw subregion. It rules out discarding that face by a shrinking-volume argument. The complete principal values can cancel and the canonical $W\chi\theta_i\theta_j$ cap needs an extra picture change. The physically relevant comparison is with that cap and its paired vertical in a single prescription.
