# A sharp exterior test for a passive halo

Andrew Ward asked whether matter could excite extra gravitational modes and so appear to have a halo. A static version has a direct test. Can even infinitely many attractive ranges flatten the circular speed outside the source? This matters for outer-slope tests that currently replace a galaxy by a single point. We need to know how far away is far enough.

## Statement and use

Work in flat three-dimensional space, with linear static superposition. Take an arbitrary finite, nonzero, positive mass measure in a cylinder of radius $A$ and half-height $H$. No symmetry or density smoothness is needed. Per unit source mass take the potential at separation $s$ to be

$$
 -G\int_{[0,\infty)} e^{-ms}\,d\nu(m)/s
$$

for a nonzero positive measure, including a possible atom at zero. Assume its Laplace transform is finite at every positive separation. This covers discrete and continuous mixtures and justifies every derivative at positive distance by domination with a shorter separation. The sign restriction applies to the **whole static exchange potential**. It does not follow merely from passivity of a time-dependent device.

Let $g(R)$ be the azimuthal mean of the inward radial acceleration in the plane $z=0$. Put $F(R)=R^2g(R)$, positive for $R>A$. This is a force measurement. Only in an axisymmetric, vertically balanced circular-orbit model can one read $F=Rv_c^2$ directly from the circular speed.

**PROVED within this class.** Whenever $R>A$ and $R-A\ge 3H$,

$$
 \frac{d\log F}{d\log R}\le\frac{3H^2}{R^2+H^2}.
$$

Equivalently, between any two such radii $R_2>R_1$,

$$
 \frac{F(R_2)}{F(R_1)}
 \le\left(\frac{1+H^2/R_1^2}{1+H^2/R_2^2}\right)^{3/2}.
$$

The ceiling is attained at every radius by a Newtonian pair of equal masses on the axis at heights $\pm H$. The dimensionless clearance factor 3 is the smallest universal constant in a rule $R-A\ge cH$ with this ceiling. In particular, a thin source gives $F$ non-increasing immediately beyond its edge. In the thick case the derivative on the right is at most $3/10$, so a flat circular speed, which would give 1, fails even at the least restrictive allowed radius. Integration uses $d[-(3/2)\log(1+H^2/R^2)]/d\log R=3H^2/(R^2+H^2)$.

## Proof

Azimuthal averaging turns each source point into a ring of radius $a\le A$ at height $z$. It suffices to prove the inequality for every ring and every mass parameter $m$. The inequality is linear in $F$ after multiplication by $F$ and the ceiling increases with $|z|$. Write

$$
 q=a/R,\quad t=z^2/R^2,\quad h=1+t,\quad x=q\cos\theta,
 \quad u=1-x,\quad D=h+q^2,\quad d^2=D-2x,\quad b=mR.
$$

The separation is $s=Rd$. Use angle brackets for the uniform angular mean. Up to a positive constant the ring gives

$$
 F=\langle u d^{-3} w\rangle,\qquad
 w=(1+bd)e^{-bd}.
$$

At fixed source and $m$, $R\partial_R u=x$, $R\partial_R d^2=2(u-d^2)$ and $R\partial_R w=-b^2u e^{-bd}$. Direct differentiation gives

$$
 h R F'-3t F
 =\langle wP(x)d^{-5}\rangle-hb^2\langle u^2e^{-bd}d^{-3}\rangle,
$$

where

$$
 P(x)=[h+(2-t)u]d^2-3hu^2
 =3q^2-Bx+(1-5t)x^2,\qquad
 B=2+2q^2-(5+q^2)t-t^2.
$$

For $q=0$ the polynomial term is zero. For $0<q<1$ first set $w=1$ and write $X=\langle x d^{-5}\rangle$, $Y=\langle x^2 d^{-5}\rangle$ and $Z=\langle x d^{-3}\rangle=DX-2Y$. Integration of the derivative of $q\sin\theta\,d^{-k}$ over the circle gives

$$
 \langle x d^{-k}\rangle=k\langle(q^2-x^2)d^{-k-2}\rangle.
$$

Using $k=3,5$ yields $Z=3q^2\langle d^{-5}\rangle-3Y$, $X>0$ and

$$
 Z/X \ge \tfrac35[(1-q)^2+t].
$$

Indeed the ratio is $3/5$ times the weighted mean of $d^2$ with weights $(q^2-x^2)d^{-7}$. Substitution gives

$$
 \langle P d^{-5}\rangle
 =\tfrac32 t(3-q^2-t)X - \tfrac12(2-5t)Z
 \le \tfrac35 X\big[(9-5q)t-(1-q)^2\big] \le 0.
$$

Here $t\le (1-q)^2/9$ by the clearance hypothesis. This proves the Newtonian statement. To include all $m$, observe that $B>0$, $1-5t>0$, $P(0)>0$ and

$$
 P(q)/q=-2(1-q)^2+t(5-5q+q^2+t)<0.
$$

Thus $P$ changes sign just once on $[-q,q]$, from positive to negative at some $x_0$. The weight $w$ increases weakly with $x$, so $wP\le w(x_0)P$ throughout. The extra derivative term is nonpositive. This completes the proof.

## Why the clearance cannot be omitted or improved uniformly

For $m=0$, $q\downarrow0$ at fixed $t$, the weighted-mean identity gives $Z/X\to3(1+t)/5$. Consequently

$$
 \lim_{q\downarrow0}\frac{\langle P d^{-5}\rangle}{X}
 =\tfrac35(9t-1).
$$

For any $0\le c<3$ choose $H/R>1/3$ with $cH/R<1$ and take two identical small Newtonian rings at $\pm H$ with $A=qR$. For sufficiently small positive $q$ they satisfy $R-A>cH$ but strictly violate the ceiling at $R$. Continuity gives a two-radius violation as well. The extremisers and sharpness examples use the full class of sources in the cylinder. A thin galaxy with a known aspect ratio might admit a better guard.

**FALSE extrapolation.** A single radial direction cannot replace the azimuthal mean. Put a Newtonian point on the opposite ray at radius $A>0$ in a thin plane. The measured $F$ on the chosen ray is proportional to $R^2/(R+A)^2$, which grows outside the edge. Even with perfect circular symmetry, a trace of mass outside a nominal edge is dangerous. A narrow coplanar ring just inside a test radius can produce arbitrarily large local inward acceleration at fixed mass. For radius $a$ and $R=a+\epsilon$, restrict to $|\theta|\le\epsilon/a$ with $0<\epsilon<a$. The projected separation is at least $\epsilon$ and $s^2\le3\epsilon^2$, so the angular mean grows at least as a constant times $1/(a\epsilon)$. A bound on tail mass alone does not suffice.

## Scope and what remains open

This applies only to the specified static unscreened positive exchanges, with independent knowledge of support and no omitted forces. It says nothing by itself about a separately populated massive field, nonlinear screening, signed forces or cosmological initial conditions. It supplies no direct constraint from galaxy data. A useful extension would replace compact support with a resolved vertical profile and radial bounds on the tail, or bound what survives non-circular streaming and a finite observing beam. An upper bound on total tail mass alone is inadequate.

Andrew Ward supplied the motivation. OpenAI Codex derived this result. During derivation an incorrect angular moment coefficient gave preliminary clearance estimates below 3. The equations above use exponents 3 and 5 separately. The small-ring counterexample excludes both earlier estimates.
