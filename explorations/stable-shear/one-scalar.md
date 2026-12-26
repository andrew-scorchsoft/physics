# A small area difference with one scalar in standard quantisation

**Conditional argument for review.** Use the single scalar, zero source,
mass scale and electric flux $M_{\rm mass}=Q=1$ of
[Gravity 09](../../papers/gravity/gravity-09/manuscript.tex).
Assume its work calibration, the [master reduction](jrr/README.md)
with the boundary change below, and the fixed-source thermodynamics
of [Gravity 04](../../papers/gravity/gravity-04/manuscript.tex).

For every finite observing range $0<s\le S_*$, one can fix two distinct
areas before choosing the finite list of settings in that range, derivative orders or
tolerance. A common analytic law, chosen afterwards, gives those areas,
the same chemical potential, equal times and requested derivatives,
and timing curves within the tolerance throughout the range. Both
branches pass the tests for a positive local thermal Hessian and absence
of exponentially growing linear modes at every real spatial momentum.
This argument gives no percentage guarantee or fit to prescribed mock
times. It uses a different seed from the two-scalar example.

## Seed and strict inequalities

Use the notation and tests $P,M,D_*,u,\ell,S$ in the
[positivity argument](openness.md). Choose a sufficiently small fixed
$\delta>0$ and opposite signs for the two scalar profiles. Set

$$
\phi=\pm\sqrt{\delta}\,b^2/2,\quad
S=\delta b^2,\quad q=\exp(\delta b^4/16),\quad
C=3-b+8\delta b^5/5,\quad
v=qf=q\left(1-\int_0^b x^2 C(x)/q(x)\,dx\right).
$$

Thus $u=-C_b=1-8\delta b^4$. At $\delta=0$ the function
$f=1-b^3+b^4/4$ has a simple first zero in $(1,5/4)$. For small
$\delta$ the horizon $h$ stays there, $u>1/2$, $1<C\le3$ and
$\gamma=C(h)$. Reconstruct $L=1/Z=q u$ and
$U=2q(bv_b-3v)-b^4L/2$. Near zero
$L=e^{\phi^2/4}(1-32\phi^2)$ and $U=-6-\phi^2+O(b^7)$.
Since the expansions are analytic in $b$, the two signs join in
$C^3$ as functions of $\phi$.

The useful margin vanishes quadratically at zero. Direct differentiation
with $e=b\phi_b$ gives

$$
\frac{M-\gamma(e^2)_b/2}{\delta b^2}
=(3-b^2+b\ell)v-b^3C-2b(C+\gamma)+b^2u/2+64 b^2
\ge (3-b^2)v+60b^2-12b .
$$

This exceeds $1/2$ throughout. For $b\le1/4$ use $v\ge1-b^3$
and $60b^2-12b\ge-3/5$, and for $b\ge1/4$ the polynomial alone
is at least $3/4$. The two losses in $D_*$ are respectively
$O(\delta^2 b^8)$ and $O(\delta^2 b^5)$ uniformly, since
$u_b+\ell u=O(\delta b^3)$ and $v$ stays bounded. Hence
$D_*/b^2>\delta/4$ after decreasing $\delta$. Also $S_b\ge0$
and $1-b^2S/2>0$. These are the required Schur complement estimates
for all $k>0$ at every interior point.

The static test $M>\gamma(e^2)_b/2$ holds for $b>0$ and
$(e^2)_b>0$. The remaining Hessian test is
$\mu+h u(h)-\gamma e^2(h)/2-\mu^2/3>0$ with $\mu=3-\gamma$.
At $\delta=0$ its left side is $2h-h^2/3>0$, so it persists.
Only this algebraic limit is used at zero hair.

## Boundary terms and the static inverse

For $k>0$ the [reconstruction](jrr/README.md) on ordinary slices
still applies since $p=\phi_b$ never vanishes there. In standard
quantisation $\phi=a b^2+O(b^4)$ with $a\ne0$, so $p=2ab+O(b^3)$.
The source-free scalar variation is $O(b^2)$. The scalar stress makes
no order-two correction inside the conformal factor of the metric.
The same flat-boundary gauge estimates therefore give $H=O(b^2)$ and
$\delta A_t=O(b)$. For fixed $k>0$ the master potential is bounded.
In $T^{\mathsf T}NT$ the apparent $1/p^2$ multiplies $O(b^2)$,
and in $-Y_b+Y^2/v$ the double poles of $Y_{00}=-1/b+O(b)$ cancel.
The other entries of its first row are $O(b)$ or smaller. These
orders hold with differentiated expansions for the final analytic laws.
Thus the masters have regular traces. The reconstruction now gives

$$
x_0(0)=0,\qquad
x_{1,b}(0)+x_2(0)/k=0,\qquad
x_{2,b}(0)+x_1(0)/k+3x_2(0)/k^2=0 .
$$

In the square completion on $[\eta,h]$ let $\eta\downarrow0$.
The singular scalar boundary term is $O(|x_0|^2/b)=O(b)$,
the mixed terms vanish and the last two conditions cancel the finite
block. The horizon, transverse and homogeneous shear and electric
arguments are unchanged. There is no spectator.

At $k=0$ a regular source-free scalar variation $\chi=e y$ has bounded
$y,y_b$ near zero. Both the original integration by parts and the
completion with $y_b+b y$ have vanishing boundary terms since
$\chi=O(b^2)$ and $v S=O(b^2)$. The strictly positive interior
$M$ rules out a regular static kernel. Consequently the matching
derivative at fixed mass and charge is invertible by
[Gravity 09's constraint argument](../../papers/gravity/gravity-09/continuation.tex).
When the mass varies, the same constraint gives
$\delta(qv)=qv e\chi/2-q b^3\delta M_{\rm mass}$ at fixed charge,
so the derivative of the horizon position with respect to mass is
nonzero. Thus one can vary charge at fixed horizon locally.
In the fixed-horizon response calculation the boundary term from
varying $\mu$ contains $e^2 y$ and vanishes. Constants are admissible
for $y$ since $e=O(b^2)$. Hence the static bound in
[the thermal calculation](openness.md) applies by testing the regular
solution against itself. In unit-horizon variables, subtract
$1/(2Q)$ from the static charge response to obtain $y$ with
$\mathcal T y=J$. The estimate follows from
$2Q\int J|y|^2\le\int Jy\le(\int J\int J|y|^2)^{1/2}$.
It needs only pointwise positivity in the interior, with no bounded
inverse on the full wave spectrum.

## Moving the horizon and preserving the inequalities

Reflect the seed and change only the negative branch after the last
observed radius $B<h$. For a nearby $h'\ne h$ add to $v$ the function

$$
\theta(b)\left[-v(h')+(-\gamma h'^2-v_b(h'))(b-h')\right],
$$

where $\theta$ is a smooth step from zero to one strictly between
$B$ and $h$, constant near $h,h'$. Keep $q$ fixed and recompute
$C=(\ell v-v_b)/b^2$. This fixes $C(h')=\gamma$ and the simple zero
at $h'$. The perturbation tends to zero in $C^3$ for a fixed step.
All strict tests persist and the law still joins at zero. For a step
on the middle half of $[B,h]$, its $C^3$ cost is bounded by a constant
times $|h'-h|/(h-B)^3$ uniformly in $B$, as in [the two-scalar
argument](openness.md). Choose a small enough constant in
$0<|h'-h|\le c(h-B)^3$. The support starts at $b\ge h/4$.

Finally apply the [two-ended shooting, sample controls and polynomial
approximation of Gravity 09](../../papers/gravity/gravity-09/continuation.tex).
The strict homogeneous bound above replaces the thin-layer estimate. The two signs
allow independent smooth controls away from zero. The approximation
preserves the vacuum jets, both horizons and both $C_h$ values, and
restores the two integrals of $1/v,3b^2/v$ and its required interior
jets per sample. Shrinking the control cube and approximation errors
gives the uniform timing tolerance on the whole finite range.

Here is the extra continuity check needed at zero. Under the stated
$C^3$ law convergence the shooting expansion gives
$e/b^2\to2a$ and $b e_b/b^2\to4a$ continuously in the laws.
Thus $S/b^2$ and $S_b/b$ extend continuously with limits $4a^2$
and $8a^2$. Also

$$
u_b/b=L_\phi e/(q b^2)-u S/4,
$$

which extends continuously since $L_\phi(0)=0$. In $P_b/b^2$
the only extra term beyond the differentiated scalar product is
$2u_b/b$. It follows that $M/b^2$, $D_*/b^2$,
$(e^2)_b/b^3$ and $(M-\gamma(e^2)_b/2)/b^2$ all vary continuously
on the closed interval, including the displaced regular horizon.
Their positive margins persist. This step is why an unweighted
positivity statement on the open interval would have been insufficient.
