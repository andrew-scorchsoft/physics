# Analytic laws, finite observations and the zero-error limit

This addendum uses the [timing bound](README.md) with a **different
reference state**. It connects it to the [main construction](../README.md).
It also shows why the limits of perfect accuracy and infinitely dense
sampling require care.

Use an analytic replacement of branch I from [the transfer proof](../openness.md),
fixed once with $h=1$ and all its strict margins, including the
thermodynamic test. Set $Q^2=18$, $C_h=3/25$, $C_0$ as in that branch,
$H=C_0/C_h$ and take $B$ strictly above its third-derivative bound.
Require the two-scalar action to be analytic near the field ranges,
with the strict mode and thermal tests of that proof. As in the timing
bound let the action vary across examples, sharing one action within
each pair.

* For **positive** timing tolerance, the order bounds and sharp
  noise-dominated constant in the timing note still hold, now with
  these parameters.
* At **zero** error the entire record gives $W_\infty=0$ by analytic
  continuation. Indeed the interior analytic field equations and $ds/db>0$
  give an analytic timing curve for $s>0$. For every finite number $n\ge4$ of preassigned
  readings, even if $n$ grows with $S$, the optimal worst-case
  spread is of order $\exp(-3S/H)$, with constants independent of $n$.
  Thus for large fixed $S$, the noiseless finite-data widths need
  not converge to the width for one exact open record.

## Proof

The Taylor upper bounds in the timing note use only the common
derivative bound. The smooth changes $a(u)$ in its lower examples,
for $u=\exp(-s/H)$, still give strict signs for our new reference.
Indeed in the changed region $b_u$ stays negative and bounded away
from zero. The same formula for $q$ gives $C^2$ control of $q,C,v$,
hence $C^1$ control of the scalar gradient squared. The spectator,
Schur and thermodynamic bounds in [the proof](../openness.md) are open
in that topology away from $b=0$, which has so far been untouched.
Choose amplitudes with strict room in the prior. Use the cross
coefficient of the new reference on both axes.

Now put $x=b_*(s)$ in the analytic reference. Express the smooth
perturbation of the area as $a(x)$ by composition. It vanishes near
$x=0$ and is smooth at $x=1$, since $u(x)$ has a simple zero there.
We want to approximate it by $a_P(x)=x^8 P(x)$ for polynomials $P$.
For any such approximation set

$$
 b=x(1+x^2a_P)^{-1/2},\qquad
 f(b)=f_*(x),\quad C(b)=C_*(x),\quad
 q(b)=(b/x)^2 b_x q_*(x).
$$

Here $s$ stays fixed, $dz/ds=1/(C_0 b^2)$ and
$db/dz=(b/x)^2 b_x v_*(x)$, proving the displayed relations including
$C=-(\log f)_z/b^2$. For sufficiently accurate approximation in $C^5$
of $a(x)/x^8$ the map is increasing throughout, and the new profiles
are analytic in $b$ through both endpoints. The horizon area is
$1+a_P(1)$. The flux and $C_0,C_h$ are unchanged. The change in $b$
is $O(x^{11})$ at zero and that in $q$ is $O(x^{10})$. Thus the divided
quantities at zero used in the strict inequalities, such as $q_b/b$,
are continuous under this weighted approximation. On the rest of
the interval ordinary composition and inversion give convergence
in the required norms. The derivative prior persists because $x(u)$
is smooth on the late compact interval. The axis reconstruction and
the common two-scalar action are as in the transfer proof.

Require $P(1)=a(1)$. For the noisy lower examples first leave strict
slack in the bound $2\epsilon$ on the difference of the two timing
curves. For the sharp coefficient multiply the perturbation by
$1-o(1)$ from below as $D\to\infty$. The integrated timing error of
the approximation is at most $S\|a_P-a\|_\infty/C_0$. Approximate
separately for each experiment to preserve the slack. This retains
the order and the sharp leading constant.

For exact finite readings choose the smooth lower example supported
after $S$. Write $x_i=b_*(s_i)$ for the $n$ distinct nodes and
$x_0=0$. To keep their times exactly, impose

$$
 \int_{x_{i-1}}^{x_i} x^8 P(x)\,\frac{ds}{dx}\,dx=0
 \quad(1\le i\le n).
$$

Along with the endpoint value, these are independent linear conditions
on polynomials of degree at most $n$. In the homogeneous system the
positive weight forces a zero inside each interval, and the endpoint
adds one more. A polynomial approximation can therefore be corrected
by a polynomial of degree at most $n$ tending to zero in $C^5$ for
each fixed list. This preserves the full smooth lower shift
$c\exp(-3S/H)$ at the horizon. The approximation accuracy can depend
on the nodes and on $n$, while $c$ is independent of both. The four
settings already suffice for the upper bound. No common radius of
analyticity or common complex norm is assumed.
