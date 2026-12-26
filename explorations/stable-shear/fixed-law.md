# A fixed-theory control experiment

**Why change model?** An observer who knows the action and solution
family may do much better. Consider the standard electric planar
Reissner–Nordström family in four-dimensional Einstein–Maxwell AdS
gravity. We give an exact optimal sampling rule and its small-error
asymptotic. This is a benchmark within a specified solution family,
without an extra matter sector or a claim about phase selection.

In the units of this note take $q=1$, known $C_0=12$, and

$$
 f(b)=1-4b^3+\lambda b^4,\qquad
 C=12-4\lambda b,\quad Q^2=4\lambda,\qquad 0\le\lambda\le3.
$$

These follow directly by integrating $C_b=-Q^2$ and $f_b=-b^2 C$.
They are the usual [planar solution, eq. (3.2)](https://arxiv.org/pdf/1204.0518),
before setting the horizon radius to one. The outer horizon $h$ is
the smallest positive zero. It increases from $4^{-1/3}$ to 1.
The endpoint $\lambda=3$ is the extremal limit.

**With mass and flux supplied as in our main experiment, the area is
already fixed.** This family cannot realise the matched pair in the
main result. To give shear something to measure we now hide the charge
as well as temperature and chemical potential. Retain the known mass
and use the same ideal optimised work calibration and absolute errors
$\epsilon$ in half-duration $\tau$ as in the [noise note](bounds/README.md).

## One setting is optimal

Choose $S>0$. Put $y=b^3$. At fixed work setting $s$ the equations are

$$
 y_s=(1-4y+\lambda y^{4/3})/4,\qquad
 \tau_s=y^{-2/3}/12,\qquad y(0)=\tau(0)=0 .
$$

Their solution stays below $h^3$ for finite $s$. Let $U=\partial_\lambda y$.
Then

$$
 U_s=(-1+\lambda y^{1/3}/3)U+y^{4/3}/4,\qquad U(0)=0 .
$$

Consequently $U>0$ at every positive setting. Near zero $y\sim s/4$,
$U=O(s^{7/3})$, uniformly in charge. Therefore

$$
 D_S(\lambda)=-\partial_\lambda\tau(S)
 =\frac1{18}\int_0^S y^{-5/3} U\,ds
$$

is finite, positive and continuous, including at extremality.
For any two distinct charges in magnitude the difference of the
timing curves has constant sign and increasing absolute value.
Their sup distance on $[0,S]$ is precisely the distance at $S$.
The whole noisy record and the single reading at $S$ thus have
**exactly the same worst-case area spread**. Indeed indistinguishability
is equivalent in either case to separation at $S$ of at most
$2\epsilon$, by supplying midpoint data. This is a minimax statement,
not a claim about conditional intervals for a particular noisy record.

## Sharp small-error constant

Write $W(S,\epsilon)$ for this spread and $A=h^{-2}$. Then

$$
 \lim_{\epsilon\downarrow0}\frac{W(S,\epsilon)}{\sqrt\epsilon}
 =\frac{2}{\sqrt{3 D_S(3)}},\qquad
 \lim_{S\to\infty}S\lim_{\epsilon\downarrow0}
 \frac{W(S,\epsilon)}{\sqrt\epsilon}=24 .
$$

To see this, $\lambda=4/h-1/h^4$ gives
$A=1+(2/\sqrt6)\sqrt{3-\lambda}+O(3-\lambda)$, with the remainder
Lipschitz since the inverse is analytic in $\sqrt{3-\lambda}$ at its
simple root after the double zero is factored out. On a compact
interval away from extremality the area spread is $O_S(\epsilon)$.
Any other sequence of candidate maximising pairs has a subsequence
tending to extremality, since $D_S$ has a positive minimum and only
there can the area derivative diverge. Its parameter separation is
at most $(2+o(1))\epsilon/D_S(3)$. The inequality
$|\sqrt x-\sqrt y|\le\sqrt{|x-y|}$ gives the first upper bound.
Taking one endpoint extremal gives equality to leading order. Equally
one can take the supremum over strictly nonextremal solutions.

Finally at $\lambda=3$, $y_s\sim(1-y)^2/6$, hence $1-y\sim6/s$.
The equation for $U$ becomes
$U_s=-(2+o(1))U/s+1/4+o(1)$. Bounding the two coefficients between
constants arbitrarily close to their limits after scaling and solving
the two comparison equations gives $U/s\to1/12$. Thus
$D_S(3)\sim S^2/432$. The limits above are ordered. We do not infer a
uniform joint limit or compare constants between differently calibrated
families. The minimax absolute error is half the spread.

