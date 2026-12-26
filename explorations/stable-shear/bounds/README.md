# How much area can timing errors hide?

Research note for review, 26 December 2026. The argument is conditional
on the optimal shear work calibration of [Gravity 09](../../../papers/gravity/gravity-09/)
and the mode tests in [Gravity 04](../../../papers/gravity/gravity-04/).
No outside specialist has checked it.

**Failure tests.** A slope estimate that assumes the late-time offset
known would understate the error. A late change of geometry that loses
positivity as its support shrinks would invalidate the lower bound. The
proof tracks the offset explicitly and controls three derivatives in a
coordinate regular at the horizon.

## The experiment

Use the dimensionless units of branch 1 of Gravity 04. Hold fixed

$$
 Q=2,\qquad C_h=\gamma_{*}=20021/7928,\qquad C_0=\gamma_{*}+3,\qquad
 H=C_0/C_h,\qquad \mu=(C_0-C_h)/Q .
$$

The experiment chooses an **exact** target
$s=C_0\int_0^z b^2\,dz$ through the calibrated optimal shear work.
It returns the half-duration $z(s)$ with unknown absolute error at most
$\epsilon$. Errors can be correlated and adversarial. This assumes access
to an inverse reading. It does not count the trials needed to locate a
target, model error in work, or assume a noise distribution. The limit
$S$ is a maximum **setting**, not elapsed time. In these units set

$$
 u=e^{-s/H},\qquad A(u)=b(s)^{-2},\qquad
 \frac{dz}{ds}=\frac{A(u)}{C_0},\qquad A_h=A(0).
$$

The entropy density is $A_h/(4G)$. Temperature is unobserved.
Supplying it would give $A_h=C_h/(4\pi T)$ immediately.

Take smooth nonextremal planar exteriors with the action, two scalar
directions and source-free dimension-one boundary conditions of Gravity 04.
Allow the couplings to vary across the class. Require the homogeneous,
spectator, transverse and coupled positive-momentum tests there. For the
coupled test we assume its master equations and necessary boundary data.
Impose the additional common prior

$$
 \sup_{0\le u\le e^{-1}} |A'''(u)|\le B
$$

for any fixed finite $B$ strictly above the branch 1 value. Here the
derivatives are in $u$. This is a quantitative smoothness assumption
across theories. Regularity of each horizon alone does not provide it.

## Result

Let $W_\infty$ be the supremum of the area differences between any two
states compatible with the same noisy record throughout $0<s\le S$.
Equivalently their true times differ by at most $2\epsilon$ everywhere,
since the midpoint is an admissible record. Let $W_4$ be the infimum
of that worst-case spread when only four preassigned settings are read.
Thus $W_\infty\le W_4$. The minimax absolute error is half the corresponding
spread, by taking the midpoint of the feasible area extremes.

For $S$ sufficiently large and $0\le\epsilon\le\epsilon_0$ sufficiently
small, put

$$
 E=e^{-3S/H},\qquad L=\frac H3\log(1/\epsilon),\qquad
 D=\max(0,S-L)
$$

with $L=\infty$ for exact readings. Up to positive constants independent
of $S,\epsilon$,

$$
 W_\infty\ \asymp\ W_4\ \asymp\
 \max\left(E,\frac{\epsilon}{1+D}\right).
$$

In the noise-dominated limit $D\to\infty$ the leading coefficient is sharp,
even if $\epsilon$ varies with $S$.

$$
 W_\infty\ \sim\ W_4\ \sim\ \frac{4C_0\epsilon}{D}.
$$

In particular a fixed small timing tolerance gives worst-case absolute
area error asymptotic to $2C_0\epsilon/S$. Even the whole noisy curve
cannot improve that leading guarantee. Every lower-bound pair can share
one smooth action chosen for the experiment. [The analytic extension](analytic.md) uses another reference state. This does not give a lower
bound for a specific theory fixed before $S$ and $\epsilon$ are chosen.

## Four readings suffice for the upper bound

Taylor's theorem and integration of $C_0 z'=A$ give, for $s\ge H$,

$$
 C_0 z(s)= A_h s + a_0+a_1 u+a_2 u^2+r(s),
 \qquad |r(s)|\le BH u^3/18 .
$$

Indeed the Taylor error is at most $B u^3/6$ and its integral from $s$
to infinity is bounded as displayed. The earlier integral goes into
$a_0$. No bound on the first three nuisance coefficients is needed.

For $H\le s_1<s_2<s_3<S$, put $u_i=e^{-s_i/H}$ and take
$w_i=\prod_{j\ne i}(u(S)-u_j)/(u_i-u_j)$, the quadratic interpolation
weights at $u(S)$. With $d=S-\sum_i w_i s_i$, subtract the interpolant
from the last reading and divide by $d$. For observed times $\tilde z$,

$$
 \left|\frac{C_0(\tilde z(S)-\sum_i w_i\tilde z(s_i))}{d}-A_h\right|
 \le
 \frac{C_0\epsilon(1+\sum_i |w_i|)
  +(BH/18)(E+\sum_i |w_i|u_i^3)}{|d|}.
$$

For bounded $D$, take the four settings spaced by $H$ ending at $S$.
The weights depend only on the spacing. The denominator is nonzero
because the third divided difference of $-H\log u$ is strictly negative.
The error is $O(E+\epsilon)$.

For large $D$ choose $s_i=L+i\sqrt{HD}$, $i=1,2,3$. Consecutive $u_i$
have ratio tending to zero, and $u(S)/u_3\to0$. The product formula
gives $(w_1,w_2,w_3)\to(0,0,1)$ and $d/D\to1$. All four cubic remainders
are $o(\epsilon)$. Twice the error bound gives the stated sharp upper
coefficient. Fixing a sufficiently large threshold for switching rules
gives the uniform order bound.

## A neighbourhood of physical timing curves

Write a star for branch 1. Its horizon is $b_*=1$ and
$v_*=(b_*)_z$ has derivative $-\gamma_{*}$ in $b_*$ there. Thus
$ds/db_*=C_0 b_*^2/v_*$ has singular part $H/(1-b_*)$.
The function $u$ is a smooth coordinate with a simple zero at the
horizon and $f_*/u$ has a smooth positive limit.

Any smooth change $a(u)$ to $A_*$ supported in $0\le u\le e^{-1}$
and sufficiently small in $C^3$ can be realised. Set

$$
 b=(A_*+a)^{-1/2},\quad f(u)=f_*(u),\quad C(u)=C_*(u),\quad
 q=-\frac{C_0 u b^2 b_u}{H f},\quad v=qf .
$$

Here the subscript $u$ is a derivative. These formulas preserve
$b_z=qf$ and $C=-(\log f)_z/b^2$, because $s_z=C_0 b^2$. On the
changed interval $b_u$ stays negative and bounded away from zero.
In the new $b$ coordinate $q$ stays $C^2$ close to its original value,
using the smooth positive factor $u/f$. The functions $C$ and $v$
are at least $C^2$ close as well. To compare moving intervals one can
pull all functions and their $b$ derivatives back to the common $u$
interval. The signs $q_b>0$ and $C_b<0$ persist on that compact part.
Nothing changes near the boundary.

For each axis reconstruct the active scalar and couplings by

$$
 \phi_b=\sqrt{4q_b/(bq)},\qquad
 Z=-Q^2/(qC_b),\qquad
 U=2q(bv_b-3v)-Q^2 b^4/(2Z).
$$

Monotonicity gives smooth functions of the field. These relations
solve the independent background equations, and the scalar equation
follows from the Bianchi identity since $\phi_b>0$. Combine the two
axes with $U_1+U_2+6+50\phi_1^2\phi_2^2$ and $Z_1 Z_2$ as in
Gravity 04. Both axes have the branch 1 boundary expansion and the
spectator coupling curvature is no larger than in its original test.
The common $C_0,C_h,Q$ fix the same enthalpy, mass scale and chemical
potential. The two temperatures differ when their areas do.

**Why the mode tests persist.** The positive homogeneous and spectator
remainders in Gravity 04 depend continuously on $q,C$ through second
derivatives and $v$ through first derivatives on the changed interval.
The transverse square still has determinant $k^4$ before the factor of
$f$. For the coupled test use the same branch 1 correction polynomials
in $b$ as in Gravity 04, Sections 12–13. The endpoint term at the moved
horizon still vanishes since $v=0$. The cleared reversed minors remain
polynomials in $m=k^2/q$ of degrees at most $7,13,20$. Indeed the
clearing factor grows as $m^6$, only entries 11 and 33 of the remaining
matrix can grow as $m$, and all others stay bounded. Their coefficients
depend continuously on the same data, with $4q_b/(bq)$ and its first
derivative supplying the scalar terms. After $m=35t/(1-t)$ and clearing
the stated degrees, [all_k.py](../../../papers/gravity/gravity-04/all_k.py)
checks strictly positive seed minors on the changed compact set including
$t=0,1$. Positivity therefore persists under a fixed sufficiently small
$C^3$ change of $A$. The delicate corner $b=m=0$ stays untouched.
This argument needs no uniform frequency gap. It gives no numerical
radius and makes no claim about nonlinear stability or phase preference.

## Lower bounds even for the entire record

Take a fixed smooth nondecreasing cutoff $\chi$ equal to zero on
$(-\infty,0]$ and one on $[1,\infty)$. A perturbation
$a(u)=p\,\chi((s-s_0)/H)$ has horizon value $p$ and $C^3$ norm at
most $K|p|e^{3s_0/H}$, for a fixed $K$. This follows by scaling
$u$ by $e^{-s_0/H}$. The function is constant on a neighbourhood of
zero in $u$. Choose a small constant $c>0$ to stay inside both the
mode-test neighbourhood and the strict smoothness allowance.

* For any $\epsilon$, take $s_0=S$ and $p=cE$. All readings through
  $S$ agree exactly.
* If $\epsilon>E$, take $s_0=L$ and $p=c\epsilon/(1+D)$. The maximum
  timing change is at most $pD/C_0\le2\epsilon$ for $c\le 2C_0$.
  Here $\epsilon_0$ was chosen small enough that $L>2H$.

For the sharp coefficient let $\eta(s)=\chi((s-H)/H)$ and instead use

$$
 a(u)=-2C_0\epsilon\,\eta'(s)+p\,\chi((s-L)/H),\qquad
 p=\frac{4 C_0\epsilon}{\int_L^S\chi((s-L)/H)\,ds}.
$$

The early term lowers the timing difference monotonically from zero
to $-2\epsilon$. The late term lifts it monotonically to $+2\epsilon$
at $S$. The whole record is compatible with both states. The first
term is $O(\epsilon)$ in $C^3$ and the second is $O(1/D)$ in the same
norm. The latter estimate uses $e^{3L/H}=1/\epsilon$. Hence for all
sufficiently small $\epsilon_0$ and sufficiently large $D$ both mode
tests and the prior persist. The horizon shift is $p\sim4C_0\epsilon/D$.

## Scope and prior work

[Mohsenvand, Sections XVIII and XXII–XXV](https://arxiv.org/html/2612.01537v2)
gives the shear calibration, stopping rules with curvature or potential
bounds and examples obstructing recovery. [Gravity 04](../../../papers/gravity/gravity-04/)
already uses compactness of the positive-momentum test under interior
changes, conditional on its reduction of [Jansen, Rostworowski and
Rutkowski](https://arxiv.org/abs/1909.04049). Cancellation of known
error powers is classical [Richardson extrapolation](https://arxiv.org/abs/2002.02835).
The issue here is whether smooth charged exteriors passing the tests can
attain the error rate, including the factor from the unknown time offset.

On 26 December 2026 searches of arXiv, the web and indexed GitHub pages
for finite-time shear reconstruction, horizon area, minimax timing noise,
black branes and extrapolation found no earlier example of this combined
bound. No exhaustive priority claim. The exact-record lower example
uses a smooth cutoff. Requiring a common analytic domain and norm, or
fixing a particular action in advance, could change the answer.
