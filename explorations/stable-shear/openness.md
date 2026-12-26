# A finite observing window can hide a whole interval of horizon positions

**Research draft. Conditional theorem.** We use the classical background equations,
the source-free master equations and boundary reduction of
[Gravity 04](../../papers/gravity/gravity-04/manuscript.tex), including its
interpretation of the [Jansen–Rostworowski–Rutkowski system](https://arxiv.org/abs/1909.04049).
We use the optimised homogeneous shear work calibration of
[Mohsenvand](https://arxiv.org/abs/2612.01537) as in
[Gravity 09](../../papers/gravity/gravity-09/manuscript.tex).
The issue here is whether the positivity tests survive a change of horizon
that preserves selected shear data. No specialist has checked this argument.

## Claim and measurements

Use planar four-dimensional Einstein gravity with AdS radius one, a Maxwell
field and two canonical neutral scalars. Both scalars have mass squared $-2$
and the source-free dimension-one boundary condition of Gravity 04, without
a finite cubic boundary term. Write $v=db/dz=qf$, where $z$ is inward optical
distance and $b^{-2}$ is the transverse area density. Use

$$
W=1/v,\qquad z(b)=\int_0^b W(x)\,dx,\qquad
s(b)=C_0\int_0^b x^2 W(x)\,dx,\qquad \tau(s)=z(b(s)).
$$

Here $s$ is the dimensionless work coordinate, **not** the entropy.
The half-duration is $z$. The factor $C_0$ is common to both states.
We compare the optimised work readings or their inverse curve, without
supplying the temperature. The thermal covariance costs in Gravity 04
carry an extra inverse-temperature normalisation.

Take a fixed analytic reference obtained from branch I as below. Choose a finite window $0\le s\le S_*$,
and let $B=b(S_*)<1$ in that state. There is a constant $c>0$ independent
of the window such that for **each**

$$
0<|h-1|\le c(1-B)^3
$$

and **each** finite list of positive settings in this window, with arbitrary
finite derivative orders and any tolerance $\epsilon>0$, the following holds.

* One action, real analytic on a neighbourhood of the field ranges, admits
  the reference branch and another with horizon at $h$. They agree in mass
  density, charge density and chemical potential. The ratio of entropy
  densities is $h^{-2}$.
* The two curves agree exactly in the listed values and derivatives, and
  $\sup_{[0,S_*]} |\tau_2-\tau_1|<\epsilon$. Preassigned durations are
  allowed too, using their reference depths in selecting $B$.
* Both states have positive local thermodynamic Hessians. Under the stated
  master-field assumptions, neither admits a source-free ingoing linear mode
  growing exponentially in time at any real spatial momentum.

The law may depend on all these choices. The interval of possible horizon
positions does **not** depend on the number of samples, their spacing,
the orders or the tolerance. The local argument gives no numerical value of
$c$. Separately, the [exact spline checks](verify.py) and the transfer
argument below give the two horizons $1$ and $197/200$ for every finite
list with $s\le 2.7$. The fractional increase in entropy density is
$(200/197)^2-1>3\%$. The analytic reference in this second construction
can depend on the list. This is a companion to
Gravity 09, which used one scalar in a different quantisation.

## Background and boundary data

Use [branch I](README.md) or an analytic replacement as reference.
The splines have $Q^2=18$, $q=(1-b^2/1000)^{-1}$ and $\gamma=3/25$.
We denote the constants by
$Q>0$, $C_0=C_1(0)$ and $\gamma=C_1(1)>0$. Write

$$
\ell=q_b/q,\quad S=4\ell/b=\phi_b^2,\qquad
\phi(0)=0,\quad \phi_b>0,\qquad C=(\ell v-v_b)/b^2.
$$

A subscript $b$ denotes differentiation. Set $u=-C_b$. In the main
construction $q$ stays fixed. We give the stability argument also for
nearby $q$ because it is useful for bounding the measurement error.
For a branch with horizon $h$ require

$$
v(h)=0,\qquad v_b(h)=-\gamma h^2,\qquad
v-v_1=O(b^7),\quad q-q_1=O(b^7)\quad(b\to0).
$$

Reconstruct the couplings on its scalar axis by

$$
Z_j=Q^2/(q u),\quad U_j=2q(bv_b-3v)-Q^2 b^4/(2Z_j),\quad
A_t=(C-\gamma)/Q.
$$

These are the background equations of Gravity 04 with $f=v/q$.
Strict scalar monotonicity gives the inverse $b(\phi)$, and the remaining
active scalar equation follows from the Bianchi identity. In particular
$C(h)=\gamma$, $C(0)=C_0$ and $\mu=(C_0-\gamma)/Q$. With $A=16\pi G_4$
the common enthalpy density is $C_0/A$. The source-free trace identity
gives energy density $2C_0/(3A)$ and charge density is $Q/A$.
The temperature is $\gamma h^2/(4\pi)$ and entropy density $4\pi/(Ah^2)$.

For analytic profiles the stated boundary orders change $C$ by $O(b^4)$,
$C_b$ by $O(b^3)$ and $U$ by $O(b^7)$ as functions of $b$. Thus both axes
retain $U_j=-6-\phi_j^2+O(\phi_j^4)$, $Z_j(0)=1$, $Z_j'(0)=0$ and the
same $Z_j''(0)$ (field derivatives). The scalar has no quadratic term
in $b$, hence zero source. Combine the two axes by

$$
U=U_1(\phi_1)+U_2(\phi_2)+6+\Lambda\phi_1^2\phi_2^2,
\qquad Z=Z_1(\phi_1) Z_2(\phi_2).
$$

Use $\Lambda=500000$ as in the certificate.
The inactive scalar vanishes consistently. Each solution uses just its
own axis. For analytic profiles the couplings are real analytic on a neighbourhood
of the two field intervals. No completion at arbitrary field values is
required for these classical solutions.

## Why the stability tests are open

It suffices that $v,q,C$ are close in $C^2$ and $S$ is close in $C^1$
to profiles satisfying the strict tests below, including the boundary.
For moving $h$ compare on a common interval after regular extension, or
use $b=h x$ with $0\le x\le1$. We preserve the boundary orders and the
specified horizon value and slope. All inequalities apply over the
closed interval unless explicitly stated otherwise. Positivity of
$q,S,C,u$ persists. The simple horizon and $v>0$ before it persist by
the endpoint slope and compactness away from the endpoint.

### Coupled modes at every positive momentum

Set

$$
P=b^2 S C/2-2b C_b+2C,\qquad M=(bvS)_b-b^2 vS-P_b.
$$

Use the first completion in Gravity 04, “A positive form at all momenta”,
with $t=Q/\sqrt{Z}$, $m=k^2/q$ and $\Delta=m+b C$. The symbolic identity
in [low_k.py](../../papers/gravity/gravity-04/low_k.py) treats $t$ as a
variable. The boundary matrix uses $-Q/k$ in the electric-gravitational
entry and the same scalar coefficient and $C_0$ on both axes. We assume
this is the necessary source-free boundary condition and the masters
capture every growing mode as in Gravity 04. The completed form is a sum
of squares plus a symmetric matrix $N$ with
$N_{22}=u$, $N_{33}=\Delta$, $N_{23}=0$ and

$$
N_{11}=M+E,\quad N_{12}=b(u_b+\ell u),\quad
N_{13}=-b S\left(v-b C+\frac{m S v}{4\Delta}\right)/2,
$$

$$
E=S m\left[
1-\frac{b^3 S C}{2\Delta}+\frac{b v S_b}{2\Delta}
+\frac{S v (b^2 m S+2b^2 u+2m)}{8\Delta^2}
\right].
$$

The following two strict tests suffice, with $y_- = \max(0,-y)$.

$$
1-\frac{b^2 S}{2}-\frac{v(S_b)_-}{2C}>0,
$$

$$
D_*=M-\frac{b^2(u_b+\ell u)^2}{u}
-\frac{b S^2}{4 C}\left[(1+S/4)v+b C\right]^2>0 .
$$

Indeed $b/\Delta\le 1/C$ and $m/\Delta\le 1$. The first test gives
$E\ge0$. On both splines $S=0.008q$ is increasing and $b^2S<0.009$.
The second bounds the Schur complement
$N_{11}-N_{12}^2/u-N_{13}^2/\Delta$ from below by $D_*$. The estimates
also hold at $b=0$ for each $k>0$. This argument covers arbitrarily small
and large positive momenta without assuming a uniform spectral gap.
The strict tests involve only the functions and derivatives in the
stated topology. They persist under small changes by compactness.
A growing ingoing mode would have positive real $\omega^2$, which is
impossible for $\operatorname{Im}\omega>0$.

### Other modes and the thermodynamic check

At $k=0$ put $n=v/b^3$, $e=b\phi_b$, $X=U+Q^2 b^4/(2Z)$.
The active scalar operator of Gravity 04 is

$$
\mathcal L\chi=-(bn\chi_b)_b+
\left[ X_{\phi\phi}/(qb^4)-(ne^2/2)_b\right]\chi .
$$

Differentiate $(ne)_b=X_\phi/(qb^4)$ along the profile, retaining
the explicit $b^4$ in $X$. Using $Q^2/Z=-q C_b$ gives

$$
e X_{\phi\phi}/(qb^4)=
b(ne)_{bb}+(4+e^2/4)(ne)_b+2b(C_{bb}+\ell C_b)/e .
$$

Substitute $bn_b=-(3-e^2/4)n-C$ and its derivative. Then
$e\mathcal L e=2b C_{bb}-(Ce^2/2)_b=-P_b$.
For $\chi=e y$ the reduced operator is $-(v S y_b)_b-P_b y$.
The source condition $y_b(0)=0$ and horizon decay remove the
endpoint terms, and completing the square with $y_b+b y$ leaves
$M>0$ from the second test. Time-dependent homogeneous scalar modes keep the flux fixed by Gauss's
law. Shear and electric modes have nonnegative forms from the weights
$b^{-2}$ and $Z$, with the electric form gaining $Q^2 b^2 f$. The
nonzero-momentum transverse completion in Gravity 04 uses positivity of
$f,Z$ in the exterior, its stated boundary conditions and the determinant
$k^4$ of its remaining positive two by two matrix.

The spectator potential divided by $v$ at $k=0$ is

$$
2(v-1/q)/b^2-v_b/b + b^2 C_b Z_{\rm other}''(0)/2
+ 2\Lambda\phi^2/(q b^2).
$$

Its strict positivity persists including the removable limits at zero,
by $C^2$ control and the unchanged boundary coefficients. At $k>0$ the
spectator gains $k^2 f$ in the wave potential.

For the static thermodynamic test use the fixed-action bounds of
[verify.py](verify.py) and the response formula in
[thermodynamics.py](../../papers/gravity/gravity-04/thermodynamics.py).
Rescale each horizon to one with $x=b/h$,
$\bar v(x)=v(hx)$, $\bar S=h^2 S(hx)$, $\bar C=h^3 C(hx)$,
$\bar Q=h^2 Q$, $\bar\gamma=h^3\gamma$, $\bar\mu=h\mu$.
Build $\bar P$ with $x$ in place of $b$. The static operator is
$\mathcal T y=-(\bar v\bar S y_x)_x-\bar P_x y$. Complete its form
with $h^2 x$ in place of $x$. Integration by parts gives

$$
\langle y,\mathcal T y\rangle=
\int_0^1\left(\bar v\bar S |y_x+h^2 x y|^2+h^4 M(hx)|y|^2\right)dx.
$$

Here $\bar P=h^3 P(hx)$, and the endpoint term is zero since $x\bar v$
vanishes at both ends. There is no regular zero mode at fixed charge,
horizon and source. As in Gravity 04 this makes the derivative of the
local shooting map nonsingular. Put $e^2=b^2 S$ and
$J=\bar\gamma (x^2\bar S)_x/(4\bar Q)$. The strict test in the script is

$$
M>\gamma (e^2)_b/2,\qquad\text{so}\qquad h^4 M(hx)> 2\bar Q J.
$$

Since $2S+bS_b>0$, we also have $J\ge0$. Both strict tests persist.
The static response formula then gives

$$
\partial_{\bar Q}\bar\mu=
\frac{\bar\mu}{\bar Q}
-\frac{\bar P(0)-\bar P(1)+\bar\gamma\bar S(1)}{4\bar Q^2}
-\langle J,\mathcal T^{-1}J\rangle,
\qquad
0\le\langle J,\mathcal T^{-1}J\rangle\le
\frac{\int_0^1 J\,dx}{2\bar Q}
=\frac{\bar\gamma\bar S(1)}{8\bar Q^2}.
$$

This gives $2\bar Q^2\partial_{\bar Q}\bar\mu\ge
h^3[Q\mu+h u(h)-\gamma e^2(h)/2]$. Thus the Hessian determinant
$h^3 C_0\partial_{\bar Q}\bar\mu/2-\bar\mu^2/4$ is positive if

$$
Q\mu+h u(h)-\gamma e^2(h)/2-(Q\mu)^2/C_0>0 .
$$

This strict test persists by continuity. Rescaling back multiplies
the Hessian by a positive scalar. All charge derivatives are taken within
each action. The intermediate splines need only pass the inequalities.
The physical mode and thermodynamic conclusions apply to the repaired
analytic profiles and the smoothed pair below. The latter remain analytic
near both endpoints, so the same local shooting argument applies.

## Analytic transfer for finite data

This step applies separately to each input profile. Suppose it has
the specified analytic $q$, is analytic on a neighbourhood of $[0,B]$,
has $0<B<h$, satisfies $C(h)=\gamma$ and $v(h)=0$, and has $C$ of class
$C^2$ throughout, including any joins. Since $v_b=\ell v-b^2 C$, its
$v$ is $C^3$. Assume the strict signs above. We replace the input by
analytic profiles preserving $h$ and the chosen measurements and converging
to it in the stability topology. For a pair with a shared initial segment,
apply this result twice with the same data.

Let $0=b_0<b_1<\dots<b_n\le B$ be distinct reference depths of the
chosen settings. Merge duplicates. For each $i$ choose a nonnegative
integer $r_i$ at least the highest requested derivative order. Impose the
following linear constraints on the change of $W$ from the input profile.

* On each consecutive interval $[b_{i-1},b_i]$, its integrals against
  $1$ and $b^2$ vanish.
* At each $b_i$ its derivatives of orders $0$ to $r_i-1$ vanish
  (empty if $r_i=0$).

Summing the integrals retains both $z(b_i)$ and $s(b_i)$. The derivative
constraints retain their derivatives through order $r_i$. Since $b_i>0$
and $W>0$ both curves are locally invertible. Thus the settings and the
requested derivatives of $\tau$ or its inverse agree.

**Polynomial correction.** Put $L=2n+\sum_i r_i$. Applying these $L$
functionals to a polynomial of degree below $L$ times a weight positive
in $(0,B]$ gives an invertible square matrix, provided the weight is smooth
near the nodes and integrable. Indeed a nonzero polynomial in the kernel
must vanish to order $r_i$ at $b_i$. Each open interval requires at least
two further sign changes. With none the first integral cannot vanish.
With just one at $y$ the integral against $b^2-y^2$ has a strict sign.
This requires at least $L$ roots counting multiplicity, a contradiction.

**Analytic approximation.** We may take $v$ smooth near $h$ for this
step. This already holds for the splines. Otherwise replace $v$ near $h$
by its cubic Taylor polynomial, using a smooth cutoff in the last $\delta$
of the interval. The Taylor remainder in derivative order $j\le3$ is
$o(\delta^{3-j})$ there. Thus even differentiating the cutoff, which costs
$O(1/\delta)$ per derivative, gives a change tending to zero in $C^3$,
with the horizon and slope fixed. We may choose the smoothing region
beyond $B$.

Separate the pole at the horizon and the Taylor coefficients at zero by

$$
W=\frac{1}{\gamma h^2(h-b)}+T_6(b)+b^7 G(b),
$$

where $T_6$ is the degree-six Taylor polynomial of the regular part at
zero. Thus $G$ is $C^3$ on $[0,h]$ and smooth on a neighbourhood of
$[0,B]$. Choose $p\ge3$ at least as large as every $r_i$. Approximate
$G$ by polynomials in $C^3[0,h]$ and $C^p[0,B]$ simultaneously.
For example, first approximate in $C^3$ and blend the approximation with
the original $G$ using a fixed smooth cutoff equal to one on $[0,B]$ and
supported in the smooth region there. Then approximate each resulting
smooth function in $C^p$. Each polynomial approximation follows by
approximating the highest derivative uniformly and integrating, matching
initial derivatives.

The resulting residuals of the $L$ constraints tend to zero. Add to the
polynomial for $G$ a polynomial of degree below $L$, using the invertible
matrix above with weight $b^7$. The repair coefficients tend to zero and
the measurements become exact. For $L=0$ omit this step. If $G$ changes
by $\eta$, the new velocity is

$$
\widetilde v=\frac{v}{1+b^7 \eta v}.
$$

The denominator stays positive. The expression extends to $h$ with the
same derivative there and $(\widetilde v-v)/b^7\to0$ in $C^3$.
Hence $(\ell\widetilde v-\widetilde v_b)/b^2\to C$ in $C^2$, even
through the boundary. The reciprocal formula for the repaired $W$
gives an analytic $\widetilde v$ on a neighbourhood of the whole interval.
All strict signs persist.

The integrals defining $z,s$ converge uniformly on any interval extending
a little beyond $B$ but ending before $h$. Strict monotonicity and
continuity of the limiting inverse give uniform convergence of $\tau$
through the last setting, including zero where $s_b$ vanishes. Thus any
positive tolerance can be met, even when a point at the very end of the
window has not been sampled.

## A smooth pair and uniform derivative bounds

For the two splines one can keep the **entire** common exterior through
$b=17/25$ in a single smooth action. Work with $v$, which is $C^3$
and piecewise analytic. At each knot $r$ extend the left and right
expressions to a common neighbourhood. On $[r,r+\delta]$ replace the
right expression by a smooth blend from the left expression to the
right one, equal to the left near $r$ and the right near $r+\delta$.
Choose the intervals disjoint and away from both horizons. The two
expressions agree through order three at the knot, so the change in
derivative order $j\le3$ is $O(\delta^{4-j})$, including derivatives
of the rescaled cutoff. This gives $C^2$ convergence of $C$. It leaves
$v$ and $v_b$ at each horizon **exactly** fixed, so no correction to
the horizon or flux is needed. Choose one sufficiently small $\delta$
and keep it fixed. All strict tests persist. The two reconstructed
axes coincide in their background profiles over the common prefix.
Their scalar expectation values point in different field directions.

Starting with this fixed smooth pair, take the polynomial approximation
and repair above to successively higher differentiability on the **whole**
interval. For each integer $j$ one can make the corrected error in $G$
smaller than $1/j$ in $C^j$ by approximating in sufficiently high order.
Even if the finite list changes with $j$, its matrix inverse has finite
norm at that step, so choose the initial accuracy after fixing the list.
Thus for each fixed order all derivatives up to that order converge on
both closed radial intervals. Reconstruction preserves this convergence
at every finite order, allowing enough extra derivatives before dividing
by powers of $b$ at zero. The scalar inverse is fixed and regular.
Consequently the couplings on the sampled field ranges have uniform
bounds in each fixed finite derivative order along this sequence.
No uniform complex domain or analytic norm follows.

## Two consequences

**A specified gap.** The two splines are identical and analytic for
$b<17/25$. The rational left sum in [verify.py](verify.py) gives
$s(17/25)>2.7$ since $x^2 d(x)/F(x)$ increases there
($d=1/q$, $F=v/q$, and $x^2 d$ increases while $F$ decreases).
Thus $B$ corresponding to $s=2.7$ lies strictly below the join.
Apply the transfer to both splines with the same settings and with
errors less than $\epsilon/2$. Both profiles have $\gamma=3/25$
and the same $C_0,Q$, giving the claimed pair. The settings include
$X=1-e^{-s}\le0.93$ for $X>0$. This specifies **where** to take
readings. Their values are those of the common spline prefix.

**Any finite observing window.** Fix once and for all a sufficiently
close analytic replacement $v_1$ of the first spline with $h=1$ and
no measurement constraints. Its strict margins are positive. For any
$0\le B<1$ put $\alpha=1-B$ and use a smooth step $\chi$ that vanishes
for $b\le 1-3\alpha/4$ and equals one for $b\ge1-\alpha/4$.
Use a fixed step shape scaled to this interval. For $|h-1|\le c\alpha^3$
with $c<1/4$, set

$$
v_*=v_1+\chi(b)\left[-v_1(h)+(-\gamma h^2-v_{1,b}(h))(b-h)\right].
$$

A fixed analytic extension of $v_1$ beyond one suffices by taking $c$
small. Both coefficients in the brackets are $O(|h-1|)$. Hence
$\|v_*-v_1\|_{C^3[0,h]}\le K |h-1|/\alpha^3$ with $K$ independent
of $B$. The support of the change is away from zero ($b\ge1/4$), so
the same estimate holds in $C^2$ for the change in $C$. The horizon
value and slope are exact. Choose $c$ sufficiently small for all strict
tests to persist. The new profile still agrees on a neighbourhood of
$[0,B]$. Apply the transfer to this profile, preserving $h$ and the finite
readings, and keep $v_1$ unchanged. For $B=0$ use a small positive
prefix inside the unchanged region.

Since $v_1(b)=\gamma(1-b)+O((1-b)^2)$,
$1-B$ is asymptotic to a positive constant times
$\exp(-\gamma S_*/C_0)$ as $S_*\to\infty$. This gives a lower bound
of order $\exp(-3\gamma S_*/C_0)$ on the worst ambiguity in this
construction. The argument does not give an upper bound.

## What this leaves open

For a deterministic finite protocol choosing each setting from the
previous readings and common parameters alone, run it on the reference
data first. Apply the construction to that finite list. Induction gives
the same transcript for the second state. This argument allows the
action to depend on the protocol. It gives no lower bound when the
observer is told the action before choosing the settings.

Exact agreement on an open interval is impossible for distinct areas
in the analytic class. Indeed $\tau_s=1/(C_0 b^2)$ and analytic
continuation would give the same limiting $b$. A temperature measurement
also distinguishes the pair, as can the direction of the scalar expectation
value. The result concerns optimised shear work. It gives no statement
of nonlinear stability, global thermodynamic preference, or a microscopic
dual.
