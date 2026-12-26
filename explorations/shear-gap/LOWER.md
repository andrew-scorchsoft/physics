# A smooth charged family above 74.7664%

**Claim.** Within the single canonical scalar, positive Maxwell coupling,
standard source-free AdS₄ class of [G06B](../../papers/gravity/gravity-06/shear.tex),
there are smooth nonextremal exteriors with both Figure 53 readings **exact**,
area ratio greater than 0.747664 and no negative direction in the homogeneous
fixed-flux scalar form. Couplings may vary between examples. We assume the
constrained equations of [G05](../../papers/gravity/gravity-05/) and the
shear calibration of G06B. This says nothing about finite momentum modes.

**Failure tests.** A negative scalar direction, a wrong sign on any face of
the fitting rectangle, a singular coupling or loss of a reading under smoothing
would defeat this construction. The idealised step itself has a discontinuity
and is inadmissible. All strict margins below concern the limit and persist
for sufficiently small positive widths. [finite.py](finite.py) separately
tests a specific width, with different parameters and no exactness claim.

## 1. Smooth profiles

Take mass scale and flux $M=Q=1$. Use $r=b/b_c$, $B=b_c^3$, and
$c=1-D=C/3$. We choose a slope $d=0.1066$ and two adjustable parameters
$B,J$. Set $h>0$, $\epsilon=2\cdot10^{-5}\sqrt h$. Let $P$ be a smooth
nondecreasing step from zero to one on $[1-h,1+h]$, constant off it.
Primes below denote $r$ derivatives. Define

$$
q=e^{\epsilon r^4/4}J^P,\qquad u=rq'/q,\qquad
D'=(d-3\epsilon r^2)(1-P)+20\epsilon(2.5-r)P,\qquad
f'=-3Br^2 c/q.
$$

Start at $D=0,f=1$. On $0<r\le2$ and for sufficiently small $h$ we
have $u,D',c>0$. The first zero of $f$ occurs before 2 and is simple, as
shown below. Set $b\phi_b=2\sqrt u$, $\phi(0)=0$ and reconstruct

$$
Z^{-1}=3qD'/b_c,\qquad
U=2q[-3c b^3-(3-u)qf]-b^4/(2Z).
$$

These solve the background equations. In particular differentiating the
equation for $U+b^4/(2Z)$ and using $q_b,C_b,f_b$ gives the scalar equation
after division by $\phi_b$, nonzero in the interior. The gauge potential
is $C-C_h$. At the boundary $\phi=\sqrt\epsilon\,r^2$ exactly,
$D=dr-\epsilon r^3$ and $Z^{-1}$ is analytic in $\phi$. Expanding the
analytic expressions in $r$ gives $U=-6-\phi^2+O(r^6)$, hence at least
two continuous field derivatives at zero. We use the standard $m^2=-2$
extension with zero source. For each fixed positive width the couplings
are regular along the profile, including at the horizon. There is no
uniform bound on their derivatives as the width shrinks.

## 2. Stability survives the smoothing

Write a compactly supported interior perturbation as $\chi=\eta b\phi_b$.
By G06B §6 its energy divided by six is

$$
\int (K\eta'^2-A'\eta^2)\,dr,\quad
A=c(1+u)+rD',\qquad K=2qfu/(3Br^2).
$$

Such perturbations are a form core for the standard extension (Dirichlet
on $\chi/b$ at the regular UV end and a limit-point horizon, G05).
Off the step $A'=cu'-uD'+rD''\le0$: on the left use
$4\epsilon r^3-6\epsilon r^2\le0$, on the right
$4\epsilon r^3-20\epsilon r\le0$ up to $r=2$.

On the step solve $V'=-(V-A)^2/K$ starting at $V=A$ at the left edge.
With $g=V-A$, completing the square gives the step contribution as

$$
\int K(\eta'-g\eta/K)^2\,dr+g(1+h)\eta(1+h)^2.
$$

Let $k=1-d$, $F=1-B(1-3d/4)$. Uniformly on this step $c\to k$,
$f\to F>0$ and $rD'$ stays bounded. While $|V|\le2$, expansion of the
square gives

$$
V'=-\frac{3Br^2}{2qf}\left[c^2u+O(1+1/u)\right].
$$

The remainder integrates to $O(h+h/\epsilon)=o(1)$. Also
$\int u/q\,dr=-\int r(1/q)'\,dr\to1-1/J$ across the step.
The leading loss is nonnegative and its total is below 0.2 in the limit.
Since $V$ starts at $1+o(1)$ this precludes a first exit from $[-2,2]$
for small widths, and proves existence through the step. As $A(1+h)\to k$,

$$
g(1+h)\longrightarrow d-\frac{3Bk^2}{2F}(1-1/J)>0.000002 .
$$

All estimates are uniform on the closed rectangle in §4. Thus the entire
form is nonnegative, including perturbations that cross either edge.

## 3. Limiting measurements

In the limit $q=1,D=dr$ before $r=1$ and $q=J,D=d$ afterwards.
The equations $ds/dr=3Br^2/(qf)$ and $d\tau/dr=B^{1/3}/(qf)$ give

$$
f_0(r)=1-Br^3(1-3dr/4),\quad
s_c=3B\int_0^1 r^2/f_0(r)\,dr,\quad
\tau_c=B^{1/3}\int_0^1 1/f_0(r)\,dr.
$$

After the step $Y=b^3$ obeys $Y_s=Jf$, $f_s=-kf$, hence

$$
y=B+JF/k,\qquad Y(s)=y-(y-B)e^{-k(s-s_c)},\qquad
\mathcal R=y^{-2/3}.
$$

The limiting horizon has $r_h^3=y/B<8$. Both readings come after the step.
For $S(x)=\int_0^{x^{1/3}}(1-v^3)^{-1}dv$,

$$
\tau(s)=\tau_c+\frac{S(Y(s)/y)-S(B/y)}{k y^{2/3}} .
$$

Convergence is uniform in the parameters. Indeed $D,f$ converge uniformly
by integration, since $1/q$ is bounded and differs from the limiting
profile by $O(\epsilon)$ off a set of length $2h$. The simple horizon
persists. At the two finite readings $f\ge e^{-s_2}=0.07$. The time
integrals therefore converge uniformly on a neighbourhood of their
endpoints and $ds/dr$ there is bounded away from zero. The same holds
for the inverses at those readings. For each $h>0$ the times are continuous
in $B,J$.

## 4. An exact fit for positive widths

Use the rectangle

$$
|B-0.21795121144713|\le10^{-7},\qquad
|J-1.48499142079679|\le3\cdot10^{-7}.
$$

Set $X_1=0.30$, $X_2=0.93$, $s_i=-\log(1-X_i)$ and subtract from each
time the target

$$
\int_0^{X_i^{1/3}}\frac{(1+0.8v^6)^{-2/3}}{1-v^3}\,dv .
$$

In the limiting family both times increase with $B$ and decrease with $J$.
To see this, use $Y$ as coordinate. At fixed $Y$,
$q=1$ below $B$ and $J$ above it, $c=1-d\min((Y/B)^{1/3},1)$ and
$f=1-\int_0^Y c/q\,dY$. Increasing $B$ decreases $q$ weakly and
increases $c$ weakly. Increasing $J$ increases $q$ weakly with $c$
unchanged. Thus $ds/dY=1/(qf)$ gives the ordering at fixed $Y$ up to
the smaller horizon. Inverting orders $Y(s)$ oppositely, and
$3\tau_s=Y^{-2/3}$ gives the assertion.

[lower.py](lower.py) bounds the limiting residuals at all four corners.
By monotonicity the first is below $-10^{-9}$ on the low-$B$ face and
above $10^{-9}$ on the high one. The second is above $10^{-9}$ on the
low-$J$ face and below $-10^{-9}$ on the high one. The same script verifies
$y<8B$, the stability margin and $\mathcal R>0.747664$ over the whole
rectangle. All strict signs persist for sufficiently small $h>0$.
The two-dimensional intermediate value theorem (Poincaré–Miranda)
therefore gives simultaneous equality at some interior pair for each
such width. This does not require assuming the fit is unique.

**Arithmetic.** The check uses integers scaled by $10^{32}$, rounding
outwards, with cube roots by bisection. For the two prefix integrals
expand $1/f_0$ geometrically through degree 31 in $1-f_0$, integrating
each polynomial exactly up to interval rounding. Bound the remainder by
$B^{32}/(1-B)$. For $S$, the log and the mock integral, sum 480 terms
in $x$ after extracting the leading $x^{1/3}$ or $x$. Mock coefficients
before integration are partial sums of the binomial series in $0.8x^2$,
with absolute value at most 5 by geometric comparison. All three tails
are bounded by $5x^{480}/(1-x)$ before restoring the leading factor.
For $e^{-t}$ invert the degree-50 exponential sum with its positive tail
bounded by $2\cdot3^{51}/51!$ for $0\le t\le3$. Printed decimals are for
orientation only. Every assertion uses integer endpoints.
