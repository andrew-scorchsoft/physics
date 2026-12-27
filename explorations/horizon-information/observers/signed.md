# D98 · A sharp test from finitely many radii

A measured ray stays away from a centre. Its positive sphere radius obeys $R_{kk}=-2r''/r$ in an affine parameter on $(a,b)$. Assume
$$
\int R_{kk}u^2\ge -Q\int |u'|^2\qquad (u\in C_c^\infty(a,b)).
$$
Allow every smooth positive radius on a neighbourhood of the closed interval. Each has a local spherical realisation $-2\,d\lambda\,dv+r(\lambda)^2d\omega^2$ along $v=0$. No matter equation is imposed. This does not establish a quantum energy inequality or realise a state.

At cuts $a<x_1<\dots<x_m<b$ the radii lie in positive compact intervals, possibly singletons. Write $y_i$ for a choice of log radii, $l_i=x_{i+1}-x_i$, $l_0=x_1-a$, $l_m=b-x_m$, $\Delta_i=y_{i+1}-y_i$. Put $q=Q/2>0$, $p=(1+q)^{-1/2}$. For $w_i\ge0$, $\sum w_i=1$ set
$$
B_p(y,w)=-\frac{w_1}{l_0}-\frac{w_m}{l_m}
+\sum_{i=1}^{m-1}\frac{
 e^{p\Delta_i}w_i^{(1+p)/2}w_{i+1}^{(1-p)/2}
+e^{-p\Delta_i}w_i^{(1-p)/2}w_{i+1}^{(1+p)/2}
-w_i-w_{i+1}}{l_i}.
$$

**Theorem.** A compatible smooth geometry exists exactly when
$$
\min_{y\,\text{in log boxes}}\max_{w\,\text{in simplex}} B_p(y,w)<0 .
$$
The sharp infimum of $Q$ is twice the infimum of passing $q>0$. Bisect since feasibility increases with $Q$. At $p=0$ this is minus the sum of squared differences of adjacent $\sqrt{w_i}$ divided by their spacings, including zero endpoints. Its maximum is strictly negative so sufficiently large $Q$ works. No positive threshold is attained in the smooth class.

## Proof

Put $z=(\log r)'$. Integration by parts gives the requirement
$$
G_z(u)=\int\big[(zu-u')^2-(1+q)u'^2\big]\le0
$$
on $H^1_0$. Fix nodal values $f_i=\sqrt{w_i}>0$. On one measured interval put $L=l_i$, $F=f_i$, $H=f_{i+1}$, $d=p(\Delta_i-\log(H/F))$, $t=(x-x_i)/L$. Define
$$
 f^2=(1-t)^2F^2+2t(1-t)FH\cosh d+t^2 H^2,\qquad
 C=\sqrt{1+q}\,FH\sinh d/L .
$$
Then $f''=-C^2/[(1+q)f^3]$ and $C\int f^{-2}=\Delta_i-\log(H/F)$. For the second identity factor $f^2$ into the linear factors $(1-t)F+tH e^{\pm d}$ and differentiate half the log of their ratio.

The least segment contribution to $G_z(f)$ among $z$ with $\int z=\Delta_i$ occurs at $z_* = f'/f+C/f^2$. The excess is $\int f^2(z-z_*)^2$. Integration by parts gives the minimum as $-(1+q)[ff']_{\rm left}^{\rm right}$, precisely $(1+q)$ times the segment summand of $B_p$. In each end collar take $f$ linear down to zero. Drop the nonnegative square, giving the end terms. Equality requires $z=f'/f$ all the way to a zero of $f$, impossible for smooth positive $r$ up to the endpoint.

Every maximiser of $B_p$ has positive coordinates. Otherwise add a small mass to a zero adjacent to a positive entry and rescale. The gain has a power strictly below one and dominates the linear cost. This proves strict necessity. Convexity in $y$ follows from exponentials, concavity in $w$ from weighted geometric means. Compactness gives both extrema.

For sufficiency fix a passing $y$. Enlarge both collars slightly, retaining strict negativity by continuity. Construct the piecewise $f,z_*$ at a maximiser for the enlarged interval, setting $z_*=f'/f$ on the collars. Only use $z_*$ on the original closed interval where $f$ stays strictly positive.

On each open piece $q f''+(z_*'+z_*^2)f=0$ since $z_*'+z_*^2=f''/f+C^2/f^4$. At each node the jump of $q f'+z_*f$ equals $\lambda f_i$, with $\lambda=(1+q)\max_w B_p<0$ for the enlarged collars. To see this differentiate the segment minimum with respect to nodal values. Its variation through $z_*$ is $2C\int\delta z_*=0$ since the integral of $z_*$ is fixed. The variation through $f$ gives the endpoint term $-2[(qf'+z_*f)\delta f]$ by the open-piece equation. On a collar differentiate $-(1+q)f_i^2/l$ directly. Summing gives twice the jump at each node. Stationarity on $\sum f_i^2=1$ and homogeneity give the multiplier.

Expanding $G_{z_*}(u)$ with $u=fv$ on the original interval therefore gives
$$
 G_{z_*}(u)=\lambda\sum_i u(x_i)^2-q\int f^2 |v'|^2 .
$$
This is strictly coercive with negative sign relative to $\int |u'|^2$ since $f$ is Lipschitz and bounded away from zero and $v$ vanishes at both original endpoints. Approximate $z_*$ in $L^2$ by smooth functions, correcting each segment integral by a vanishing multiple of an interior unit-integral bump. The form changes by $o(1)\int |u'|^2$ uniformly by the one-dimensional supremum bound. Integrating the smoothed logarithmic slope normalised at $x_1$ gives a smooth positive interpolant. Strict negativity persists for slightly smaller positive $q$.

## A valley with a sharp price

Take radii $(\rho,1,\rho)$, $\rho>1$, equal internal spacings $l$ and equal collars $L$. Concavity and reflection permit $w_1=w_3$. Set $x=\sqrt{w_2/w_1}$. The sign test becomes
$$
 \max_{x>0}\big[\rho^p x^{1+p}+\rho^{-p}x^{1-p}-1-x^2\big]< l/L .
$$
The threshold is positive for any fixed positive collar since at $p=1$ the bracket grows without bound as $x$ increases. Longer permitted smearing can only strengthen the obstruction. Absolute units of radius and affine length cancel.

At $Q=0$ itself one needs a positive concave smooth interpolant. For fixed readings choose non-increasing slopes $s_i$ at the cuts. On each measured interval the secant must lie strictly between the adjacent slopes or equal both. Require also $r_1-l_0s_1>0$ and $r_m+l_ms_m>0$ by the tangent bounds. These conditions suffice by taking the lower of adjacent tangent lines on each internal segment, extending by tangents over the collars and smoothing corners by a symmetric compact mollifier, as in [the finite-cut argument](../follow-up/records.md). For noisy boxes vary the readings.

The earlier [reversal estimate](../reversal.md) measures the negative part only. The signed problem has different extremisers and depends on the collars. [Prior work](signprior.md) includes spectral positivity and paired logarithmic derivatives. Does a test class with a minimum smearing length still permit a finite reduction? Which additional inequalities would enforce a particular matter model?
