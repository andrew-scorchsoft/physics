# D156 · How far a single instrument needs to see

28 December 2026. Mathematical result for the flat experiment. The [scalar renewal spectrum is known](RAYS-PRIOR.md). The question here is the boundary error in the presence of arbitrary bounded reading errors. Directly truncating the ordinary renewal density is problematic because that density tends to two.

## Question and answer

Use the [flat hypotheses and nine directions of R357](../horizon-information/records/INDEPENDENT.md). Fix $0<r\le R$ and $L>0$. For each $x\in B_{3R}$ and each $k=(1,n)$, let $q(x)=D_{ab}(x)k^ak^b$ for a smooth symmetric conserved tensor. Require

$$
 |q(x+sLk)|\le Q\quad(0\le s\le m+1),\qquad
 |w(x+sLk)|\le\epsilon\quad(0\le s\le m),
 \qquad w(x)=2\int_0^1(1-t)q(x+tLk)\,dt.
$$

Here $m\ge0$ is continuous. In the older notation $m=N-1$. There is no independent derivative budget. Bound the largest possible max-component error of the mixed tensor averaged on a single four-ball of radius $r$ at zero, modulo one multiple of the identity. With $0\le\epsilon\le Q$ its order for fixed geometry is

$$
 \boxed{\epsilon + Q e^{-a m}},\qquad a=2.088843\ldots
$$

where $a$ is the smallest real part of a nonzero root of $e^z=1+z$. The same order holds if one fits a common constant over all target centres in $B_R$. This is the ambiguity of near-zero data. For the diameter of the feasible set take differences (double both budgets), and for the lower bound take opposite fields with the same reported zeros. It is a continuum experiment. The constants in the lower bound can deteriorate with $R/L$ and $r/L$.

## Invert the records

Use dimensionless forward translation $T_s$ by $sLk$ and write $\partial=Lk\cdot\nabla$. Let $A$ be integration of $T_s$ over $[0,1]$. Then $\partial w=2(A-I)q$. Write $U=\sum_{j\ge0}A^{*j}$ for the renewal measure in the forward coordinate, with $A$ identified with its uniform probability measure. Set $H=U-2\,ds$ on $[0,\infty)$.

**Tail.** $H$ is a finite signed measure with $|H|((m,\infty))\le C e^{-a m}$. Indeed $U$ has a unit atom at zero and locally bounded density $u$ elsewhere (the $j$th density is bounded by $s^{j-1}/(j-1)!$). For $s>1$ the renewal equation gives $u(s)=U([0,s])-U([0,s-1])$ almost everywhere. Apply [Dombry and Rabehasaina, Theorem 3 and Example 9](https://arxiv.org/pdf/1611.09197#page=9) at a line strictly between the first and second root pairs. The cumulative is $2s+2/3$ plus the two first-root terms of order $e^{-a s}$ and a faster remainder. Taking the difference gives $u(s)-2=O(e^{-a s})$ without differentiating the remainder.

A nonzero root has strictly positive real part since $\int_0^1 e^{zt}\,dt=1$. No real root works. For $z=x+ib$, $b>0$, $x=\log(b/\sin b)$ and $b\cot b-1-x=0$. In each interval $(2j\pi,2j\pi+\pi/2)$ the left side decreases, since its derivative times $b$ is $-(b\cot b-1)^2-b^2$. Its limit at zero is zero and it crosses once in each interval with $j\ge1$. No other positive intervals have the required signs. The identity $e^{2x}-(1+x)^2=b^2$ orders the real parts. All such roots are simple.

For compactly supported $q$ along the ray, $U\partial w=-2q$ by telescoping and $\int_0^\infty T_s\partial w\,ds=-w$. Hence

$$
 q=w-\tfrac12\partial\left(\int_{[0,m]}T_s w\,dH(s)\right)+b_m,
 \qquad
 b_m=-\tfrac12\int_{(m,\infty)} T_s\partial w\,dH(s).
$$

For the bound at each starting point, extend the ray past $m+1$ by a bounded compact continuation of size at most $Q$ (a linear taper suffices). The identity uses only continuity and the displayed ramp derivative. On the tail $|\partial w|\le4Q$, so $|b_m|\le 2CQe^{-a m}$. The truncated primitive is bounded by $\|H\|_{\rm TV}\epsilon$. This argument does not require a conserved extension. The truncated term and its derivative on the open ball use the original smooth field, so the residual there is the difference of those actual functions.

Substitution into Steps 2 and 3 of the [flat proof](../horizon-information/records/INDEPENDENT.md) now gives the more informative upper bound

$$
 C'\big[(\epsilon+Qe^{-am})(1+\log(R/r))+\epsilon L/r\big].
$$

Indeed the trace-free projection is a fixed linear combination of the nine $q$'s. Its bounded part costs $O(\epsilon+Qe^{-am})$ and the primitive of its derivative part costs $O(L\epsilon)$. Conservation transfers the same bounds to the trace differences by the first and second derivatives of the ball kernel in Step 3. For a single target modulo a scalar only the trace-free part is needed, so one may omit the logarithm. No derivative of observed noise has been bounded.

## Why the exponent cannot improve

Constant spatial pressure $\epsilon$ gives error at least $\epsilon/2$. For the other term take only $D_{ij}=p(t)\delta_{ij}$ with

$$
 p(t)=Q\Re\{\exp[i\theta+z(t/L-3R/L-m-1)]\},
 \qquad z=a+7.46148\ldots i
$$

using the exact first root. Conservation is automatic, the cap holds, and all ramp integrals vanish by R356. Cut off beyond the domain if desired. The complex ball mean of $e^{zt/L}$ is nonzero at every radius. Otherwise the spherical mean of $e^{zy_1/L}$ on the five-sphere in six Euclidean dimensions would vanish at that radius, since its first coordinate has the same normalised density proportional to $(r^2-t^2)^{3/2}$ as in the uniform four-ball. The rotational average solves $\Delta F=(z/L)^2 F$ with $F(0)=1$. A zero on that sphere would give a Dirichlet eigenfunction with a nonreal eigenvalue, forbidden by integration against $\bar F$. Choose $\theta$ to align the mean. Comparing the zero time component with a spatial diagonal gives half its magnitude after fitting. The maximum of the two lower bounds gives the claimed order.

Each additional length multiplies the boundary scale by about 0.124. Reaching the measurement floor costs $a^{-1}\log(Q/\epsilon)+O_{R/L,r/L}(1)$ extra lengths when $\epsilon>0$. This is no prediction of a pressure in nature.

**Open.** How do sharp constants change in the simultaneous fine-resolution and long-strip limit, or if rays curve and the directional frame changes along each segment? This proof uses fixed straight translations throughout.
