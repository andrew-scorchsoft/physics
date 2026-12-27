# D98 · Numerical checks for one valley

**NUMERICAL.** For cuts at 1, 2 and 3 in $(0,4)$ with readings $(\rho,1,\rho)$, the [signed test](signed.md) gives the following infima of $Q$ (twice $q$). The last three columns are lower estimates from test functions on increasingly fine meshes.

| $\rho$ | Scalar | Full simplex | 8 cells | 32 cells | 128 cells |
|---:|---:|---:|---:|---:|---:|
| 1.1 | 0.1551581362 | 0.1551581362 | 0.09105523 | 0.14435980 | 0.15417045 |
| 1.5 | 1.0772826247 | 1.0772826247 | 1.05646960 | 1.07574670 | 1.07718513 |
| 2 | 2.3965485054 | 2.3965485054 | 2.38088873 | 2.39549971 | 2.39648261 |
| 3 | 4.9863598820 | 4.9863598820 | 4.97016091 | 4.98531106 | 4.98629417 |
| 10 | 17.6745882973 | 17.6745882973 | 17.64428373 | 17.67266464 | 17.67446794 |

Run `OPENBLAS_NUM_THREADS=1 python signed_check.py` beside [the script](signed_check.py) with NumPy and SciPy.

**Scalar.** Write $x=\sqrt2 e^s$, $c=\log(\sqrt2\rho)$ and $A(s)=\operatorname{arcosh}(\sqrt2\cosh s)$. Threshold contact requires $p|s+c|=A(s)$. The branch $s+c\le0$ cannot give contact for $0<p<1$, since $A(s)>|s|$. On the other branch minimise $A(s)/(s+c)$. Its derivative has the sign of $h(s)=(s+c)A'(s)-A(s)$. Here $h$ increases since $A''(s)>0$, with $h(0)<0$ and $h(+\infty)=\log\rho>0$. The script locates the zero of $h$.

**Simplex.** Optimise the original three weights from an asymmetric start and find the root in $Q$ independently. At an interior trial point $w$, concavity and homogeneity give $B_p(w)\le\max B_p\le\max_i\partial_i B_p(w)$. The code checks that the lower estimate is positive at $0.99999$ times the scalar threshold and the upper estimate negative at $1.00001$ times it.

**Direct form.** Independently, take a symmetric piecewise linear test $f$ with values $0,1,x,1,0$ at the integers and free positive values on $n-1$ equally spaced interior nodes of each measured segment. Keep the collars linear. On $[1,2]$ Cauchy–Schwarz applied to $zf-f'$ and $1/f$ bounds the integral of $(zf-f')^2$ below by $\log^2(\rho x)/I$, where $I=\int_1^2 f^{-2}$. Reflection gives the same estimate on the other segment. Dropping the collar squares and retaining their derivative cost gives
$$
Q\ge 2\left(\frac{\log^2(\rho x)}{I E}-1\right),\qquad
E=1+\int_1^2 |f'|^2.
$$
Each cell with endpoint values $u,v$ contributes $1/(nuv)$ to $I$ and $n(v-u)^2$ to $E$. This calculation uses neither the proposed extremiser nor the finite formula. Any positive trial suffices for a lower estimate, even if the optimiser misses the maximum. The shallower valley shows the largest relative mesh error.

These are floating-point checks without interval certification. The first two methods share the finite reduction. The third checks necessity only. They do not test the smooth construction, threshold attainment, arbitrary noisy readings or a matter model.
