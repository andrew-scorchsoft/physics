# Enclosing the two weak-noise coefficients

This supplements [the mean-kernel proof and disc-transform identity](upweak.md). Run `python3 -I upweak.py` and `python3 -I upweak_enclose.py` together in the same directory. The second step needs the stability and small-disc inequalities of the first step. Both use the Python standard library and integer interval arithmetic.

| Rule | Lower bound for $c_*$ | Upper bound for $c_*$ |
|---|---:|---:|
| Six layers (K5) | 1.259323971 | 1.259323973 |
| Eight layers (K7) | 1.039822804 | 1.039822806 |

These are **coefficient bounds** in a successive weak-noise limit. They give no error estimate at a fixed positive smearing.

## What is integrated

Write $R=625$, $y=u/R$, and let $A(y),B_1(y)$ include the infinite series tails in the notation of [the mean-kernel proof](upweak.md). On the upper lip,
$$
 D(-u+i0)=A(y)(\log u+i\pi)+B_1(y),\qquad
 w(u)=\frac{A(y)}{|D(-u+i0)|^2}.
$$
By the disc-transform identity,
$$
 32\pi c_*^2=\int_0^\infty C(t)^2dt,\qquad
 C(t)=\frac1\kappa+\int_0^t w(u)du=-\int_t^\infty w(u)du.
$$
The script encloses this ordinary real integral in three regions.

## Near zero

For $0<u\le r_0=R2^{-58}$, the first series check gives $|D(-u+i0)|\ge0.3\kappa u\ge0.15u$. The polynomial $A$ starts in degree two. Sum the bounds for its absolute coefficients after division by $R^2 y^2$, using $y\le 2^{-58}$. The omitted degree-$N$ and higher part of $A$ is bounded by the series majorant $E y^N$ from the first check, with $E<10^{-44}$ for both rules. This gives $|A(y)|\le10u^2$ and hence $|w(u)|\le 500$. Start the cumulative integral within $500r_0$ of $1/\kappa$ and enclose the contribution from $[0,r_0]$ by $[0,9r_0]$ since $|C|\le3$ there.

## On the finite cut

The [enclosure script](upweak_enclose.py) subdivides $[0,R]$ dyadically, omitting the initial segment already treated. Write a panel as $u=t+h x$, $-1\le x\le1$. Each model is a polynomial with interval coefficients together with a uniform absolute error. Start with the first check's two polynomials, each with independent error $E$. Its termwise absolute majorant controls their separate tails. The initial change $y=(1+x)/2$ and the child changes $x=(\pm1+x')/2$ use interval translation and rescaling. Dropping a coefficient costs at most its absolute upper bound. Add errors for sums. For a product of two polynomials $p,q$ with errors $e,f$ add
$$
 e(\|q\|_1+f)+f\|p\|_1,
$$
where the norm sums absolute upper bounds on coefficients. This includes all products of errors. For products, drop terms of degree 24 and higher with their full absolute cost. For the logarithm require $h/t\le1/2$ and expand $\log t+\log(1+(h/t)x)$ through degree 23, with error at most $(h/t)^{24}/[24(1-h/t)]$.

Form a model for $Q=|D|^2=(B_1+A\log u)^2+(\pi A)^2$. Bound $Q$ below by its constant lower coefficient less the sum of magnitudes of all higher coefficients and the model error. If the result $b$ is positive, choose a degree-23 trial polynomial $W$ by formal division of midpoints. Its choice needs no accuracy assumption. Use interval products and subtraction to bound the full uniform residual $|A-QW|$. Accept only when this residual divided by $b$ is at most $10^{-10}$. Otherwise subdivide. On accepted panels $|w-W|$ is at most this quotient, called $e_W$.

The integrated polynomial is $C(t-h)+h\int_{-1}^x W(v)dv$. Call it $U$. Its initial value has an interval enclosure but is constant throughout the panel. Enlarge $U(1)$ by $d=2h e_W$ in both directions to start the next panel. Integrate $U^2$ by coefficient products and exact monomial integrals, with rounding outwards. The remaining error in $C$ can vary within the panel, so include a separate absolute error $2h d(2\|U\|_1+d)$ for the integral of the square. This avoids any odd-power cancellation assumption for the residual.

## The infinite cut

For $u\ge R$ take $q=i\sqrt{u}$ and rotate the radial transform by $-\theta=-\pi/8$. On this ray $v=cs^4$ is purely imaginary, so the exponential in the step polynomial has modulus one. The rotation is legitimate for $\Re q>0$ in the upper quadrant by Bessel decay and $\Re v\ge0$ throughout the sector. Pass to the lip by dominated convergence on the rotated ray.

Subtract all monomials of degree below four in $v$. Their transforms are real on the lip. Indeed the integral of any such monomial for real $q>0$ is a real multiple of $q^{-4m-4}$, which continues to the rotated expression by the same contour argument. For the term $b_k v^k e^{-v}/k!$ with $k<4$ the integral Taylor remainder after subtraction has magnitude at most $|b_k| |v|^4/(k!(4-k)!)$ since $|e^{-av}|=1$ for $0\le a\le1$. For $k\ge4$ use the whole term.

Set
$$
 T_m=\frac{8\pi(16c)^m(2m+1)!(2m)!}{R^{2m+2}\sin^{4m+3}\theta}.
$$
This bounds the absolute transform of a single monomial on the rotated ray at $R$, by $|K_1(qs)|\le K_1(|qs|\sin\theta)$ and the Mellin integral $\int_0^\infty x^{2+4m}K_1(x)dx=2^{1+4m}(2m+1)!(2m)!$. The real polynomial terms instead use the exact absolute factors $T_m\sin^{4m+3}\theta$. At any $u\ge R$ each factor scales by $(R/u)^{2m+2}$. With $m_k=\max(4,k)$ the code checks
$$
 \sum_k \frac{|b_k|T_{m_k}}{k!(m_k-k)!}<2\times10^{-6},
$$
and adding the polynomial majorant still leaves a sum below $0.01$. Thus $|D|\ge0.99$ and $|\Im F|\le 2\times10^{-6}(R/u)^{10}$ there. It follows that $|w(u)|\le10^{-6}(R/u)^{10}$ and
$$
 \int_R^\infty C(t)^2dt\le\frac{10^{-12}R^3}{81\cdot17}.
$$
