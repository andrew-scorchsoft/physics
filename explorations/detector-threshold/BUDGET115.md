# Separating peak amplitude from regularity

28 December 2026 · Implementation detail for [the finite certificate](CERT115.md)

A common upper bound $M$ on derivatives including order zero is sufficient, but using the same number everywhere can make even the starting density absurdly high. In the window units of the paper, all derivatives through order 36 vanish at either support edge, using continuous representatives. Integrating the bound for derivative 37 from the nearer edge gives
$$
 |F(s)|\le M_{37}\frac{(A-|s|)^{37}}{37!},\qquad
 E\le \int_{-A}^A F^2\le\frac{2M_{37}^2 A^{75}}{75(37!)^2}.
$$
For unit energy and $A<1.5$, the derivative budget at order 37 must exceed $2.10\times10^{37}$. This restriction on a derivative gives no such lower bound on the peak of $F$. It also gives no necessary lower bound on the measurement density.

## A tighter input convention

Give separate nonnegative rational bounds $M_j$ for each order $0\le j\le37$. For the proof of [uniform convergence](UNIFORM115.md) use their maximum. For the search in CERT115 use the following substitutions.

* The start condition is $X>2(M_0+1)\sup |P|$. It keeps the intensity positive both for the profiles and for the net centres below.
* Cap nodal magnitudes by $M_0+b$ and the order-$j$ mesh difference by $M_j q^j+2^jb$. In particular every interpolant has slope at most $M_1+2b/q$.
* Use radius $z=M_1q+b$. In the moment enclosure replace $2M+b$ by $2M_0+b$. The spatial Poisson coupling uses this same radius $z$.

The substitutions follow from the individual derivative bounds before rounding. For closure, the norm of the scaled order-$j$ difference is at most $M_j+2^jq^{40-j}$, which yields the separate bound $M_j$ by the distributional test in CERT115. The same subsequence and slack argument therefore applies. One must have a valid peak bound to use the smaller start condition. Substituting a guessed peak can invalidate the certificate.

## A nonempty test class

For $A=1$ the function $F(s)=32s(1-s^2)^{37}$ on $[-1,1]$, zero elsewhere, is odd and belongs to the stated weak derivative class. All derivatives through 36 match zero at both ends. Its energy is
$$
 32^2\int_0^1 u^{1/2}(1-u)^{74}\,du
 =32^2\frac{2}{3}\prod_{j=1}^{74}\frac{2j}{2j+3}>1 .
$$
The peak is below 4 by maximising at $|s|=1/\sqrt{75}$. Take $M_0=4$ and for positive orders sum the absolute values of the differentiated polynomial coefficients. These rational inputs and $E=1$ include this example. The [arithmetic check](check_budget115.py) also verifies the moment by integrating the expanded polynomial.

This example tests the assumptions. It does not evaluate a single finite inverse contrast. The cost of checking the strict population margins remains open.
