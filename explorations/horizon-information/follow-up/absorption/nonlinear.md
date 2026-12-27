# One coupled inverse trial at fixed energy

**NUMERICAL.** Run `python nonlinear_check.py` with NumPy and SciPy. The
target incident energy is 1, twice the initial mass. The field need
not return. Take the lag to be $4/d$.

For $z=(t-0.1)/0.9$ use $h(t)=\exp(1-1/z)$ when $z>0$, and zero
otherwise. With $B=\int_0^1 h^2$ and $C=\int_0^1 (h')^2$, the substitution
$u=1/z$ gives

$$
B=0.9 e^2\int_1^\infty e^{-2u}u^{-2}\,du,\qquad C=5/(4\cdot0.9).
$$

Prescribe $\theta(v,1)=b\sqrt{8/B}\,d^{-3/2}h'(v/d)$ until
$v_0=d-d^{-3}$. Continue a copy of the inverse to sample its incident
derivative. Taper that derivative to zero over the next $d^{-3}/2$ and
drive the forward equations with the result. A secant iteration varies
$b$, evolving the coupled equations afresh at every trial. The integrated
incident energy $I$ differs from 1 by less than $2\times10^{-9}$ on both
grids.

The predicted ratios for this particular profile are $4C/B$ through
the deadline and $4h(1)^2/B$ for the additional lag cost. Each entry
uses the measured $I$ as denominator. The table shows the finer grid.

| $d$ | $b$ | $d^2 M(d)/I$ | $d^2 [M(d+4/d)-M(d)]/I$ | Mass discrepancy |
|---:|---:|---:|---:|---:|
| 64 | 1.113953 | 28.317018 | 15.351190 | 3.69e-9 |
| 128 | 1.065597 | 25.559997 | 15.905956 | 1.76e-8 |
| 256 | 1.037435 | 24.083403 | 16.057796 | 5.78e-8 |
| 512 | 1.021162 | 23.269734 | 16.083724 | 1.23e-7 |
| 1024 | 1.011849 | 22.817040 | 16.074621 | 2.18e-7 |
| Predicted limit | 1 | 22.257078 | 16.025096 | |

The solver evolves $U$ and $m$ by fourth-order Runge–Kutta, with
centred sixth-order differences in the interior and Simpson quadratures
on a uniform grid in $\log(1+d/r)$. It locates the zero of $c$ by cubic
interpolation. The metric uses $m$ and radial integration throughout,
so we can compare $\mu(v,\infty)$ with the independently accumulated
$\int_0^v f^2/2$. The last column gives the larger absolute discrepancy
at the two readouts. Doubling the radial panel count from 96 to 192
and refining the main time step reduces that discrepancy at each
duration. Neither scaled ratio changes by as much as 0.0001.

At $d=1024$ the combined ratio is 38.8917, about 1.6% above the
predicted limit of 38.2822 for this profile. The run checks one
construction. It cannot establish optimality, regularity or a rigorous
continuum error bound.
