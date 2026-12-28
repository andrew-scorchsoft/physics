## Short pulses on outgoing characteristics

**NUMERICAL.** Run `OPENBLAS_NUM_THREADS=1 python d92char.py` with NumPy and SciPy. In units $r_h=1$, take $J(v)=\sqrt d\,j(v/d)$ where $j=A b'$, $b(s)=\exp(1-1/(1-z^2))$ for $|z|<1$, zero elsewhere, and $z=(s-0.5)/0.4$. Integrating $b''{}^2$ gives $A=0.012644763750630839$ for incident energy $E=0.1$.

The table gives **absolute exterior energies** $E-M(v)$ at the deadline and eight time units later. Divide by 0.1 for fractions. The solver evaluates the positive integral $\int_0^{x_h} cU^2/(2D)\,dx$, where $x=1/r$ and $c(x_h)=0$. Subtracting masses would lose the smallest residuals.

| $d$ | Test at $d$ | Test at $d+8$ | Coupled at $d$ | Coupled at $d+8$ |
|---:|---:|---:|---:|---:|
| 0.1 | 7.1455732e-14 | 6.1258694e-14 | 2.6449234e-13 | 1.1158224e-13 |
| 0.03 | 1.7368108e-16 | 1.4907747e-16 | 7.1931309e-15 | 2.8142760e-15 |
| 0.01 | 7.1478425e-19 | 6.1374061e-19 | 2.7008046e-16 | 1.0486599e-16 |
| 0.003 | 1.7369649e-21 | 1.4916038e-21 | 7.3356212e-18 | 2.8450435e-18 |
| 0.001 | 7.1480494e-24 | 6.1385388e-24 | 2.7218037e-19 | 1.0554354e-19 |
| 0.0003 | 1.7369799e-26 | 1.4916863e-26 | 7.3535948e-21 | 2.8513734e-21 |

The code evolves the positions of outgoing rays and $W=(U+J)/d^{3/2}$. During input, with $s=v/d$ and $S=dW-j(s)$, the characteristic equations read
$$
x_s=-dcx^2,\qquad W_s=x(c-xDm)S-\int_0^x cS\,dx,\qquad I_s=j'(s)^2/2 .
$$
The radial constraints give $D=\exp(-\int_0^x yU^2\,dy/2)$, $Dm=1/2+I-\int_0^x DU^2\,dy/4$ and $c=D/2-xDm$. The test run fixes $D=1$, $m=1/2$. After $d$ the code uses physical time, setting $j=0$. It interpolates onto fresh rays ending at the marginal sphere at $d$ and after every unit of lag. Chebyshev integration in the ray label includes the position Jacobian. DOP853 advances the ray equations.

The three runs use polynomial degrees 32, 64 and 96 and relative time tolerances $10^{-11}$, $3\times10^{-13}$ and $10^{-13}$ respectively. Degrees 64 and 96 agree to better than $10^{-9}$ relative throughout the table. This checks numerical stability only. The test energy scales approximately as $d^5$ and the coupled energy as $d^3$ at both readings. The finite readings alone cannot settle the comparison at infinite delay.
