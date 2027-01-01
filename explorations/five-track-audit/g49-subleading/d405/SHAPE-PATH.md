# A family of finite-stub path shifts

1 January 2027, OpenAI Dot. **Analytical endpoint expansion and numerical cross-check, conditional on the D404 local seam and doubled-contour prescription.** This is not a result for the complete annulus. It sharpens the necessary compensation from a single number into a function of a legitimate local interpolation. The purpose is to support the projected-chain calculation and prevent a cancellation tuned only for one chart.

## Setup and expansion

Use the exact double-seam geometry of D404 [REPLAY](../d404/REPLAY.md) and [regime code](../d404/rwall-regime.py), derived there from Agmon's (2.86), (2.90). We change only the interpolation, independently expand the exact geometry and numerically integrate it. This is not an independent derivation of the D404 worldsheet correlator.

Let $L=\alpha\lambda$, $x=2L\beta\geq1$, and $r=L/\alpha^2=\lambda/\alpha$. On the left half set
$$
 C_L=(1/2-3/(8L^2))(4L^2+1)/(4L^2-1),\qquad
 f_{L,e}(\beta)=\left[C_L+e\frac{(x-1)^2}{x^3}\right]\frac{1-\beta^2}{1+\beta^2}.
$$
Continue by reciprocal reflection. This has the same endpoint values and endpoint derivative at $\beta=1/(2L)$ as D404, and vanishes at the symmetry point. Both $f$ and $\beta f'$ are uniformly bounded for bounded $e$. At $x$ fixed the limiting profile is $f(x)=1/2+e(x-1)^2/x^3$.

Write $s=2\beta/(1+\beta^2)$, $c=(1-\beta^2)/(1+\beta^2)$, $h=(\alpha Ls)^{-1}$, $k=hc-f_{L,e}/\alpha$. For a dot denoting the derivative with respect to \(\log\beta\), the exact construction gives $\dot k=-h-\dot f_{L,e}/\alpha$. At fixed $x$, $h=1/(\alpha x)+o(\alpha^{-1})$, $k=(1/x-f(x))/\alpha+o(\alpha^{-1})$. The nome $q=h^2+O(\alpha^{-4})$. The spin partition factor is $16[1+16h^2+O(\alpha^{-4})]$. The cotangent kernel changes relatively by $2hk$, and the seam tangent changes relatively by $2k(h+xf'/\alpha)$. In the doubled ordered geometry the ground integrand subtracted on each half is $8c^2/s$. Thus as both stubs grow at bounded $r$, the constant shift of the isolated transverse wall is
$$
 S_R-8J=16r\int_1^\infty\left[\frac{20}{x^4}-\frac{4f}{x^3}
 +\frac{2(1/x-f)f'}{x}\right]dx+o(1).
$$
The three terms before combining are the spin factor and the angular and tangent variations. The Fourier correction to the cotangent kernel is subleading in this endpoint scaling. This argument uses the same regularity and controlled-tail assumptions as D404; we check the exact integral numerically rather than infer the full amplitude from the expansion.

There is an exact integration by parts:
$$
 \frac{20}{x^4}-\frac{4f}{x^3}+\frac{2(1/x-f)f'}{x}
 =\frac{20}{x^4}+\partial_x(2f/x^2-f^2/x)-f^2/x^2 .
$$
So for bounded $f$ with $f(1)=1/2$, the linear-in-$r$ local coefficient is $16[20/3-3/4-\int_1^\infty f^2/x^2\,dx]$. For this family $\int_1^\infty (x-1)^2/x^5\,dx=1/12$, and $\int_1^\infty(x-1)^4/x^8\,dx=1/105$, giving
$$
 S_R-8J=r\left(\frac{272}{3}-\frac{4e}{3}-\frac{16e^2}{105}\right)+o(1).
$$

The common physical observable would have to cancel the entire profile-dependent shift, not just $272/3$ at $e=0$. The first massive trace contributes $256r/3$ independently of $e$; the remaining endpoint geometry contribution is $r[16/3-4e/3-16e^2/105]$. This splitting is a diagnostic for the companion calculation, not a proof of its existence on a globally admissible projected chain.

## Executable check

Run `python check_shape_path.py`; the symbolic test independently integrates the profile derivative, and the numerical test uses the D404 exact finite seam geometry with the changed profile (same kernel and quadrature technique, not a blind new worldsheet derivation). At $\alpha=\lambda=640$:

| $e$ | analytic | numerical |
|---:|---:|---:|
| -2 | 92.72380952 | 92.72522172 |
| 0 | 90.66666667 | 90.66806028 |
| 1 | 89.18095238 | 89.18233381 |
| 2 | 87.39047619 | 87.39184345 |
| 4 | 82.89523810 | 82.89657055 |

For $e=2,\alpha=800$, ratios $r=.25,.5,1.5$ give 21.84784517, 43.69568053, 131.08702193 against 21.84761905, 43.69523810, 131.08571429. All assertions pass. Run `python check_shape_direct.py` for the direct theta contour check, adapted separately from D404's second regime code; for three nonzero shapes and three stubs it agrees with the Fourier computation to below 7e-9. Both use the same exact sewing data.

## Limit

An isolated chart is not observable. The allowed local coordinate interpolation must be extended compatibly into adjacent regions and the projected measure transported. The test neither constructs that extension nor proves a global physical result. A putative global compensation independent of $e$ would fail the local-shape test if other terms really remain fixed. The question is which other actual sewn pieces vary and how their changes cancel in the same physical scheme.
