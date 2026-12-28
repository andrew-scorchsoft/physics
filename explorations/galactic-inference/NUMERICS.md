# A finite-aperture test with synthetic data

D164, NUMERICAL. This checks how many interior mass measurements can
distinguish lenses with identical deflections in a fixed field. A residual
inside that field that persists under refinement, a central singularity, or
failure of the dominant energy condition at the chosen amplitude would
invalidate the example. A one-switch tail matching at two distinct
interior points would contradict the count in [OPTICS.md](OPTICS.md).

From the repository root run `python explorations/galactic-inference/optics_check.py`
(NumPy 2.3.5 and SciPy 1.17.0 here). There are no input files.

## Forward check

Take $a=B=1$, $M=0.08$, $C=2.1$, $\epsilon=10^{-6}$. On each band
$1.1<b<1.5$ and $1.6<b<2$ map $t=b^2$ linearly to $-1<z<1$.
Set $w(t)=\exp(1-1/(1-z^2))$ there and zero outside.
Use $\Delta\alpha(b)=\epsilon b(w_1+c w_2)$, first with $c=0$, then
with $c=-2.16047210066\ldots$ chosen by adaptive quadrature of the
interior kernel in $db$ to cancel $\Delta A(0.5)$.

Invert using $t=R^2+u^2$ and the analytic bump derivative. Independently
trace the bending difference by integrating $2\Delta A(b/\cos\theta)$
in $d\theta$. Both steps use Gauss–Legendre quadrature split at band edges.
Maximum absolute deflection errors divided by $\epsilon$ over both examples
are as follows. The script lists the five inner and eleven outer impact parameters.

| Nodes per interval | $b\le 1$ | $b>1$ |
|---:|---:|---:|
| 32 | 1.70e-5 | 3.19e-5 |
| 64 | 6.87e-8 | 2.32e-8 |
| 128 | 1.24e-11 | 1.44e-12 |

Omitting the compensating $R<1$ part of the first model leaves a
spurious deflection of $0.11427\epsilon$ at $b=0.8$. The interior kernel
and the derivative inversion agree to within $10^{-11}$ in the following
values of $\Delta A/\epsilon$. At fixed lapse $\Delta m$ has the same sign.

| Tail | $R=0.25$ | $R=0.5$ | $R=0.8$ |
|---|---:|---:|---:|
| One bump | −0.002987 | −0.014406 | −0.060395 |
| One sign switch | +0.000298 | within 1e-11 of zero | −0.014798 |

## Stresses and a failed amplitude

Use the positive-pressure background in [OPTICS.md](OPTICS.md) with
$\lambda=0.0005$. For $v=(r-C)/C$ in $(0,1)$ take
$\chi=[1+\exp(1/(1-v)-1/v)]^{-1}$ and continue by one and zero.
Normalise the lapse by quadrature from infinity to $2C$ and integrate
inward. Use [the field equations](PRESSURE.md) with centred differences
in the interior, scaling $y,D,S,P$ by $1/r^2$ before differentiation.
For instance $4\pi\rho=3(y/r^2)+r(y/r^2)'$ extends directly to zero.

On 8,192 equal intervals from zero to $2C$, both models have minimum
$4\pi(\rho-\max(|p_r|,|p_t|))=0.000158538$ to six significant figures.
The minimum is 0.000158541 on 2,048 intervals and 0.000158539 on 4,096.
Central $4\pi\rho$ is 0.2399998401 and 0.2400000210 respectively.
For the one-switch case the minimum $p_r/\rho$ on $R\le C$ is 0.000364,
and $p_t/\rho$ runs from 0.000500 to 0.01758 on the full grid.
The unchanged exterior beyond $r=2C$ is the analytic cluster.

At ten times the amplitude the one-switch example still passes the grid
DEC check but reaches $p_t/\rho=-0.05755$. Positive pressures fail there.
These are finite samples. They leave open how large an ambiguity survives
a specified matter model and observational errors.
