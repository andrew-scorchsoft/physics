# D180 · Numerical checks on the central orbit splitting

This tests whether the quadrupole's slow orbital frequency can be small compared with scaled angular momentum in the smooth D170 seed. A non-positive central limit, a positive signal for a harmonic oscillator or disagreement with direct geodesic evolution would undermine the proposed check. These are synthetic orbit tests on a fixed background.

**NUMERICAL.** Run `python orbits.py` here with NumPy and SciPy (tested with SciPy 1.17). Both methods use the [same background solver](../kinetic/forward.py) at $\kappa=0.001$, $d=0.01$. Let $j=\sqrt{L/\kappa}$ in [D170 notation](../kinetic/PAIR.md), and $A$ be the azimuth from one apocentre to the next. Each entry gives $(A-\pi)/j$. Column headings give $r_{\rm peri}/r_{\rm apo}$.

| $r_{\rm apo}$ | 0 (limit) | 0.001 | 0.5 | 0.99 | 1 (limit) |
|---:|---:|---:|---:|---:|---:|
| 0.1 | 2.719781 | 2.719781 | 2.742106 | 2.806079 | 2.807797 |
| 0.01 | 2.636297 | 2.636297 | 2.636512 | 2.637140 | 2.637157 |
| 0.001 | 2.635446 | 2.635446 | 2.635448 | 2.635454 | 2.635454 |

**Angle integral.** Write $a=r^2$, $p,q$ for the squared turning radii and $W=(1-N_c^2/N^2)/\kappa$. With divided differences put $b=W[p,q]$, $c=W[p,a,q]$, $\chi=W(p)+qb$, $V=U/r^3$. The turning conditions give $1-\kappa\chi=N_c^2/E^2$ and $(1-\kappa\chi)j^2=pqb$. In the radial equation
$$
 a(\chi-W)-pqb=(a-p)(q-a)(b+ac).
$$
Set $Z=\sqrt{(1-2\kappa a V)(b+ac)}$. Subtract the integral with $Z$ replaced by $\sqrt b$ (angle $\pi$) and rationalise the difference to get
$$
 \frac{A-\pi}{j}=\sqrt{1-\kappa\chi}
 \int_p^q\frac{2\kappa V(b+ac)-c}{Z\sqrt b(Z+\sqrt b)}
 \frac{da}{\sqrt{(a-p)(q-a)}}.
$$
Polynomial division avoids cancellation as the nodes merge. Taking $p,q\to0$ gives
$\pi[\kappa V(0)-W''(0)/(4W'(0))]/\sqrt{W'(0)}=2.635436925$.
For this value the script differentiates the central field equations, using centred differences of the velocity moments in $Y$. Raising the moment order from 128 to 256, the Chebyshev degree for $W$ from 9 to 12 and the angular quadrature order from 32 to 64 changed the integral and central values by at most $3.0\times10^{-9}$.

**Direct evolution.** Independently of the interpolated $W$, solve for $j$ by equating the energies at the two turns. Integrate the geodesic in $X=(r\cos\phi,r\sin\phi)$ with dots in $\sqrt\kappa$ times proper time. Writing $u^2=\dot r^2/s^2$, $w^2=j^2/r^2$ here, the equation used is
$$
 \ddot X=-X\left[(V+4\pi\kappa P)(1+\kappa(u^2+w^2))
 +\kappa((4\pi D-V)u^2+2Vw^2)\right].
$$
This follows by differentiating $\dot r^2=s^2[(E^2/N^2-1)/\kappa-w^2]$ and using $\dot\phi=j/a$. Read the small angle from the negative of the final position. The nine interior cases agreed with the integral within $2.9\times10^{-7}$ in absolute value. The largest discrepancy came at the smallest nearly circular orbit. The two endpoint columns use the continuous integral alone. The Newtonian harmonic control ($W=a$, $s=1$, radius ratio $1/2$) gave zero by quadrature and $8.7\times10^{-16}$ by evolution.

The tests cover the seed only. They give no certified lower bound, no test of the perturbed metric and no conclusion about collective stability.
