# D170 · Independent numerical check of the isotropic seed

The check asks whether a concrete smooth background for the optical inverse has a positive radial energy gap. Reject the example as a numerical demonstration of the stated bound if either the smooth mass profile fails to terminate regularly or the estimated projected field norm squared exceeds $31/32$. Require mesh convergence, an independent shooting check and sensitivity to dropping the mass constraint. This does not test a corrected distribution.

**NUMERICAL.** At $\kappa=0.001$, $d=0.01$, the estimated minimum of $Q[h]/\|h\|_X^2$ at zero first-order ADM mass is **0.118055**. Removing that restriction makes the form indefinite. That control says nothing by itself about growing modes. The calculation concerns the energy form in [STABILITY.md](STABILITY.md), not the spectrum of the time evolution generator.

Run `python spectrum.py` here with NumPy and SciPy. The [script](spectrum.py) uses only the [seed equations](PAIR.md) and the stability formula. It integrates from $r=10^{-6}$ with the leading regular central expansion, locates the first $Y=0$ by event detection, imposes the Schwarzschild normalisation and solves $r=RN(r)$ for the optical sample. Velocity integration uses Gauss–Legendre nodes in $|u|=u_{\max}\sin\theta$. Doubling the order from 64 to 128 and halving the maximum radial step from 0.02 to 0.01 gave the same figures below.

| Quantity | Computed value |
| --- | ---: |
| Surface $r_s$ | 0.7148022680 |
| Cutoff $E_0$ | 0.9996048569 |
| ADM mass $M$ | 0.0002823933997 |
| Areal $r$ at $R=0.04$ | 0.03994484171 |
| $q$ there | 0.00003026933257 |
| $m/r$ there | 0.00003024261110 |

## Two ways to compute the gap

With the weight $W$ in the energy argument put
$$
 B(r)=4\pi r^2\int W^2\,d^3u,
 \qquad S(r)=\int_0^r B(t)\,dt,\qquad
 w(r)=\frac{N(1+2q)}{s^3 r^2},\qquad s^2=1-2m/r .
$$
Here $B$ denotes a radial weight and $w$ the field weight. Since the overlap of two nested balls is the smaller one, the kernel of $KPK^*$ on radial $L^2(dr)$ is
$$
 \sqrt{w(r)w(t)}
 \left[S(\min(r,t))-\frac{S(r)S(t)}{S(r_s)}\right] .
$$
The subtraction implements the orthogonal projection off the mass direction. The largest eigenvalue equals $\|KP\|^2$. The exterior vanishes after projection. For the control omit the subtraction and retain the whole exterior. There $S$ is constant and $w=(r-2M)^{-2}$, so one additional node with integrated weight $1/(r_s-2M)$ suffices exactly.

| Midpoint intervals | Projected $\|KP\|^2$ | Unconstrained $\|K\|^2$ |
| ---: | ---: | ---: |
| 256 | 0.8819919264 | 4.5393622280 |
| 512 | 0.8819566820 | 4.5393533208 |
| 1024 | 0.8819478711 | 4.5393510940 |
| 2048 | 0.8819456684 | 4.5393505373 |

The changes fall by a factor of four per doubling. Extrapolating the last two projected values assuming quadratic convergence gives 0.8819449342.

For a second computation minimise the kinetic cost for prescribed cumulative mass $z$. Cauchy–Schwarz gives $\int |z'|^2/B\,dr$ with equality for the perturbation parallel to $W$ at each radius. Stationarity relative to $\int w|z|^2dr$ gives
$$
 z'=Bp,\qquad p'=-\omega w z,\qquad z(0)=z(r_s)=0.
$$
Shoot with $p(0)=1$ and seek the root in $0.5<\omega<1.5$. Also change how the susceptibility is computed. The matrix uses $B=4\pi r^2s\int H^2\psi'_d(t)\,d^3u/E_0$ directly. Shooting instead uses the equivalent integral obtained by parts with $u=|u|$,
$$
 \int H^2\psi'_d(t)\,d^3u
 =4\pi e^{\kappa Y}\int_0^{u_{\max}}
 (H^3+3\kappa u^2H)\psi_d(t)\,du .
$$
The boundary term vanishes at both ends. The reciprocal root is 0.8819449342 at both velocity orders, matching the largest projected eigenvalue. The two methods share the background. Their agreement supplies a numerical cross-check without rigorous error bounds.

The finite-amplitude question remains open for this check. To assign a gap to a particular corrected star one would need to recompute $B$ with its full angular and energy dependence and to use its changed radial metric. The existence argument covers sufficiently small parameters without specifying a numerical neighbourhood.
