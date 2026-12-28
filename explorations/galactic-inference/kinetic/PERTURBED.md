# D170 · Radial energy at the two sampled optical amplitudes

The finite-amplitude check asks whether the two [microscopic reconstructions](TESTS.md) still give a positive energy margin when their angular momentum dependence and changed radial metric enter the [collective energy test](STABILITY.md). An estimated projected norm squared above $31/32$, loss of convergence, or disagreement between direct differentiation and integration by parts would defeat this numerical check. A positive energy margin alone cannot validate the distribution's sign.

**NUMERICAL.** The estimated gaps on the zero first-order ADM mass space are **0.11805506 for A** and **0.11805421 for B**. Both exceed $1/32$. This is an energy calculation with reconstructed distributions. It does not certify the exact finite-amplitude equilibria or compute the spectrum of the evolution generator.

## Angular and radial velocity checks

Run `python explorations/galactic-inference/kinetic/perturbed.py` from the root with NumPy and SciPy. The [script](perturbed.py) uses the direct Abel spline inverse of [the forward test](TESTS.md) and the seed velocity integrals of [the independent calculation](SPECTRUM.md). Write $\chi=\int H^2\kappa^{3/2}(-F_E)\,d^3u$. The correction to $\sqrt\kappa F$ is $\epsilon(g_0(z)+\ell g_1(z))$ with $z=x+N^2u^2$, $u=|\mathbf u|$. At fixed $L$ the energy derivative acts only on the $g_j$. The angular mean of $\ell$ is $b=2r^2u^2/3$. Thus
$$
 \frac{\Delta\chi}{\epsilon}=-8\pi N\int u^2H^3(g'_0+b g'_1)\,du
 =\frac{4\pi}{N}\int\left[H^3(g_0+3b g_1)+3\kappa u^2 H(g_0+b g_1)\right]du .
$$
Here primes differentiate in $z$. For the second expression use $dz/du=2N^2u$ and differentiate $uH^3$ and $ubH^3$ by parts. The factor three on the angular term matters. The speed prefactor vanishes at zero and the correction vanishes at its upper energy edge. Use ten Gauss nodes on every speed interval between spline knots. On the finer grid the largest absolute differences between the two estimates of $\Delta\chi$ are below $7\times10^{-17}$, against peak corrections of $9.68\times10^{-7}$ and $5.84\times10^{-4}$ respectively. This comparison shares the recovered spline.

A separate check bypasses recovery. Write $a=r^2$, $d=\Delta\rho/(\epsilon\kappa)$ and $P=\Delta p_r/(\epsilon\kappa^2)$. Treat $a$ and the lapse coordinate $x$ as independent inside the moment integrals. Then $P=P_0(x)+aP_1(x)$, with $P_1=(\Delta p_t-\Delta p_r)/(\epsilon\kappa^2a)$ by [the angular moments](PAIR.md). Differentiation in $N$ at fixed $a$ gives $\Delta\chi/\epsilon=-\kappa\partial_N d$ and radial momentum integration by parts gives $d=-\kappa P-2N^2\partial_x P$. Along the actual star, with primes now denoting derivatives in $x$ along the profile, this yields
$$
 \frac{\Delta\chi}{\epsilon}=-2N\left[d'+a'\left(\kappa P_1+2N^2P_1'\right)\right].
$$
The $a'$ term removes the explicit radial dependence. Differentiate degree-seven interpolants of the specified density, anisotropy coefficient and $a$ to compare with the recovered susceptibility.

## Projected energy

Use the [projected kernel](SPECTRUM.md) with $B(r)=4\pi r^2 s\chi$ and $w=N(1+2q)/(s^3r^2)$. Both weights use $s^2=1-2\widetilde m/r$ from the corrected metric. The lapse and $q$ stay fixed. Accumulate $B$ by Simpson quadrature on twice as many intervals as the midpoint eigenvalue grid. The seed uses 256 speed nodes for the background and 128 angular-substitution nodes for the susceptibility. Recheck the sampled signs on both inverse grids.

| Inverse intervals | Radial midpoints | A gap | B gap |
| ---: | ---: | ---: | ---: |
| 512 | 256 | 0.118008070348 | 0.118007220037 |
| 512 | 512 | 0.118043316453 | 0.118042466150 |
| 512 | 1,024 | 0.118052127441 | 0.118051277141 |
| 1,024 | 512 | 0.118043316453 | 0.118042466150 |
| 1,024 | 1,024 | 0.118052127441 | 0.118051277141 |
| 1,024 | 2,048 | 0.118054330152 | 0.118053479852 |

The grid changes fall fourfold at each doubling. Extrapolating the last two rows as quadratic gives 0.11805506439 and 0.11805421409. Relative to the peak correction, the maximum mismatch with the stress calculation falls from $1.92\times10^{-4}$ to $1.20\times10^{-7}$ for A and from $8.39\times10^{-8}$ to $2.40\times10^{-9}$ for B. Substitution of that susceptibility changes either finest-grid gap by less than $10^{-12}$. Subtracting the seed on identical meshes gives small estimated gap decreases of $1.41\times10^{-9}$ and $8.52\times10^{-7}$, respectively. The raw radial discretisation error exceeds the smaller difference. These are numerical comparisons without rigorous error bars.

**Open.** Can one bound the projected norm directly from the two stress profiles with validated quadrature, while separately enclosing the signs of $F$ and $-F_E$ throughout the accessible region? Only the two angular powers in this inverse justify the stress shortcut used here.
