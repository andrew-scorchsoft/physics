# Independent horizon calculation and infinitely differentiable potential joins

Run `python audit/audit.py` from the parent directory (Python 3, NumPy, SciPy). The script imports the parent model by location, writes its two CSVs and one JSON next to itself, and checks numerical agreement. No outside data are required.

## Which early continuations the construction allows

The late background selects one trajectory, including the field, its velocity and the phase-number constant at redshift 3. Matching the potential, slope and curvature there gives a $C^2$ quadratic continuation. The dimensionless designer third derivative tends to $4.688\times10^3$ at the join, while the quadratic third derivative vanishes. The two branches are exactly $C^2$ at this point. Using different initial data for the same early quadratic would generally change the late solution.

For a $C^\infty$ counterpart, put $t=(\chi-\chi_j)/\epsilon$. Set $g=0$ for $t\le0$, $g=1$ for $t\ge1$, and use
$$
g(t)=\left[1+\exp\left(1/t-1/(1-t)\right)\right]^{-1}
$$
inside the bridge. Then $U=U_d+g(U_q-U_d)$, where $U_d$ is the reconstructed designer potential and $U_q$ the quadratic. Both endpoints are flat to all orders. The force includes the full derivative $g_{,\chi}(U_q-U_d)$. Since the underlying two potentials already agree through second order at the join, $U_q-U_d=O((\chi-\chi_j)^3)$ there. The perturbation of the unsmoothed force is uniformly $O(\epsilon^2)$ on the shrinking bridge. Continuous dependence of the background equations on the force on any fixed regular field/time interval preserves a finite geometric discrepancy for sufficiently small widths.

The source field increases monotonically when integrated backwards through the bridge. The physical velocity is negative. Widths $0.001,0.01,0.05$ in reduced-Planck units exit the bridge at $z=3.056,3.581,6.269$ respectively. In each case the field then samples the quadratic up to the $z=10000$ cutoff. On the fitted interval $0\le z\le3$, the field remains on the designer potential. For each width, increasing the Hermite table for the *underlying analytic* designer branch from 600 to 1200 points changes the $100\theta$ bound by less than $7\times10^{-12}$. The finite table supplies a numerical interpolation of the analytically defined bridge. The first CSV reports every case.

Infinitely differentiable functions can differ beyond a common open interval. An assumption of real analyticity on a connected field domain changes this mathematical example: exact knowledge of one analytic potential on an open interval fixes its analytic continuation. Actual late-time observations have finite precision. A paper should distinguish these two regularity assumptions.

## Recompute the sharp-join horizon in different coordinates

Use $y=\ln(1+z)$ and write $B=\rho_b+\rho_r+\rho_\theta+U$, $\lambda=\operatorname{arsinh}(\dot\chi/\sqrt{2B})$. Then $E=H/H_0=\sqrt{B/3}\cosh\lambda$ and $d\chi/d\ln a=\sqrt6\tanh\lambda$. The script integrates the field, rapidity and accumulated comoving distance by implicit Radau, using the numerically fixed common boundary data at $z=3$. This part has its own background, integrator, distance and tail calculations. The radiation density, velocity and potential conventions match the parent study.

At $z=500$ the comoving distance is 12,601.646 Mpc and light travels at most 6.710623 comoving Mpc between $z=10000$ and $500$. If $H(a)\ge H_{\rm cut}$ into the past by the null energy condition, and $H(a)/H_0\ge r/a^2$ from a separately conserved positive radiation floor without subsequent entropy injection, the pre-cutoff light horizon obeys
$$
D_{\rm tail}\leq\frac c{H_0}\int_0^{a_{\rm cut}}\min\{1/r,1/(a^2E_{\rm cut})\}\,da.
$$
The full radiation coefficient gives 2.469141 Mpc. A weaker photon-only floor gives 2.820041 Mpc. The resulting upper limits for $100$ times the light-horizon-to-distance ratio are 0.072846 and 0.075630. Sound propagation is slower. The analogous unmodified quadratic bounds at $z=200$ are 0.350735 and 0.353527. The corresponding ratios at earlier emission times can only shrink. The second CSV includes $z=1089$ as well.

This calculation tests the conventional interpretation of the acoustic pattern as propagation in the early photon–baryon fluid. Planck inferred $100\theta_*\simeq1.041$ from measured spectra under perturbation and recombination assumptions. The present comparison does not fit those spectra or constrain arbitrary primordial oscillations, entropy release, nonstandard initial conditions or a fully different last-scattering history. The separate visibility test in the parent directory is a three-level hydrogen diagnostic. Its upper-grid maximum at $z=6000$ in the kinetic branch flags a broad or unresolved visibility function. The exact-expansion designer continuation gives a different early background while agreeing with the same late solution. [Planck Collaboration (2020)](https://doi.org/10.1051/0004-6361/201833910).

Files for archiving are `audit.py`, `audit.json`, `smooth_join.csv`, `independent_horizon.csv` and this README.
