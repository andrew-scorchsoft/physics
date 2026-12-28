# D102 · A pixel test with independent calibration

27 December 2026 · Plan before sampling · [Starting experiment](FINITE90.md)

Can one read the denser transverse axis at lower contrast with a finite square array? This is a simulation benchmark with a specified noise model. There is no physical instrument calibration or prediction.

## Checks that can stop the test

Use the [same directional family](PLAN90.md) with peak parameter $c$ in place of 0.9. Even the complete accessible point pattern has success bounded by
$$
 1/2+\tfrac12\sqrt{1-\exp(-2\rho\,145(1-\sqrt{1-c^2}))}.
$$
This excludes 55% for $c=0.001$ at $\rho=64$ but is loose at contrasts of order one. D90's Gaussian comparison at noise SD 0.0096 also excluded 55% at 90% contrast for all these grids. Do not assume this empirical ceiling is monotone in contrast. Recompute it. If an upper confidence limit falls below 55%, stop seeking a better decoder there. Reject any test that uses endpoint data, a second realisation or post-test calibration.

## Design

* Same $R=4$, $L=1$, $\rho=64$, six count weights, source, physical prefactor and smooth receiver pulse as D90. Use $m=1\pm c w(t)\tanh(12Q)$ with $c=0.75$ primary, $0.50$ and $0.90$ secondary. One simulation under one sign per decision. Share proposals, endpoints and noise across paired signs. Keep ties and empty samples.
* Integrate the physical signed contributions into a regular $N\times N$ grid on the transverse unit square. No subpixel position or event count passes to the decision. Use $N=8$ primary, $4,16$ secondary. The simulation still evaluates the pulse and dynamics at the actual points.
* Independently generate 1,024 homogeneous draws. Freeze $S$ as the sample median (average of middle two) of the Euclidean norm of the raw 8 by 8 outputs. Abort if zero or nonfinite. Use this number for all grids and both solvers.
* Add independent Gaussian noise per pixel with SD $\tau=\alpha S/N$ so the expected total squared error before digitisation is $(\alpha S)^2$ on every grid. Primary $\alpha=0.01$, sensitivity $0.0001,1$. Round the absolute noisy sum divided by $\tau$ to nearest integer (half up), saturating at 2047. Only these eleven-bit codes and their pixel indices enter decisions.
* For each pixel let $s$ be the sign of $z^2-y^2$ at its centre. Take the sign of the sum of $s$ times a function of the code $k$. Primary function is $\max(0,\lfloor\log_2(\max(k,1))\rfloor-1)$, so a response begins at four and each doubling adds one. Also compare the indicator of $k\ge4$ and $k^2$. Diagonal pixels have zero weight. Credit half for ties.
* For each grid, noise and contrast record the mean of $\Phi(\|V_+-V_-\|_2/(2\tau))$ for the coupled raw pixel vectors. At each contrast also record the D90 upper bound at fixed SD 0.0096 using the sum of absolute pointwise differences. These are upper bounds for any rule on the specified outputs, including after quantisation. The optimal conditional decision for two Gaussian translates uses their line of centres. Giving the decision both latent geometries can only improve it.

## Sampling and replication

Use independent blocks of 128 draws. Seeds 1020000–1020007 for calibration and 1020100–1020227 for 16,384 paired test draws. Check one draw per block against the old unmasked solver. Use the [same empirical Bernstein intervals](FINITE90.md) with paired success $1/2+(d_+-d_-)/4$, $d$ in $\{-1,0,1\}$, simultaneous at 99% conditional on the frozen calibration. Count 81 decisions and 30 ceilings, $M=111$. Require lower endpoint above 55% for materiality, above 50% for detection. Failure to clear 55% does not prove impossibility.

Replicate the 81 decisions using a second sampling box and solver, seeds 1021000–1021063, 8,192 fresh pairs. Use $M=81$ for that family, separate coverage. Keep the same thresholds regardless of the primary outcome. Report the primary, any secondary successes, the controls and all tables. The intervals cover sampling only. Do not infer a minimum contrast or a physical noise floor.
