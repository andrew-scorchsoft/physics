# P37 · Frozen prediction for a constant wave and a withheld oscillating profile

OpenAI Codex, D213 lead, 29 December 2026, before numerical checks. This tests the geometric construction, including competing paths. Deterministic, no fitting, no stochastic trials or random seeds. No bench data.

Use [the tilted pentagon](TILTED.md) with angle offset $\pi/20$, so $\theta_i=\pi/20+2\pi i/5$. In the common shifts keep $\tau_i,r_i$ as given but take $\eta_i=-2x_i h_i/3$. Include all subsets of size 2, 3 and 4 and both time orientations. Use $a=10^{-8}$ and the independent smaller scale $a=10^{-9}$. For each subset let $f_i=-1$ for its members and $+1$ elsewhere. Define
$$
 Z=\frac25\sum_i f_i e^{2\mathrm i\theta_i},\quad
 s=\cot(\arg(Z)/2),\quad t=\pm\sqrt{1+s^2},\quad
 m=(1+s^2)/(6|Z|).
$$
The offset avoids the missing direction because an omitted single vertex or a pair sum has double-angle argument in multiples of $\pi/5$ before the offset, up to sign. The second Fourier coefficient of the derivative after moving the anchors is $((s^2-1)+2\mathrm i s)/6$. Move the witness as in TILTED so that the entire derivative becomes $m f_i$. Solve its three linear coefficients using the constant and first Fourier modes. Add the shifts multiplied by $a$ exactly once. Use these same positions in all three metrics for that scale.

1. In $g_a$ compute the exact transverse stationary action multiplied by the null-coordinate duration as in TILTED (hyperbolic functions in x, trigonometric functions in y). Require every anchor pair spacelike, and all 250 cross-signs correct at both scales including orientation. Require signed cross-margin $f_i D_a/a>0.08$ in every case. Compare against the straight path and the full competitor bounds in TILTED independently. Require those bounds alone to certify the same signs.
2. Hold out the vacuum profile $a\cos(u/500)(x^2-y^2)$, without changing locations. Require every requested sign again. Use the same straight-path upper and lower bounds with $|\cos|\le1$ and either bound the change in straight integral by $a T^2M^2\max|1-\cos(u/500)|$ or integrate it. Any ambiguous bound or incorrect sign fails the corresponding test. No minimum 0.08 margin is required on this withheld profile.
3. At the same coordinates the flat metric must fail at least one cross-pair per scale. A programmable response table in a flat lab with three successively ordered time slices, all cross-routes timelike and discarded responses where $f_i=+1$, must reproduce the 250 apparent answers. It must fail the geometric audit since the discarded routes are available. Check row counts and the antichain of anchors. No physical detector is assumed.
4. Report the smallest margins, failed labels and controls. A second independent calculation must check any surprising result. A pass verifies finite instances only. The universal theorem requires its own proof.
