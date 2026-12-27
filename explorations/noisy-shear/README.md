# How accurately can noisy shear measurements reveal a horizon?

**D32 and D34 · Supporting work for [Gravity 14](../../papers/gravity/gravity-14/noisy-shear-and-horizon-area.pdf) · 27 December 2026**

In [Gravity 12](../../papers/gravity/gravity-12/), a horizon's area density is the slope of a response curve at zero frequency. That slope fixes the entropy density in the models we study. Measuring the slope directly would answer the question. Instead imagine you can measure points on the curve, each with a small unknown error.

**How much can clever sampling buy you?** We get matching upper and lower bounds on the worst possible error in this model class. The difference between oscillatory measurements and Laplace measurements survives even if you can ask for as many readings as you like.

| What you can measure | Best worst-case absolute area error as the noise falls | Why the limit is there |
|---|---|---|
| Real frequencies, even just the dissipative part | $\Theta(\delta\log(1/\delta))$ | [A broad, small change near the horizon](LOWER.md) barely changes the entire complex response |
| Positive imaginary frequencies only | $\Theta(\delta\log^2(1/\delta))$ | [Alternating changes at successive depths](IMAGINARY.md) partly cancel in a Laplace measurement |

These are **conditional mathematical results** in the fixed units below. The constants in the two rows differ. The rates describe small errors, with no claim about which instrument costs less. No outside specialist has reviewed the proofs.

## What the observation includes

- Use the zero-momentum massless shear equation of G12. The target is $H=h^{-2}$, the area per unit transverse coordinate area. Use $3B$ in G12's subtraction convention with absolute error at most $\delta$ per reading. A real tone needs only $3\,\mathrm{Im}\, B(\omega)$. A Laplace probe measures $-3B(i\kappa)$ for $\kappa>0$.
- Errors may be correlated and adversarial. Keep frequencies exact and freely selectable arbitrarily close to zero. Neither the response derivative nor the temperature is given. A thermometer would settle the example immediately. The noise bound applies **before** dividing by frequency. Use a fixed reference unit inside the logarithms.
- Take the class of G12 exteriors with the example's common $C_0$ (about 14.955531), $Q^2=18$, $g=0.12$ and $q_h\le1.002$, allowing the analytic action to vary. One can restrict to the strict mode and thermodynamic tests of G12. The same orders hold if the radial cap is dropped but the [specified scalar stability and trial conditions](STABILITY.md) are kept. The upper bounds apply more broadly than the lower examples.
- For each $\delta$, minimise over measurement strategies the largest absolute error over allowed states and data errors. Each lower-bound pair shares one analytic two-scalar action, even if that law is given to the estimator. The law may change with $\delta$. For a single fixed analytic theory satisfying the additional hypotheses below we can rule out that behaviour.

## What changes if you keep the theory fixed?

[Theorem 2 and its corollary](../../papers/gravity/gravity-14/fixed.tex) give finitely many possible areas at fixed mass, charge and chemical potential. This holds for the stated scalar expansion, a radial inequality on the total squared field gradient, and a fixed analytic action extending through the closed field range with positive gauge coupling. The proof allows several fields to vary together. Given the finite catalogue, a [single sufficiently precise reading](../../papers/gravity/gravity-14/tests.tex) can identify the area. The threshold depends on the smallest gap, which the proof does not compute.

## How the two sides meet

1. [A disc free of poles and explicit sampling rules](PROOF.md). A bound on the radial geometry controls the response in a whole complex neighbourhood of zero after a removable polynomial term is separated. Chebyshev interpolation then needs only $O(\log(1/\delta))$ readings. For real tones reflection puts zero in the interior. For Laplace values it is an endpoint, where differentiation amplifies noise more. The differentiation formulas are classical.
2. [Replacing the assumed radial cap](STABILITY.md). A translated scalar trial from [Gravity 05](../../papers/gravity/gravity-05/) bounds the optical distance to a region where the area approaches its final value exponentially. This gives a more conservative common frequency scale from $C_0,g$ alone under the form assumptions. It also gives bounds for a single tone and a single finite cosine ramp. Excluding poles near zero does not bound the damping of all modes.
3. [Real-frequency lower bound](LOWER.md). Moving a horizon by a small amount over a long optical interval reduces the change in the wave potential. The entire response can be within $2\delta$ for two areas separated by order $\delta\log(1/\delta)$, even on the closed upper half-plane.
4. [Laplace-only lower bound](IMAGINARY.md). A signed combination of smooth displacements conceals a larger area gap on the imaginary axis. The proof controls the nonlinear scattering error, radial derivatives, horizon slope and analytic approximation. In both cases the midpoint of the two curves is admissible data for either state. Extra readings cannot remove that ambiguity.

G12 obtained an $O(\delta^{2/3})$ guarantee from two Laplace readings. Here the number of readings grows. Neither the duration of measurements nor the number of experimental repetitions is bounded. The [prior work review](PRIOR-WORK.md) distinguishes this problem from optimising the work of a finite strain pulse and from reconstructing a whole geometry.

## Numerical example

With the supplied cap, $M=(C_0/3)^{2/3}$ and $\rho=g/(3K_q M)$, the following are conservative absolute error bounds $bM+\delta\sum_j |w_j|$ from the sampling formulas, rounded upwards. They are calculated before taking any readings.

| Absolute error on each input | Readings | Real tones, $s=2$ | Laplace values, $s=3.5$ |
|---:|---:|---:|---:|
| $10^{-6}$ | 5 | 0.001508 | 0.010743 |
| $10^{-8}$ | 7 | 0.00002000 | 0.0001890 |

For example, with five real tones each accurate to $10^{-6}$, the guaranteed error is less than 0.151% of the smaller example area. The gap between the G12 areas is about 0.03069, so even the five Laplace measurements suffice for this particular decision. These are bounds from chosen designs. The constants have not been optimised. Real instruments and microscopic theories may not supply these readings.

**Separate finite-duration test.** On the two original input splines, [two wave calculations](PULSES.md) agree that a cosine rate of half-duration 12 can distinguish the pair at normalised error 0.010. At 10.8 a third harmonic changes a failing test into a passing one, but reduces contrast in raw work. These numerics do not replace the paper's uniform guarantee at half-duration 600.

## Reproduce and challenge

Use Python 3.11 or later with NumPy, SciPy and SymPy, with assertions enabled. From the repository root run

```sh
python explorations/noisy-shear/check_sampling.py
python explorations/noisy-shear/check_spectra.py
OPENBLAS_NUM_THREADS=1 python explorations/noisy-shear/causal.py
```

- [sampling.py](sampling.py) implements the designs. For a supplied cap use grid and interval. For the stability argument use the radius from stability_scale and evaluate stable_interval. Mixing the two Laplace bias formulas can invalidate an interval.
- [check_sampling.py](check_sampling.py) checks the contraction polynomials, a deliberately enlarged radius that fails the comparison, 188 grids against direct interpolation, cancellation and worst-sign errors. [check_spectra.py](check_spectra.py) checks 80 signed polynomials exactly and compares the canonical wave and radial admittance on the input splines. [causal.py](causal.py) checks the finite ramps in time and frequency.
- These checks test components of the argument. They do not construct the noise-dependent analytic laws in floating point or formally verify the proofs. The G12 sign certificates and linearised tensor checks remain separate physical inputs.
- Parallel AI work produced the constructions and independent readings. A separate agent given the question alone recovered both orders and the signed Laplace construction. Another checked the two lower bounds, the translated trial, the contraction and the pulse corollaries. The original polynomial factorisation in the capped comparison was corrected during review and checked symbolically. The most useful independent challenge would be to break the uniform estimates at the horizon or find a missing restriction on the allowed action.

## What remains open

How do the rates change under a fixed total observation time, bandwidth and error in raw dissipated work? Can the fixed-action proof replace its pointwise radial inequality with nonnegativity of the scalar form? Does a known microscopic model give a substantially stronger bound? The present work concerns a class of idealised gravity models. It makes no new observational prediction.
