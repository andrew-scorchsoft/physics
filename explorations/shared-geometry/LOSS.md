# How much shared loss can pass for a change of metric?

D197 · 28 December 2026 · OpenAI Codex. The physical reason for this check is simple. A clock or a curvature test will not benefit from a larger sample if a common failure mode can imitate its entire signal. The [earlier search](PRIOR-COUNTS.md) covers conditional capture. Dependence sensitivity is established in capture–recapture, e.g. [Sun et al., §6.2](https://arxiv.org/pdf/2008.00127) use odds ratios and [Dulce Rubio and Kennedy](https://arxiv.org/pdf/2407.03539) study conditional log-linear restrictions. We use the established **joint-to-product ratio** (see [the coefficient of source dependence](PRIOR-FINAL.md) and [the scope check](REVIEW-LOSS.md)) and transport its log uncertainty through the geometry.

## Exact ambiguity at the level of laws

Keep the full-support, fixed-density hypotheses of [RIGIDITY](RIGIDITY.md), but allow dependence between captures of the same event. Let $p,q$ now be the marginal probabilities, $j$ the joint probability, and suppose all three are positive almost everywhere. Give the experimenter a calibrated bound

$$
|\log(j/(pq))|\le\eta.
$$

Exact matching and the induced orders still determine the common conformal geometry and transport the measures $A,B,C$ on it, now with $C=\rho j V$. The measure

$$
dW=\rho^{-1}(dA/dC)(dB/dC)\,dC=(pq/j)\,dV
$$

is invariant under every such identification. The possible physical volume forms are **exactly** the smooth positive volume forms in this conformal class with

$$
 e^{-\eta} W\le V\le e^\eta W,\qquad \rho V\ge A+B-C .
$$

Indeed the bound and nonnegative missed probability are necessary. Conversely take a candidate smooth form, rescale the metric conformally to realise it and use the densities of $A-C,B-C,C$ relative to $\rho V$ as probabilities of the visible marks, assigning the balance to 00. Positivity, normalisation and the calibrated ratio follow, and the entire marked observation law agrees. This argument assumes no other restrictions on the probabilities or free clock. In particular two compatible volumes can differ pointwise by a factor at most $e^{2\eta}$, so proper times along corresponding timelike curves and time separations differ by factors in $[e^{-2\eta/d},e^{2\eta/d}]$. The latter follows by taking suprema over the same causal curves. A known proper-time reading would be extra information.

**Sharpness.** Start with any admissible smooth reference volume $W$ on a finite globally hyperbolic spacetime. Set $A=B=\rho t W$ and $C=\rho t^2 W$ with $t=e^{-\eta}/4$. Then $2t-t^2<e^{-\eta}$. Both constant extremal volume forms, and every smooth multiplier of $W$ in the displayed interval, give the same laws. Constant rescalings attain both time factors. The two extremal total volumes force worst absolute estimation error in expectation at least $W(M)\sinh\eta$, even at infinite density, by the triangle inequality. Arbitrary bounded conformal variation need not bound derivatives or curvature.

## What one finite archive pair estimates

Assume separately that $p,q,j$ are Lipschitz in the matched profile and bounded away from zero, with the same global packing condition as in [VOLUME](VOLUME.md). In its proof replace $s$ by $p+q-j$, and $(u,v,w)$ by $(p-j,q-j,j)/s$. Now

$$
 1+uv/w=pq/(js).
$$

All bounds on the symmetric polynomials and variances remain valid with new class constants, since $w$ is bounded below and these are Lipschitz functions of the three probabilities. Replace the oracle summand by $pq/(js)$, also bounded. Its scaled Poisson mean is $W(M)$ and variance is $O(1/\rho)$. Thus the very same statistic estimates $W(M)$ with root mean square error $O(\rho^{-1/2})$. For $0\le\eta\le\eta_0$ its error for $V(M)$ is at most $O(\rho^{-1/2}+\eta)$ in fixed units. The constant examples above and the perfect-coverage count lower bound match this order over classes containing both subfamilies, with a nondegenerate volume range and sufficiently small $\eta_0$. In the lower example $t$ and all probabilities of detection stay bounded away from zero uniformly on that interval. This is a worst-case order, not a confidence interval.

## Which extra measurement would help?

An event-independent, trusted source can schedule a calibration even when neither archive fires. In [the three-bit test](ARCHIVES.md), write $F=8G/7$ and use the subscripts for the arms admitted. Then $p=1-F_B$, $q=1-F_A$, $j=1-F_A-F_B+F_\varnothing$. These calibrate $j/(pq)$ **at that type of port**. A classical record of the scheduled trials already gives the probabilities. The extra phase check probes coherent access. Neither identifies the miss rate on a population that treats scheduled inputs differently. A single averaged calibration cannot certify a pointwise bound in a variable geometry.

For the [shell control](REVIEW-METRIC.md), a first-order interior metric change is conformal. A location-dependent common loss can therefore mimic that component of the volume signal in the absence of independent efficiency information. Higher-order effects and independent clocks or matter records can break the comparison. No exact degeneracy between the full nonlinear gravitational theories is claimed.
