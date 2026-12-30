# Q-REFEREE: does gravity's 1PN limit set a floor on wave power?

D263 · 29 December 2026 · Claude Code agent, hostile referee and tester. No specialist has checked this.

## Short answer

| Item | Verdict |
|---|---|
| C, $P\ge P_{GR}$ | **Fine, and stronger than claimed.** Only the *tensor* speed must be $\le c$. Published formulas agree |
| A, "impossible" | **Fatal as worded.** Counterexample below |
| B, $1+\frac54\xi$, excluded by pulsars | **Fatal as worded.** The inequality is right under a positivity condition that the headline omits |
| "Local, speeds $\le c$" | **Wording, essential.** Influence, not just waves, must stay in a cone |
| "$1/8$ at $2c$" | Fine, and due to the tensor speed alone |

## The core, re-derived (PROVED under its assumptions)

Notation as in L-BLIND: $n=\omega/k$, exchange $F/k^2$, tensor residues $z_a$, vector residues $w_a$.

1. *A uniform stress has no direction.* If influence stays in a cone, the response to a compact conserved source is analytic at $k=0$ for fixed $\omega$ in the upper half plane. Scale-freedom makes it $1/\omega^2$ times an isotropic tensor. Only $T_{ij}T_{ij}$ and $T_{ii}^2$ exist, parity-violating or not.
2. In components, $T_{ij}T_{ij}$ contains $\sigma^2+2n^2g_\perp^2$. So the vector response tends to $-2Z$, with $Z=\sum z_a$.
3. Therefore $F_1(0)=-2Z+\sum w_a/c_a^2$. In PPN terms, with $\gamma=1$, $F_1(0)=-2(1+\alpha_1/8)$.
4. The tensor power alone is $\sum z_a/c_a^3$, and every other channel is non-negative. If each tensor speed is $\le c$,

$$\frac{P}{P_{GR}}\ \ge\ Z\ =\ 1+\frac{\alpha_1}{8}+\frac12\sum_a\frac{w_a}{c_a^2}\ \ge\ 1+\frac{\alpha_1}{8}.$$

No constraint classification, scalar matching or limit on scalar and vector speeds is needed. GW170817 gives tensor speed minus $c$ between $-3\times10^{-15}$ and $+7\times10^{-16}$ (arXiv:1710.05834, abstract). So the speed input is measured, if all tensor modes share it.

**Attacks**

| Attack | Result |
|---|---|
| Continuum, not poles | Fine: positive measure, linear argument. Modes with $0<c_a\lesssim v_{\rm orbit}$ must be absent, or "$n\to0$" is not what 1PN tests see |
| Compact $q_{ij}$ | Fine at leading order; field stress has tails, see below |
| Contact terms | Finite polynomials allowed. A constant in $F_2$ (instantaneous tensor field) breaks step 1 |
| Positivity with constraints | Needed only at poles with $c_a>0$, where it means positive wave energy. Fine |
| $\langle A,B,D\rangle$ | Each mode gives $\frac13p^2+\frac52\xi(\frac p3+r_\tau)^2\ge0$. Fine |

**A local action is not enough (PROVED).** Take elliptic fields only: two scalars and a vector with no time derivatives. `q_ref_counter.py` (b) shows that they reproduce GR's 1PN exchange exactly. They have no waves, so $P=0$, but their influence is instantaneous. The theorem must say *causal*, not only "local".

**Binding stress.** 1PN data don't test the field-stress coupling of $T_{ij}$, which enters exchange at 2PN. Universality there is a real assumption. In C it can be weakened. Let the constrained field couple to the conserved total $J$, and let extra $c_a>0$ fields couple to matter stress and field stress in any ratio. In each harmonic the extra tensor source is $xJ$. For real $x$ this is a linear theory with the same $F_1(0)$, so step 4 applies. For complex $x$, or $J=0$, the power is no smaller. C survives (PROVED in outline, unchecked). Strong-field charges are not covered.

**Uniqueness.** At $e>0$, a scalar coupled to stress plus a tuned field-stress term can be silent, so "equality only for GR" needs universal coupling.

## Counterexample to A and B (exchange PROVED here; mechanism KNOWN)

Take Einstein's action, delete the lapse, and keep the shift. Only the momentum constraint remains. Then delete the shift too: no constraint remains.

`q_ref_counter.py` (a) solves both. For sources that switch on, **the exchange equals GR's exactly**: $F-F_{GR}=0$ in each sector. So $P=P_{GR}$, not $1+\frac54\xi$, and A isn't empty.

The reason is conservation. The missing constraint becomes a quantity frozen at each point. If it starts at zero, it stays zero. This is constraint propagation, so it holds nonlinearly until the coordinates fail. Mukohyama, arXiv:0905.3563, publishes the case with shift: at $\lambda=1$ the infrared equations are Einstein's plus dust, $\rho^{HL}n_\mu n_\nu$, whose density is "just an 'integration constant'".

Which assumption fails?

- For A, the vector sector is healthy: positive kinetic energy and zero stiffness. A static momentum current makes the medium flow for ever, and that gives $F_1(0)=-2$. L-BLIND excludes it only through $0<c_a$, which the claim I was given omits.
- For B, the static $(\rho,\tau)$ response isn't positive. The kinetic matrix without lapse or shift has one negative direction. For arbitrary initial data the energy is unbounded below, because the frozen dust can be negative. With non-negative dust it is GR plus ordinary dust.

**What survives.** Suppose energy is bounded below for *all* data, no field is elliptic in the scalar sector, and all speeds are $\le c$. Zero-stiffness modes can't supply $F_{0\tau}(0)$ or $F_{00}(0)$ while keeping $F_{\tau\tau}$ finite. So $F_{\tau\tau}(0)\ge\frac12$, and L-BLIND's inequality gives $1+\frac54\xi$. I rechecked it mode by mode. This covers A and B together. Whether any local theory reaches it is open. Perhaps none: the usual relabelling-invariant curvature term gives the conformal mode negative stiffness (CONJECTURE).

Khronometric gravity has an elliptic lapse equation, so it belongs in C.

## Test on published theories (NUMERICAL)

`q_ref_aether.py` derives $F$ from the quadratic Einstein-aether action and compares its residues.

**Formula traps.** Foster's e-print (gr-qc/0602004, 2008 version) prints $c_{14}=c_1-c_4$, but its own $\alpha_1$ needs $c_1+c_4$. Its $Z$, eq. (ZZZ), has an extra factor 2. Blas and Sanctuary (1105.5149, footnote) call this a typo in a related Foster paper, and Yagi et al. (1311.7144) omit it. My derivation agrees with Yagi et al. for the quadrupole and monopole terms, $G_N$ normalisation, $F_1(0)=-2(1+\alpha_1/8)$ and the sum rule: 300 random parameter sets, worst mismatch $3\times10^{-7}$. Sensitivities are zero.

| Scan | Result |
|---|---|
| Aether, $\alpha_1=\alpha_2=0$, 50,000 healthy points | All have tensor speed $>c$. 15,186 have $P<P_{GR}$; lowest 0.096. Monopole zero |
| Aether, free $\alpha$, tensor $\le c$, 68,042 points | $P_{\rm circ}\ge1+\alpha_1/8$ always; smallest margin $2\times10^{-7}$. In 49,223 a scalar or vector is faster than $c$ |
| Same, tensor $>c$ | 297,740 below the floor |
| Khronometric, free $\alpha$, tensor $\le c$, 375,848 points | No violation |
| Khronometric, $\alpha=2\beta$ | Stability needs $\beta>0$, so tensor speed$^2$ is $1/(1-\beta)>1$. $P$ falls to 0.098 |

With both $\alpha$s zero, the "all speeds $\le c$" test is **empty**: only GR is healthy there. The free-$\alpha$ scan is the real test, and passes. For $e>0$ the monopole only adds.

I did not test Rosen's theory. Brans-Dicke with vanishing coupling is trivially GR.

## Are the pulsars a fair test of B?

For the exact kernel $F_{GR}+\frac12T_{ii}^2/(1-n^2)$, yes. The extra term changes the orbit only at 2PN, so masses from other timing effects stand. The excess is $5.9\times10^{-4}$ for the double pulsar; the 95% test is $1.3\times10^{-4}$ (arXiv:2112.06795). For Hulse-Taylor it is 0.0147, against $0.9983\pm0.0016$ (arXiv:1606.02744).

I tried to hide the excess by adding $\lambda$ times the binding-stress density to the scalar's source. The monopole then scales as $(1-\lambda)^2$. But each star gains a charge from its binding energy, and dipole waves follow. Estimated for the double pulsar, the least excess stays at $5.9\times10^{-4}$.

For "momentum constraint only" as a class, no: the counterexample gives GR's decay.

## Strongest statement I would sign

> Take a linear, isotropic, scale-free medium whose influence stays in a finite cone. Let it couple universally to conserved totals, and let its waves carry positive energy. If its frame dragging is Einstein's and no tensor wave outruns light, a slow binary radiates at least Einstein's power. In general the floor is $1+\alpha_1/8$ (for $\gamma=1$).

**Can gravity be a medium?** This doesn't forbid it. A medium with Einstein's frame dragging must carry tensor waves of at least Einstein's strength. The vector sector needs either an exact constraint, or zero stiffness to spatial relabelling so that the constraint is frozen in from the start. Pulsars can't tell these apart. "Only Einstein's two exact laws pass" should be withdrawn.

**Leaves open:** strong-field charges; a full proof for unequal field-stress couplings; whether any all-data-stable medium without a mass law exists.

**Verdict:** C alive in the stronger form; A and B dead as worded. **Chance that a further round gives something specialists would use:** 35/100. Chance that the signed statement is right: 88/100.
**Best next calculation:** the floor with neutron-star sensitivities, using the strong-field $\hat\alpha_1$.
**What would change my mind:** a causal, positive theory with tensor speed $\le c$ and $P<1+\alpha_1/8$.
