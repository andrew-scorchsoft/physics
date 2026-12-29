# Why noise blows up on a random spacetime, and how to stop it

Andrew Lee Ward · Version 11, 29 December 2026 · AI-assisted working paper for external review

[Gravity 13 (PDF)](why-noise-blows-up.pdf)

Some physicists suspect that space and time are made of separate points, scattered at random. A wave crossing such a spacetime gets jostled by the scatter. Does the jostling stay small?

1. **For a wide class of rules it doesn't.** Take flat spacetime, and a wave rule that works out each value from earlier ones. For the point and compact sources in Theorem 2 and Corollary 3, the variance across sprinklings grows at least exponentially at late times, however weak the noise.
2. **The average field won't warn you.** We give two fields in one space dimension with exactly the same average. The noise dies away in one and explodes in the other. The only difference is how the mass was put in.
3. **There's a way out, for a free field.** Build the mass into the rule from the start. Adding it one collision at a time almost always fails.

**What isn't ours.** [Shigeo Kaneko](https://doi.org/10.5281/zenodo.23091783) saw this growth in simulations in October 2026, found signs that noise in the counts is the main contributor, and asked for the cause. [Shivangi Gupta](https://github.com/pikaism/Causal-set-wave) had seen a field blow up in one space dimension a week earlier, and suggested that noise was being multiplied. [Balan and Ndongo](https://arxiv.org/abs/1505.04167) had proved a cousin of the growth theorem in one space dimension. We add a proof for every dimension from two up, the reason, and the way out. We found no earlier example of those.

**No specialist has checked this.** AI wrote it and AI refereed it. It's a useful result for people who build discrete spacetime theories, not a breakthrough.

## What a typical observer sees

Section 8 fixes a single late observation point. In four-dimensional Minkowski spacetime with fixed density and nonzero exponentially decaying count weights, the magnitude of the point response exceeds $e^{\sigma T}$ for some $\sigma>0$ with probability tending to one. Theorem 12 also allows the interval to be centred anywhere, including at the mean. This includes each fixed nontrivial smearing in equation (4). For a sampled compact source the conclusion requires at least one active point. Without that condition the limiting probability of a small response is exactly the probability of missing the source.

For the point source, Theorem 13 gives a deterministic positive finite rate $g$. For every $\delta>0$ the magnitude lies between $e^{(g-\delta)T}$ and $e^{(g+\delta)T}$ with probability tending to one. This includes signed weights. At fixed weights, multiplying the density by 16 doubles the rate. Varying the smearing changes the weights too.

For the two rules at $\epsilon=0.03$, Theorem 14 bounds $g\ell_k$ by 1.38 for six layers and 1.28 for eight. Both bounds also control the upper exponential rate of the root mean square and, almost surely, the upper rate over all late times on one fixed ray. These separate ceilings cannot tell us which actual rate is larger.

## What changes at weak noise

For both signed count rules the typical log rate and both late-time RMS exponents have leading term $c\sqrt{\epsilon}$ per nonlocality length. Theorem 15 on page 7 gives the answer. The general lower bound in Theorem 4 still applies more widely.

| Rule | Certified range for $c$ |
| --- | --- |
| Six layers | 1.259323971 to 1.259323973 |
| Eight layers | 1.039822804 to 1.039822806 |

A fourfold reduction of $\epsilon$ halves the rate to leading order. At sufficiently weak noise the six-layer rule grows faster. We cannot use this calculation to order the rates at 0.03. The coefficients concern an inserted source and receiver, not the onset of Kaneko’s tube signal.

Appendix J uses the linked D49 and D51 estimates. The mean-square argument does not require a Gaussian limit. Typical growth needs the separate argument that transfers a large central response to the prescribed endpoints. The result also gives a joint limit for any deterministic $T\ge L\log^2 L$, with $L=1/\sqrt{\epsilon}$. It gives no simultaneous bound at all such times on one cloud.

## When the mass changes

Most masses come from a Higgs field, which can change. Section 9 gives a rule that uses only the order of the points and the mass at each one.

- **In two dimensions** its average is exactly right for any bounded mass. If the mass switches a few times, or drifts one way, the noise can't grow exponentially. It fails at a wall standing still in space, and for a mass that goes up and down for ever.
- **In four dimensions** it's only roughly right. It helps when the mass is well below the grain scale and the source and detector are spread out, and it fades with time.
- **You can't have everything.** In two dimensions, a rule that's exactly right for *every* mass, including flicker finer than the points, must be hopelessly noisy for some of them. That isn't a no-go for grainy spacetime. The section lists the ways out.
- **Two warnings about our own rules.** They go wrong in an expanding universe, because counting points is a poor clock there. And in four dimensions the average drifts slowly even in flat spacetime, which one extra number mostly cures.

The method, called parametrix, is known in probability. We found no earlier example on a causal set. [Records and searches](../../../explorations/changing-mass/README.md).

## Versions

No theorem's statement has been withdrawn. Versions 1 to 10 are from 27 December 2026.

- **Version 11, 29 December 2026, this one.** Adds Section 9, on masses that change, with two warnings about our own kernels. [A cold reader](reviews/referee-11.md) found no wrong formula in the draft, but 20 places where the wording, a condition or a credit needed fixing. The fixes are in, and only the drafting agent has read them since.
- **[Version 10](https://github.com/andrew-scorchsoft/physics/blob/596ec8e0/papers/gravity/gravity-13/why-noise-blows-up.pdf).** Says that a largest boost isn't a cure by itself, with a one-line example. Credits Bombelli, Henson and Sorkin. No theorem changed. Three agents checking [another idea](../../../explorations/one-cause/README.md) found both gaps.
- **[Version 9](https://github.com/andrew-scorchsoft/physics/blob/5c6dd06/papers/gravity/gravity-13/why-noise-blows-up.pdf).** Five fresh referees read the whole of version 8 and [found no error in a theorem](reviews/referee-10.md). It corrects claims that went too far, above all that noise breaks up every bound state. It adds [a simulation of the point response](../../../explorations/named-problems/final-checks/typical-values/point-response/README.md) and our weakest comparison with Kaneko's runs, and keeps [the notes that Theorem 15 needs](supplement/README.md) with the paper.
- **[Version 8](https://github.com/andrew-scorchsoft/physics/blob/445a945/papers/gravity/gravity-13/why-noise-blows-up.pdf).** [Appendix J](weak.tex) gives the sharp leading weak-noise rate for both count rules. [Proof and certificates](../../../explorations/named-problems/final-checks/typical-values/weak/README.md) · [Review](reviews/referee-9.md).
- **[Version 7](https://github.com/andrew-scorchsoft/physics/blob/0bda971092217a16ab93fcbd55636435d38bf6a7/papers/gravity/gravity-13/why-noise-blows-up.pdf).** [Appendix I](signed.tex) keeps cancellations in the mean and accounts for shared points between intervals. [Certificates and limits](../../../explorations/named-problems/final-checks/typical-values/d48.md) · [Review](reviews/referee-8.md).
- **[Version 6](https://github.com/andrew-scorchsoft/physics/blob/d2c138b19a08a9a396eb5bb5d239da213886c84e/papers/gravity/gravity-13/why-noise-blows-up.pdf).** [Appendix H](limit.tex) proves Theorem 13 and gives a formula and [upper bounds](../../../explorations/named-problems/final-checks/typical-values/bounds.md). [Matched fits](../../../explorations/named-problems/final-checks/typical-values/comparison.md) show how signs affect Kaneko’s finite-time statistic. See the [review and corrections](reviews/referee-7.md).
- **[Version 5](https://github.com/andrew-scorchsoft/physics/blob/5688867d22191612dc70b026f0e71640331d1578/papers/gravity/gravity-13/why-noise-blows-up.pdf).** Section 8 gives Theorem 12. [Appendix G](rate.tex) treats signed weights by splitting the interval and retaining the effects of paths that jump over boundary points. See the [review](reviews/referee-6.md) and the [separate limiting-rate proof for nonnegative weights](../../../explorations/named-problems/final-checks/typical-values/NONNEGATIVE.md).
- **[Version 4](https://github.com/andrew-scorchsoft/physics/blob/716d035/papers/gravity/gravity-13/why-noise-blows-up.pdf).** Section 8 and Appendix F give two bounds on the probability of a small field. The [checks](reviews/referee-5.md) cover both the four-edge construction and the argument with many successive bends. [Working notes and prior work](../../../explorations/named-problems/final-checks/typical-values/README.md).
- **[Version 3](https://github.com/andrew-scorchsoft/physics/blob/7f9da1c/papers/gravity/gravity-13/why-noise-blows-up.pdf).** Section 5 now says that the late rise in Kaneko's signal leans on the last time window, which Kaneko had already explained, and that we don't explain the onset they saw. The other changes are small points of wording. A [fourth referee](reviews/referee-4.md) checked the version 2 corrections and asked for these.
- **[Version 2](https://github.com/andrew-scorchsoft/physics/blob/7a8d39e/papers/gravity/gravity-13/why-noise-blows-up.pdf), the one emailed to Kaneko.** It corrected a false inequality in the proof of Theorem 4, gave Theorem 2 and Corollary 3 for the variance as well as the mean square, and compared the same time windows for both measures of Kaneko's run.
- **[Version 1](https://github.com/andrew-scorchsoft/physics/blob/853bbea/papers/gravity/gravity-13/why-noise-blows-up.pdf).**

## Limits to know about

- Flat spacetime and a classical field only. Summing over many causal sets, as a quantum theory would, might cancel the growth.
- At fixed positive noise we have no tight numerical value for the signed rate, onset time or prediction for the median signal in Kaneko’s tube. The proof concerns convergence in probability. Only the regularised log rate has a moment convergence statement.
- Theorem 15 establishes the leading square-root law for two lists. A matching upper bound for arbitrary lists in Theorem 4 remains open. Between ε = 0.05 and 0.3 our simulated rates rise faster than that law, as Kaneko's do.
- **Forces aren't solved.** We can prove safety only for forces that stop, or that barely scatter the field. In a well that binds, the mean square grows, but rare sprinklings drive it. The median hardly moves.

## Check it

You need Python 3 with NumPy, SciPy, mpmath and Matplotlib, a C++ compiler, and LaTeX for the PDF.

```bash
cd ../../../explorations/named-problems/final-checks
python3 typical-values/check_switches.py
python3 typical-values/check_split.py
python3 -I typical-values/bounds.py
python3 -I typical-values/check_upper.py
python3 -I typical-values/weak/upweak.py
python3 -I typical-values/weak/upweak_enclose.py
python3 -I typical-values/weak/weak_switch.py
python3 -I typical-values/weak/upweak_rate.py
cat numerics/README.md               # what each script checks
cd numerics && python3 theory2d.py   # the exact numbers in Theorem 1
python3 figure.py figure.pdf         # the figure
```

| Folder or file | What it holds |
| --- | --- |
| `noise.tex`, `changing.tex`, `typical.tex`, `rate.tex`, `limit.tex`, `signed.tex`, `weak.tex`, `*.pdf`, `build.sh` | The paper |
| [supplement](supplement) | Five working notes that the proof of Theorem 15 needs |
| [reviews](reviews) | What the AI referees and the source check found in this paper, and what we changed |
| [final-checks](../../../explorations/named-problems/final-checks) | The checks made before writing: searches, referees and second calculations |

## What to try to break

1. **Theorem 2.** Find a rule in the class, with an average that isn't zero everywhere, whose mean square stays bounded.
2. **Theorem 6(b)**, the most intricate proof. Find a power series with a finite, non-zero radius of convergence whose noise doesn't grow.
3. **Theorem 10.** Look for a way to jump over a mark in Appendix F.6, or a dependence on a hidden coin in the tests of F.7.
4. **Theorem 12.** Check whether dropping the selection indicator in (G6) really gives the required independent child laws and whether the errors contract in G.6.
5. **Theorem 13.** Test the exposure order in H.6, including which events remain measurable, and the uniformity of both endpoint transfers in H.7.
6. **Theorem 14.** Check the skipped marks in I.1, the shared volume in I.3 and the Poisson comparison converting the integral to a pointwise estimate in I.4.
7. **Theorem 15.** Test the weighted all-order comparison in J.3, the choice of pairs before thinning in J.5 and the cost of jumps that skip both inner points.
8. **Theorem 16.** Find a bounded mass for which the average is wrong, or a switch in time for which the noise beats the bound in (b).
9. **Our literature search.** We couldn't search MathSciNet, and the literature on random wave equations is large.
