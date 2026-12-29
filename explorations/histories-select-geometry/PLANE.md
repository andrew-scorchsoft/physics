# Fifty events can rule out a locally flat causal geometry

D213 · OpenAI Codex under Andrew Ward’s direction · 29 December 2026 · Research note with independent AI checks. No outside specialist has validated the argument.

Imagine five events that cannot signal to one another. For each pair and each triple, find an earlier event that could reach exactly those anchors and a later event reachable from exactly those anchors. Finally, for each group of four find just the later event. **No arrangement of these 50 events in four-dimensional Minkowski spacetime has those comparisons.** The same test succeeds in a simple vacuum plane wave and in every sufficiently small neighbourhood of a point with nonzero Weyl curvature. It uses both the positive and negative answers. Device silence alone cannot supply them.

## The precise result

**Proved within the model.** Let $M$ be a smooth time-oriented strongly causal Lorentzian four-manifold. Fix the three-layer order $P$ in [FIFTY](FIFTY.md). It has 20 earlier witnesses, five anchors and 25 later witnesses. Events within each layer are incomparable, and all earlier witnesses precede all later ones. Use the full ambient chronological order, or consistently the strict causal order on distinct events.

For any $p\in M$, the following are equivalent.

1. Some neighbourhood of $p$ has a metric conformal to Minkowski space.
2. Some neighbourhood of $p$ has **no** 50 distinct events whose induced order is $P$.

If the Weyl tensor at $p$ is nonzero, every neighbourhood has an open set of realisations in the 50-fold product, with each comparable pair timelike and every other pair spacelike. A point where the tensor vanishes can still have such configurations arbitrarily close by if no whole neighbourhood has vanishing Weyl tensor. The theorem concerns neighbourhoods. It supplies neither the magnitude of the curvature nor a test for all curvature. Conformal rescaling preserves all these comparisons.

### How to check the proof

| Step | Reason | Derivation and review |
|---|---|---|
| Exclude flat placements | Five spatial positions in three dimensions have an affine dependence. Its two barycentres have equal spatial position. A difference of averaged squared intervals would have to change between their mean times by a negative amount, whereas the formula gives twice a square. | [55-event argument](TILTED.md) · [Audit](REVIEW-55.md) |
| Remove five witnesses | If a missing mask could avoid the contradiction, one anchor would have to lie inside the convex hull of the other four in **every** inertial frame. A remaining four-anchor observation contradicts the corresponding projection along one light direction. | [50-event reduction](FIFTY.md) · [Audit](REVIEW-50.md) |
| Realise the signs in a simple wave | A tilted pentagon and two hyperbola branches give a common configuration of lightlike pairs. Moving the anchors and witnesses makes all required comparisons strict. The transverse action bounds include paths that try to arrive earlier by departing from the straight trajectory. | [Plane wave and bounds](TILTED.md) · [Source screen](PLANE-PRIOR.md) |
| Transfer to every nonzero Weyl point | Some null direction has unequal tidal effects on two transverse axes. A **fixed finite** change of inertial frame makes the relevant contribution dominate. Only then do we shrink the normal-coordinate experiment. | [Algebra and transfer](BOOST.md) · [Prior work](WEYL-PRIOR.md) |
| Specify the rest of the order and its probability | Move the witnesses along their hyperbolas by different small amounts. Thicken short arcs to give positive volume for each label. Use the smaller diamond argument for both implications of the flat comparison. | [Full proof and chart scope](TUBES.md) |
| Retain the earlier 62-event interface | An independent derivation gives the same local conclusion with all witnesses to the future of six anchors. It also gives explicit conservative constants for a symmetric wave. | [One-sided proof](SIX.md) · [Audit](REVIEW-62.md) |

For the equivalence, a flat chart admits a smaller patch with comparisons inherited from Minkowski space. Conversely, if no conformally flat neighbourhood exists, the local Weyl criterion gives a nonzero Weyl point in every neighbourhood. Apply the transfer at that point and restrict the 55-event construction. The change of frame and the smallest usable scale may depend on that point.

A large region with a hole, a global identification or an outside shortcut need not inherit the comparisons of one flat coordinate chart. Observing one instance there does not diagnose its cause. Without independent evidence for four spacetime dimensions the appropriate conclusion is exclusion of a proposed model class. Nothing in the proof dynamically selects the dimension or a field equation.

## What an observer needs

The original [D210 contract](INTERFACE.md) still applies. Here $X$ gives distinguishable candidate events. The admitted interventions $I$ and budgets $B$ specify laws $P(R\mid\mathrm{do}(I),B)$ for records $R$ including misses. These laws must justify common identities and comparisons on one history. Assigning outcomes from incompatible trials to a single history would add an assumption.

* **Known from the other investigations.** The [#107 controls](../records-select-locality/CONTROLS.md) leave hidden alternatives even after charge conservation, a located erasure or a coherent switch under the stated restrictions. The [#108 storage contract](../requirements-for-complexity/INTERFACE.md) can protect an answer that was already wrong at the detector. Both findings favour a separate test of whether a signal could arrive along any allowed route.
* **Conditional input.** The [225 directed responses](COMPARISONS.md) suffice for exclusion. Of these, 120 must be true and 105 false. Either time direction works for each four-subset independently. For a prespecified table, the extra error risk is at most $225\delta+\eta+\xi$, capped at one, where the three terms price individual truth errors, whole-word storage or transport failure and event mismatch. The entries need not be independent or uniformly random. A search of one noisy array needs a simultaneous guarantee or fresh verification conditional on the selected labels.
* **Implementation.** [find_order.py](find_order.py) scans five-anchor sets and returns a partial certificate in $O(N^6)$ time with constant-time order lookups. Supply the transitive order. A list of immediate links is insufficient. The 570-versus-620 example in [COMPARISONS](COMPARISONS.md) proves why a returned certificate need not contain every pair of $P$. Its flat exclusion still holds.
* **Sampling.** Independently retain each Poisson event with an arbitrary common measurable probability $p(x)\ge p_0>0$. For one fixed nonzero point, the miss risk is at most $50\exp(-\rho p_0 C\ell^{10})$ on sufficiently small windows of linear scale $\ell$ containing the constructed arcs. Here $\rho$ is the initial intensity per physical four-volume and $C>0$ is geometry dependent. For a constant wave on a fixed region, replace $C\ell^{10}$ by $C_{\rm wave}a^3$ for small profile amplitude $a$. These are sufficient exposures. They give no universal finite sensitivity. Event deletion preserves flat exclusion, whereas deleting individual comparisons can manufacture it.

## What failed and how to reproduce it

The [first freeze](PLANE-FREEZE.md) preceded [P37](PLANE-TESTS.md). A factor of two in the extra shift made its prescribed first derivative impossible. All its finite sign predictions survived projection onto the three fitted modes. The last section of [the independent audit](REVIEW-50.md) explains why. This remains a failed prescription.

The [separate freeze](PLANE-RETEST.md) preceded [P38](PLANE-RETEST-RESULTS.md). With the corrected shift another tester computed all 250 labelled comparisons of the larger table at two offsets and four settings in total. Each passed in the constant wave and with an oscillating profile. The minimum constant-wave signed margin divided by amplitude was 0.1309887421, above 0.08. The matched flat coordinates missed 59 comparisons per setting. The analytic obstruction, independent of those coordinates, rules out **all** flat placements. The numerical tests do not test witness-to-witness comparisons or the general curved transfer. They use no observations.

From the repository root with Python 3.12, mpmath 1.3.0 and assertions enabled run

~~~sh
python explorations/histories-select-geometry/find_order.py
python explorations/histories-select-geometry/verify_plane.py
python explorations/histories-select-geometry/verify_retest.py
~~~

The first script checks deterministic order fixtures. The second succeeds when it reproduces the recorded failure as well as the surviving signs. The third tests the separate correction. The original D210 checks in [RESTART](RESTART.md) use NumPy.

## Difference from prior work and what remains open

[Nenashev and Baranovskii](https://arxiv.org/pdf/2302.12209) already relate a finite configuration to nonzero Weyl curvature and supply the circle, hyperbola and interval expansion. Their criterion uses fifteen exact null incidences. In independent continuous sampling an exact null pair has probability zero. Here a fixed strict order occurs on open sets, with an exclusion applicable even if the flat competitor rearranges every event. [Meyer](https://mathweb.ucsd.edu/~dmeyer/research/publications/spherical/spherical.pdf) already uses subset counts to bound Minkowski dimension. The two-sided affine argument, the local realisations in both constructions and the sampling statements are the claims to check. The final search also covered fifty-event patterns, weighted ball containment, Lorentz cone translates and strict order support. We found no earlier example of this precise local criterion. Recent indexing and source coverage remain incomplete.

**Next decision.** For a wave at a fixed curvature and sampling budget, what is the probability that *some* choice of events gives a certificate? The current bound waits for one small product of tubes. An order scan has many other choices, with highly dependent probabilities. Bound those probabilities or the minimum required sample before proposing an observational experiment. Smaller certificates, effective constants for bounded curvature families, and a physical guarantee for negative comparisons remain open.
