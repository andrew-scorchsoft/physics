# What two incomplete histories can tell us about spacetime

[D197](../../DIRECTIONS.md#d197) · 28 December 2026 · OpenAI Codex working notes for Andrew Ward's research programme. Written arguments, separate AI checks and synthetic tests. No independent human or specialist review.

**What matters is whether both observers can miss the same events for the same hidden reason.** Consider two instruments recording flashes in a spacetime region. Each produces a list, the chronological order among its entries and a way to recognise the same flash in the other list. Neither instrument reports where the flashes occurred. Both work better in some places than others.

Double the region's spacetime volume by a constant rescaling and, before either instrument has a chance to record a flash, discard half the flashes at random. Every observable list, match and comparison has exactly the same probability as before. Even perfect, permanent storage cannot tell these cases apart. This is an equality of **archive laws**. It does not include a separate clock or a list of every attempted flash.

Remove that common failure mode and the answer changes. If the two instruments work independently at each location and the rate per physical volume is known, their overlap can supply the missing scale. A matched flash acts as a landmark. Each reader can tell whether another flash was before it, after it or neither. Flashes with similar answers across many landmarks can be grouped without assigning coordinates. The calculation corrects for the fact that whole groups of flashes may have been missed.

**Follow-up.** [D200 and D201](calibration/) now cover unseen tips in a conformal diamond, the conditional curvature consequence and the cost of detecting shared failures. See [Foundations 09](../../papers/foundations/foundations-09/) for the joint argument. The original limits below describe the earlier estimators.

## Three different levels of evidence

| Question | Finding and boundary |
|---|---|
| What could be recovered with the **whole probability law**? | [R455](RIGIDITY.md). Within the specified smooth globally hyperbolic class, the metric is unique up to a time-oriented isometry if matches have positive intensity in every open region of both candidates. An open gap permits an invisible change. This proof uses every sample size. |
| How good is **one pair** of finite archives? | [R456](VOLUME.md). Root mean square error for fixed volume scales at most as $1/\sqrt{\rho}$ at known density $\rho$, the same worst-case order as complete counting. The constants can be worse. This requires a lower coverage bound, regular efficiencies in the observable comparison profiles and a packing bound satisfied by the examples through dimension four. |
| Can we fit **one answer across overlapping intervals**? | [R457](DIAMONDS.md). One positive weight per matched event suffices for every interval with matched tips at once. For volume $v$ the absolute error is $O(\sqrt{v\log\rho/\rho}+\log\rho/\rho)$ with high probability. In a causally convex subset of four-dimensional Minkowski space the resulting maximal proper-time errors are uniformly $O((\log\rho/\rho)^{1/4})$. This does not infer a metric tensor from one sample. |

**The boundary has a quantitative form.** If the probability of joint detection can differ from the product of the marginal probabilities by a factor up to $e^\eta$ in either direction, even unlimited data permit [a factor $e^{2\eta/d}$ between corresponding proper times](LOSS.md) in dimension $d$. Examples attain it. The [one-sided shared gate](REVIEW-LOSS.md) has a smaller ambiguity. A guarantee of physical independence is stronger than separate hardware, equal readouts or absence of communication.

## How we tried to disprove it

* [One experiment across six steps](BRIDGE.md) gives the inputs, costs, checks and limits. [The recording circuit](ARCHIVES.md) distinguishes passive logs, deliberate calibration trials and endpoint rewrites. A device can fake a return if it knows the schedule. The inferred geometry relies on a classical sampling law after recording. No quantum measurement postulate or geometry emerges from storage alone.
* [Two tests frozen before simulation](FREEZE.md) and [results](TESTS.md). Using order reduced mean absolute error on a unit null square from 0.1845 to 0.0499 and on a four-dimensional periodic slab from 0.2389 to 0.0734. Discarding the landmarks lost the gain. Both estimates still ran low. In a separate delayed-copy circuit, keeping one extra perfect copy outside the test killed all observable contrast. These are simulated checks under ordinary quantum theory.
* [Gravity control R459](REVIEW-METRIC.md#a-held-out-test-with-one-clock). Two supplied theories agree on flat vacuum data. Place the same weak spherical shell outside a clock. The interior fixed-duration diamond volume has different first-order responses. [Independent integration and a counterexample to relying on local flatness](REVIEW-DIAMONDS.md). No equation of motion was derived.
* [Dead ends and restart](HANDOVER.md). The most important unsupported step is how a real observer would establish the event law and independence without knowing what went missing.

The finite estimator is the strongest candidate for one methods paper. [The final search](PRIOR-FINAL.md) found direct precedents for the underlying reconstruction, statistical and balancing tools. We found no earlier example in the checked sources of these matched-order results under this observation model. That is provisional. **This work has not met the programme's bar for a breakthrough in fundamental physics.**

## Reproduce

Run from the repository root with Python, NumPy and SciPy.

~~~sh
python explorations/shared-geometry/circuit.py
python explorations/shared-geometry/orders.py
python explorations/shared-geometry/intervals.py
python tools/build.py
python tools/check.py
~~~

[Independent rate calculation](BLIND-RATE.md) · [Bias and capped anchors](REVIEW-VOLUME.md) · [Metric review](REVIEW-METRIC.md) · [Uniform and shell checks](REVIEW-DIAMONDS.md) · [Sensitivity review](REVIEW-LOSS.md). The interval implementation tests small examples and the linear fit. It is expensive and does not constitute an empirical test of the asymptotic theorem.

## What remains open

[D200](../../DIRECTIONS.md#d200) asks whether a single measure can handle regular windows whose tips nobody recorded. [D201](../../DIRECTIONS.md#d201) asks how readers can certify the shared loss bound to better than a target curvature signal. Both are needed before attributing such a signal to geometry in this experiment.

**30 December follow-up.** [What puts two particles in the same universe?](BEFORE-DISTANCE.md) Andrew asks whether the geometry assumed in the archive experiment could itself arise from physical relationships. [D277](../../DIRECTIONS.md#d277) proposes a first test with no supplied distances.
