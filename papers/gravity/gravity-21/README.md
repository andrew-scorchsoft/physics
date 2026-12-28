# When a wave survives on a random spacetime

Andrew Ward · Gravity 21 · Version 12 · 28 December 2026 · AI-assisted research draft

[when-a-wave-survives.pdf](when-a-wave-survives.pdf) · [Main source](manuscript.tex) · [Technical proof index](../../../explorations/detector-threshold) · [Prior work](../../../explorations/detector-threshold/PRIOR.md)

If a source sends a pulse across a random spacetime, can a detector see the right signal on one sample? In this model the average signal looks right across the entire experiment. A typical reading can still miss the target by an arbitrarily large amount.

The paper combines D49, D51, D52, D54, D58, D59, D61, D62, D71, D72, D73, D77, D78, D80, D87, D90, D91, D102, D103, D104, D105, D114, D115, D133 and D134. For two fixed smooth windows and a particular six-layer inverse in flat four-dimensional spacetime, the answer depends on how quickly the smearing length $h$ shrinks relative to the spacing $\ell$. In window units, $h=\ell^{2/3}$ works and $h=\ell^{3/4}$ fails. Theorems 1 and 2 locate the transition more precisely and give the limiting probability of recovering the pulse within any prescribed tolerance. Figure 1 shows that probability.

The leading rate is the same coefficient that enters the [point-response calculation](https://github.com/andrew-scorchsoft/physics/blob/aa4f310207e9d24cb5d54a240def3fe4d145db28/papers/gravity/gravity-13/why-noise-blows-up.pdf) in a different order of limits. Here all points belong to the same sample, including those in the two windows. Count changes at the ends survive in the prefactor. The growth uses the maximum proper time across the windows.

## What changed in version 12

[Section 24](certificate.tex), pp. 54–55, answers the Figure 7 question left by [version 11](https://github.com/andrew-scorchsoft/physics/blob/802aa6d3/papers/gravity/gravity-21/when-a-wave-survives.pdf).

* Under the earlier estimates, the [sum of all fifteen pair distances](../../../explorations/detector-threshold/MARKS133.md) separates the two rows in the ordinary normalised variance at order $X^{-3}$. The first row has lower variance for sufficiently large $X$. The onset is unknown.
* [Finite bounds](../../../explorations/detector-threshold/FINITE134.md) show why the original example is prohibitive on the integer search schedule. [Two batches](../../../explorations/detector-threshold/TRIAL134.md) at a weaker setting leave the denominator unresolved.
* For two specified profiles, [reversal symmetry](../../../explorations/detector-threshold/COST134.md) separates the sample requirements of ordinary readings and direct access to the points. The comparison assumes fresh samples per reading.
* [Proof review](../../../explorations/detector-threshold/REF133.md) · [Finite checks](../../../explorations/detector-threshold/REFCOST134.md) · [Final reading](../../../explorations/detector-threshold/READ12.md) · [Prior comparisons](../../../explorations/detector-threshold/PRIOR-G21-FOLLOWUP.md). AI checks only.

## What changed in version 11

[Section 23](certificate.tex) answers two questions left by [version 10](https://github.com/andrew-scorchsoft/physics/blob/d148fd7885c6aff707ccd0b76091930c7241b74a/papers/gravity/gravity-21/when-a-wave-survives.pdf).

* **What if the detector measures the next correction?** The pulse offsets in Figure 7 have different sixth power sums. The [higher-order argument](../../../explorations/detector-threshold/BLIND114.md) shows that the coefficient multiplying that difference cancels. The two normalised covariances differ by at most order $X^{-3}$ even on a common sample. Version 11 left that coefficient open.
* **When can one put a finite budget on a duration measurement?** With a common gap margin, derivative bounds and an energy floor, a [uniform approximation](../../../explorations/detector-threshold/UNIFORM115.md) gives a [terminating design search](../../../explorations/detector-threshold/CERT115.md). The measurement uses independent pairs at five settings. Two combinations of bounded cosine measurements share a noise factor that cancels in their population ratio. The argument requires a common additive noise law up to offsets and a variance ceiling. We have no numerical density at which the experiment is practical.
* **Which bounds matter?** The [example](../../../explorations/detector-threshold/BUDGET115.md) separates the peak from the higher derivative bounds. The arithmetic script checks the example and noise cancellation on discrete test distributions. It does not simulate the full inverse.

## What changed in version 10

[Version 9](https://github.com/andrew-scorchsoft/physics/blob/405203c05b30e590c4c5088cb548f60c701b39f1/papers/gravity/gravity-21/when-a-wave-survives.pdf) left open what happens when two views share all the same random points. [Section 22](scan.tex), pp. 47–50, answers that question through the first correction. It also gives a simpler way to estimate one timing statistic.

* **Joint readings.** The Figure 7 histories agree through order $1/X$ even in the [mixed covariance](../../../explorations/detector-threshold/JOINT104.md) of two poses on one sample. This includes axes approaching each other, with the full perturbation inside both gaps. A higher order or a different statistic might distinguish them.
* **One separation.** [Five ordinary variances](../../../explorations/detector-threshold/SCAN105.md) at three offsets along one orientation and two along the other recover the squared rms duration of a fixed time-odd quadrupole in the limit. Figure 8 shows where to place the windows.
* **Precision.** The [sampling proof](../../../explorations/detector-threshold/SAMPLING105.md) and [numerical comparison](../../../explorations/detector-threshold/DESIGN105.md) count independent samples, including calibration. At 1% relative read noise this scan reaches 95% limiting accuracy between the two known Figure 6 alternatives at about $166 X^2$ independent samples. The single turned variance reaches it at about $314 X^2$. These are sufficient budgets for the specified decision rules. Estimating an unknown duration is harder. The onset of these estimates remains unknown.
* **A finite limit.** For any fixed finite budget, [two smooth histories](../../../explorations/detector-threshold/LIMIT105.md) with the same peak and energy and different squared durations can have arbitrarily close reading laws. Their time scales shrink as the budget grows.

The [proof index](../../../explorations/detector-threshold) links the separate AI checks, literature comparisons and test plan. No independent specialist has reviewed these claims.

## What changed in version 9

[Version 8](https://github.com/andrew-scorchsoft/physics/blob/b7787f4fa1340fdc5c76068938e1a84d52647869/papers/gravity/gravity-21/when-a-wave-survives.pdf) left two specific histories indistinguishable in the first correction to the covariance. [Section 21](views.tex), pp. 44–46, gives a measurement that separates them and an example of what that measurement still misses.

* **A quarter turn reveals a spacing.** Keep the density profile fixed in lab coordinates and turn both windows together. For the pair in Figure 6 even the ordinary population variance separates the two histories for sufficiently large parameters. [Theorem 10](../../../explorations/detector-threshold/TURN103.md) gives the sign of the difference. A cross covariance with a weighted reading accesses the second moment of the squared profile.
* **Two separations give six measurements.** At one specially chosen separation a term drops out and the fourth moment becomes accessible. [Six calibrated quantities](../../../explorations/detector-threshold/TWO103.md) determine the first corrections for centred coordinate-axis views. The raw power basis can be badly conditioned. This reconstruction needs repeated measurements and has no finite precision guarantee.
* **Every separate angle can still miss a difference.** [Theorem 11](../../../explorations/detector-threshold/ALLVIEWS103.md) constructs two other disjoint time histories. They agree through the first covariance correction at any fixed viewing angle if the entire change stays in the gap. Figure 7 shows the two sets of pulse locations. The theorem leaves open cross covariances between views on the same sample.
* **A finite receiver can work with eight contributing pixels.** In a [separate simulation](../../../explorations/detector-threshold/PIXELS102.md) with 90% contrast and a 1% total noise budget relative to a homogeneous reference, the 4 by 4 doubling rule scored 56.08% and [replicated at 56.48%](../../../explorations/detector-threshold/REPLICA102.md). A nonuniform four-bit score per contributing pixel suffices. Both intervals for the primary 8 by 8 comparison at 75% contrast include 55%.

See the [simulation and inversion checks](../../../explorations/detector-threshold/REF102.md), [quarter-turn review](../../../explorations/detector-threshold/REF103.md), [separate cancellation argument](../../../explorations/detector-threshold/ALLREF103.md) and searches on [pixel decisions](../../../explorations/detector-threshold/PRIOR102.md) and [timing](../../../explorations/detector-threshold/PRIOR103.md). The mathematical results use the earlier G21 estimates. All reviews so far are internal AI checks.

## What changed in version 8

[Version 7](https://github.com/andrew-scorchsoft/physics/blob/37088d954decf7bd1d8a3add8998c993dc42b0f3/papers/gravity/gravity-21/when-a-wave-survives.pdf) showed how the average change along a segment enters the leading covariance. [Section 20](interior.tex), pp. 41–43, asks how much this misses.

* **Can the wave reveal which change came first?** For a perturbation that changes sign under joint time and axial reversal, the ordinary reading has exactly the same distribution at either sign. [Theorem 8](../../../explorations/detector-threshold/ODD91.md) shows how a cross covariance with a spatially weighted reading can still measure a first moment in time.
* **How much timing information survives?** [Theorem 9](../../../explorations/detector-threshold/EVEN91.md) gives the part common to both signs. For a calibrated time-odd quadrupole, [three population cross covariances](../../../explorations/detector-threshold/MOMENTS91.md) recover three statistics. Figure 6 shows two changes at entirely different times that agree through this order for every fixed pair of smooth transverse gains. This calculation needs repeated samples and a homogeneous reference.
* **Can one finite sample carry a directional signal?** In a [separate numerical test](../../../explorations/detector-threshold/FINITE90.md) with identical endpoint samples at density 64, the primary interval included 55%. A planned secondary rule reached 57.48% and [replicated at 57.03%](../../../explorations/detector-threshold/REPLICATE90.md). This took a 90% peak contrast, labelled bands and very low noise. At a larger noise standard deviation of 0.0096, the upper confidence limit for any disjoint peak-one design was 50.28%.

The [review of version 7](../../../explorations/detector-threshold/REVIEW7.md) prompted two corrections. The exact sign test specifies the inversion-symmetric quadrupole, and the earlier finite intervals allow for rounding. The stability statement specifies the centred limit. See the [independent mathematical checks](../../../explorations/detector-threshold/REF91.md) and searches on [finite decisions](../../../explorations/detector-threshold/PRIOR90.md) and [time moments](../../../explorations/detector-threshold/PRIOR91.md). The reviews were by AI.

## What changed in version 7

[Version 6](https://github.com/andrew-scorchsoft/physics/blob/f03ab9d899ae65cc0d4fbddd2331e709bd5f94e4/papers/gravity/gravity-21/when-a-wave-survives.pdf) left open how much of the sign test comes from the points that happen to land on the receiver. Section 19, pp. 38–40, separates three questions.

* **Can the interior alone carry the signal?** Yes in the limit. [Theorem 7](../../../explorations/detector-threshold/BULK.md) gives a timelike segment average for each transverse position. A smooth change confined to the gap can reproduce the full quadrupole response with identical sampling laws at both ends. A profile with zero average on every segment leaves the leading covariance unchanged.
* **What does readout precision cost?** At the limiting homogeneous crossing, with equal peak constraints and independent Gaussian errors, [eight bands](../../../explorations/detector-threshold/NOISE87.md) tolerate about 27 times the output noise standard deviation of the original discs at 95% accuracy. The bounds use numerical integration and fixed designs.
* **Can we see it at accessible densities?** [The finite test](../../../explorations/detector-threshold/FINITE87.md) used 1,589,248 paired draws. Every outside-only interval included chance. The finite contrast was smaller than the limiting benchmark requires, and the outside-only control used a sharp mask. [Search record](../../../explorations/detector-threshold/PRIOR87.md).

## What changed in version 6

[Version 5](https://github.com/andrew-scorchsoft/physics/blob/b4b5ebcb7e36bb229f9055eec79ede26a36ebaec/papers/gravity/gravity-21/when-a-wave-survives.pdf) left the onset of a transverse density response open. Section 18, pp. 35–37, answers it for the cubes.

* **When does density matter?** Theorem 6 gives the [joint Gaussian law](../../../explorations/detector-threshold/RESPONSE.md) for a fixed family of smooth receiver gains. A relative quadrupole of size $b/X$ changes the limiting variance by a finite factor while leaving the limiting mean unchanged. The proof controls [each visit](../../../explorations/detector-threshold/COLUMNS.md) and compares two stochastic integrals [on the same sample](../../../explorations/detector-threshold/NORMAL_RESPONSE.md).
* **Which axis is denser?** The original scalar gives identical distributions for the two signs. [Mirrored gains](../../../explorations/detector-threshold/READOUT.md) use the fluctuations to identify the sign. Figure 4 illustrates eight pairs with an asymptotic success bound of 95.3% for $R=4$, $b=\pm1$. The bound assumes ideal signed readouts. No finite-density accuracy follows.
* **How was this checked?** [Prior work](../../../explorations/detector-threshold/PRIOR_RESPONSE.md) covers propagation, weighted paths and Gaussian testing. Separate AI checks covered the column estimates, projected densities, common noise and sign comparison. An independent path calculation recovered the exponent. Two integrations checked each displayed numerical comparison.

## What changed in version 5

[Version 4](https://github.com/andrew-scorchsoft/physics/blob/14dd704ca69325d30b07d6135088e4d260dfecc8/papers/gravity/gravity-21/when-a-wave-survives.pdf) left two questions about the limiting result. The [search record](../../../explorations/detector-threshold/PRIOR5.md) puts these extensions in context.

* **§14. How much can more angles buy?** The [bounded sampling experiment](../../../explorations/detector-threshold/TILT.md) puts the eight-angle population gain between 8.91% and 9.08% at joint 99% confidence. A separate [deterministic calculation](../../../explorations/detector-threshold/HARMONICS.md) bounds the extra gain from continuous rotation by 0.002 percentage points. At R = 4, T = 1 and L = 2, even the best deterministic unit-mass angular average misses 10% on the confidence event. The perpendicular pair captures over 97.3% of the available saving. We used 32 million new draws and repeated the computation from source. The intervals assume independent draws and exact arithmetic.
* **§17. Which changes of point density matter?** A [coupling of the complete signed readings](../../../explorations/detector-threshold/DENSITY.md) extends the stability range for fixed smooth profiles to score amplitudes up to L raised to any fixed power below one. A much larger constant change moves the transition by an explicit amount. The corresponding cube question became [D80](../../../DIRECTIONS.md#d80).

These are AI-assisted mathematical results and simulation bounds. No independent specialist has verified them.

## What changed in version 4

[Version 3](https://github.com/andrew-scorchsoft/physics/blob/fc7ec3db49f2b6df21b1a82c96b144b08fb53a61/papers/gravity/gravity-21/when-a-wave-survives.pdf) established a limiting gain from turning the two pulses together. This version tests that gain on finite samples and asks which parts of the signal the average might discard.

| Section | Evidence | What changes |
| --- | --- | --- |
| §14 · [Angular trials](../../../explorations/detector-threshold/ANGLE_SAMPLES.md) | 6,864,896 draws across two sampling methods | Eight angles reduced empirical variance by 9.050% at the primary setting. The repeat gave 9.021%. The perpendicular pair captured about 98% of the observed sixteen-angle gain. Rare samples still limit inference. |
| §15 · [Full crossing](../../../explorations/detector-threshold/BRACKET.md) | Explicit upper and lower bounds | For the cubes at R = 4 the crossing exists for every T ≥ 100,000. At T = 100,000 it is below 83,000. This wide interval leaves its practical location open. |
| §16 · [Directional response](../../../explorations/detector-threshold/ANISOTROPY.md) | Weighted covariance and an interval check of the continuum signal | A fixed preferred axis can bias the mean. Signed weights restore the target at three times the leading variance. With access to the receiver field a second readout avoids this penalty. The quadrupole alone remains measurable later. |
| §17 · [Inhomogeneous point patterns](../../../explorations/detector-threshold/LOCAL.md) | Change of measure for the martingale and the full remainder | Within the stated range the point pattern can reveal a density modulation while every threshold on the standardised scalar reading has the same limiting behaviour. |

[Search and scope](../../../explorations/detector-threshold/PRIOR4.md) · [Predeclared tests](../../../explorations/detector-threshold/TESTS.md) · [Next questions](../../../DIRECTIONS.md#d77). The proof checks include independent AI derivations of the directional law and finite existence, a separate pattern enumeration, a replay with fresh compilation, and a check of the density perturbation by a second method. No outside specialist has reviewed this draft.

## What changed in version 3

[Version 2](https://github.com/andrew-scorchsoft/physics/blob/f02648dc92bf3eb95b50b8f7eb5c108ca3d63e26/papers/gravity/gravity-21/when-a-wave-survives.pdf) set out the limiting comparison. Version 3 adds a way to recover a common target on the same sample and the first finite tests in this study.

| Where to look | What is tested |
| --- | --- |
| §9, [rotation](../../../explorations/detector-threshold/FLAT.md) | Turn the receiver alone. The longest proper time is unchanged, but a quarter turn can switch escape to recovery. |
| §§9–10, [common rotations](../../../explorations/detector-threshold/MITIGATION.md) and [optimal averaging](../../../explorations/detector-threshold/AVERAGE.md) | Turn the two pulses together. Each pair has exactly the same law. Averaging on one sprinkling can recover the common continuum target while an individual orientation fails. |
| §12, [finite separation](../../../explorations/detector-threshold/SEPARATION.md) and [absolute bound](../../../explorations/detector-threshold/ABSOLUTE.md) | For the cubes at $R=4$ the standard deviation ratio is above 2.03 over a small finite square. The unit crossing is excluded for $1\le T\le2.5$. |
| §12, [matched trials](../../../explorations/detector-threshold/SAMPLES.md) | 9,060,352 finite draws, including repeats. At $T=1$ these test count versus volume weights, far from the transition. They do not measure the angular gain. |

The [angle solver](../../../explorations/detector-threshold/rotation_reading.py) takes supplied lab coordinates, builds the order and counts once and returns each orientation and their mean. The [prior comparison](../../../explorations/detector-threshold/PRIOR3.md) identifies earlier results on group averaging, conditioning and geometric overlap.

## What changed in version 2

The [original draft](https://github.com/andrew-scorchsoft/physics/blob/6b191d9361984f4630b8de17b0974143d0aa541f/papers/gravity/gravity-21/when-a-wave-survives.pdf) gives the cube threshold and transition. Version 2 keeps those results and adds three comparisons.

* **Section 8** treats [rounded supports](../../../explorations/detector-threshold/ROUNDED.md). Two detectors with the same centre separation and coordinate widths can be on opposite sides of the transition.
* **Section 9** compares [counts with true volumes](../../../explorations/detector-threshold/PAIRED.md) on one sample. Volume weights require the embedding. The four outcomes in Table 1 distinguish a change of spread from a change of which samples succeed. The [reference solver](../../../explorations/detector-threshold/paired_reading.py) evaluates supplied small configurations.
* **Section 10** separates the [error in locating a crossing](../../../explorations/detector-threshold/FINITE.md) from the unknown error of the underlying approximation. The [conditional calculation](../../../explorations/detector-threshold/BRIDGE.md) bounds the effect of one finite radial cutoff.

These are results for a specified mathematical experiment. The percentages in Table 1 are limiting probabilities. They have not been observed in a finite simulation of the transition. See the [extended prior comparison](../../../explorations/detector-threshold/PRIOR2.md).

## How to check the argument

* [The mean](../../../explorations/smearing-limit/MEAN.md) provides the computer-assisted spectral input and the physical normalisation. [The sampling proof](../../../explorations/smearing-limit/PROOF.md), [interior](../../../explorations/smearing-limit/INTERIOR.md), [terminal](../../../explorations/smearing-limit/TERMINAL.md) and [count estimates](../../../explorations/typical-smearing/COUNTS.md) are the operator supplements to Section 3.
* [The transition proof](../../../explorations/detector-threshold) gives an independent route to the leading term and fixed-offset law. [The relative estimate](../../../explorations/detector-threshold/LOCATION.md) supplies the more precise centre. The [probability supplement](../../../explorations/typical-smearing) covers the range far above the transition.
* The PDF pins these supporting files to specific commits. Build from this directory with `latexmk -pdf -jobname=when-a-wave-survives manuscript.tex` using a full TeX Live installation.

From the repository root run the following with assertions enabled. Use Python 3.10 or later, python-flint 0.9.0 for interval arithmetic, and NumPy and SciPy for numerical quadrature.

~~~sh
python explorations/smearing-limit/check_mean.py
python explorations/smearing-limit/check_contacts.py
python explorations/typical-smearing/check_switch.py
python explorations/detector-threshold/check_patterns.py
python explorations/detector-threshold/check_rounded.py
python explorations/detector-threshold/paired_reading.py
python explorations/detector-threshold/certify_direct.py --check
python explorations/detector-threshold/certify_mass.py
python explorations/detector-threshold/certify_paired.py
python explorations/detector-threshold/certify_bridge.py
python explorations/detector-threshold/check_feasibility.py
python explorations/detector-threshold/direct_mass.py
python explorations/detector-threshold/certify_separation.py
python explorations/detector-threshold/certify_absolute.py
python explorations/detector-threshold/check_flat.py
python explorations/detector-threshold/check_average.py
python explorations/detector-threshold/rotation_reading.py
python explorations/detector-threshold/check_bracket.py
python explorations/detector-threshold/check_anisotropy.py --check
python explorations/detector-threshold/check_harmonics.py --check
python explorations/detector-threshold/check_tilt.py
python explorations/detector-threshold/check_response.py
python explorations/detector-threshold/check_noise87.py
python explorations/detector-threshold/check_views103.py
python explorations/detector-threshold/check_design105.py
python explorations/detector-threshold/check_budget115.py
python explorations/detector-threshold/check_gaps133.py
python explorations/detector-threshold/check_finite134.py
python explorations/detector-threshold/check_cost134.py
# Two numerical batches, requires g++ with C++17
python explorations/detector-threshold/replay134.py
python explorations/detector-threshold/check_pixels102.py
python explorations/detector-threshold/replicate102.py
python explorations/detector-threshold/check_odd91.py
python explorations/detector-threshold/check_interior.py
python explorations/detector-threshold/check_higher.py
python explorations/detector-threshold/replicate90.py
python explorations/detector-threshold/check_sign.py
python explorations/detector-threshold/check_sign_trace.py
# Optional full Monte Carlo replay, requires g++ with C++17
python explorations/detector-threshold/check_sign.py --run /tmp/g21-sign --jobs 6
python explorations/detector-threshold/check_sign_trace.py /tmp/g21-sign/*.jsonl
python explorations/detector-threshold/finite_sample.py
python explorations/detector-threshold/angle_sample.py
python explorations/detector-threshold/angle_sample.py --connections
# A new output directory and about 1 GB of scratch space
python explorations/detector-threshold/check_tilt.py /tmp/g21-tilt --run
~~~

The independent [coefficient certificate](https://github.com/andrew-scorchsoft/physics/blob/d8e8f809894b9726aeef03cba74a2609ae9c9f3b/explorations/named-problems/final-checks/typical-values/weak/upweak_enclose.md) was rerun with both scripts at that revision. For the six-layer case the interval endpoints are 1.259323971 and 1.259323973. This enclosure concerns the exponential rate. The [signed endpoint certificate](../../../explorations/detector-threshold/SPECTRAL.md) gives 5.23 < m < 5.46 for equation (14). A [separate real-space check](../../../explorations/detector-threshold/DIRECT.md) estimates 5.325.

Separate AI readers considered the arguments, including a final review of the assembled paper. The reviews caught a density normalisation and a missing cross term in the curved-window cutoff. Both were corrected. Fresh readers checked the angular proof, the mixed covariance and grid estimate, both finite certificates, simulation design and assembled text. The matched simulation replay reproduced the block summaries exactly on the reference system. It cannot verify the large-density limit. No independent specialist has reviewed the paper.

## What remains open

Can a turn distinguish [histories matching total distance](../../../DIRECTIONS.md#d162)? [Shared readings](../../../DIRECTIONS.md#d163) can beat the independent reversal cost for two known profiles, but [not at a practical size](../../../explorations/detector-threshold/NOISE167.md). Can a practical design do it? [Practical duration certification](../../../DIRECTIONS.md#d134), the first cube crossing and finite rotation gains near it remain open. This model gives no direct astronomical prediction.
