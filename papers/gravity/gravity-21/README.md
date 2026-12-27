# When a wave survives on a random spacetime

Andrew Ward · Gravity 21 · Version 1 · 27 December 2026 · AI-assisted research draft

[when-a-wave-survives.pdf](when-a-wave-survives.pdf) · [Main source](manuscript.tex) · [Technical proof index](../../../explorations/detector-threshold) · [Prior work](../../../explorations/detector-threshold/PRIOR.md)

If a source sends a pulse across a random spacetime, can a detector see the right signal on one sample? In this model the average signal looks right across the entire experiment. A typical reading can still miss the target by an arbitrarily large amount.

The paper combines D49, D51, D52 and D54. For two fixed smooth windows and a particular six-layer inverse in flat four-dimensional spacetime, the answer depends on how quickly the smearing length $h$ shrinks relative to the spacing $\ell$. In window units, $h=\ell^{2/3}$ works and $h=\ell^{3/4}$ fails. Theorems 1 and 2 locate the transition more precisely and give the limiting probability of recovering the pulse within any prescribed tolerance. Figure 1 shows that probability.

The leading rate is the same coefficient that enters the [point-response calculation](https://github.com/andrew-scorchsoft/physics/blob/aa4f310207e9d24cb5d54a240def3fe4d145db28/papers/gravity/gravity-13/why-noise-blows-up.pdf) in a different order of limits. Here all points belong to the same sample, including those in the two windows. Count changes at the ends survive in the prefactor. The growth uses the maximum proper time across the windows.

## How to check the argument

* [The mean](../../../explorations/smearing-limit/MEAN.md) provides the computer-assisted spectral input and the physical normalisation. [The sampling proof](../../../explorations/smearing-limit/PROOF.md), [interior](../../../explorations/smearing-limit/INTERIOR.md), [terminal](../../../explorations/smearing-limit/TERMINAL.md) and [count estimates](../../../explorations/typical-smearing/COUNTS.md) are the operator supplements to Section 3.
* [The transition proof](../../../explorations/detector-threshold) gives an independent route to the leading term and fixed-offset law. [The relative estimate](../../../explorations/detector-threshold/LOCATION.md) supplies the more precise centre. The [probability supplement](../../../explorations/typical-smearing) covers the range far above the transition.
* The PDF pins these supporting files to specific commits. Build from this directory with `latexmk -pdf -jobname=when-a-wave-survives manuscript.tex` using a full TeX Live installation.

From the repository root run the following with assertions enabled. Only the first script needs python-flint 0.9.0.

~~~sh
python explorations/smearing-limit/check_mean.py
python explorations/smearing-limit/check_contacts.py
python explorations/typical-smearing/check_switch.py
python explorations/detector-threshold/check_patterns.py
~~~

The independent [coefficient certificate](https://github.com/andrew-scorchsoft/physics/blob/d8e8f809894b9726aeef03cba74a2609ae9c9f3b/explorations/named-problems/final-checks/typical-values/weak/upweak_enclose.md) was rerun with both scripts at that revision. For the six-layer case the interval endpoints are 1.259323971 and 1.259323973. This enclosure concerns the exponential rate. The full signed endpoint integral in equation (14) has not been numerically enclosed.

Separate AI readers considered the arguments, including a final review of the assembled paper. They found and corrected a density normalisation in an intermediate calculation. The finite checks test identities and a projected limiting constant. They cannot verify the large-density limit. No independent specialist has reviewed the paper.

## What remains open

The next priorities are [a finite-density error bound](../../../DIRECTIONS.md#d58) and [rounded pulse supports](../../../DIRECTIONS.md#d59). This model gives no direct astronomical prediction.
