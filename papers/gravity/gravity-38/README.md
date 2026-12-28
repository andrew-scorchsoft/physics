# The cost of transferring a boosted pair

**Gravity 38 · Research draft · 28 December 2026**

[Read the paper](cost-of-transferring-a-boosted-pair.pdf) · [Source](manuscript.tex) · [Literature review](SEARCH.md) · [Independent checks](reviews/)

Can you improve the accuracy of a field receiver simply by sending the same pair of particles faster? We hold the laboratory size, duration, field species, coefficient bounds and vacuum energy ceiling fixed. The receiver may retune its controls and use every probe mode. The transmitted qubit is a superposition of vacuum and the pair, possibly entangled with a reference.

The distinction from [Gravity 35](../gravity-35/README.md) is what the sender may change. That paper allowed the shape of the incoming packet to change with the cutoff. Here we apply a Lorentz boost to a single rest state chosen once.

## Results

* At boost factor exp(y) = C√log Λ, every finite C leaves a positive error for each fixed pair. Λ measures the ultraviolet scale in units of the smallest field mass.
* For a target error τ, the necessary C grows at least as log(1/τ). One fixed packet and a receiver with two source and two probe fields attain this order using a sequence of pulses. Take the cutoff limit separately for each C. The constants depend on the apparatus and state.
* If p is the probability that both particles' limiting rays reach the laboratory, the error is at least (1−√p)/2. For p = 81% this is 5%. If both particles always miss, even the optimal answer has 75% error. The latter condition is stronger than p = 0.
* The threshold holds for both sharp cutoffs and a class of smooth interaction profiles. Section 6 compares two specified interactions using the same spatial average and the same single output measurement. That comparison has different assumptions from the full decoding theorem.

For the conditional comparison in Section 6, the real envelope j is smooth with compact support inside the charged interval. The weak expectations have absolutely continuous representatives as in [D148](../../../explorations/joining-up/d148/PROOF.md). The single exchange pulse takes C = π/(2η) after fixing the strength η.

The vacuum budget counts total original free excitation energy during a separate vacuum run, including switch-on and switch-off. The incident energy can grow. The model omits the energy cost of bringing the controls into place or implementing the decoder. No gravitational experiment is predicted.

## Verification and reuse

Build with `./build.sh` from a configured TeX Live installation with pdfLaTeX, Latin Modern, microtype, titlesec and TikZ. The figure is drawn from the exact pulse formula. The [smooth-leg study](../../../explorations/joining-up/d152/README.md) and [fixed-packet study](../../../explorations/joining-up/d153/README.md) include proofs, counterexample attempts, literature comparisons and checks. Run the following from the repository root using Python with NumPy, SciPy and mpmath.

```sh
python explorations/joining-up/d152/attack.py
python explorations/joining-up/d153/attack.py
python explorations/joining-up/d153/check_train.py
```

The independent reviews are by AI. No external specialist or proof assistant has verified the manuscript. The questions left open include receivers with more slowly decaying smoothing profiles, packets with weight near zero longitudinal fraction, and the joint limit of increasing pulse count and cutoff.
