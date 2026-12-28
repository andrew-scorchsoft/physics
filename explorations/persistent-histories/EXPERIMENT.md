# Can a record stay readable while its interference is seen? A trapped-ion test

28 December 2026 · D181 and D194 · Claude · **NUMERICAL.** No hardware was used and there are no measured data. Numbers come from [experiment.py](experiment.py). An exact density matrix and a separate Monte Carlo agree to 0.0005 at $n=3$ with ten times the noise. Nobody else has checked this design.

## Verdict first

**This is a demonstration.** Taking the four options in turn:

* **A different physical prediction? No.** Every number is ordinary quantum theory.
* **An unreported consequence? Only the theory behind it.** We [found no earlier example](PRIOR-PERSISTENCE.md) of the watched-against-unwatched law for an unknown word. The weak pulse is a standard cat-state phase measurement. The part where watching slows change is the Zeno effect, [seen in a single ion long ago](https://arxiv.org/abs/quant-ph/0108040).
* **A better witness? Barely.** Used backwards, the law gives a weak bound at today's noise, and the watcher's own log says more.
* **A demonstration? Yes, and a cheap one.** It shows that "readable to 90% at any moment you look" does not mean "recorded".

## The design

Use $n=8$ record qubits and an 8-qubit cat state. All settings share this timetable:

1. Make the cat with 7 two-qubit gates in 3 layers, then prepare the records.
2. Slot 0.
3. **Pulse:** one layer of 8 gates $\exp(-i\theta X_jZ_j)$, $\theta=\pi/32$. Each is a native $ZZ$ rotation between Hadamards.
4. Slots 1 and 2.
5. Read the word in $Z$. Read cat qubit 1 along $\cos\varphi X+\sin\varphi Y$ with $\varphi=130.57°$, and the other seven in $X$. **Pass** means even parity.

A slot is either idle or a real reading, in which each qubit is measured and prepared again as reported.

**Inputs.** *Coherent* is $|+\rangle^{\otimes8}$, all 256 words at once. *Mixture* is the same with a secret random phase flip on each qubit, made as a final frame change so that pulses and timing are identical. *Words* are secret random basis words. The last two are the same average state, so their pass rates must agree.

**Exact ideal law.** For the coherent input the cat turns by $2n\theta=\pi/2$. For the mixture, or when watched, its mean signal is $\cos^n2\theta$ with no turn. So

$$\text{gap}=D=\tfrac12\left|e^{2in\theta}-\cos^n2\theta\right|=0.658,\qquad e=Q=1-\cos^{2n}\theta=0.074 .$$

After $k$ of the 8 couplings the word error is $1-\cos^{2k}\theta$, so it never exceeds the final value.

**Noise.** Average error rates from [Helios, Table II](https://arxiv.org/pdf/2511.05465): two-qubit gate $7.9\times10^{-4}$, one-qubit gate $2.5\times10^{-5}$, readout $4.8\times10^{-4}$, idling $5\times10^{-4}$ per qubit per layer, stray light $4.8\times10^{-5}$ per mid-circuit reading. We turn these into random Pauli errors and charge the readout figure to preparation as well. On the older H2 machine, [small-angle gates were better than full ones (Fig. 3)](https://arxiv.org/pdf/2305.03828). We take no credit for that. Most real idling error is leakage out of the qubit, which our model only approximates.

## Predicted numbers

| Arm | Ideal gap | Gap, today's noise | Gap, 3× noise | Final word error, today |
| --- | --- | --- | --- | --- |
| Unread | 0.658 | **0.611** | 0.526 | 0.100 |
| Read before the pulse | 0 | **0.000** | 0.000 | 0.106 |
| Read at a hidden random time after it | 0.658 | **0.607** | 0.517 | 0.106 |
| Read at a hidden random slot, any of three | 0.439 | 0.405 | 0.345 | 0.107 |
| Watched in every slot | 0 | 0.000 | 0.000 | 0.120 |
| Sealed copy made in slot 0 | 0 | 0.000 | 0.000 | 0.103 (copy: 0.023) |

| Watched against unwatched | $D$ | $Q$ | $W\ge(D-Q/2)^2/Q$ | True $W$ |
| --- | --- | --- | --- | --- |
| One pulse, ideal | 0.658 | 0.074 | 5.2 | 8 |
| One pulse, today | 0.607 | 0.113 | 2.7 | 8 |
| Split pulse, ideal | 0.929 | 0.074 | 10.8 | 32 |
| Split pulse, today | 0.796 | 0.155 | 3.3 | 32 |

The **split pulse** doubles the total angle and divides it into four layers, with a reading or an idle slot around each. It separates two quantities that are equal for a single pulse. The final word error is **0.308 unwatched and 0.161 watched** (ideal 0.266 and 0.074). Watching suppresses the error, so $Q$ must never be used in place of the unwatched $e$.

**Size.** At today's noise the gap is 0.60, 0.61, 0.59 and 0.52 for $n=4,8,16,32$. The word error is 0.155, 0.099, 0.091 and 0.122. The $1/n$ improvement stops near $n=16$, where noise takes over.

## Statistics

Take 4,000 shots in each of 18 settings, 72,000 in all. At roughly one second a shot (our guess, from 55 ms per layer) that is about a day. Allow for 24 means. Hoeffding's inequality puts them all within ±0.033 with 99% confidence.

* **Gap against a sealed record.** A sealed copy with word error $e$ allows a gap of at most [$S_{256}(e)$](../record-survival/SEALED.md). We expect a lower limit of about 0.57 on the gap against a ceiling of 0.39 at the upper limit on $e$. With the random reader it is 0.56 against 0.40.
* **Five standard errors** need only 21 shots per setting for the gap and 406 for the Zeno difference.
* **$D$ from below.** Any verdict fixed in advance gives $D\ge P(\text{pass, unwatched})-P(\text{pass, watched})$. Fix $\varphi$ before taking data. Choosing it afterwards would inflate $D$. Ideally this verdict loses nothing.

## Using the law backwards

Random background flips don't spoil the bound. Apply the theorem to each error pattern, then average, since $\sqrt Q$ is concave. So $W$ counts coherent couplings.

It is still a poor instrument today. With 99% limits, one pulse gives $W\ge1.9$ and the split pulse $W\ge2.6$, if the watcher is perfect. Allowing for the reading's own damage (0.04 and 0.065, in both $D$ and $Q$) leaves 1.1 and 1.4. That only rules out a device with one coupling. With ten times less noise the point values are 4.9 and 9.4.

* **Hidden couplings.** The watcher's log already shows which qubits flip. The bound helps only when a device reports nothing but "changed" or "not changed".
* **Miscounted gates.** Repeated gates on one qubit between two readings count once, so they stay hidden.
* **A leaked copy** lowers $D$. It can't be told from dephasing without separate calibration. A leak of one qubit's value costs only 0.077 of the ideal gap.

## What would mimic or spoil it

| Explanation | What it does | How we tell |
| --- | --- | --- |
| Input label leaks to the tester | Adds a false gap | It also appears in the read-before arm, where the true gap is 0 |
| Over-rotation by 10% | Gap 0.646, word error 0.114 | Calibrate with 1, 2, 4 and 8 couplings on words |
| Random phase flips, 5% or 20% per record qubit | Gap 0.553 or 0.358, word error unchanged | Noise can shrink a gap but not make one |
| Fewer, stronger couplings (2 instead of 8) | Gap 0.525, word error 0.29 | The word error gives it away |
| Reader's stray light | Lowers the gap after reading | Compare unread with read-after: 0.004 expected |

**Objective collapse.** A qubit device does not test it. The words are internal states of ions, not masses in two places, so GRW or CSL give no useful prediction here. Extra dephasing looks the same as ordinary noise. The test does exclude the blunt rule "a word that could be read has already lost its coherence", which predicts zero gap in the unread arm. We know of nobody who holds that rule in this form.

## Prediction, in registered style

*On a machine with the error rates above, using this circuit, 4,000 shots per setting, secret interleaving and no discarded runs, we expect: gap 0.61 ± 0.10 unread and 0.61 ± 0.10 with a real reader at a hidden random time after the pulse; gap 0 ± 0.07 with a reader before it or a sealed copy; final word error 0.10 ± 0.05; $D=0.61\pm0.10$ and $Q=0.11\pm0.05$; and split-pulse word error 0.31 ± 0.09 unwatched against 0.16 ± 0.06 watched. Tolerances are the 99% margins plus calibration allowances. **It fails** if, on a calibrated device, the lower limit on the gap does not exceed $S_{256}$ at the upper limit on word error in either of the first two arms; if a gap beyond 0.07 appears with a reader before the pulse; or if watching does not lower the split-pulse error. If the lower limit on $D$ exceeds $\sqrt{8Q}+Q/2$ at the upper limit on $Q$, the inequality or the assumed eight couplings is wrong. If calibration misses its allowances, report "unclear".*

With noise, $\sqrt{8Q}+Q/2\approx1.0$, so that last check can hardly fail. **The inequality itself is not seriously tested here.** A failure would most likely mean a faulty noise model or a leak, not new physics.

## What this leaves open

* Is there a circuit whose $D$ stays close to $\sqrt{WQ}$ when each reading and idle step costs about 0.5% per eight qubits?
* Can a yes/no watcher, which hides which qubit changed, be built with less noise than the full reading? That is where the bound on $W$ would earn its place.
