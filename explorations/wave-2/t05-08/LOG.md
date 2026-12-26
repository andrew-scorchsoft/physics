# Log: T05-08

## 26 December 2026

**Start.** Read the registry entry, the wave-1 folders t05-34 and t05-01, and opened 2603.26075v2, 2311.08971v5 and 2301.08378v1 as PDFs.

**What the closest papers leave.**
- 2603.26075 (Fabiano, Fujita, Matsumura, Carney) assumes Galilean *covariance*, not momentum *conservation*. Their general jump operator is `exp(ik.R) J(r)`, which moves the centre of mass. The word "conserv" is never used for momentum in the text. Their eq. (25) and footnote 4 already contain the special case of quadratic noise in `x1 - x2`: it saturates the positivity limit, so any Newtonian coupling entangles.
- 2311.08971 (Feng, Marletto, Vedral) says a classical field can't pass on *any* momentum if the total is conserved. But it forbids by definition any quantum influence on the classical field (their axiom 2), so it doesn't cover models where the field measures the masses.

**Kill test, written before running anything.** The claim dies if someone can write down a momentum-conserving, Newton-on-average generator whose partial transpose stays completely positive. The numerical search is over kernels `f(r, r')` on a lattice of positions. It must first flag two planted cases: noise that's strong enough and breaks momentum (should pass as non-entangling) and a constant force from shared random kicks (should pass while conserving momentum).

**First pen-and-paper pass.** Expected answers, to be checked:
1. Markovian and position-diagonal: non-entangling plus exactly conserving happens if and only if `f(r,r') = g(r - r')`. Then the mean force is the same at every distance.
2. Any separable channel, any memory: `K = A x B` commuting with `p1 + p2` forces each factor to carry a definite momentum. So momentum transfer can't depend on position.
3. Approximate version: `<(change in p1)^2> <(change in P)^2> >= (hbar x gradient of the impulse)^2`, from Cauchy-Schwarz for the partially transposed channel.

**Earlier work found that has the headline.** 2501.13030v3 (Angeli, Donadi, Di Bartolomeo, Gaona-Reyes, Vinante, Bassi; v3 dated 8 July 2026), Theorem 5, "Total momentum statistics change", proves that total momentum can't be conserved if gravity is classical. Theorem 6 adds that the centre of mass must diffuse, by some amount greater than zero, given Galilean covariance and a decoupled centre of mass. The registry's "closest" line missed this. **The headline idea is KNOWN in substance.** What I don't see there:
- the assumption is "a classical record that collapses position sectors", which the authors say "neither includes nor excludes LOCC". It isn't "creates no entanglement";
- no number for how big the violation must be (only that it's above zero);
- no classical field carrying its own share of the momentum;
- no more than two bodies.

2301.08378 also says in passing that energy-momentum conservation is violated, citing Banks, Susskind and Peskin (1984), whom I haven't opened yet.

So the work moves to the open part: **how big must the violation be, and does it survive memory, many bodies and a classical field that carries momentum?**

**More earlier work opened (26 December 2026).**
- 2205.00198v4 (Di Pietra, Marletto): one quantum probe plus a classical system. If an additive quantity commutes with the joint evolution, the probe can't be driven from a sharp value of it to a superposition. Nothing on separations, noise size or several bodies.
- 2506.15291v5 (Hotta, Murk, Terno), section V: a rotation-symmetric classical-quantum toy model that loses angular momentum. They say it's "not yet known" whether the full relativistic model does the same. An example, with no general bound.
- 2605.26215v1 (Li, Miki, Chen), eq. (11): `S_A S_B >= K^2 + S_AB^2` is enough for Markovian noise to be imitated by local measurements and messages. With 2603.26075's converse this fixes the Gaussian Markovian case. **So our Markovian quadratic trade-off is a two-line corollary of theirs.** What's ours to try is the version with no Markov, Gaussian or two-body assumption.
- 2501.13030v3 Appendix E covers only short-lived memory in linearised dynamics.
- Two targeted searches with the final wording (total momentum diffusion, partial transpose, classical mediator, finite-time) found no such bound.

**Refined target.** For any separable channel, with any classical carrier:
`Var(change in P_A) Var(change in P_total) >= (hbar^2/4) (|dg/dx_A - dm/dx_A| + |dg/dx_B|)^2`,
where g is the impulse on A and m is the average leak in total momentum. The proof uses Cauchy-Schwarz twice, once for the channel and once for its partial transpose.

**What would kill it:** any random local-operations-and-messages circuit (with a classical register that carries charge) that breaks the inequality. **Planted failure:** a strictly conserving quantum swap interaction must break it, or the test is useless.

**Runs.** `scripts/verify.py`:
- The first run flagged a planted pass as a failure. Noise linear in position can't protect against Newton's higher-order terms on a lattice. Replaced it with noise that tells every site apart, then all planted cases came out right.
- 300 random momentum-conserving noises all entangled. No survivor.
- 1,200 cases from random local circuits with a charged classical register obeyed the bound. A conserving quantum exchange broke it, as planted.
- The interferometer check first mixed in noise that adds its own force, which the claim doesn't cover. Restricted it to noise that doesn't. It still holds.

`scripts/attack.py`, written separately with state vectors, finite differences and an optimiser: best local ratio 0.9986 out of 14 searches, never above 1. The entangling control passed 10^8.

**Corrected claims.**
- "Must break conservation by a fixed amount" is FALSE. Measuring weakly and giving equal and opposite pushes makes the leak as small as you like.
- The bound with a classical carrier has a factor of 1/4 that disappears when there's no separate field.
- Added the version for two separate masses (Corollary 3.3), which removes the memoryless assumption from Kafri and Taylor's bound. It bears on T05-09, which asks about steady-state spectra. We haven't done that.

**Later searches.** Opened 1311.4558 (memoryless carrier), 1612.07735 (nothing on conservation found) and 2611.17642 (a determinant bound for Markovian local channels). arXiv abstract searches for local operations with conservation laws found nothing closer.

**Possible misprint noticed.** Eq. (36) of 2603.26075v2 quotes about 6 Hz for 10 fg, 100 micrometres and 1 mm. Putting those values into its own formula gives 6.3e-10 Hz. The digits match, so a power of ten may have been dropped. It doesn't affect their argument or ours.

**Not done.** No independent referee. Theorem 3's operator-domain details in infinite dimensions are assumed, not proved. Steady-state spectra not attempted.

**Stopped here.** Headline KNOWN. The trade-off for any memory, the exact-conservation theorem and the classification are written up in PROOF.md.

## 26 December 2026, after the referee

An AI referee read the proofs line by line and found no wrong step, but it broke the wording of claims 3 to 3c. I checked each point before changing anything.

- **Entangled starts. The referee is right.** I redid the averages by hand: `Var(dT) = <T^2>(1-w)/w`, which goes to zero for a wide enough centre. I reran `referee/attack.py` and the first part of `referee/attack2.py` and got the same numbers as the report. Claims 3 to 3c are now PROVED for product or separable starts and marked FALSE for entangled ones. The proof itself didn't change.
- **Claim 1** now says that the field's starting state doesn't depend on the bodies' positions, that conservation holds for every starting state, and that evolution is linear.
- **Theorem 2** now counts local potentials in Phi.
- **Proposition 4:** the sentence about removing self-force has gone. I multiplied out the averaged pushes, and they give exactly the wanted potential with nothing left over.
- **2611.17642: a correction to the "Later searches" note above.** I called it "a determinant bound for Markovian local channels". I reopened it. Eq. (60) is a relation between force-noise spectra, for linear monitoring-and-feedback models with independent local ancillas. It isn't framed as Markovian, so part of claim 3c is already there for linear models. Added to the README, with 2611.31247.
- The scripts gained only comments saying that they test unentangled starts. `verify.py` still passes.

No referee point was rejected. No second referee has read these changes.
