# Attack on "Can gravity be half quantum?", version 1

**Verdict. KILLED as worded. A repaired version survives, but it is trivial, and most of it is already in print.**
Don't spend a proof on it. Nothing here meets the project's bar.

One agent did this in one sitting. Nobody else has checked it, and no specialist has. Labels: PROVED means the short argument is written here. NUMERICAL means a script here shows it. The literature search was light and aimed at the attack, so it isn't the full prior-art search.

## The three things that matter

1. **"Unless extra noise hides them" already contains the conclusion.** If a theory gives the right average pull and treats quantum states linearly, then the masses become linked unless the noise passes a fixed level. That's true with no gravitons at all, so g² does no work. Kafri and Taylor (1311.4558) and Fabiano and others (2603.26075) have published this.
2. **"Emit single gravitons with strength g²" doesn't fix the pull.** A quantum field can be emitted by atoms at full strength and still ignore mass completely. So version 1 is FALSE without a stronger assumption.
3. **The repaired claim was already argued in 2021.** Danielson, Satishchandran and Wald (2112.10798, section 5) suppose that Alice's particle emits entangling gravitons but that Bob can't get entangled through the Newtonian field. They say this "would not make sense in any theory where quantized gravitational radiation can be produced".

## 1. What each phrase really says

| Phrase | Made precise | What it forbids in a plain case | Problem |
|---|---|---|---|
| Matter emits and absorbs single gravitons with strength g² | The rate of a one-graviton process is g² times the standard one | *Atom:* a decay with no quantum of radiation. *Still masses:* nothing at all | It doesn't say **which** process. An internal jump tests the coupling to curvature. Only shaking a whole mass tests the coupling to mass. The claim needs the second |
| Relativity obeyed exactly | Same laws and statistics for every steady observer, **and** no signals faster than light. For the quantum part, also a lowest-energy vacuum | *One mass and a wave:* a preferred frame for the wave's noise | Three assumptions under one name. The vacuum part does the real work: it forces noise at spacelike wave numbers to be zero |
| Static pull | Zero-frequency response of B to A at a distance larger than both bodies, held for much longer than the light travel time | *Still masses:* nothing | Fine, but "the quantum part of the pull" is not observable. Only the total response and total noise are (section 2a) |
| Creates quantum links at a rate | For a linear theory: coupling K − 2D for two masses in the best starting state, with K the force gradient and D the momentum diffusion of each (hbar = 1) | *Still masses:* pull with too little noise | The rate depends on the starting state. Quote the coupling, not "the rate" |
| Extra noise hides them | D is at least K/2 | *Still masses:* nothing | **Contains the conclusion.** Every linear theory with no links has this much noise. "Extra" compared with what? |

## 2. Counterexamples

Write K for the total Newtonian force gradient, 2Gm²/d³.

**(a) Weak quantum gravitons plus a noisy classical field. Not a counterexample; it supports the claim.** PROVED for two oscillators, and checked in `noise_partition.py`.
- A feedback link of strength K' adds diffusion of at least K'/2 to each mass (measure: 1/(8S); feed back: K'²S/2; the least total is K'/2).
- The matter only sees the total K and total noise. Links form exactly when 4 D_A D_B < K² + 4 D_AB². How the pull is split drops out. This is KNOWN: it matches equation 25 of 2603.26075.
- A quantum share g² with a least-noise classical share has K = 1 and D = (1 − g²)/2, so the coupling left is exactly g². NUMERICAL: 0.01, 0.1, 0.5 and 0.9 come out as they should.

**(b) Cancelling the quantum pull. Three different answers.**
- *Curvature-only coupling. This KILLS version 1.* Let the quantum field couple only to curvature, through a quadrupole on the atom's worldline. The coupling is covariant, gauge invariant and spin 2, with positive norms and no fifth force. Its effective source is conserved and has the same radiating part as an ordinary moving quadrupole, so atoms emit at whatever g² you choose. It has zero total mass, so the quantum part of the pull between two still masses is zero. PROVED at lowest order (`weyl_coupling.py`). The rest of the pull has to come from a classical source: noisy if linear, noise-free if it follows an average. The averaged version has its own trouble with measurement and signalling, so this breaks the logic of the claim rather than offering a healthy theory of nature.
- *Repulsive spin 1.* A quantum vector coupled to baryon number has positive norms and repels. Tune it to cancel graviton exchange for gold. It can't cancel for everything, because mass isn't a conserved charge: 0.001 to 0.003 of the pull is left between common materials (`cancel_vector.py`, NUMERICAL). Equivalence-principle tests rule this out if the vector acts alone. Bellucci (hep-ph/9710562) quotes a range limit of about 1 metre for the supergravity version. But they test the *total* force. If a classical part cancels the vector's average force, those tests see nothing. So neither positivity nor fifth-force tests save version 1. It needs "no such vector" as an assumption.
- *Contact, ghost and non-local terms.* A relativistic contact term is a polynomial in momentum, so it vanishes once the bodies are apart. A ghost breaks positivity. A non-local term isn't excluded by relativity alone, only by causality and by ordinary field commutators.

**(c) Classical feedback that undoes the links.** Local operations with no feedback can never undo the linking phase, because they don't change the joint part of the evolution. Feedback of strength −K does stop links from forming. It costs D of at least K/2 and also removes the pull. Putting the pull back classically costs the same again. PROVED for the oscillator model and checked in the script. So this is just the noise condition again.

**(d) Noise.** `relativistic_noise.py`
- *How much?* D of at least hbar K/2 = hbar G m²/d³ on each mass. KNOWN.
- *Must it obey relativity?* No experiment requires it. Version 1 does, by its own wording.
- *Is relativistic noise infinite?* **Not for slow masses.** White noise gives infinity. But take a random field whose spectrum depends only on k² and sits only at spacelike k. Every observer sees the same statistics, and the kick rate is the same at speeds 0, 0.6 and 0.9 (NUMERICAL). Smoothed at a tenth of the separation, with strength of order one, it hides every link between masses kept inside two separate balls (NUMERICAL, on a grid of points). The heating is about 5e-30 W/kg for 0.1 mm, hopelessly small. The strength needed grows as the balls approach each other: 0.8 at radius 0.25 d and 1.5 at 0.35 d, still rising slightly with grid size.
- *What about empty space?* One kick at spacelike k can't make particles, so the glow is zero at first order. At second order two kicks can. The amplitude isn't zero in a simple scalar model, and adding up all boosted versions gives an **infinite** glow. PROVED for that toy model at that order only. This fits the "zero or infinite" lesson in `../../quiet-vacuum/DEAD-ENDS.md`. A preferred frame at a huge energy would tame it without showing up on a bench.

**(e) What would show single-graviton emission?**
- A click isn't enough. A classical wave gives the same average click rate. Carney, Domcke and Rodd (2308.12988) say this and point to sub-Poisson counting instead.
- The energy lost by binary stars measures the *total* response, quantum plus classical. It says nothing about g².
- To measure g² you'd have to prepare one excited source, count the quanta that arrive (never two at once), and divide by energy lost over hbar omega. For the repaired claim, the source must be a whole mass being shaken, not an atom's internal jump. They call such tests "likely impossible to perform in practice". So **no foreseeable experiment can supply the starting assumption**.

**(f) Quantum waves, averaged Newtonian part.**
- *One frame: KILLED by causality.* PROVED in linear theory (`tt_tail.py`). Let a source's quadrupole jump at t = 0. In Fourier space the non-local part of the tidal field is 2 pi G k_i k_j k_a k_b Q_ab / k² times (cos kt − 1). The cosine comes from the transverse waves and the −1 from the Newtonian part. The transform of cos(kt)/k² is 1/(4 pi r) for r > t and zero for r < t. So before light arrives, **the waves alone carry minus the full Newtonian tide**. If the waves are quantum, that tide is an operator. Only an operator Newtonian part can cancel it. Replace that with its average and Bob feels −(Q − average Q) at once. Alice can then change how blurred Bob's state is, faster than light, by choosing a superposition over a definite state with the same average.
- This is the cleanest form of the original T05-31 idea, and it needs no boost. The ingredients are KNOWN: Flanagan and Hughes (gr-qc/0501041, section 2.2) say the split fields are non-local although the physical tide is causal. We found no earlier use for this exact purpose, but the search was too light to claim anything. It does answer the comment by Anastopoulos and Hu (1804.11315) that the Newtonian term is "agnostic" to whether the waves are quantum: with exact causality it isn't.
- *Covariant version.* Keep a full quantum field of share g² and let an average supply 1 − g². There is no noise, and at lowest order the links have strength g². This **agrees** with the repaired claim. It isn't linear in the quantum state, so it has the usual signalling trouble once measurements happen.

## 3. What survives

**Repaired claim.** Assume:
1. the quantum part is an ordinary relativistic field theory: positive norms, a lowest-energy vacuum, causal;
2. it contains a massless spin-2 particle that couples to **mass itself** (the long-wave, whole-body coupling) with strength g²;
3. no light quantum vector couples to a number the masses carry;
4. the rest of gravity is either local operations with classical signals, or an average;
5. fields are weak, masses are slow, and the bodies are apart for much longer than light takes to cross.

Then the entangling part of the pull is at least g² times Newton's. For two oscillators in the best starting state, the entangling coupling is at least **g² K − 2 D_x**, where D_x is noise beyond the least the classical share needs. If the rest is linear too, it is exactly K − 2D with the total pull and total noise, and g² drops out.

**PROVED at lowest order, in a few lines.** Exchange between two conserved sources is a pole at q² = 0 plus a positive sum over massive states plus contact terms. Spin 2 and spin 0 both attract static masses. The pole's strength is the on-shell coupling squared, g². At zero frequency it gives −g² G m m'/r. The massive part only adds, and contact terms vanish at a distance. Section 2a then handles the noise. So yes, it's a two-line result of the spectral representation plus a published noise bound.

**Is it known?** The physics is. 2112.10798 argues both directions, though strictly only within its thought experiment. Carney (2108.06320) proves the reverse direction from unitarity and Lorentz invariance: links imply massless bosons coupled to mass. Fragkos, Kopp and Pikovski (2206.00558) dispute how much that shows. We found no paper that writes g² K − 2 D_x, but it's a one-line combination.

**Would proving it change anything? No.** Physicists already say quantised gravity predicts the links, so a quiet null result already counts against ordinary gravitons. All the repaired claim adds is that a null result also limits a *partial* graviton share. Few people believe in such theories, and nobody can measure g² independently.

## 4. The nearest question that would matter

> **Drop the gravitons. If gravity is linear in the quantum state, causal and exactly relativistic, and matter is an ordinary quantum field, does a finite glow from empty space force the static pull to create links?**

- *Why it's better.* It would turn a null bench result into "relativity, or the linear rules of quantum theory, fails", with no unmeasurable assumption.
- *Why it might be true.* Section 2d: the only relativistic noise we found that spares empty space at first order gives an infinite glow at second order. CONJECTURE beyond that toy model.
- *Try to kill it first with* noise that isn't Gaussian, noise that depends on the matter, and couplings where every order leaves the vacuum alone. If matter only has to stay finite, not silent, look for infinite sums that cancel.
- *Honest risk.* It's close to T05-120, which came out as known, and to T05-121. Gravity that follows an average escapes it. It needs its own literature search first.

For experimenters, the useful advice is already published. Measuring single-mass force noise below the threshold, with the pull known, tests all linear theories without links. 2603.26075 gives about 1e-18 m/s² per root hertz for masses 1 mm apart.

## Limits of this attack

- Everything is lowest order in G, with slow matter.
- The infinite glow is shown for one scalar toy model, not for gravity.
- "Kills" in (b) are logical counterexamples. The classical part they need is either noisy or has the averaged field's problems.
- We used the standard fact that long-wave gravitons couple to all energy with one strength, but didn't open Weinberg's papers on it.

## Scripts

All run in seconds with `OMP_NUM_THREADS=1`: `noise_partition.py`, `weyl_coupling.py`, `cancel_vector.py`, `tt_tail.py`, `relativistic_noise.py`.

## Papers opened

Read in part, at the sections used: 2112.10798, 2108.06320, 1804.11315, 2603.26075, 1311.4558, 2308.12988, gr-qc/0501041, hep-ph/9710562. Abstract or keyword search only: 2206.00558, 2501.16253, 2412.04839, 1706.01856, 1807.07015, 2408.00094.
