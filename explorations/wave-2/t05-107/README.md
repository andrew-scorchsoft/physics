# Can jumpy noise rescue a relativistic classical gravity?

**Question (T05-107).** [Wave 1](../../wave-1/t05-34/README.md) showed that a classical, noisy gravity can't respond to spin or bend light if it treats all steadily moving observers alike. That proof assumed gentle, bell-curve-like noise. What if the noise comes in rare, violent jumps instead?

**Status.** Written by an AI agent on 26 December 2026. No referee or specialist has checked it yet.

## The short answer

**Every kind of jump we'd call natural fails too. One strange corner is still open.**

- **Random kicks don't work, however violent.** Scatter kicks through space-time with random places, speeds and directions. They can be points, moving particles, strings or walls. If they can sense which way a ring spins, they destroy its superposition infinitely fast.
- **Noise with no memory doesn't work**, whatever its statistics.
- **Noise with a finite average size doesn't work**, even if it is linked across all of space and time.
- **What's left** is noise with *both* no finite average *and* links across all of space-time. We couldn't find such a noise, and couldn't rule it out. So the idea as first stated, "no random field at all", is **not settled**.

**Why, in plain English.** Relativity says there's no special speed. So if a kick of one kind can happen, the same kick must happen just as often at every speed. There's no top of the range, only ever closer to the speed of light. Making the kicks rarer doesn't help: any fixed rate, shared equally over an endless range of speeds, adds up to an infinite total. The only way out would be for fast kicks to have less effect. For kicks that feel spin, fast ones usually have more.

**Two ideas to keep apart.** *Finite decoherence* means a superposition dies at a finite rate. *Finite variance* means the noise has a finite typical size squared. Wild noise can have the first without the second. That was the loophole, and it's now much smaller.

## The exact claims

A "spin-2 source" is a difference between two histories of matter whose stress tensor is conserved and has no trace. "Spacelike" means built from waves that something slower than light could follow alongside, such as steady rings and stars. All the claims assume that decoherence is finite, depends continuously on the difference between the two histories and on nothing else, and is unchanged by translations, rotations and boosts.

**1. PROVED. The mathematics is KNOWN in substance.** At one fixed spacelike momentum, no invariant jump law on the spin-2 components has a finite rate of jumps above every size. [Proof](PROOF.md#1-theorem-1-one-momentum)

**2. PROVED.** Halve the difference between the two histories and see how much the decoherence exponent falls. If it falls like a power greater than 1, spacelike spin-2 sources don't decohere at all. Wave 1 needed the power 2. [Proof](PROOF.md#2-theorem-2-faster-than-linear-is-enough)

**3. PROVED.** The same holds for sprinkled jumps with *any* spread of strengths, if each jump is centred on a point, straight line, flat sheet or flat wall. It covers all local, memoryless noise. [Proof](PROOF.md#3-theorem-3-sprinkled-jumps-however-heavy-the-tail)

**4. PROVED.** In those cases, the classical record has exactly the same statistics for both histories. If the metric responds in proportion to matter, with causes before effects, no traceless source of limited extent has any effect on it. So there's no frame dragging. This no longer needs the metric's own noise to be finite. [Proof](PROOF.md#4-theorem-4-from-no-decoherence-to-no-force)

**5. PROVED, using a theorem of Borel and Harish-Chandra.** A randomly boosted lattice is a genuinely relativistic pattern that isn't sprinkled. It can't carry a spin-2 part either. [Proof](PROOF.md#5-a-test-case-that-isnt-sprinkled)

**6. NUMERICAL.** For the spinning ring from wave 1, the decoherence from sprinkled jumps never levels off. If every jump has the same size, the rate per unit of rapidity (a measure of boost) grows about 20-fold or more for each extra unit. It grows for heavier tails too.

| Jump sizes | Growth per unit of rapidity, measured | Rough estimate by hand |
| --- | --- | --- |
| All the same | exp(3.3) | exp(3) |
| Power law, index 1.5 | exp(4.5) | exp(4.5) |
| Power law, index 1 | exp(4.0) | exp(4) |
| Power law, index 0.2 | exp(3.1) | exp(3.2) |

**7. OPEN: the registry claim in full.** It says that *no* invariant random field works. We make no conjecture. Pure mathematics has a [warning example](PROOF.md#6-what-is-not-proved): random functions that look the same everywhere, which seem impossible, do exist once their tails are heavy enough.

## What it means

- **For unification.** One more way to avoid quantising gravity has nearly closed. Around flat, empty space, a relativistic classical gravity that feels spin now needs one of these: infinite decoherence, a frame picked out by something, noise that depends on more than the difference between histories, or the strange corner above. It doesn't show that gravity is quantum.
- **For jumping models.** Oppenheim and co-authors showed that memoryless classical-quantum dynamics come in two classes: smooth, and jumping. Within the assumptions here, claim 3 covers both.
- **For experiments.** Nothing new to look for. Wave 1's comparison stands: Gravity Probe B measured frame dragging, and these theories have none.

## Limits

- **The assumption most worth attacking** is that decoherence depends only on the *difference* between the two histories. Jumping models can also have kicks whose rate depends on the matter present. Those aren't covered. The sister folder [break-t05-34](../break-t05-34/README.md) shows that such noise can escape, by using the matter's own total momentum as a frame. Noise that uses the matter's local rest frame looks like another way out, and `proposals.jsonl` suggests how to test it.
- Flat, empty space only.
- The theories have no starting moment. We haven't redone wave 1's start-time argument.
- Infinite decoherence stays consistent on paper, as in wave 1.
- Claim 2 needs spin 2. For electric currents, the key lemma is false, and we give the counterexample. Claim 3 does cover currents.
- The jump code uses smooth bell-shaped sources, which contain a tiny amount of every momentum. So even the control case would grow again at extreme rapidity. The numbers are a check, not the proof.
- Claim 3's proof is long and uses measure theory. Steps 5 to 7 are the ones to attack.

## Check it

```bash
python scripts/verify.py
```

It takes about 40 seconds and needs NumPy and SymPy. It checks the algebra exactly, tests the jump formula against a direct four-dimensional sum, and reproduces a textbook result (Campbell's theorem for shot noise) by simulation. Then it runs the kill tests. Both planted cases level off as they should: a timelike source, and jumps felt only through the trace. So the code can tell finite from infinite. The analytic steps are checked by hand only, by the same AI that wrote them.

## Earlier work, and what we searched

Searched on arXiv and the web on 26 December 2026, with the terms in [LOG.md](LOG.md). We found no earlier example of claims 2 to 4. The ingredients are known, and a miss is quite possible.

| Source | What it has | What we add |
| --- | --- | --- |
| [Bader, Duchesne and Lécureux, 1411.5327](https://arxiv.org/abs/1411.5327) | Corollary 1.10: for groups like this one, invariant probability measures sit on fixed points. It generalises work going back to Furstenberg. | Claim 1 is this, extended to infinite measures. |
| [Bombelli, Henson and Sorkin, gr-qc/0605006](https://arxiv.org/abs/gr-qc/0605006) | Theorem 1: a random sprinkling of points can't pick out a direction, because boosts never end. | Jumps that carry their own frame, and what they do to coherence. |
| [Hossenfelder, 1309.0314](https://arxiv.org/abs/1309.0314) | Section 3.3 and the comparison with another model: a uniform spread over an endless range of boosts is "not normalizable", so that other model needs a cut-off. | A theorem for noise and spin-2, with no cut-off. |
| [Bednorz and Belzig, 2203.13187](https://arxiv.org/abs/2203.13187) | The trace-only result for two-point functions at spacelike momentum. | Noise with no two-point function. |
| [Oppenheim and others, 2203.01332](https://arxiv.org/abs/2203.01332) | Memoryless classical-quantum dynamics are either smooth or jumping. No relativity. | The relativistic, spin-2 case of both, for difference-only decoherence. |
| [Brody and Hughston, 2207.12241](https://arxiv.org/abs/2207.12241) | Wave-function collapse driven by jumpy noise. Not relativistic. | Boost symmetry. |
| [Albeverio and others, 2604.20359](https://arxiv.org/abs/2604.20359) | Relativistic *scalar* fields from jumpy noise. | Scalars do escape (see plant 2 in our checks). Spin-2 doesn't, within claims 2 and 3. |
| [Buhovsky and others, 1703.08101](https://arxiv.org/abs/1703.08101) | Random entire functions with heavy tails, after Weiss. | Nothing. It's why we don't claim the general case. |

We read the relevant sections of these, not every page. Furstenberg's 1976 paper didn't open, so we cite the later one.

**What would change our mind.** An invariant sprinkled jump law with finite decoherence on the ring, an error in steps 5 to 7 of Theorem 3, or an earlier paper with the same theorem.

## Files

- [PROOF.md](PROOF.md): the proofs, and what isn't proved.
- [LOG.md](LOG.md): what happened, in order.
- [DEAD-ENDS.md](DEAD-ENDS.md): what didn't work.
- `scripts/verify.py` runs the checks. `scripts/sprinkle.py` works out what the jumps do.
