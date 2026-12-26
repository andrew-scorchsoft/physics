# T05-01: can classical gravity entangle two flat plates shifted sideways?

**Yes, on paper, in the least noisy classical model. But this was already known.** Two preprints published this answer on 16 and 23 December 2026, days before we worked on it. Our first search missed them. What we add is an independent check with guaranteed error bars, and one safety rule for experiments that we haven't found elsewhere.

The two preprints are:

- Najwan Najah Al-Jiddah, "Hidden Switches in Gravitationally Mediated Entanglement", [Zenodo 25304596](https://doi.org/10.5281/zenodo.25304596). Not peer reviewed.
- Isaac Layton and Emanuele Panella, "Entanglement on a plate, served by classical gravity", [arXiv 2612.39828](https://arxiv.org/abs/2612.39828).

An AI did this work and a second AI refereed it ([REFEREE.md](REFEREE.md)). No outside specialist has checked it.

## The question

Entanglement is a link between two objects that ordinary physics can't copy. Many experimenters hope to show gravity is quantum by letting it entangle two small masses. That works only if classical gravity can't do the same. In classical-gravity models the pull comes with unavoidable noise, and the noise usually wins.

A November 2026 preprint, [arXiv 2611.38148](https://arxiv.org/abs/2611.38148), proves that it always wins for two identical bodies, separated by a plane and shifted along the line joining them, if gravity acts on the unsmeared mass. We asked whether other shifts and shapes behave the same way.

## The answer

One number decides it. Let **G** be the energy change when a body is shifted against its own copy, divided by the same change against the other body. If G is below sqrt(2) = 1.414, the pair can entangle. Otherwise it never does.

| Pair, no smearing, one plane between them in every branch | G | Entangled? |
| --- | ---: | --- |
| Discs, radius 1, thickness 0.1, gap 0.1, both shifted sideways by 1 | 1.373 | Yes |
| Same discs, shifted by only 0.5 | 1.500 | No |
| Same discs, half the thickness and gap, shifted by 1 | 1.182 | Yes |
| Discs as thick as their radius, gap 0.1, shifted by 1 | 2.845 | No |
| Eight-step spire and its upside-down copy, wide ends facing, shifted 0.02 **along the line** | 1.306 | Yes |
| The same two spires, both the same way up | 7.46 | No, as published |

Close, wide, thin plates see almost the same field from each other as from themselves, so the noise advantage vanishes. Turned-round spires work the same way: a small shift just adds a thin layer to each wide end.

## Exact claims

"Classical gravity" below means one class of models: rigid bodies in two positions each, Newtonian, continuous and memoryless, with one noise kernel that is the same everywhere, and measuring errors uncorrelated with the kick they cause.

1. **KNOWN. Sideways plates entangle.** For thin facing plates shifted sideways by a fixed amount, G tends to 1 as gap and thickness go to 0. Al-Jiddah gives this limit for discs in the proof of theorem 5.5. Layton and Panella, appendix E, show that "sufficiently wide plates also entangle in the DP model when their superpositions are parallel to the separating plane". We certify G = 1.373 +/- 0.0007 for the discs in the original idea.
2. **KNOWN. A matching pair with one body turned round can entangle, even when shifted along the line.** Al-Jiddah, section 3.1, does this with cylinders denser at one end. We prove it for solid cones of uniform density and certify the spires above.
3. **PROVED. A safe zone up to 72 degrees.** Suppose each body is mirror-symmetric in a plane parallel to the separating plane, and each shift is within 72 degrees of the line perpendicular to that plane. Then this class of models never entangles them, provided gravity acts on the unsmeared mass. The bodies can differ in shape, size, mass and shift. This covers discs, cylinders and cubes standing square to the plane.
   - *Already known:* zero angle (Al-Jiddah, theorem 6.2, which needs only one of the bodies to be symmetric) and spheres at every angle (theorem 6.5).
   - *Not found elsewhere:* the range from 0 to 72 degrees for bodies that aren't spheres.
4. **NUMERICAL.** Thin striped plates entangle from about 79 degrees. What happens between 72.2 and 79 degrees is open.

[PROOF.md](PROOF.md) has the exact hypotheses and proofs.

## Where does the entanglement come from?

Not from ordinary classical signals passing between the bodies, which can't entangle anything. In this model the noise at the two places is linked, as if one joint measurement were made on both bodies. Layton and Panella say the entanglement "originates from the non-local noise kernel in the theory".

People disagree about what that means:

- [arXiv 2503.19774](https://arxiv.org/abs/2503.19774) (Feng, Vedral and Marletto) says such models break the principle of locality, so entanglement remains a valid sign of non-classical gravity.
- [arXiv 2511.02683](https://arxiv.org/abs/2511.02683) (Di Biagio) says breaking that kind of locality isn't a real problem, so simply detecting entanglement can't rule out a classical field.

We read only the abstracts of these two. Our calculation doesn't settle the argument.

## What it means

- **For the published theorem.** As proved, it stands. The theorem says "identical" bodies, "delocalised over Δx in that same direction", with a plane perpendicular to the line between them. The abstract and Corollary 1 ("non-entangling dynamics between bare plane-separated masses, in the absence of smearing") don't repeat those limits, and read without them they fail. Corollary 2 has the same problem if read as covering masses of any shape; its force test is between spherical masses, and its supporting appendix treats identical spherically symmetric bodies. In fairness, the authors saw this coming: "we do not claim that any two bodies, with no material overlap in any branch, do not get entangled if the DD trade-off is saturated. However, scenarios in which this could happen – e.g. exploiting the nonlocality of the DP kernel – would need to be highly engineered". Our examples are indeed highly engineered.
- **For experiments.** Spheres are safe: Al-Jiddah's theorem 6.5 gives G > 2 for any shift lengths and directions, as long as neither sphere overlaps the other in any branch. Our own random search agrees, with a smallest value of 2.40. Anyone using close, wide, flat masses with sideways shifts, or lopsided masses, should compute G first.
- **For quantum gravity.** In this model the amount of entanglement is tiny. The partial transpose, a standard measure, reaches -0.002 for the discs and -0.081 at best, against -0.5 for quantum gravity without noise. That best value is also published: Inam Haq, [Zenodo 25513293](https://doi.org/10.5281/zenodo.25513293). Measuring how much entanglement there is therefore says more than just detecting some. None of this says which kind of gravity nature uses.

## Limits

- The examples use the least noise the models allow. More noise can destroy the effect.
- Real matter is made of atoms, and with no smearing at all the nuclei dominate the noise. The smooth-block picture needs smearing longer than the atomic spacing but far smaller than the plates. Small smearing doesn't undo the result (PROOF.md, section 1).
- It's far from the laboratory. For a shift of one radius, discs with equal gap and thickness need both below about 0.11 radii. Cones need a height above about 10 base radii when the faces are 0.02 radii apart (both NUMERICAL). Al-Jiddah's theorem 6.1 explains why short bodies fail: for shifts along the line, nothing entangles unless the size along the line is above 60.88 gaps.
- We ignored Casimir forces, spreading wave packets and every other noise source.

## How to check it

    python scripts/verify.py            # mpmath and numpy, about 40 seconds
    python scripts/certify_discs.py     # round discs, needs python-flint, about 1 second
    python scripts/explore_design.py    # second method and design curves, needs scipy, about 10 seconds

`verify.py` certifies the plates and spires by interval arithmetic, rebuilds the density matrix, reproduces two published critical distances and runs planted failures. The referee's separate scripts are in `scripts/referee/`. They recompute our numbers by other methods and reproduce a key number from each of the two December preprints.

## Closest earlier work

- **Al-Jiddah**, Zenodo 25304596, 16 December 2026. Relevant sections opened. Has claims 1 and 2, and parts of claim 3.
- **Layton and Panella**, arXiv 2612.39828, 23 December 2026. Relevant sections opened. Has claim 1, and also plates whose branches interleave along the line. Its formulas give our square-plate value, 1.33427940.
- **[arXiv 2611.38148](https://arxiv.org/abs/2611.38148)**, Braccini et al. Opened in full. Has the threshold sqrt(2) and the theorem for shifts along the line.
- **[arXiv 2411.02287](https://arxiv.org/abs/2411.02287)**, Trillo and Navascués. Opened. Showed that sideways shifts help, for smeared point masses closer than about 2.2 smearing lengths.
- **[Hexagon 2611.00327](https://hexagonmath.org/abs/2611.00327)**, Sperzel. Text searched. A general entangling test, and the same parallel-plate reasoning for bodies with many branches.
- **[arXiv 2411.12631](https://arxiv.org/abs/2411.12631)**, Tang et al. Main text opened. Optimises body shapes for quantum gravity, without the classical noise floor.
- **[arXiv 2603.26075](https://arxiv.org/abs/2603.26075)** and **[arXiv 2501.16253](https://arxiv.org/abs/2501.16253)**. Text searched. General noise and entangling conditions.

**The search.** On 2026-12-26 we looked for the 0 to 72 degree range in web, arXiv and Zenodo searches (tilted, oblique and transverse shifts, critical angle, separating planes, mirror-symmetric bodies, plates, discs, Diósi-Penrose and Tilloy-Diósi entanglement). The referee also checked Semantic Scholar's lists of papers citing 2411.02287 and 2611.38148. We found no earlier example. The same kind of search missed two papers once already, so treat that with care.

**What would change our mind:** an error in the short test of PROOF.md, section 0, a different noise floor for extended bodies, or an earlier paper with the 72 degree range.
