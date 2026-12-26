# T05-01: can classical gravity entangle two flat plates shifted sideways?

**Yes, in the least noisy classical model. PROVED on paper, with interval-arithmetic certificates.** And it doesn't need plates or a sideways shift: two identical long cones, base to base, do it in the standard layout. No outside specialist has checked this.

## The question

Many experimenters hope to show gravity is quantum by letting it entangle two small masses. That works only if classical gravity can't do the same. In classical-gravity models the pull comes with unavoidable noise, and the noise usually wins.

A 2026 preprint, [arXiv 2611.38148](https://arxiv.org/abs/2611.38148), proves that it always wins for two identical bodies, separated by a plane and shifted along the line joining them, if gravity acts on the unsmeared mass. Its abstract states this for "masses that can be separated by a plane". We asked whether other shifts and shapes behave the same way.

## The answer

One number decides it. Let **G** be the energy change when a body is shifted against its own copy, divided by the same change against the other body. If G is below sqrt(2) = 1.414, the pair entangles. Otherwise it never does.

| Pair, no smearing, one plane between them in every branch | G | Entangled? |
| --- | ---: | --- |
| Discs, radius 1, thickness 0.1, gap 0.1, both shifted sideways by 1 | 1.373 | Yes |
| Same discs, half the thickness and gap | 1.182 | Yes |
| Eight-step spire and its upside-down copy, wide ends facing, shifted 0.02 **along the line** | 1.306 | Yes |
| The same two spires, both the same way up | 7.46 | No, as published |
| Discs as thick as their radius, shifted sideways | 2.845 | No |

Close thin plates see almost the same field from each other as from themselves, so the noise advantage vanishes. Turned-round cones work the same way: a small shift just adds a thin layer to each base.

## Exact claims

1. **PROVED.** For thin facing plates of any shape, shifted sideways by a fixed amount, G tends to 1 as gap and thickness go to 0. The discs in the original idea have G = 1.373 +/- 0.0007 (certified), and the partial transpose of the evolved state goes negative.
2. **PROVED.** Two congruent solid cones, base to base and shifted along their axis, also reach G close to 1 when they're long and close enough. The spire pair above is a certified finite example.
3. **PROVED, a wider safe zone.** If each body is mirror-symmetric in a plane parallel to the separating plane, and each shift is within 72 degrees of the line perpendicular to that plane, then classical gravity never entangles them. The bodies can differ in shape, size, mass and shift, and can be offset sideways. This covers spheres, and discs, cylinders and cubes standing square to the plane.
4. **NUMERICAL.** Thin striped plates entangle from about 79 degrees. What happens between 72.2 and 79 degrees is open.

[PROOF.md](PROOF.md) has the exact hypotheses.

## What it means

- **For the published theorem.** As proved, it stands. In fairness, the paper says its shifts are "collinear with the direction of the separation", the theorem says "delocalised over Δx in that same direction", and its appendix adds: "we do not claim that any two bodies, with no material overlap in any branch, do not get entangled if the DD trade-off is saturated". But the abstract and Corollary 1 ("non-entangling dynamics between bare plane-separated masses, in the absence of smearing") don't repeat the limits. Read without them, they're false. So is the wide reading of Corollary 2, that entangling needs the force law to fail by about 84%: our examples keep Newton's force intact.
- **For experiments.** Spheres shifted within 72 degrees of the joining line are safe. For equal shifts straight sideways, a scan of touching and separated spheres never went below G = 2.4 (NUMERICAL). Anyone using close, wide, flat masses with sideways shifts, or lopsided masses, should compute G first.
- **For quantum gravity.** Seeing some entanglement doesn't by itself prove gravity is quantum, unless the geometry or the amount is checked too. The classical amount is tiny: the partial transpose reaches -0.002 for the discs and at most -0.081 as G nears 1, against -0.5 for quantum gravity without noise. This says nothing about which kind of gravity nature uses.

## Limits

- It covers one family: continuous, memoryless, Newtonian classical-gravity models. The counterexamples use the least noise allowed. More noise can destroy the effect.
- Bodies are rigid, continuous blocks in two-position superpositions. Real matter is made of atoms, and with literally no smearing the nuclei dominate the noise. The continuum picture needs smearing longer than the atomic spacing but far smaller than the plates. Small smearing doesn't undo the result (PROOF.md, section 1).
- It's far from the laboratory. Discs need gap and thickness below about 0.11 radii each for a shift of one radius. Cones need a height above about 10 base radii when the faces are 0.02 radii apart (NUMERICAL).
- We ignored Casimir forces, spreading wave packets and every other noise source.

## How to check it

    python scripts/verify.py            # mpmath and numpy, about 40 seconds
    python scripts/certify_discs.py     # round discs, needs python-flint, about 1 second
    python scripts/explore_design.py    # second method and design curves, about 10 seconds

`verify.py` certifies the plates and spires by interval arithmetic, rebuilds the density matrix, reproduces two published critical distances and runs planted failures.

## Closest earlier work

Searched on 2026-12-26: web and arXiv, using classical-gravity entanglement, Diósi-Penrose, plates, discs, perpendicular and transverse shifts, form factors, separating planes and mirror-image bodies.

- **[2611.38148](https://arxiv.org/abs/2611.38148)**, Braccini et al. Opened in full. Has the threshold sqrt(2) and the collinear theorem. Its unequal-body appendix gives G >= 1 but no example below sqrt(2).
- **[2411.02287](https://arxiv.org/abs/2411.02287)**, Trillo and Navascués. Opened. First showed that sideways shifts help, for smeared point masses closer than about 2.2 smearing lengths. We add unsmeared, disjoint bodies.
- **[2411.12631](https://arxiv.org/abs/2411.12631)**, Tang et al. Main text opened. Optimises body shapes for quantum gravity's entangling rate, including interleaved combs. It doesn't treat the classical noise floor.
- **[2603.26075](https://arxiv.org/abs/2603.26075)** and **[2501.16253](https://arxiv.org/abs/2501.16253)**. Text searched. General noise and entangling conditions, no plate or flipped-body example seen.

We found neither the plate and cone examples nor the 72 degree theorem stated earlier. That isn't proof they're new.

**What would change our mind:** an error in the short test of section 0, a different noise floor for extended bodies, or an earlier paper with the same examples.
