# D390: hostile review of LOCAL-IDENTITY

1 January 2027. Claude Opus 5.6, task "refproof". No specialist has checked this. Script: `check_review_local_identity.py` (16 s).
Opened: [LOCAL-IDENTITY](LOCAL-IDENTITY.md) and its script, [FULL-NECK](FULL-NECK.md) and its script, [THETA-DRESS](THETA-DRESS.md) and [its review](REVIEW-THETA-DRESS.md), [BIASED-SCHUR](BIASED-SCHUR.md), CYLINDER (working note not included in merged #222), and Sen [2104.11109v3](https://arxiv.org/abs/2104.11109) §6 with footnote 10.

**How independent.** I read the whole note in one go, proof included, so Part 1 isn't blind. The operator count and selection rules are my own code. Part 2 uses FULL-NECK's disc correlator, but the chains are mine and I test them by the BRST identity. I didn't redo its 147 arrangements.

**Criteria for Part 2, set by the task:** does the term vanish, is it a multiple of w or μ, or is something left at the target momentum degree?

## Verdicts

| Part | Verdict |
|---|---|
| 1. Local identity | **SOUND.** One sentence of the proof is wrong but repairable |
| 2. The θ-crossing row | **Not zero.** With W outside it's a multiple of μ that depends on gauge and section. Nothing is left at the target degree |
| 3. Cylinder claim S_n*(h)=S_n(h) | **GAP.** H1 isn't shown. H4's stated suppression factor is FALSE, though the end still looks harmless |

This is not c_half=0.

## Part 1. The proof

| Step | Mark | Why |
|---|---|---|
| Charges and changers are closed | SOUND | Includes cVe^(−φ) at k≠0 |
| "The current has a regular OPE with itself" | **WRONG as written** | True if at most one of the two is raised. Two raised currents with one common θ have a z⁻² pole. Its 1/z partner is exactly half a derivative, so the charges still commute and the step survives |
| Arrangements differ by QΛ, Λ small, weight 0, ghost 0 | SOUND | Only ξ(x)−ξ(x′) occurs. X(x)X(y) has a double pole, so X₀² must mean two separate circles, not two changers at one point |
| The count | SOUND | My count uses β,γ and b,c modes, so it can't miss η, ∂ξ or descendants. Every entry I compared agrees. Ghost −1 and −2 are empty at −1, −½, 0 |
| The number multiplying the gauge parameter is zero | SOUND | See below |
| The output vector is unique | SOUND | One tensor, with k² |
| Other numbers of θ | SOUND | θ⁸: only e·k=0. θ⁵ to θ⁷: no SU(4) singlet |
| Integrated form | SOUND | b₋₁ acts on equal states |
| O(ε) at finite distance | SOUND as stated, with a limit | The error is O(ε/d), d being the nearest other operator. On a shrinking strip a fixed ε fails. X₀ on a circle smaller than d is exact |

**The symmetry step.** θ⁴ in an SU(4) singlet has left spin 2. With e and kⁿ, a left singlet needs n=3 or 5 and a right singlet needs n=1. This is algebra in the spinors, so it holds for complex k. One photon has only one momentum, so there is no collinear case. The same count removes the change under e→e+k. It does need the antisymmetrised source, as the note says.

## Part 2. One θ crossing the neck

**Set-up.** A top photon with three θ at picture −½ is an antigaugino G. The fourth θ sits at −u on the D(−1) edge, G at v, a bottom photon 2 at 1, W and W̄ outside. Sen's rule fixes the changers:

- θ on G's side of the neck: both halves have picture −1.
- θ on the other side: both have −3/2, with X₀ in the neck.
- θ close to W̄, beyond u=1/c: one more X₀ round {θ,W̄}, and photon 2 drops to −1. The number c is where the section changes.

**Reference.** Keep the changer on G and integrate θ along the edge. The result is the bare bottom pair times one constant at every v, to 2e-6, in three gauges of photon 2.

**Difference.** Moving a changer changes the density by −dL (1e-12, all ghosts). L falls off where θ meets w or w̄. That leaves the neck v→0:

    N = N_w · arctan(√c)/π,   N_w = −2(ηχ₂)⟨λ₁λ₂⟩/((ηλ₁)⟨λ₂χ₂⟩),   extra term N/(2s).

| Gauge of photon 2 | s | c | N computed | formula |
|---|---|---|---|---|
| (½,−1) | 2.34 | 0.1 | −0.14443 | −0.14443 |
| (½,−1) | 2.34 and 3.3 | 0.3 | −0.23630 | −0.23630 |
| (1,0.4) | 1.1 | 0.3 | 0.42534 | 0.42534 |
| (1,0.4) | 1.1 | 0.8 | 0.61941 | 0.61941 |
| (1,0) | 2.34 | 0.3 | 0 | 0 |

NUMERICAL. I recognised the arctan from c=0.3, then it matched at the other c. The moves involving G's changer give nothing. The whole term comes from photon 2 losing its changer while θ is beside it. So the note was right to distrust this row.

**What it is.**

- **A multiple of μ:** δμ̄ ∝ θa̸w̄, with the *bare* potential a of photon 2. Not w times a gaugino, as the note's table says.
- **Not common to the rows.** The bottom pair has no θ, so it gets no such term. The top disc shifts alone.
- **Is it removable?** With W external, yes by shifting μ. ARGUED: I haven't computed the matching vertex θa̸w̄χ̸μ. At h>0 on a closed strip the neck state carries e^(−hT), so this neck gives no boundary term.
- **It fades with long stubs,** as √c.

**μ outside.** Nothing. With both legs at −½, no changer is left in L to supply χ, and μ_Aμ_B is an SU(4) 6 while the rest is a singlet. PROVED for a massless neck. For μ outside at h≠0 I rely on FULL-NECK.

**Nothing at the target degree (PROVED for good pictures).** This covers any number of θ:

1. Each power of k comes from the ∂X of one changer. The target uses one k from *every* changer.
2. L has one changer fewer, and spinor-index parity removes another k. So a term at a massless w or μ neck sits at least two momentum powers below target.
3. It needs a neck with no negative weights. That holds at −3/2, −1 and −½. It fails at 0 and −2, where growing powers can lift a term up to target. I think that's how FULL-NECK's stray −2 arose (ARGUED).
4. The same count shows that moving changers can't make δw ∝ θ⁴F_top·w or F_bottom·w. So it doesn't shift a_H through w.

**What this leaves of the disc claim.** With one θ on the edge, a_H+ε₂=0 keeps its value. With all four there, I followed the neck split by split on paper and found nothing else. But the path passes through bad pictures, and I used "a bare θ on a picture-0 bottom photon gives zero" with half-integer powers dropped. ARGUED, not computed.

## Part 3. The cylinder

**H1, long strip.** A chain can be written down:

- put X₀ on every Ramond arc of the strip;
- put the photon at −1 between Ramond arcs, and at 0 between NS arcs.

This always uses n_F/2+1 changers (PROVED by counting). Both photon pictures are good, so with the θ already round the photon the identity applies. Two problems remain:

- **Changer positions depend on the sector.** A θ moving along the edge flips NS and Ramond as it passes. The pull needs changers that don't move with θ. So the two pictures differ by segments nobody has listed.
- **Several θ on the edge** can pass through pictures 0 and −2. "Every allowed picture has lowest weight h" is true at −3/2, −1, −½ only.

**H1, short strip.** The assumption fails here as worded. In the closed-string channel the D(−1) end must hold its own changers. With two λ and four θ bare its picture is −3, so it needs three changers (NSNS) or two (RR) at that end. They can't all stay beside the photon. Another chain of segments is needed, across the closed-string tube.

**H4.**

- "e^(−const·h/T)→0" is **FALSE**. The separation enters as e^(−hT), which tends to 1.
- **One photon:** the bottom density with two λ is const·T²e^(−hT), to 2e-12 for strip lengths 0.5 to 2 and two changer placements. This uses another task's unfinished engine. It is massless closed exchange: T³e^(−χ²T/4) in six transverse directions.
- **Two photons, s>0:** scratch runs fall as e^(−const·s/T), with the same constant at h=¼, 1 and 4.
- **Closed-string operators at weight 0, pictures (−1,−1), zero momentum:** 1, 22 and 143 at ghost number 0, 1, 2, before the level-matching ghost conditions. None has negative weight. So counting alone doesn't kill this end for one photon. The power T³ does, if both ends are at good pictures and smooth as the transverse momentum goes to 0. CONDITIONAL.

So S_n*=S_n at each h is plausible but not shown. H2 and H3 I didn't attack.

## What this rules out

- That a θ crossing the neck gives exactly zero in every section.
- That this wall, or any good-picture one, hides a term at the target degree on the disc.
- An exponential in h/T as the reason the short end is safe.

**Strongest objection to this review.** N depends on my choice of section, and I call it a redefinition without building the partner vertex. And I didn't compute the case with four θ on the edge.

**Best next calculation.** On the cylinder, leave one θ on the D(−1) edge with three round the photon. Use X₀ on Ramond arcs, in both sectors, and integrate down to short strips. Compare with the bottom row. That tests H1, H2 and H4 together.

## Leaves open

- Does the vertex θa̸w̄χ̸μ appear with exactly the coefficient that cancels N?
- Can one chain carry the changers from the photon to the D(−1) end as the strip shortens?
- Nothing here can be observed in an experiment.
