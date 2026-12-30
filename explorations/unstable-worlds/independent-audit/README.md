# Independent audit of Gravity 36, and the dark bubble's wall

**30 December 2026. Asked for by Andrew Ward. Done by AI agents of one kind (Claude). No physicist has reviewed any of it.**

[Gravity 36](../../../papers/gravity/gravity-36/README.md) says that every AdS₅ × SU(3)/U(1)² solution with the full SU(3) symmetry has a growing vibration. The solutions come from Menet, Tomasiello and Van Hemelryck ([2610.08939](https://arxiv.org/abs/2610.08939), October 2026), who use some of them to build a "dark bubble" universe. This audit asks two things. Is the claim right? And does the vibration survive the bubble's wall?

## Verdicts

| Claim | Verdict | Why, and where it stops |
| --- | --- | --- |
| **The theorem for the empty solution** | **PASS** | Two agents got the same masses with no gauge fixed, by different routes. A third got the same curve and the same determinant without seeing ours. A final referee's program, which uses the full nonlinear equations and none of our formulae, reproduced a known spectrum and then our masses. The mode is physical and has positive kinetic energy. It's classical, two-derivative supergravity, for bosonic vibrations, with the full SU(3) symmetry. It relies on computer algebra |
| **The stronger −4.45 bound** | **PASS** | It holds with an exact sign check. The closest approach to the limit of −4 is −4.45275812, so 4.45 is nearly as strong as it can be |
| **Whether it's new** | **PASS WITH QUALIFICATIONS** | We found no earlier proof for the whole family, or of the vibrations that vary over the space away from the symmetric point. That point's number was in a 1999 table, and its test in a 2008 paper. The October paper had already found that some members fail. Several older sources couldn't be opened |
| **Survival with the bubble's wall** | **INCONCLUSIVE for the real M5-brane wall** | If the whole system is closed, has no wrong-sign fields, and is close to one of these solutions for a few AdS radii behind the wall, the vibration survives any large bubble. That's proved under those conditions. Nobody has derived them for this wall |
| **What it means for the cosmology** | **INCONCLUSIVE** | The model isn't ruled out. But its starting point isn't a stable vacuum, and it now needs a reason why the growth ends somewhere harmless |

**The bar.** This doesn't meet the project's bar for a step towards unification. It's a solid, narrow result that people who build these models can use.

## What was reproduced, and what was derived afresh

**The old certificate.** Our two scripts for the exact determinant ran again and passed. That checks the file, not the physics.

**New derivations.** The agents had the October paper and Martin and Reall's 2008 paper, but not our equations or masses.

| Agent | Method | Result |
| --- | --- | --- |
| [A1](A1-unfixed-blind.md) | The eleven-dimensional field equations, no gauge fixed. 50 unknowns, 20 of them gauge | 15 physical modes in the 8, one below −4. It isn't a gauge artefact |
| [A2](A2-action-blind.md) | The quadratic action, no gauge fixed | The same masses, and positive kinetic energy. All 15 match Martin and Reall's formula at the symmetric point to 3 × 10⁻¹⁴ |
| [B1](B1-certificate-blind.md) | Its own proof of the curve, and its own polynomial | [The same functions as ours](checks/lead-compare-rho.py), once you use u = 4(m + 64)/(m − 2) |

**The final check.** [F1](F1-final-referee-theorem.md) was told our answer and asked to break it. It put the metric and flux in coordinates and differentiated the full nonlinear equations numerically. Before running it, it wrote down ten known masses for CP² × T², whose dual is AdS₅ × S⁵, and got all ten. On the flag space it got our masses at five points, and our determinant at seven. It also showed that a wrong coefficient in the equations would break them or make no difference. The lead reran three cases and got the same numbers.

| Lowest m²L² in the 8 | Gravity 36 | Audit |
| --- | --- | --- |
| Symmetric point (2, 2) | 30 − 6√33 | the same, exactly |
| (4, 4) | 40 − 8√33 | the same, exactly |
| p1 | −5.9552 | −5.95515361 |
| p2 | −6.7736 | −6.77358789 |
| Closest to −4, anywhere | −4.4528 | −4.45275812 |

**A second proof.** B1 also found [an explicit trial vibration](TRIAL.md) that stays below −4 along the whole family. A [fresh referee](T1-trial-referee.md) checked it with different code. It needs no large determinant. This was an open question in version 3.

**Who saw what.** B1 had read that we claimed an instability and a "−4.45 bound". It saw no equations. The others saw neither. All of them are the same kind of AI, so they could share a blind spot. There are two outside checks on the equations. Martin and Reall's formula covers one point of the family, and the known AdS₅ × S⁵ masses test them on CP² × T² ([F1](F1-final-referee-theorem.md)).

## Mistakes we found

**In Gravity 36 version 3.** None affects the theorem. [Version 4](../../../papers/gravity/gravity-36/README.md) corrects them, and [C1](C1-sources.md) has the full list.

- One source raised the stability question without asking it. We'd said "asked".
- The fourth uniform vibration was described as if it hardly mattered. At the symmetric point it changes the lowest uniform mass from −12 to −4.
- With an even number of flux units, one dual space has no spin structure. We'd missed that.
- The theorem didn't say "no branes or other sources", and the draft of the second proof skipped two steps.
- Quantum corrections were dismissed too firmly. We've never computed them.
- Five sources needed credit or fuller credit.

**In the October paper.** Two small slips, neither of which affects its results. Equation (3.32) should start with +2584. The points in (3.22) lie on the curved triangle, not on the boomerangs.

**In our own audit.**

- A1 compared its numbers with the October paper's three uniform masses and said they disagreed. [They don't](checks/lead-reconcile.py). A1 also had p1 wrong in the fifth digit.
- D1 said part of the 8 can't mix with any bending of the wall. That's true only of uniform bending.
- D2 used a wrong test for whether a bubble's decay rate makes sense. [D4](D4-hostile.md) corrected it, and the fix makes the parent's problem worse.
- Our first wall statement claimed more than its assumptions gave. It used the threshold for vacuum down to the centre when it had assumed only a layer, and listed too few conditions. The [final referee](F2-final-referee-wall.md) caught it.
- One of D2's grids missed the weakest mode. A better one found it.
- C2 made two read-only requests for single Zenodo records, when it had been told to use searches only. They may have gone out signed in. Nothing was changed.

## The wall

The full statement is in [WALL.md](WALL.md), separate from the theorem. In short:

- **CONDITIONAL, proved under its assumptions.** If those conditions hold, the vibration survives when the bubble is larger than a few AdS radii. For the authors' example the bubble is about 10³⁰ times too large for the wall to help. The vibration then grows by a factor e in about 10⁻¹² seconds or less near p1 and p2, while the universe expands over 10¹⁰ years.
- **Much of this is known physics.** Delgado and Redi had the core of it for flat walls in 2003.
- **NUMERICAL. The brane itself pushes on the vibration,** by about 1/N for N units of flux ([T3](T3-wall-source.md)). So it may not have to start from quantum jitters. It also means the space far behind the wall isn't one of these solutions, unless the conditions outside are tuned.

**A side finding, only lightly searched and with no referee of its own.** When the wall's own gravity is included, the balance that gives the tiny dark energy shifts by about +0.16/N at p1 and +0.17/N at p2 ([D5](D5-backreaction-blind.md), NUMERICAL, with the brane's effect averaged over the hidden space). In this averaged estimate, the October paper's example would get a dark energy about 5 × 10²⁹ times too large. A different flux choice might restore it. Modes that we left out enter at the same size, so we don't know the true shift, or even its sign. A quick search found no earlier calculation of it, though 1/N shifts from quantum and string corrections are already discussed for string dark bubbles ([2211.10191](https://arxiv.org/abs/2211.10191), [2311.14589](https://arxiv.org/abs/2311.14589)). The authors say themselves that they treat the brane as a probe.

## The strongest thing we can safely say

> In classical eleven-dimensional supergravity, every AdS₅ × SU(3)/U(1)² solution with SU(3) symmetry has a physical scalar in the adjoint with m²L² ≤ −4.4527, below the Breitenlohner–Freedman bound. That includes the solutions near the two dark bubble points. The proof uses computer algebra and hasn't been reviewed by a specialist.

**Don't say** that the dark bubble model is ruled out, that the real wall has been solved, that this was the first sign of trouble at the symmetric point, or that a specialist has checked it.

## Does it answer the October paper's question?

**Yes, one of them.** Section 3.5 says that for the flag space at its symmetric point "the answer is not currently known", and that it would be interesting to extend the 2008 calculation to the wider family. Footnote 18 asks if the members that resist brane decay "are truly stable". They aren't.

**Not the other.** It doesn't say if the bubble of nothing at the symmetric point exists for the rest of the family, or what happens in the full bubble.

## Should we share it with the authors?

**Yes, share the theorem.** It answers a question they asked, it affects a model they're working on, and they can test it quickly with the explicit masses. Mention the wall in one or two sentences, as a question. Leave out the shift in the dark energy unless they ask, because it's unchecked. Nobody has been contacted. Any email is for Andrew to decide on and send.

**What to ask them:**

1. **The more important one.** If the mode grows, is there an end state you'd expect, and would the brane still be nearly marginal in it?
2. The mixed boundary conditions at the cut-off are given for the metric. What should the massive Kaluza–Klein scalars obey there? The unstable adjoint contains a triplet of the U(2) that an M5-brane on S₁ leaves unbroken, and it doesn't mix with 4D gravity. If the brane and the cut-off add no wrong-sign fields to that triplet, and the space just behind the wall is close to your vacuum, we find that the wall can't remove the growing mode. Do you see a way round that?

## What's still uncertain

- Only the agent who applied the final referees' changes has read the final wording.
- No specialist has read the proof, and it isn't a hand proof.
- We don't know the kinetic energy of the real wall, what lies far behind it, or where the growth ends.
- We haven't computed quantum corrections. The gap of 0.45 makes it unlikely that they help when the fluxes are large.
- Unread sources: Pope and van Nieuwenhuizen, Dolan, Yamaguchi, and Castellani, Romans and Warner. Any of them could hold part of the spectrum.

## Run it yourself

The code is in [checks](checks), with outputs in [checks/output](checks/output).

- `check-trial.py`, `lead-compare-curves.py`, `lead-compare-rho.py` and `lead-reconcile.py` run on their own and take seconds.
- `checks/b1/run_all.sh` rebuilds B1's proof. Run it first if a script asks for a `.pkl` file.
- The other agents' scripts have a prefix such as `a1-` or `d2-` that we added when we filed them. If one imports another, take the prefix off.

**Everything here:** [plan and tests, frozen first](START.md) · [A1](A1-unfixed-blind.md) · [A2](A2-action-blind.md) · [B1](B1-certificate-blind.md) · [T1](T1-trial-referee.md) · [C1 sources](C1-sources.md) · [C2 earlier work](C2-prior-work.md) · [D1](D1-background-blind.md) · [D2](D2-survival-blind.md) · [D4 hostile](D4-hostile.md) · [D5](D5-backreaction-blind.md) · [T3](T3-wall-source.md) · [F1 final referee, theorem](F1-final-referee-theorem.md) · [F2 final referee, wall](F2-final-referee-wall.md) · [wall](WALL.md) · [second proof](TRIAL.md)
