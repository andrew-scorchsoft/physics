# The flag-space solutions behind M-theory dark bubbles are unstable

**Gravity 36 · Version 4, 30 December 2026 · AI-assisted research, not reviewed by a specialist**

[Read the paper](flag-space-solutions-are-unstable.pdf) · [LaTeX](manuscript.tex) · [Notes, referees' reports and code](../../../explorations/unstable-worlds/README.md) · [Independent audit](../../../explorations/unstable-worlds/independent-audit/README.md)

A "dark bubble" is a model in which our universe rides on the wall of a bubble, inside a larger space that's slowly decaying. In October 2026, Menet, Tomasiello and Van Hemelryck built one in M-theory, with six hidden dimensions shaped as a "flag space". They checked three ways the hidden dimensions could vibrate. Some solutions failed, but not the ones they used, and they said the full check hadn't been done. We did it, for the one kind of vibration that settles the question.

## What we show

- **Every solution in their family has a vibration that grows.** In technical terms, a scalar in the 8 of SU(3) always has m²L² below −4.45, and the stability limit is −4. That includes the solutions near the two dark bubble points. The closest any of them gets to the limit is −4.45275812.
- **A second proof.** [One explicit vibration](../../../explorations/unstable-worlds/independent-audit/TRIAL.md) on each piece of the curve breaks the limit all the way along, without the large determinant.
- **Two exact values.** The lowest mass in the 8 is 30 − 6√33 at the most symmetric point, and 40 − 8√33 at (4, 4).
- **Other symmetric spaces.** A table gives low modes for the other seven we know of, with a label for what's known and what's only numerical. Four are unstable everywhere we looked. CP3 and two families with a flat torus sit exactly on the limit, one of them only when its fluxes are equal and the torus is small.

Both proofs use computer algebra. Neither is a hand proof. They're about small vibrations in classical supergravity, in the empty solution.

## What isn't ours

- Martin and Reall asked the question in 2008 for the symmetric point, and found the test we use there. Ooguri and Spodyneiko showed in 2017 that this point decays another way, and that CP3 does too.
- The family, its equations and the dark bubble points are from Menet, Tomasiello and Van Hemelryck. They also found that some solutions near the tip of one region are unstable.
- Duff, Lü and Pope wrote down the two families with a flat torus in 1998. Horowitz, Orgera and Polchinski found numerically in 2007 that some spaces decay which, on our reading, are the first family in another form.
- Gubser and Mitra showed in 2001, in the dual picture, that the second torus family is unstable whenever its two fluxes differ. Version 2 wrongly gave this as our own numerical finding.
- The number behind the symmetric point can be read off a 1999 paper by Termonia, on our reading. Its place in that list is now checked. Pilch and Yoo used Termonia's paper and Martin and Reall's test together in 2013, but only for the uniform vibration. The number behind the quadric is in a 2004 paper by Cao, Hamilton and Ilmanen, who credit Gasqui and Goldschmidt.

For the rest of the family we found no earlier example. We searched arXiv, INSPIRE, Zenodo, GitHub and the web on 28 December 2026, and a second agent searched again on 30 December. [PRIOR-WORK.md](../../../explorations/unstable-worlds/PRIOR-WORK.md) and [C2-prior-work.md](../../../explorations/unstable-worlds/independent-audit/C2-prior-work.md) have the details and the gaps.

## How it was checked

- One AI agent found the instability. [A second](../../../explorations/unstable-worlds/checks/blind.md), given only the question, got the same masses with its own equations and code.
- [A third](../../../explorations/unstable-worlds/checks/referee-1.md) found the proof and showed that one of our earlier claims was false. [A fourth](../../../explorations/unstable-worlds/checks/referee-2.md) tried to break the proof, and closed its one weak step.
- Those four share one choice of gauge, so they aren't fully independent. The audit below removes that worry.
- The agent that drafted the paper [rechecked its numbers](reviews/drafter-numbers.py), with [this output](reviews/drafter-numbers.txt).
- [A fresh AI referee](reviews/referee-1.md) then read version 1. It found that the theorem holds, reran the determinant, matched the masses with its own program, and confirmed the list of spaces after repairing one step. It asked for changes to the credit, the set-up and one short proof.
- Version 2 made those changes. [A second fresh reader](reviews/check-2.md) checked each of them and read the whole paper once. It confirmed the set-up, the short proof and the uniform vibrations, and found the 2001 result we'd missed. It didn't recheck the determinant, the other vibrations or the condition on the torus size.
- Andrew Ward asked for [an independent audit](../../../explorations/unstable-worlds/independent-audit/README.md) on 30 December. Two agents derived the masses again with no gauge fixed, by two different routes, and a third derived the curve and the determinant. None had our equations or masses, though one had seen the claimed −4.45. All agree with the paper. Others checked the sources and version 3's changes, and version 4 fixes what they found.
- [A final referee](../../../explorations/unstable-worlds/independent-audit/F1-final-referee-theorem.md) wrote a program for the full nonlinear equations. It reproduced a known spectrum from another solution, then our masses at five points. It asked for small changes to the wording, now made. Only the agent who made them has read them.
- All of these are AI agents of one kind, so they could share a blind spot.
- No specialist has checked any of it.

## What it doesn't show

- The theorem doesn't include the wall of the dark bubble. [A separate, conditional note](../../../explorations/unstable-worlds/independent-audit/WALL.md) finds that the vibration survives a large bubble if the space just behind the wall is close to one of these solutions, and the whole system is closed with no wrong-sign fields. Nobody has derived these conditions for this wall.
- It doesn't undo the authors' work on bubbles or uniform vibrations near their two points. Those conclusions stand.
- It covers only solutions with the full SU(3) symmetry.
- It doesn't prove the conjecture that all such spaces decay. It removes one set of possible counterexamples.

## Check it yourself

Run `bash build.sh` to rebuild the PDF. The scripts for the proof are in [explorations/unstable-worlds/checks](../../../explorations/unstable-worlds/checks). `referee-2-operator.py` and `referee-2-matrix.py` need only Python. `python3 -B referee-2-rho.py 1` and `python3 -B referee-2-rho.py 89/80` do the determinant. They need the library python-flint and take about two minutes each.

## What it leaves open

- Why does the 8 always fail? A trial vibration now shows that it does, but its numbers came from a fit. Is there a geometric reason?
- What does the vibration do in a real dark bubble? Do the wall's own fields have positive kinetic energy, does the brane push on the vibration, and where does it end?
- Does the bubble of nothing found at the symmetric point exist for the rest of the family? The October paper asks this too.
- One solution with a flat torus, S² × S² × T², sits exactly on the limit when the torus is small. With equal fluxes of more than one unit, do quantum corrections push it over, and can it decay through a bubble of nothing? For two units, is its dual supersymmetric? That depends on a choice we haven't settled.
- Is there an M-theory dark bubble whose parent space has no growing vibration?

## What changed in version 4

The theorem and its first proof are the same as in version 3. The audit led to these changes.

- A second proof, with an explicit trial vibration.
- The closest approach to the limit is now exact to eight decimals, not just numerical.
- "Asked the question" is now "raised the question" for one of the three sources, which didn't put it as a question.
- The fourth uniform vibration changes one mass a lot: at the symmetric point it's −4, where the three-scalar potential gives −12.
- For an even number of flux units, the first torus family's dual has no spin structure. We'd missed that.
- Fuller credit to Pilch and Yoo, Delgado and Redi, Kaplan and others, Morrison and Plesser, and Acharya and others.
- Softer wording about quantum corrections, which we haven't computed.
- The theorem now says "no branes or other sources", and cites Ishibashi and Wald for why such a vibration grows.
- Two small slips in the October paper are noted. Neither affects its results.

## What changed in version 3

The theorem and its proof are the same as in version 2.

- The result for unequal fluxes on S² × S² × T² is now marked KNOWN and credited to [Gubser and Mitra](https://arxiv.org/abs/hep-th/0108239).
- Version 2 said the dual keeps some supersymmetry with two units of flux. It has two spin structures, and only one of them does that. We now say we haven't settled which one applies, and the open question says so too.
- Section 2 gives the signs of the three two-forms, and says why their combination must be closed.
- A footnote says where we differ from a remark in a 1998 paper about T¹,¹.
- The status lines say what each reader checked.
