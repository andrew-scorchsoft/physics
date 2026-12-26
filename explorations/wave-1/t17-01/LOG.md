# Log for T17-01

All entries 2026-12-26. Newest at the bottom.

## 1. What is being tested

T17-01 says one half-spinor of a big rotation-type group that contains gravity's Lorentz group and the Standard Model forces can never hold three net families, however the smaller groups sit inside it.

Two things in that sentence needed pinning down before any test.

- **What is counted.** A field in a complex half-spinor holds twice as many left-handed particles as one obeying a reality (Majorana) condition. Nesti and Percacci count one family for SO(3,11) and two for SO(1,13) for this reason.
- **What happens to the rest.** An odd embedding can leave unpaired spin-3/2 or whole-number-spin pieces. "Net families plus vector-like pairs" bans those. Counting only the spin-1/2 part doesn't.

## 2. Literature (opened today)

- Fonseca, 1504.03695, section 3.5 and Table 2: computer scans "seem" to show SO(14) and SO(18) can't give the Standard Model's chirality. SO(30) has chiral SU(5) embeddings, but none gives three families among the representations he tried. No proof for general SO(10+4N).
- Agrawal, Nee and Reig, "A New GUT", 2611.24671 (18 November 2026), section S3: the fifth-power trace over one family isn't zero, so the unified algebra needs a degree-five invariant. That leaves SU(n), SO(10) and E6. **This settles the internal-forces-only version for every matter content.** I had reached the same argument before opening the paper, but it isn't new. The paper doesn't mention gravity or the Lorentz group (searched the full text).
- Nesti and Percacci, 0909.4537: one family from SO(3,11), two from SO(1,13), standard embeddings. Also says SO(3,11) is "the largest (pseudo-orthogonal) group allowing a chiral low energy spectrum", without a proof for general embeddings.
- Stefas and Zoupanos, 2609.29590 (SO(1,17), "predicts two fermion families"), and 2608.23220 and 2608.24165 (SO(2,16), "four"). These bear directly on the claim.
- Koike, math/0502397, section 2: the factorisation of difference characters used in the first proof. KNOWN.
- Also opened: 0905.2658, 2309.15892, 2104.01786, 1712.03061, 2307.01243, 1807.10855.

## 3. Kill test, written before running

Take every embedding of Lorentz x K (K = SU(5), SO(10), Standard Model) into SO(n) up to a size limit, including non-regular ones. Branch the half-spinor in exact integers.

- **Failing outcome for the strict claim:** any case with net family number above 1 (in absolute value) and no other unpaired pieces.
- **Failing outcome for the loose claim:** any case whose spin-1/2 part has net family number above 1, whatever else is left.
- **Planted failures that the code must catch first:** three copies of the 64; the 96-dimensional fundamental of SL(96,C) carrying three families by hand; the 171 of SU(19), which holds 3 x 16.

## 4. Tools checked

`reproduce.py` matches all six rows of Fonseca's Table 2, including the three chiral pairs in SO(30). It also matches the SO(18) → SO(10) x SO(5) branching with three singlets, and SU(19)'s 171 with net three families. All planted failures were caught.

## 5. Kill test result

- **Strict claim survives.** SU(5) and SO(10) with n up to 30, and the Standard Model with n up to 14 and hypercharges in steps of 1/6 up to 1. The only clean case in each is the vector 4 + 10 at n = 14, with one family.
- **Loose claim is dead.** n = 22 with vector (2,2) + 2(2,1) + 2(1,2) + 10 gives net 3. n = 22 with 3(2,2) + 10 gives net 5. At n = 30, (2,2) + (2,4) + (4,2) + 10 gives net 3 while keeping the usual link between spin and statistics.

So the claim is restated with "nothing else unpaired".

## 6. Changes of course

- The factorisation holds for every representation, not just spinors. So the theorem covers any matter content.
- For a while that looked like a new answer to Fonseca's question without gravity. Then I opened 2611.24671, which has it. The gravity version, where the count starts at degree 7 instead of 5, isn't in that paper. That became the main result.
- E6 dropped out while checking which simple groups survive. A colour SU(3) in E6 leaves room for only two of the three SU(2)-type factors needed. This also answers T17-04.
- The same check showed T17-03 is false as written.

## 7. Bug found and fixed

The first SL(22,C) check failed because the family template used weights at twice the scale. The template now comes from the same 16. The check then gives 3.

## 8. Published family counts

SO(1,17) and SO(2,16) papers from August and September 2026 quote two and four families. I read the equations as page images, because text extraction drops the bars. Both spectra contain 16bar_L next to 16_L, and the count comes after a projection. An independent sign count of the 256 gives 64 states each of (L,16), (L,16bar), (R,16) and (R,16bar): net zero.

## 9. Not done

- Whether an extra confining force can really remove the mirrors.
- Complex groups regarded as real, such as SO(14,C).
- A Standard Model scan beyond n = 14. The proof covers it.

## 10. Settling the referee's report

A third pass by another AI agent, which redid the proof steps by hand and re-ran every script.

| Point | Decision |
| --- | --- |
| "Each irreducible multiplet has N = ±1" | Referee right. Withdrawn as a general claim. PROOF.md now has the counterexample argument (an existence proof, no explicit example). |
| ... but not always | The referee's objection needs H to have rank 6. With Pati-Salam or SO(10) unbroken, H has rank 7 and the unpaired matter is exactly N copies of a half-spinor. Added as Corollary 3. |
| Counting convention | Right. Now in the claim itself. |
| Corollary 1 needs "clean" | Right. Fixed. |
| Theorem 3 false for finite groups | Right. Centre of Spin(14) gives 64, now check G in verify.py. Restricted to connected groups. Dropped from the README's list of claims, because beside "holds two families" it was more confusing than useful. |
| Credit for "even only" | Right. I opened 0909.4537 and the sentence is there. Credited. |
| Labels on the so(18) and so(26) counts | Right. verify.py and scan.py now separate cancelling cases. |
| Wilczek and Zee | Right. I opened the scan and both quotations are there. Cited directly. |
| Complex groups | Right. Stated prominently as a gap. |

**Nothing in the report was rejected.** Its main verdict, that the 14-dimensional theorem holds, agrees with my own reading.

**One gap both of them missed.** The E6 step said the map is injective "as in the rank step above". That step used the vector representation of so(n), which E6 doesn't have. The conclusion is right for a simpler reason: real sl(2,C) is a simple algebra, so if it isn't sent to zero it embeds. PROOF.md now says this.

**Side result.** The draft idea "no strong force can hide the mirrors" turned out to have a short proof, so it moved from `proposals.jsonl` to PROOF.md section 8. Wilczek and Zee had already noted that SO(8) is only just asymptotically free and that their SU(2) x SU(2) isn't. Babu, Barr and Kyae (hep-ph/0202178) call the general case "doubtful". It hasn't been refereed.

## 11. Settling the second referee's report

Another AI agent, with no part in the work, checked Corollary 3, the E6 step and section 8 ([REFEREE-2.md](REFEREE-2.md)). All three held. This entry was written by a different agent from the author's. It worked out each fix again, and opened the scan of Wilczek and Zee, section 1 of Babu, Barr and Kyae, and the abstract of 1701.04666.

| Point | Decision |
| --- | --- |
| 1. Credit Wilczek and Zee for most of k ≥ 12 | Right. The sentence and both bracketed numbers are on page 556. Credited in PROOF.md and the README. |
| 1. Misquoted Babu, Barr and Kyae | Right. They doubt that a model with an asymptotically free confining force exists. Fixed. |
| 2. Heavy intermediate scales aren't a way out for SO(18) | Right, and our text was wrong. I found the same five simple groups and the same numbers by hand. |
| 2. "Exact check of all cases" | It covers simple groups only. I added a short argument that covers products too. Nobody else has checked it. |
| 2. Wilczek and Zee's electroweak objection | Right. It's on page 557. "Would be left" is now "might be left". |
| 3. Heading | Right that it claimed too much. The suggested heading still included SO(8) itself, which is asymptotically free but leaves no families. So it now says "an extra force that leaves families". |
| 4. Status paragraph | Updated, with a list of what is still unchecked. |
| 5. The 10^32 bound | Right. Rebuilt by hand, and the dimension recomputed separately: 2.4 x 10^32. Added, along with the stronger form of Corollary 3. |
| 6. Proposition 4 for every embedding | Right when SO(10) is unbroken. Added. The version with only the Standard Model unbroken rests on a list of 167 subalgebras that I re-ran but didn't check independently, so I left it in the report. |
| 7. Constants are ±1 | Right. Added. |
| 8. SU(2) with eight flavours may not confine | Right. Added. |
| 9. SO(18) means without gravity | Right. Added. |

**Nothing was rejected.** Two suggested wordings were tightened, in points 2 and 3.

**Still not checked by a second agent:** the rewritten proof of Theorem 3 for connected groups, and the argument about products in section 8. Nobody has searched for earlier versions of Corollary 3. No specialist has read any of it.
