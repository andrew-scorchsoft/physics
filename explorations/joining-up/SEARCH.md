# Has anyone already done these two, and are they worth much?

*27 December 2026. A separate AI agent did this search and scoring. It had no part in either claim. It didn't referee the proofs, and no specialist has checked anything here.*

## Short answer

| Claim | Already published? | Worth |
| --- | --- | --- |
| **1.** SL groups that hold gravity and the forces allow only even numbers of families, so three need Spin(3,11) or Spin(7,7) | **We found no earlier example** of the theorem or the two-group conclusion. But the core idea (a zero cubic anomaly forces something to be even) dates from 1987, and part of the theorem follows from it in two lines | A small, tidy result for a handful of people. Not a paper on its own |
| **2.** If classical gravity's average pull on light is Einstein's for every observer, no preferred frame in the noise stops empty space making light without limit | **We found no earlier example** of the full statement. Every ingredient is published, and one note from 11 December 2026 is a step away | The better of the two. A short paper, if it's merged with [boosts](boosts/README.md) and credits the papers below |

Neither meets the project's bar.

## Claim 1: even families in SL groups

### Closest work

| Paper | Opened | What it has | What it lacks |
| --- | --- | --- | --- |
| Geng, Marshak, Zhao and Okubo, *Phys. Rev. D* 36, 1953 (1987). Okubo, Geng, Marshak and Zhang, 36, 3268 (1987) | Abstracts only. The rule was read in Zhang, below | **The compact-group cousin.** If a representation of SU(N) has no cubic anomaly, any SU(2) inside it has an even number of doublets, in Witten's sense. The rule behind it: the second and third indices of any SU(N) representation are equal mod 2 | Gravity, Lorentz symmetry, families |
| Chang and Soo, [hep-th/9406188](https://arxiv.org/abs/hep-th/9406188) section VII, and [hep-th/9411064](https://arxiv.org/abs/hep-th/9411064) | Those sections | **Applies the doublet count to gravity's own SU(2).** Three families of 15 give 45, which is odd, so they need extra neutrinos "or even four generations" | One group holding everything. With 16 states per family it puts no limit on the number of families |
| Zhang, [hep-ph/9412383](https://arxiv.org/abs/hep-ph/9412383), [hep-ph/9407284](https://arxiv.org/abs/hep-ph/9407284), [hep-ph/0505085](https://arxiv.org/abs/hep-ph/0505085) | Main parts | Claims that families plus mirror families must be even in SO(10), from a mod 2 anomaly. States the "even odd rule" above | Gravity, SL groups. Don't rely on the SO(10) claim: [1808.00009](https://arxiv.org/abs/1808.00009) finds Spin(10) free of such anomalies, whatever the number of families |
| Chkareuli, [2411.11854](https://arxiv.org/abs/2411.11854) section 6, [2511.19210](https://arxiv.org/abs/2511.19210) section 7 | Those sections | **Already gives up on elementary quarks and leptons in SL(2N,C)**, because the spins come out wrong in antisymmetric multiplets and the others are too large. Turns to composites | A theorem. Any even or odd count |
| Maraner, [hep-th/0310240](https://arxiv.org/abs/hep-th/0310240) | Abstract and first pages | One family as one spinor of SO(13,1), SO(9,5), SO(7,7) or SO(3,11), six years before Nesti and Percacci. **Missing from our notes** | Any proof that nothing else works |
| Nesti and Percacci, [0909.4537](https://arxiv.org/abs/0909.4537) | Group choice and conclusions | "The possibilities are restricted to" those four groups, once orthogonal groups with p+q = 14 are chosen. One family from SO(3,11), two from SO(1,13) | SL groups |
| Nesti and Percacci, [0706.3307](https://arxiv.org/abs/0706.3307) section 6 | That section | Says non-orthogonal groups might change the picture. This is the gap the claim fills | The answer |
| Chamseddine and Mukhanov, [1602.02295](https://arxiv.org/abs/1602.02295) | Introduction, fermion section, conclusions | **A published three-family scheme outside the two groups:** SO(1,21), with mirror fermions made heavy by strong forces | It breaks our "nothing else unpaired" rule, so it doesn't contradict the claim. But the claim should name it |
| Stefas and Zoupanos, [2608.23220](https://arxiv.org/abs/2608.23220), [2609.29590](https://arxiv.org/abs/2609.29590) | Fermion sections and conclusions | SO(2,16) gives four families and SO(1,17) gives two. Says the scheme predicts "an even number of families" | SL groups |
| Agrawal, Nee and Reig, [2611.24671](https://arxiv.org/abs/2611.24671) | Text search | Mod 2 rules on SU(n) sets with three families | Lorentz symmetry inside the group |

Also searched by text: Maiezza and Nesti 2111.11076 and 2610.10040, Krasnov 2104.01786, Krasnov and Percacci 1712.03061, Alexander and others 2510.11674, Konitopoulos and others 2309.15892, Chkareuli 2310.11847, and 2612.27000, a lattice paper that asks for an even number of copies because of Lorentz doublets. None has the claim.

### Part of it follows from the 1987 rule

This is our own short argument, and nobody has checked it.

1. Take gravity's left-handed SU(2) inside SL(n,C). Its doublet count, mod 2, is a whole-number combination of the group's two second indices.
2. By the 1987 rule those equal the cubic indices mod 2, which are zero.
3. So the number of left-handed spin-1/2 fields is even: **15N + s is even**, where s counts leftover fields with no net charge, such as right-handed neutrinos.

So with 15 states per family and nothing else, N is even at once. That doesn't even need the whole-number-spin rule. Our own older sets agree: the SL(21,C) one has 45 + 51 = 96 and the SL(22,C) one has 48 + 54 = 102.

**What's really new** is the case where neutrinos are free to make the total even. Then the 1987 rule says nothing about N, and Theorem A does. The write-up should say this, and credit those papers. We tested the 1987 rule on 109 products of SU(3) to SU(7) multiplets and it held every time.

### Fixes the write-up needs

- Credit the 1987 papers, Chang and Soo, and Maraner.
- Say "even, or none". Say that the two-group conclusion leans on R29 and R88 for the rotation groups, not on the new theorem.
- Name the mirror-fermion way out (SO(1,21)).
- Soften "Who might use it". Chkareuli has already left elementary SL(2N,C) matter, so the theorem confirms their choice and doesn't change it.

### Scores (5 is best)

| | Score | Why |
| --- | ---: | --- |
| Specialists who'd use it | **2** | Perhaps five active groups. The three SL(2N,C) papers we checked have 7, 1 and 0 citations |
| Changes what anyone does | **1** | Nobody we found is trying to get three families from elementary SL(n) multiplets |
| How safe the assumptions are | **2** | Most open to dispute: a formal anomaly rule on a group that may never be unbroken, one simple group only, and no strongly coupled mirrors |
| Worth a paper alone | **2** | About 3 as one classification paper with R29, R87 and R88, after a referee |

**Who would do something differently:** someone about to scan elementary SL(n) multiplets for three families could skip it. We found no one doing that.

## Claim 2: a hidden rest frame in the noise isn't enough

### Closest work

| Paper | Opened | What it has | What it lacks |
| --- | --- | --- | --- |
| Caponi, [Zenodo 25095780](https://zenodo.org/records/25095780), v7.9, 11 December 2026, not peer reviewed | Sections 1, 4 and 5, and most of 2 | **The closest.** "The preferred frame alone is not the cure." Open question 4: a dark vacuum "needs a gravitational response that vanishes at all timelike four-momenta", and causality forbids that, so "the glow is forced in record-sourced models" | They mark it tentative. Their rate is for one smeared noise. They don't say that a relativistic *average* makes the glow unlimited when the *noise* has a frame |
| Oppenheim and Sajjad, [2605.05375](https://arxiv.org/abs/2605.05375) section IV and appendix C | Those parts | **The target.** Offers noise with a preferred frame, or noise at timelike momentum only, as repairs. Leaves "a detailed investigation to future work" | Any look at light made from the vacuum |
| Cline, Jeon and Moore, [hep-ph/0311312](https://arxiv.org/abs/hep-ph/0311312) | In full | The method for ghosts: the sum over boosts diverges, the gamma-ray sky limits the cut-off to about 3 MeV, and pairs that take too long to form are left out | Classical gravity and noise |
| Garriga and Vilenkin, [1202.1239](https://arxiv.org/abs/1202.1239) | Introduction, and text search | Calls the boost sum a "standard argument". **Also a way out:** a starting surface for the vacuum tames it if the force is smeared. **Missing from our notes** | Classical gravity |
| Piccione, [2610.10980](https://arxiv.org/abs/2610.10980) | Introduction, and text search | Any relativistic, non-zero rate of making particles is "necessarily divergent". Avoids it by subtracting the vacuum, and gives up ordinary positivity | A rest frame in the noise only |
| Pearle, [quant-ph/9902046](https://arxiv.org/abs/quant-ph/9902046) | Sections I, IV and V | Coupling to light forbids all timelike noise. This also closes Oppenheim and Sajjad's *other* repair | Gravity's average pull |
| Diosi, [2404.07723](https://arxiv.org/abs/2404.07723) | Text search | Infinite heating, and smooth kernels in a chosen frame as the cure | Which part must carry the frame |
| Oppenheim and others, [2203.01982](https://arxiv.org/abs/2203.01982), "A comment on divergences" | That section | The trade-off ties the two noises together, so you can't tune heating away. Says the pull itself may need to be non-local at short range | Boosts, light, preferred frames |
| Fabiano, Fujita, Matsumura and Carney, [2603.26075](https://arxiv.org/abs/2603.26075) | Introduction, and text search | **"Minimal noise in non-quantized gravity"**: a noise floor fixed only by the average pull. Newtonian. **Missing from our notes** | Relativity, light, the vacuum |
| Miki and others, [2611.17642](https://arxiv.org/abs/2611.17642) | First sections, and text search | The same framework for linearised gravity. If the hidden noise sources share quantum links, it copies quantum gravity, noise included. **Missing from our notes** | The vacuum. It shows which assumption carries the weight: the record must be truly classical |

Also opened, by text search, with nothing on the claim: Carney and Matsumura 2412.04839, Unruh and Wald hep-th/9503024, Gundhi, Diosi and Carlesso 2507.06954, Oppenheim and Panella 2511.10738, Braccini and others 2611.38148, Layton and Panella 2612.39828 (23 December 2026), Fedida and Kent 2611.24227, Pietsch and others 2605.12172, Piccione and Bassi 2502.04996. We didn't open Banks, Susskind and Peskin (1984).

### Verdict

The claim is three known facts in a row: the average pull sets a least noise, noise at timelike momentum makes light, and a relativistic rate summed over boosts is infinite. We found nobody who joins them to say that **the frame must sit in the average law, not just in the noise**. That sentence is the contribution. Caponi, Diosi or Piccione could write it in an afternoon, so the risk of being overtaken is real.

### Fixes the write-up needs

- Credit Fabiano and others for the floor, and Garriga and Vilenkin for the boost argument.
- Quote Caponi's question 4 in full. Our table entry undersells it.
- Don't lead with 70 metres. The [blind check](rest-frame/blind/REPORT.md) got about 250, with a spread of 20 to 300. The 0.7 MeV figure agreed.
- Merge it with [boosts](boosts/README.md), which makes the same point.
- Say that Oppenheim and Sajjad treat their repairs as sketches. The claim narrows one option. It doesn't rule out their theory.

### Scores (5 is best)

| | Score | Why |
| --- | ---: | --- |
| Specialists who'd use it | **3** | Perhaps ten groups build classical gravity or relativistic collapse models, and it's an active field |
| Changes what anyone does | **3** | It turns "put a frame in the noise" into "put a frame in the average law, and say where it stops". Many already expect a cut-off, so few will be shocked |
| How safe the assumptions are | **2** | It needs Einstein's pull of light on light, changing in time and at huge boosts, where nothing has been measured. It also needs a truly classical record, a linear theory, and no subtraction of the vacuum |
| Worth a paper alone | **3** | A short paper once merged and refereed. About 2 without that |

**Who would do something differently:** Oppenheim, Sajjad and anyone else completing the relativistic theory. They'd have to choose where the average law breaks relativity, instead of altering only the noise.

## What was searched

All on 27 December 2026.

- **INSPIRE full text and titles,** about 50 queries, with the newest records dated 24 December 2026: GraviGUT, graviweak, SL(2N,C), SO(3,11), SO(7,7), "even number of families" and "even number of generations", "odd number of families", "number of families must be even", "even-odd rule", global anomalies with local Lorentz symmetry, postquantum gravity with vacuum, photon pairs or preferred frames, ghosts with boost sums, and recent papers by Oppenheim, Carney, Tilloy, Layton, Weller-Davies, Russo, Diosi, Piccione and Krasnov.
- **Lists of citing papers, read by title:** both 1987 papers (13 and 18), Chang and Soo (20 and 4), 0909.4537 (67), 2111.11076 (14), 2309.15892 (21), 2310.11847 (7), 2411.11854 (1), 2511.19210 (0), 2611.24671 (0), 1602.02295 (30 of 43), 2302.07283 (40), 2307.02557 (26), 2404.07723 (14), 2412.04839 (11), 2603.26075 (10), 2502.04996 (9), 2507.06954 (4), 2605.05375 (2), 2605.12172 (2), 2203.13187 (1), 2611.17642 (3).
- **Web,** 14 searches, 12 of them in the deeper mode.
- **arXiv listings,** nine abstract searches, newest first.
- **Zenodo,** ten searches. Its search is loose and mostly returned noise. Two 2026 records use a (6,4) metric group with Pati-Salam, and one uses E8. We read their titles only.
- **GitHub,** six repository searches, nothing relevant.

**Gaps.** For the 1987 papers we read abstracts and a later account. We saw only the titles, and one abstract, of Isham, Salam and Strathdee (1972 to 1974), and knew Percacci's early SO(1,13) paper only through 0909.4537. Chkareuli's 2208.01478 failed to download. Semantic Scholar refused our requests. We didn't open Bars, or Gell-Mann, Ramond and Slansky, and one author search for Bars came back empty. A referee with library access should check the 1987 papers first.
