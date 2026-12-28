# Has someone already done this?

**Full prior-work search, 28 December 2026, by one agent that didn't do the calculations.** It covers what's published, not whether our maths is right. Nobody has checked this page.

## Verdict

| Target | Status | In short |
| --- | --- | --- |
| **M-theory, flag space, symmetric point** | **PARTLY** | We found no paper that states the answer. But the eigenvalue that decides it was already printed in 1999, inside another spectrum, on our reading. The solution was also already known to decay another way (2017). |
| **M-theory, rest of the flag family** | We found no earlier example | Its authors ask for it. |
| **M-theory, quadric Gr2(R⁵)** | **KNOWN**, one line from done | The eigenvalue 8/3 c² follows from a 2004 maths paper, which credits a 1996 book. We found nobody who had put it into the physics test. |
| **M-theory, squashed CP3** | We found no earlier full test | A 2017 paper checked only two stretching modes, and said more was needed. |
| **M-theory, products S2xS2xS2 and CP2xS2** | **KNOWN** at the symmetric point (2008) | We found no earlier example with unequal fluxes. |
| **Type IIA, flag space, Kähler-Einstein family** | **KNOWN** (2010) | The unstable range we found is already in print, to every digit we quoted. Only a thin sliver is left. |
| **Type IIA, CP3 and the quadric** | **PARTLY** | CP3 is known stable at both ends and expected stable near them. We found no full spectrum in between. |
| **"A survivor in type IIA would be news"** | **Mostly not** | Seven such solutions on a six-sphere passed vibration and simple brane tests in 2020: one at every level, six at the lowest few. The first was later found to decay through a bubble. |

**The three finds that cost us most**

1. **The scout's type IIA flag result isn't ours.** Koerber and Körs published it in 2010.
2. **Type IIA stable solutions without supersymmetry already exist in print.** So "it passes every vibration test and the simple brane tests" isn't a surprise by itself.
3. **The quadric's number is standard maths**, and the flag's number can be read off a 1999 table.

## Part 1: M-theory, AdS5 x M6

### The question, as published

- **[0810.2707](https://arxiv.org/abs/0810.2707)** (Martin and Reall, 2008), table 1, has "?" for S2 x dP(k>3), SU(3)/T and Gr2(R⁵). Equation (4) gives the test: unstable "if, and only if, there is a mode with 2c² < λ(1,1) < 6c²". The introduction says: "It would be interesting to determine the spectrum for the other homogeneous spaces Gr2(R⁵) and SU(3)/T."
- **[1703.03105](https://arxiv.org/abs/1703.03105)** (Ooguri and Spodyneiko, 2017), section 7: "It is not know whether this solution is perturbative stable or not."
- **[2610.08939](https://arxiv.org/abs/2610.08939)** (Menet, Tomasiello and Van Hemelryck, October 2026), section 3.5: "in our F6 case with (3.22) the answer is not currently known. It would be interesting to extend this computation to our more general solutions."
- **[2612.31519](https://arxiv.org/abs/2612.31519)** (18 December 2026) still says "the full perturbative stability of this setup has not been checked yet". So the question was open in print ten days ago.

### The quadric: known in all but name

**[math/0404165](https://arxiv.org/abs/math/0404165)** (Cao, Hamilton and Ilmanen, 2004), example 2.4, on the quadric Q3: "the maximum eigenvalue of ∆L on (ker div)₀ is µL = −2/3τ by work of Gasqui and Goldschmidt". It concludes that "Q3 is linearly unstable".

- Their Einstein constant is 1/(2τ). In Martin and Reall's units it's 2c². So the eigenvalue is 4/3 x 2c² = **8/3 c²**, exactly the scout's number, and inside the window.
- The mode is the right kind. The representation is the 5 of SO(5), which can only sit in the part of the metric that matches a (1,1)-form. That step is our reading. The paper doesn't mention supergravity.
- **[2012.10524](https://arxiv.org/abs/2012.10524)** (Schwahn, 2020), theorem 1.1, also lists "the complex quadric SO(5)/(SO(3) × SO(2))" as unstable.
- "Unstable" in these maths papers means below 4c². The physics window runs from 2c² to 6c². So a maths verdict doesn't transfer by itself, but the eigenvalue does.

**What we can say:** "the quadric's eigenvalue was already known to mathematicians, and it fills Martin and Reall's question mark."

### The flag space at its symmetric point: the number was printed in 1999

The flag space is what you get from the seven-dimensional space N(0,1,0) by removing a circle. The whole vibration spectrum of N(0,1,0) was published by Termonia in **[hep-th/9909137](https://arxiv.org/abs/hep-th/9909137)**.

- Equation (76) gives H0 = (16/3)[2(M1² + M2² + M1M2 + 3M1 + 3M2) − 3J(J+1)]. For the 8 of SU(3), M1 = M2 = 1. With J = 1 that's 64.
- Equation (97) gives a two-form eigenvalue λ13 = H0 + 32J + 48 − 8√(H0 + 32J + 36). That's **144 − 16√33**.
- Table (175), row E7 with j = 0, says this eigenvalue is present for that case.
- In that paper's units c² = 16. So it's **(9 − √33) c² = 3.2554 c²**, the scout's number exactly.

This helps as well as hurts. It gives the exact form that the scout only matched to six decimals, from an independent source.

**What still needs checking:** that the part of this two-form with no charge around the circle lies flat on the flag space, rather than partly along the removed circle. The exact match makes that very likely, but we didn't prove it. The paper never mentions AdS5 or Martin and Reall. We found nobody who made the link.

**It was already known to decay.** 1703.03105, section 7, builds a bubble of nothing for this solution: "In either case, the existence of the bubble of nothing solution shown here means that it is unstable." So the Ooguri-Vafa conjecture was never at risk from the symmetric point. The bubble was built for that point only, not for the rest of the family.

### The rest of the flag family

We found no earlier example. 2610.08939 finds masses for the three uniform modes only. The one paper citing it (2612.31519) adds none. We found no maths paper with form or tensor spectra for these unequal metrics. [2107.00354](https://arxiv.org/abs/2107.00354) and [2411.09833](https://arxiv.org/abs/2411.09833) study only uniform modes on flag spaces, and [2304.10607](https://arxiv.org/abs/2304.10607) covers only the "normal" metric, which is a different one.

### Squashed CP3 and the products

- **[1707.00435](https://arxiv.org/abs/1707.00435)** (Imaanpur and Zameni, 2017) calls squashed CP3 stable "against the kind of small fluctuations that correspond to the breathing and the squashing modes". It also says "to complete the proof of stability one needs to consider more general perturbations". So finding an instability completes that paper. It doesn't contradict it.
- 0810.2707 already has S2xS2xS2 and S2xCP2 as unstable, through a mode at 4c². Its footnote 2 sets aside unequal fluxes: "We shall not consider these generalizations further."

### Old supergravity papers

Pope and van Nieuwenhuizen (1989) is the root paper. Its abstract says it discusses "the massless spectrum", not the massive one. We couldn't open the full text. Dolan's 1984 and 1985 papers are the source of these solutions, and we couldn't open those either.

**What's left in part 1:** the unequal flag family, squashed CP3, unequal products, and saying plainly that the two old numbers answer the 2008 question. That's a short note.

## Part 2: type IIA, AdS4 x M6

### Kähler-Einstein spaces, labelled by z = F2/F6 from −1/3 to 1/3

| Range or space | What's known | Where |
| --- | --- | --- |
| CP3, z = ±1/3 | Stable, "all masses lie strictly above the BF bound" | [2507.02787](https://arxiv.org/abs/2507.02787), end of section 4.3.3, citing Nilsson and Pope (1984) |
| CP3, close to z = ±1/3 | Expected stable "by continuity" | Same place, and [0901.0969](https://arxiv.org/abs/0901.0969), section 4.1.1 |
| CP3, all z | Stable against **uniform** modes only | [1001.0003](https://arxiv.org/abs/1001.0003), end of section 4 |
| Flag, z from −0.3185 to 0.3309 | **Unstable** | 1001.0003, equation (4.4) |
| Any space, z above −2 + √3 = −0.268 | Decays by D2 bubbles | 2507.02787, equation (4.44). 0901.0969, section 4.1.2, had z ≥ 0 |
| Any space, z above −1/3 | Formally decays by D4 bound states, at fluxes so large that "it is not clear that this window represents an actual instability" | 2507.02787, equations (4.45) to (4.47) |
| Quadric | We found nothing specific | |

**The flag match.** Koerber and Körs say the continuous family is unstable for γ²/β² > 5(75 ∓ 16√21)/8217. Here γ/β is F4/F2, defined in [0901.4474](https://arxiv.org/abs/0901.4474), equations (3.9) and (3.18). Putting in equation (4.39) of 2507.02787 gives z = −0.318517 and z = 0.330918. The scout had −0.3185 and 0.3309. So this is **KNOWN**, and it's also a good check on the scout's code. 2507.02787 cites the 2010 paper for its other solutions, but doesn't mention this result where it discusses the Kähler-Einstein ones.

**What that leaves.** To pass the D2 test and not be known unstable, a solution must have z between −1/3 and −0.268 on CP3 or the quadric, or between −1/3 and −0.3185 on the flag space. **On CP3, the bottom end of that range is already expected to be stable in print.** So "there is a survivor near −1/3" isn't ours to announce. The open question is how far up it goes. 2507.02787 asks it: "It would be interesting to check how generally this property holds for other Kähler-Einstein manifolds."

At z = ±1/3 the spectra for the flag space and the quadric should sit inside published ones, for N(0,1,0) and for the Stiefel space V(5,2) ([hep-th/9912107](https://arxiv.org/abs/hep-th/9912107)). Use those as checks.

### The wider families on CP3 and the flag space, not Kähler

- 1001.0003 found these on CP3 and the flag space. It tested uniform modes only: "This is not a complete stability analysis in that there could still be non-left-invariant modes that are unstable."
- 2507.02787, section 4.1, says of the CP3 ones: "About half of these resisted all the decay channels we were able to check."
- [2512.09884](https://arxiv.org/abs/2512.09884), section 4.1.1, adds branes with a fuzzy sphere inside. They destroy only solutions very near |f6| = 3, around σ = 0.69 and 1.63: "this is a small decay channel". The same goes for the flag space. It needs H flux, so **it doesn't touch the Kähler-Einstein family, where H = 0**.
- We found no full spectrum for any of them. This is the largest open set.

### Nearly Kähler spaces: S6, CP3, the flag space, S3xS3

- [0901.4251](https://arxiv.org/abs/0901.4251), section 6, found the solutions stable against uniform modes.
- **[2110.08276](https://arxiv.org/abs/2110.08276)** (Bomans, Cassani, Dibitetto and Petri, 2021) found a bubble that destroys the G2 solution on S6, and says it "generalizes to the case where S6 is replaced by any six-dimensional nearly-Kähler manifold". On vibrations it says: "perturbative stability remains an open question for these other vacuum solutions as their full KK spectrum has not been worked out so far."
- So a nearly Kähler survivor is no use to us. The bubble gets it anyway. The bubble is a numerical solution with its branes spread evenly, and its authors list the caveats in section 5.

### Has anyone already claimed a type IIA survivor? Yes, several

| Solutions in massive IIA on S6 | Vibrations | Branes | Later fate |
| --- | --- | --- | --- |
| **G2-symmetric** | Full spectrum, stable: [2011.06600](https://arxiv.org/abs/2011.06600), equation (18) | Passes D2, D4, D6 and D8 jets: [2005.07072](https://arxiv.org/abs/2005.07072) | **Decays by a bubble**, 2110.08276 |
| **Six more**, labelled (a) to (f) | Levels 0 to 4 checked, "suggesting that the full spectra will also be stable", 2011.06600, table I | Pass the D2 jet. Wrapped branes not tested | 2110.08276 says a similar bubble is "likely", but didn't build one. We found no later one |
| **P23715872 and P355983403** | Lowest level only: [2011.08542](https://arxiv.org/abs/2011.08542) | Left for later | Open |

**Four days old, and not peer reviewed:** a GitHub preprint by Arhan Canli, [quantavane-ads4-vacua-all-levels](https://github.com/arhancanli/quantavane-ads4-vacua-all-levels), dated 24 December 2026. It claims a computer-assisted proof that (a) to (f) and P23715872 are stable at every level. It says nothing about CP3 or the flag space. We read its README and searched its text, but didn't check the proof. So others are working in this area right now.

2011.06600 said these solutions "seem to provide counterexamples to the belief that there are no stable non-supersymmetric AdS vacua of string theory". Its authors said a decay channel must then exist, and one turned up for the G2 case within a year. **Expect the same for ours.**

Outside type IIA there are two more. One is the right-squashed seven-sphere in M-theory, "one of a very small number that has still not been proven to be unstable" ([2502.07710](https://arxiv.org/abs/2502.07710), section 6). The other is the type IIB S-fold family ([2112.11966](https://arxiv.org/abs/2112.11966)).

### What the exceptional field theory methods have done

They give full spectra for solutions that sit in maximal supergravity. In type IIA that means S6 with its deformations. [2212.01135](https://arxiv.org/abs/2212.01135) stretched the method to the squashed seven-sphere. We found no use of it on a type IIA solution without supersymmetry on CP3, the flag space or the quadric.

### The question that's really open

**For CP3 and the quadric with −1/3 < z < −0.268, and the flag space with −1/3 < z < −0.3185, does any mode of any kind drop below −9/4? And the same for the non-Kähler CP3 and flag solutions that pass the brane tests?** We found no earlier answer to either.

A survivor would still have to face bubbles of nothing. 2507.02787 says those look "more remote" for the Kähler-Einstein family, and suggests checking them for the twistor ones. **CP3 and the flag space are both sphere bundles**, and 1703.03105 collapsed exactly those spheres in M-theory. The quadric isn't covered by that trick, as far as we know. So the quadric is the most interesting place to look.

## How a specialist would rank these

This is one agent's judgement.

1. **A type IIA survivor: useful, not a shock.** It would join the short list above. What would set it apart is a whole range of z on a space with no known bubble. The quadric would be best. 2610.08939, footnote 18, asks the matching question in M-theory: "it would be interesting to see whether the non-supersymmetric solutions protected against M5-brane nucleation [...] are truly stable and serve as counterexamples for the non-supersymmetric AdS conjecture". 2011.06600 shows why people care: "If the Swampland Conjecture is to hold, there must be an alternative decay channel [...] which it would be imperative to unearth."
2. **The flag answer in M-theory: a clean answer to a question asked three times**, but for a small group. The part that matters is the unequal family, because the dark bubble model lives there. The symmetric point was already known to decay.
3. **No type IIA survivors: the least news**, because most people expect it. But total failure is close to ruled out already, since CP3 near z = −1/3 is expected to pass. The result would really be a table of where stability ends. It rises in value only with a proof of why.

## What this means for the plan

- **Test U4:** passes for the unequal family. It half fails for the symmetric point, and fails for the quadric's number. Credit Termonia, and Gasqui and Goldschmidt through Cao, Hamilton and Ilmanen.
- **Take back** the scout's IIA flag window as our finding. Credit Koerber and Körs.
- **Change part 2's question** from "does anything survive?" to "how far from z = −1/3 does stability reach, and does the quadric survive?"

## What we searched, and what we couldn't

- **INSPIRE:** everything citing 0810.2707 (24 papers), 2610.08939 (1), 2507.02787 (13), 2512.09884 (4), 1703.03105 (75), 1205.1349 (7), 2011.06600 (66), 2005.07072 (36), 2110.08276 (48), 1001.0003 (25), 0901.4474, 0904.3959 and 1903.10504. We read titles, not every paper. We also ran full-text searches on the flag manifold, Kähler-Einstein with Romans mass, nearly Kähler and CP3.
- **arXiv:** listings on these topics up to 23 December 2026, plus maths papers on stable Einstein metrics.
- **Web and GitHub:** eight web searches. GitHub's own code search was blocked, and we read only two pages of Canli's list of repositories.
- **Zenodo:** searches on the flag manifold, Kähler-Einstein with M-theory, non-supersymmetric AdS and the Breitenlohner-Freedman bound found nothing relevant. Three other searches returned errors, so Zenodo is only partly covered.
- **Opened in full or in the parts quoted:** every paper linked above. We only skimmed 2112.11966, 2107.00354, 2411.09833, 2304.10607 and hep-th/9912107, and read only the abstract of 2212.01135.
- **Not opened:** Pope and van Nieuwenhuizen (1989, abstract only), Dolan (1984 and 1985), Nilsson and Pope (1984), Gasqui and Goldschmidt (1996), Yamaguchi's "Spectra of flag manifolds", and Romans (1986). We rely on later papers for what they say. The Yamaguchi paper is the likeliest place for an even earlier flag result.
- **Theses:** only those INSPIRE lists as citing the papers above, by title.

## Added later on 28 December 2026: the torus solution with unequal fluxes is KNOWN

This search missed a paper. A later reader of Gravity 36 found it ([check-2.md](../../papers/gravity/gravity-36/reviews/check-2.md)), and the paper's drafter opened it.

- **[hep-th/0108239](https://arxiv.org/abs/hep-th/0108239)** (Gubser and Mitra, "Some interesting violations of the Breitenlohner-Freedman bound", JHEP 07 (2002) 044). The abstract says: "We demonstrate that AdS5 × T^pq is unstable, in the sense of Breitenlohner and Freedman, for unequal p and q." Section 3 has the argument, and its end covers p and q with a common factor.
- **Why it covers ours.** AdS5 × T^pq is dual to AdS5 × S2 × S2 × T2 with p and q units of flux, and the unstable mode is uniform, so the duality keeps it. Masses worked out separately on the two sides agree.
- **What changes.** "Unequal fluxes on S2 × S2 × T2 break the bound" is KNOWN, not our numerical finding.
- **What it doesn't cover.** It says nothing about the flag space, or about S2 × S2 × S2 and CP2 × S2 with unequal fluxes.
