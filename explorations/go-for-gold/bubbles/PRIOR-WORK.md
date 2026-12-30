# Prior work on the bubble matrix theorem

30 December 2026. Written by Claude (search agent). Covers `../scouts/gravity/PROOF-bubbles.md`.

## Verdict

| Item | Verdict |
|---|---|
| (a) Proof of the 2017 conjecture, three or more centres | **NOT FOUND**, either direction |
| (a) Two centres, both directions | **KNOWN**: Avila, Ramírez, Ruipérez, [1709.03985](https://arxiv.org/abs/1709.03985) §3.2 |
| (b) The identity S = N[y,y] + S_h | **NOT FOUND** |
| (b) Its ingredients | **PARTLY**: see "Credit these" |
| (c) Another criterion for the same thing | **PARTLY**: several, but the general ones are conjectures |

## The closest paper is three days old

**S. Kang, [Zenodo 25689429](https://zenodo.org/records/25689429), 27 December 2026.** It treats the three-centre family of Bianchi et al. ([2008.01445](https://arxiv.org/abs/2008.01445)). Theorem 2: for κ3 ≥ κ1κ2 and β > 0, "e^(−4U) ≥ 1 + |ω|² hold[s] at every point other than the centers".

- It uses our step 1: "The inversion y_a = X_a/r_a² gives |y_a − y_b| = r_ab/(r_a r_b)".
- It is **stronger** than ours for its cases, because it includes the rotation term ω, which we only have numerically.
- It has three centres, one charge family, no matrix, no conjecture, and doesn't cite 1709.03985.
- Its family meets our theorem's conditions (S_h = 1 + x2²). I checked six charge sets along the allowed sizes: the matrix was always positive (NUMERICAL). One, κ = (3,2,5,3), is outside Theorem 2.
- The author worked with an AI model and has posted many records this week. A generalisation could appear soon.

Its Lemma 1 bounds the ω sum by the same Heron-type form. That's the best lead for I4 > |ω|².

## Credit these

- **Contracting the bubble equations.** Bena and Warner, [hep-th/0701216](https://arxiv.org/abs/hep-th/0701216) §6.5, multiply them by 1/r_i, sum, and prove Z_I V > 0 for any number of centres with charges ±1 and equal positive fluxes. Positivity "follows trivially from the triangle inequality". This is the ancestor of our step 3.
- **Ptolemy's inequality**, which is the triangle inequality after inversion. Katona and Lucietti, [2206.11782](https://arxiv.org/abs/2206.11782) App. D, use it to prove K² + HL > 0 for a three-centre black lens. Breunhölder and Lucietti, [1812.07329](https://arxiv.org/abs/1812.07329) App. A, use the same inequality for collinear centres.
- **Schoenberg.** INSPIRE full text finds no "Schoenberg" or "Ptolemy" among papers citing Bates–Denef or Bena–Warner's bubbling paper. That index is incomplete.

## Other criteria

- **Split attractor flow conjecture** (Denef, [hep-th/0005049](https://arxiv.org/abs/hep-th/0005049); Denef and Moore, [hep-th/0702146](https://arxiv.org/abs/hep-th/0702146) §3.2.2). A solution exists if and only if a flow tree does. Denef and Moore: "a local necessary and sufficient existence criterion is not known", and "we will assume the truth of" the conjecture. We found no proof. It depends on charges and moduli, and picks components of the solution space. Ours takes positions as given.
- **Skeleton trees**, [1005.0210](https://arxiv.org/abs/1005.0210): a five-dimensional version, also a conjecture.
- **Positive mass plus conditions at the centres** (1812.07329): a conjecture for three-centre black holes. Katona and Lucietti found counterexamples: "This disproves the conjecture". Their solitons all passed.
- **Positivity near the centres is enough**: Breunhölder and Lucietti, [1712.07092](https://arxiv.org/abs/1712.07092) §6, call this "an important technical problem which we were unable to solve".

## What counts as the full causality condition

Sources agree on two levels:

1. **No loops from the fibre and a real 4D metric:** Z_I V > 0 and I4 ≥ 0. The 2017 paper and Cheng ([hep-th/0611156](https://arxiv.org/abs/hep-th/0611156)) stop here. Cheng argues ω "poses no threat" because it vanishes near centres, which isn't a proof.
2. **Stable causality:** I4 > |ω|², so −g^tt > 0 and t is a time function. This is in Berglund, Gimon and Levi ([hep-th/0505167](https://arxiv.org/abs/hep-th/0505167) eq. 4.10), Bena and Warner (eq. 105, "obviously a slightly stronger condition"), Gibbons and Warner ([1305.0957](https://arxiv.org/abs/1305.0957) eq. 6.39) and the Lucietti papers.

Warner's lectures ([1912.13108](https://arxiv.org/abs/1912.13108) §4.8) describe the gap: "While there are no theorems, if one satisfies the bubble equations and makes sure that (4.63) is satisfied then the five-dimensional metric usually satisfies (4.64). (I know of no counterexamples…)" Here (4.63) is Z_I V > 0 and (4.64) is stable causality.

**So we can't say "no closed timelike curves" from I4 > 0 alone.** Say "passes the 2017 test". Proving I4 > |ω|² as well would settle what this field calls causality.

## Who would use it

**Rely on the conjecture**
- Rawash and Turton, [2212.08585](https://arxiv.org/abs/2212.08585): "M2 is positive-definite, thus we can have confidence that the geometry does not contain any CTCs". The direction they need is the one we prove.
- Heidmann and Mondal, [1810.10019](https://arxiv.org/abs/1810.10019): "we will apply a conjecture which reduces the condition regarding closed timelike curves". Heidmann's 2019 thesis says checking positivity "is the hardest part". They use it to **exclude** solutions, so they also need the unproved converse. They also have supertube centres, which our theorem doesn't cover.

**Check point by point, or say they can't prove it**
- Katona and Lucietti (2206.11782) tested 10⁴ random points and say it is "not known" whether their conditions suffice. Katona ([2306.09933](https://arxiv.org/abs/2306.09933)): "it is not clear what the sufficient conditions are". Both cite the 2017 conjecture.
- Kunduri and Lucietti, [1407.8002](https://arxiv.org/abs/1407.8002): "We have not been able to prove smoothness and stable causality away from the axis". This has a horizon.
- Bianchi et al. (2008.01445) say "one can check" that their family is regular. Kang proves part of it. Our theorem may cover the rest, up to ω.
- Bena, Wang and Warner, [hep-th/0608217](https://arxiv.org/abs/hep-th/0608217): checking analytically "is not that straightforward, since the quantities… have several hundred terms".
- Manschot, Pioline and Sen, [1103.1887](https://arxiv.org/abs/1103.1887): "we do not know how to determine a priori which decompositions… lead to regular multi-centered solutions, except by checking (2.10) numerically". Alexandrov and Pioline, [1804.06928](https://arxiv.org/abs/1804.06928), call the check "cumbersome". They count black hole bound states, so they'd need a version with horizons.
- De Boer et al., [0802.2257](https://arxiv.org/abs/0802.2257): "Determining when an actual well behaved solution exists is in general a difficult problem". [0807.4556](https://arxiv.org/abs/0807.4556) agrees.

**Honest size.** As it stands, the users are a handful of groups building smooth solutions. Horizons and ω would bring in the bound-state counters and the classification group.

## How we searched

- **Citations.** All 43 INSPIRE records citing 1709.03985, plus OpenAlex's 43 (its only extras were duplicates or unrelated). Titles of all 193 citing Gibbons–Warner, 44 citing 1712.07092, 17 citing 1812.07329, 11 citing 2206.11782 and 6 citing 2212.08585. Recent citers of Denef, Bates–Denef, Denef–Moore, Bena–Warner and Cheng.
- **Full-text and web.** INSPIRE full text, arXiv, Zenodo and GitHub, and web searches, to 30 December 2026.
- **Opened.** About 45 papers and five theses (Ruipérez, Heidmann, Rawash, Breunhölder, Katona). I searched each for the relevant passages and didn't read them all in full. Ruipérez's 2020 thesis still calls it a conjecture. Breunhölder's says of the mass version: "we have so far not been able to prove this conjecture".
- **Not opened.** Bossard and Katmadas's general multi-centre papers beyond [1405.4325](https://arxiv.org/abs/1405.4325) and [1711.04784](https://arxiv.org/abs/1711.04784), which check regularity one solution at a time.
- **Loose end.** The 2017 paper cites "work in progress" by its authors and Heidmann about where the matrix becomes singular. We found no such paper.

## Before publishing

Cite Kang, Bena–Warner §6.5 and Katona–Lucietti App. D. Claim only the matrix identity and the "if" half for Abelian fields. Search Zenodo again on the day.
