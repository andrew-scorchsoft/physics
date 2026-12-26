# Has anyone already done this?

*Search done on 26 December 2026 by one AI agent. It didn't referee the [proof](PROOF.md). No specialist has checked any of this.*

## Verdict

**The maths is a simple corollary of a published theorem.** Treat the theorem in `PROOF.md` as KNOWN mathematics. It follows in a few lines from Theorem 2.1 of Kuckert (1997), which extends a theorem of Landau (1969).

**The use of it is different.** We found no earlier example of anyone saying: "a classical field with memory, even hidden quantum memory entangled with matter, can keep no record of matter if empty space is quiet". "Quiet" there means the draft's assumption 3, which is much stronger than an undisturbed vacuum. See the [referee's report](REFEREE.md). The nearest are Myrvold (2017), for theories without memory, and an open question in a note by Caponi (11 December 2026), for simple theories with memory.

So the honest claim is an application of a known theorem to classical gravity. It isn't a new theorem.

## The theorem that contains it

**Kuckert, "Borchers' commutation relations and modular symmetries", [hep-th/9509155](https://arxiv.org/abs/hep-th/9509155).** Lett. Math. Phys. 41, 307 (1997). Opened and read.

- **What it says.** Theorem 2.1: "Let O be a double cone whose closure does not intersect the closure of W." In 2+1 or more dimensions, A(O')' ∩ A(W')' = C id. Here W is a wedge, and a dash on a region means everything spacelike to it. A dash on an algebra means every bounded operator that commutes with it.
- **In words.** Take any bounded operator that commutes with everything spacelike to O, and with everything spacelike to a distant wedge W. It's just a number.
- **What it assumes.** Translations with energy and momentum in the forward cone, weak additivity, commuting at spacelike separation, and one vacuum that is cyclic. Those are the draft's 1, 3, 4 and 5. **Lorentz invariance isn't assumed.** The operator needn't belong to the theory's own algebra.
- **Same method.** The proof takes the commutator function, uses its support in space-time and in momentum to show it's zero, then uses weak additivity. The draft's Step 1 does the same job with a simpler argument.

**How the draft follows.** This is our own derivation, and nobody has checked it.

1. K is preserved by every matter operator. So P commutes with F. If r is a record, then PrP is a bounded operator on K that commutes with every matter operator r commutes with.
2. Restricted to K, matter meets all of Kuckert's assumptions.
3. Pick a point p with R in its past cone. Make p the origin. Pick a double cone O that contains R and lies inside |x| < a. By "records last", PrP commutes with matter spacelike to O.
4. Take the wedge W' = {x1 + a > |t - a|}. It misses the past cone of the origin: a point with t above zero isn't in the past, and if t is zero or less, a point of W' has x1 > |t|, so it's spacelike to the origin. So PrP commutes with matter in W' too. We also checked this on 800,000 random points.
5. The opposite wedge W has x1 < -a, so it can't meet O. Theorem 2.1 applies. PrP is a number times P, and the number is `<Omega, r Omega>`. That is the draft's theorem.

**The hidden memory costs nothing.** The step that allows it is cutting r down to K. It's one line, because Kuckert's theorem never asked the operator to belong to the theory.

**Kuckert, "Localization regions of local observables", [math-ph/0002040](https://arxiv.org/abs/math-ph/0002040)** (2000). Opened and read. It restates the result as Theorem 3.1.3 and Landau's original as Theorem 3.1.1.

- Lemma 2.2.1(i) is the draft's Step 3, with almost the same formulas.
- Lemma 2.2.1(iii) says: if the vacuum average of the commutator vanishes for all translates of a region, the operator is a number.
- Theorem 3.1.5 (the "empty-intersection theorem") covers one bounded region and any finite number of wedges.
- It says a paper by Thomas and Wichmann ([J. Math. Phys. 39, 2643, 1998](https://doi.org/10.1063/1.532433)) has related results. We didn't open that one.

**Landau, "A note on extended locality"** ([Commun. Math. Phys. 13, 246, 1969](https://doi.org/10.1007/bf01645490)). We couldn't open it. We rely on Kuckert's statement of it.

**What the draft still adds to the maths:** a shorter proof that uses the whole of "records last". It may also cover 1+1 dimensions, where Kuckert's Theorem 2.1 needs O to be spacelike to W. Neither is a big step.

## The other close papers

The four things we compared are:

- (a) memory is allowed;
- (b) hidden classical or quantum memory, and a vacuum that isn't a product, are allowed;
- (c) only the light-cone spectrum is assumed, not Lorentz invariance;
- (d) the conclusion is "no record of matter at all".

| Work | (a) | (b) | (c) | (d) |
| --- | --- | --- | --- | --- |
| Kuckert 1997, Theorem 2.1 | Doesn't mention it, but covers it | Covers it after the one-line step above | Yes | Yes in substance. Not said in words |
| Myrvold 2017 | No | No. He leaves nonstandard fields open | Yes in the no-go step. Lorentz invariance is used to argue the vacuum must be stable | No. He concludes "deterministic" |
| Caponi 2026, open question 4 | Yes | No. Linear bell-curve models only | Partly. It treats responses in a preferred frame too | Close: the response must vanish |
| Buchholz and Fredenhagen 2023 | Not about this | No | Yes | No. Some information does get lost to the future |
| Halvorson and Clifton 2001 | Not about this | No | Yes | No. It's about particle detectors |
| Wightman 1964, as given by Halvorson | Not about this | No | Yes | Only for records at a single point |
| Galley and others 2023 | No | No | No relativity in it | No. It concludes "irreversible" |

### 1. Myrvold, [1709.03219](https://arxiv.org/abs/1709.03219)

Published as Phys. Rev. A 96, 062116. Read in full.

- **What it has.** The result is in Section IV, "An impossibility result". It isn't numbered. Theorem 1 there is just Reeh-Schlieder, and Corollary 1 is the tool he uses. The assumptions are Markovian (memoryless) evolution, a stable vacuum, evolution operators that commute with observables at spacelike separation, and standard fields with the forward-cone spectrum. The conclusion is that evolution is deterministic "for any initial state in the standard Hilbert space".
- **Its scope.** It is "formulated within the framework of quantum dynamical semi-groups". He says pointer fields that commute with themselves everywhere are a way out.
- **What the draft adds.** Memory, hidden memory, an entangled vacuum, and records in place of collapse. It also uses commuting with the future, which he doesn't. That extra input isn't enough to close his pointer-field loophole. Pointer models still escape by breaking the draft's assumption 3.

### 2. Caponi, "Vacuum energy creation in local objective-collapse models", [Zenodo 25095780](https://zenodo.org/records/25095780)

Version 7.9, 11 December 2026. It isn't peer reviewed, and says its calculations were AI-assisted. We read Sections 1, 4 and 5.

- **What it has.** Open question 4 looks at classical gravity driven by a record, with memory. For linear bell-curve models it argues that "a dark vacuum then needs a gravitational response that vanishes at all timelike four-momenta". It goes on: "No response with one-sided time support (retarded, or instantaneous on the preferred slices) can do this, by analyticity and uniqueness".
- **Why it matters.** This is the draft's Step 1 in a special case, aimed at the same question, two weeks earlier. He offers it as a tentative argument ("If this is right, the glow is forced in record-sourced models"), not a proof. It must be cited.
- **What the draft adds.** No linearity, no bell curves, any hidden memory, and a full proof.
- He also reads Myrvold's result as covering memory only in part. We agree.

### 3. Buchholz and Fredenhagen, "Arrow of time and quantum physics", [2305.11709](https://arxiv.org/abs/2305.11709)

- **What it has.** What later observers can and can't learn about the past. Section 3 cites a result of Araki: anything commuting with the whole vacuum algebra lies in its centre, and translations leave it alone. So one could already say that a field commuting with *all* matter everywhere can't change.
- **The other side of it.** With massless particles, the algebra of a forward light cone does have operators that commute with all of it. Light that has already left never enters the cone. [Buchholz and Roberts, 1304.2794](https://arxiv.org/abs/1304.2794), Section 3, say the cone algebra is everything if there's a mass gap. They cite Sadowski and Woronowicz (1971), Theorem 2.
- **Why it isn't a counterexample.** The draft asks records to commute with matter outside the past of R, not just inside one future cone. Outgoing light fails that: it doesn't commute with a detector placed in its path.

### 4. Fröhlich, "Relativistic quantum theory", [1912.00726](https://arxiv.org/abs/1912.00726)

He builds a theory of events on that loss of information. He notes around equation (6) that with only massive particles the algebra of the future is everything, and that then "we would probably be unable to introduce a reasonable notion of 'events'". This is the nearest we found to "no lasting record without massless particles". It has no classical field and no demand like the draft's.

### 5. Halvorson and Clifton, [quant-ph/0103041](https://arxiv.org/abs/quant-ph/0103041)

- **What it has.** Theorem 1 (strengthened Hegerfeldt-Malament) and Theorem 2 (unsharp version). With energy bounded below, translation covariance and spacelike commuting, all localised particle-detection operators are zero. No Lorentz invariance is needed.
- **What the draft adds.** Records needn't be particle detectors and needn't add up over regions. It's the same family of argument: commuting plus positive energy gives something trivial.

### 6. Wightman's point theorem

Given as Theorem 6.12 and Corollary 6.13 in a review by Halvorson, with an appendix by Müger, [math-ph/0602036](https://arxiv.org/abs/math-ph/0602036). Bounded fields at a single point that commute at spacelike separation must send the vacuum to a multiple of itself. The step "support in V and in -V, so constant" is the same as the draft's Step 2. Proposition 2.29 there (due to Longo) uses it again.

### 7. Galley, Giacomini and Selby, [2301.10261](https://arxiv.org/abs/2301.10261)

Theorem 1 says classical gravity that reacts to fully quantum matter must be irreversible. It's formally for finite-dimensional systems, with no relativity and no vacuum. The draft allows irreversible theories, so the two don't overlap. If the draft's set-up holds, they say more together than apart: classical gravity that reacts to matter must be irreversible, and it must also break the draft's strong form of "quiet".

## Papers you listed that turned out to be further away

- **[2608.26474](https://arxiv.org/abs/2608.26474)** (Muciño and others). Section 5.1 restates Myrvold. Section 6.3 says his argument fails if collapse operators depend on the state, and in curved space. It has no theorem with memory.
- **[2607.08955](https://arxiv.org/abs/2607.08955)** (Piccione). Non-relativistic collapse with memory. We read the abstract only.
- **[2404.07723](https://arxiv.org/abs/2404.07723)** (Diósi). Shows infinite heating in local theories without memory. He leaves open whether relativity and memoryless noise can be reconciled. No theorem.
- **[2303.15171](https://arxiv.org/abs/2303.15171)** (Giorgetti). Vacuum-preserving maps in conformal field theory, for classifying subtheories. It isn't about classical fields. We read the abstract only.
- **[2311.08971](https://arxiv.org/abs/2311.08971)** (Feng, Marletto, Vedral). A classical system can't change a quantum system's energy or momentum if the total is conserved. The assumptions are different: exact conservation and stepwise dynamics, with no relativity. It should be cited, because the message sounds alike.
- **[quant-ph/0008068](https://arxiv.org/abs/quant-ph/0008068)** (Peres and Terno). Hybrid dynamics breaks the correspondence principle. No relativity or vacuum. We read the abstract and introduction.
- **[2604.26267](https://arxiv.org/abs/2604.26267)** (Pachón, revised September 2026). Without relativity, positive energy still stops canonical fields in open space-time regions from commuting (Corollary 4). It's a cousin of the draft's Step 1.
- **[quant-ph/0512188](https://arxiv.org/abs/quant-ph/0512188)** (Belavkin). The "nondemolition principle" is the draft's assumption 2 without relativity. We found no vacuum theorem in this literature.
- **Baumann's theorems.** They show when a quantum field must be free. The versions we saw described don't involve a second, classical field. We didn't open the originals.
- **"Superdeterministic" fields.** We found nothing relevant under that name.

## Models that dodge the theorem

Which assumption each breaks is our own reading, not the authors' claim. Several of these leave empty space undisturbed and still record matter, so they show how strong assumption 3 is.

| Model | Empty space | What it gives up |
| --- | --- | --- |
| Bedingham 2010, [1003.2774](https://arxiv.org/abs/1003.2774) | Claimed stable | The cone (3). Its pointer field has no dynamics, and the pointer energy only roughly generates time translations (equations 52 to 55). It is also state-dependent, says 2608.26474. A [note](https://zenodo.org/records/24754078) by Caponi says it creates pairs when matter is present |
| Pearle 2014, [1412.6723](https://arxiv.org/abs/1412.6723) | Not excited | The cone (3). Energy takes "all real values", and faster-than-light momenta are allowed |
| Pearle 2005, [quant-ph/0502069](https://arxiv.org/abs/quant-ph/0502069) | No infinite production | Spacelike commuting (2), with a preferred frame. Abstract only |
| Piccione and Bassi 2025, [2502.04996](https://arxiv.org/abs/2502.04996) | Stable | Relativity altogether: Newtonian gravity, so no light cone in 2 or 3. **It's the best example of classical gravity with a quiet vacuum** |
| Piccione 2026, [2610.10980](https://arxiv.org/abs/2610.10980) | Fixed by subtraction | The set-up. The map is "not positive on the full set of standard density operators", so the one-Hilbert-space picture fails |
| Gundhi, Diósi and Carlesso 2025, [2507.06954](https://arxiv.org/abs/2507.06954) | No production, after normal ordering | The set-up. The vacuum term is removed by a rule for observables. There's no classical record in it either |
| Oppenheim and Weller-Davies, [2302.07283](https://arxiv.org/abs/2302.07283) | Not quiet | Quiet (3). It mentions memory as a way to reduce heating. [Carney and Matsumura, 2412.04839](https://arxiv.org/abs/2412.04839) say the scalar version "does not have a vacuum state for the classical fields" |
| Vaidhyanathan and Milburn 2025, [2512.19346](https://arxiv.org/abs/2512.19346) | Claims no vacuum instability | Unclear. It adds a physical clock field, so probably "same everywhere" (1) or "one vacuum" (4). Worth a proper look, because it claims memory, covariance and a hybrid version together |
| Fedida and Kent 2026, [2611.24227](https://arxiv.org/abs/2611.24227) | Not discussed as here | The set-up. Gravity responds to the state itself, so its value isn't an operator on H |
| Curvature-triggered collapse (Okon and Sudarsky), as described in [2107.02089](https://arxiv.org/abs/2107.02089) | Quiet in flat space | Flat space (1), and linearity |
| Hybrid van Hove theory, [2609.31209](https://arxiv.org/abs/2609.31209) | Not discussed | Probably the meaning of "classical" (2). Its classical observables obey a non-commuting algebra |

## Who would call it folklore

- **People in algebraic quantum field theory**, such as Buchholz, Fredenhagen, Longo and others from the Borchers and Haag schools. "Commuting plus positive energy means trivial" is a standard move for them. They'd reach for Landau's theorem or its relatives at once.
- **Philosophers of physics who work on field theory**, such as Halvorson and Myrvold. They already use the same tools for no-go results.
- **Collapse-model experts** know that a local operator that leaves the vacuum alone must be trivial. Piccione says so in Section IV of 2610.10980. They'd probably find the memory part new to them, but not surprising.

This is our guess at their reaction. We haven't asked anyone.

## What to do with the draft

1. Mark the theorem KNOWN, and credit Landau and Kuckert. Credit Myrvold and Caponi for the physics.
2. If it's kept, present it as "a known theorem says what a classical field with memory must give up". Don't say it closes Myrvold's pointer-field loophole, because it doesn't. The value is in the set-up: does every classical theory with memory really fit it?
3. The bigger open question is the draft's weak point 3. We found no published bound on how much a *nearly* quiet vacuum lets a classical field respond in general. Caponi has numbers for one model.

## What was searched

All on 26 December 2026.

- **Web search**, 16 queries. They covered classical or commuting fields with the spectrum condition, quantum-mechanics-free and non-demolition fields, forward light cone algebras, half-space algebras, lightlike translations, Araki's and Borchers' theorems, relativistic continuous measurement, hybrid classical-quantum no-go theorems, output fields, Baumann's theorems, and stable vacuum with memory.
- **arXiv listing search**, 20 queries on the same themes, including November and December 2026 papers on classical gravity and collapse. Its phrase matching is crude, so gaps are likely.
- **Papers citing** Myrvold 2017 (43 entries), 2502.04996, 2610.10980, 2507.06954 and 2404.07723, through OpenAlex. We read all the titles and opened the relevant ones. Semantic Scholar refused our requests.
- **Zenodo**, 6 queries plus everything by Caponi. We also skimmed "Time cannot run backward when gravity is classical" ([Zenodo 25252692](https://zenodo.org/records/25252692), 15 December 2026). It's about irreversibility without memory, in a theory with a preferred slicing. It has no vacuum theorem that we could see.
- **GitHub**, 4 repository searches. Nothing found.

**Not opened, because we couldn't get the text:** Landau 1969, Araki 1964, Borchers 1966 ([doi](https://doi.org/10.1007/bf01773340)), Sadowski and Woronowicz 1971 ([doi](https://doi.org/10.1016/0034-4877%2871%2990024-3)), Driessler 1975 ([doi](https://doi.org/10.1007/bf01608826)), Buchholz 1977. Streater and Wightman's book wasn't checked. One of these may contain the result even more directly.

**What would change the verdict:** a mistake in the five-step derivation above. A fresh reader should check it before the draft is relabelled.
