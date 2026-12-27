# Has anyone made these four claims before?

**27 December 2026. AI work, by an agent that wrote none of the claims.** No specialist has checked it. "Opened" means we downloaded the paper and read the parts quoted here, not always the whole thing. A script checked the quotations against each paper's text. Three that it couldn't match, because of two-column pages, were checked by eye. References: [REFERENCES.md](REFERENCES.md).

## The short answer

| Claim | Verdict |
| --- | --- |
| **A.** A classical record, noise independent of it, and a causal, relativistic average response that isn't zero: the lowest-order vacuum pair rate is infinite, whatever frame the noise has | **We found no earlier example of the whole claim.** The nearest is a public note by Caponi, which has the central step as an open question. The fully relativistic case is KNOWN, since 1990 |
| **B.** Gravity that can't entangle, one-species local kicks, relativistic pull and drag: the vacuum rate can't be both finite and first order | **We found no earlier example.** Each ingredient is KNOWN |
| **C.** Joint kicks: rare, violent flashes, an exact inequality, and a floor growing as the cube of the top boost | **Split.** The inequality is KNOWN, in the two-operator form too: Verch and Werner had it for quantum fields in 2005. The idea of an effect that's rare in empty space and violent elsewhere is Unruh and Wald's, from 1995. We found no earlier example of the counterexample itself, or of the floor |
| **D.** A frame in the noise isn't enough. It has to be in the average law | **We found no earlier example, but the wording is too strong.** It follows from A, so it's only as strong as A's assumptions. A frame isn't the only way out either |

**Nothing we found kills A, B or D. C needs its credits changed before anyone writes it up.**

## What the paper should change

1. **Credit Verch and Werner for the inequality.** `joint-kicks/PRIOR-WORK.md` says that we didn't find the two-operator form written out. We have now. [How it maps](#why-the-inequality-in-c-is-known)
2. **Credit Unruh and Wald for the idea behind the flashes.** Say what's different: theirs has one system, no pull and no count of particles.
3. **Take the infinite-rate argument back to 1990.** Our notes credit Pearle's 1999 paper. Bedingham and Pearle trace it to Pearle's 1990 chapter.
4. **Cite Pearle's 2005 model.** None of our notes in this folder mention it. It has a preferred frame, a dark vacuum, and operators that fail to commute at spacelike separation. That's our "acts only on particles that already exist" way out, without the pull.
5. **Reword D.** Suggested: "Under these assumptions, a preferred frame in the noise alone doesn't make the rate finite. If a frame is the cure, the average law must carry it too."
6. **Say that A rules on *infinite*, and Caponi's note on *not zero*.** That's the clearest line between the two.

## The ten closest papers

### 1. Caponi, public note, [Zenodo 25095781](https://zenodo.org/records/25095781), version 7.9. Touches A and D

Open question 4:

> "A dark vacuum then needs a gravitational response that vanishes at all timelike four-momenta. No response with one-sided time support (retarded, or instantaneous on the preferred slices) can do this, by analyticity and uniqueness (Titchmarsh, Paley–Wiener). If this is right, the glow is forced in record-sourced models"

And on known cures: "The preferred frame alone is not the cure".

- **What it has:** the central step of A, for a linear Gaussian measurement with linear feedback, put forward as an argument they want checked. The model has a preferred frame and a finite glow. A sister note, [24754079](https://zenodo.org/records/24754079), says that with Lorentz-invariant kernels "the boost volume makes the rate diverge", but it has no gravity in it.
- **What we add:** a proof. The step from "not zero" to "infinite" when the *average* response is relativistic, whatever frame the noise has.
- **Effect:** weakens A. Our share is the relativistic half and the proof. It doesn't kill D: that sentence is about which operators leave the vacuum alone, not about noise against average law.

### 2. Verch and Werner, [quant-ph/0403089](https://arxiv.org/abs/quant-ph/0403089), Definition 3.1 and Lemma 3.4. Touches C

They define a state of two commuting sets of observables to have the "ppt property" if the sum of ω(A_β A_α\* B_α\* B_β) over α and β is never negative, for any finite choice of operators. The paper is about "general quantum field systems". Lemma 3.3: "separable states are ppt". Lemma 3.4 gets |ω(T)|² ≤ the same sum, for T the sum of A_α B_α.

- **What it has:** our exact inequality, as the case with two operators. It's for states. Ours is for maps, which is the same thing once a helper system is added.
- **What we add:** using it on a *response*, summed over boosts.
- **Effect:** the inequality in C is **KNOWN**.

### 3. Unruh and Wald, [hep-th/9503024](https://arxiv.org/abs/hep-th/9503024), section on Markovian models. Touches C

They choose operators that are "(significantly) non-zero only for values of the field which are sufficiently large that vacuum fluctuations to that value of the field are highly improbably" (their spelling). The result "differs imperceptibly from ordinary dynamics for all states that have properties similar to the vacuum state", but "is highly non-unitary for states that differ greatly from the vacuum state".

- **What it has:** a memoryless law whose effect on empty space is as rare as you like, and as violent as you like elsewhere.
- **What it lacks:** two species, a pull, entangling, and a response that's the same at every boost. They say that Lorentz invariance would presumably fail.
- **Effect:** weakens the rare-flash part of C. The idea is theirs. The counterexample isn't there.
- **A warning for A:** their appendix has a relativistic model that loses coherence and conserves energy. It has long memory, no record and no pull. So never shorten A to "relativistic loss of coherence means infinite glow".

### 4. Oppenheim and Sajjad, [2605.05375](https://arxiv.org/abs/2605.05375), section IV and Appendix C. Touches A and D

> "a) to either dispense with the requirement that the noise have a covariant diffusion matrix or b) to restrict the kernel to time-like p. The former corresponds to a preferred frame"

- **What it has:** the repair that D is about. A frame goes into the noise, and the model still "reproduces Einstein gravity in the quasi-static limit". They "suspend a detailed investigation to future work".
- **What it lacks:** the vacuum pair rate of either repair.
- **Effect:** helps us. It shows that people do propose what D warns against. Whether their average law stays relativistic at every boost is our reading, not their statement.

### 5. Fabiano, Fujita, Matsumura and Carney, [2603.26075](https://arxiv.org/abs/2603.26075), abstract and section I. Touches B

> "We demonstrate that for any such model to be non-entangling, a quantifiable, minimal amount of noise must be injected into any experimental system."

- **What it has:** the nearest thing to B for slow masses. It covers every model that's Galilean and gives Newton's pull on average.
- **What it lacks:** fields, particle creation and relativity. They expect that "a relativistic model of gravity will reduce to our master equation in the nonrelativistic limit".
- **Effect:** doesn't weaken B. It does mean that "not entangling costs noise" is KNOWN.

### 6. Piccione, [2610.10980](https://arxiv.org/abs/2610.10980), introduction and section IV. Touches A, B and C

> "a non-vanishing Poincaré-invariant rate of particle production from the vacuum is necessarily divergent"

And: the density of particles "that come out of the vacuum in a relativistically invariant theory is either zero or infinite".

- **What it has:** relativistic flashes for quantum fields. The vacuum is kept dark by a subtraction, so the law is "linear and trace-preserving but not positive" on every state.
- **What it lacks:** a pull, a second species, entangling, or a case where only the average is relativistic.
- **Effect:** the zero-or-infinite step is KNOWN, and it credits earlier work for it.

### 7. Pearle, [quant-ph/0611212](https://arxiv.org/abs/quant-ph/0611212), sections 6.1 to 6.3, and [quant-ph/0502069](https://arxiv.org/abs/quant-ph/0502069). Touches A and B

> "if any mode of the vacuum is excited, for a relativistically invariant theory, all modes must be excited, since that mode looks like another mode in another, equivalent, reference frame."

On noise that skips the free field's mass: "no energy creation from the vacuum in this case. But, then, nothing else happens either!"

- **What it has:** the boost argument, and noise chosen so that empty space stays dark at first order. The 2005 paper has the dark vacuum with a preferred frame, and lists the conflict: "1) relativistic invariance, 2) locality, 3) Markovian evolution, 4) no vacuum excitation, 5) consistency with experiment".
- **What it lacks:** a classical record that pulls. That's what stops the noise from hiding at spacelike momenta.
- **Effect:** the relativistic-noise case of A is KNOWN. The way out in B is KNOWN without the pull.

### 8. Myrvold, [1709.03219](https://arxiv.org/abs/1709.03219), section on a stable vacuum. Touches A and B

> "if there is any particle production from the vacuum at all, it cannot be kept finite"

- **What it has:** a theorem. A dark vacuum, causality and ordinary fields leave no room for memoryless random evolution.
- **What it lacks:** noise with memory, a frame in the noise, a pull, entangling.
- **Effect:** covers the memoryless, fully relativistic corner of A and B.

### 9. Tilloy, [2403.19748](https://arxiv.org/abs/2403.19748), section 5.2. Touches A

The local version "generically induces an infinite spontaneous heating of the vacuum". On feedback: "While the total amount of decoherence cannot be decreased this way, the asymptotic heating in principle can."

- **What it has:** the problem that A answers, for classical-quantum gravity, and a hope that feedback could cool it.
- **What it lacks:** an answer. They call memory "an even bolder alternative".
- **Effect:** helps us. A speaks to both hopes at lowest order. It doesn't settle long-run cooling, which is what they mean.

### 10. Namiki and Azuma, [1404.2643](https://arxiv.org/abs/1404.2643), the Proposition, equation (6). Touches C

For any entanglement-breaking channel, with gain η and a spread of inputs set by λ, the product of the two noises, each less η/2(1+λ), is at least ¼(1 + η/(1+λ))². It extends to "probabilistic operations".

- **What it has:** "a bigger response costs more noise" for channels that can't carry entanglement, even ones that aren't Gaussian. It's the quantum-optics cousin of C, and the last search missed it.
- **What it lacks:** empty space as the input, field modes, boosts.
- **Effect:** weakens any claim that "response costs noise" is ours. The floor that grows with boost isn't there.

### Just outside the ten

- **Shchukin and Vogel** [quant-ph/0508132](https://arxiv.org/abs/quant-ph/0508132), and **Hillery and Zubairy** [quant-ph/0507168](https://arxiv.org/abs/quant-ph/0507168), equation (14): the same kind of test for two modes of light.
- **Carney and Matsumura** [2412.04839](https://arxiv.org/abs/2412.04839): relativistic scattering through a classical field. They flag the missing friction as a possible problem. No vacuum pair rate.
- **Diósi** [2404.07723](https://arxiv.org/abs/2404.07723): "infinite rate of heating at each" point, for memoryless relativistic hybrids.
- **Srednicki** [hep-th/9206056](https://arxiv.org/abs/hep-th/9206056), and **Banks, Susskind and Peskin** (1984): lost purity against relativity, locality and energy conservation. No pull. The 1984 rate is finite only because they cut it off.
- **Wang** [2501.07050](https://arxiv.org/abs/2501.07050): claims a finite energy rate with relativistic noise. **It isn't a counterexample to A as stated:** the law isn't linear once normalised, and there's no pull.

## Why the inequality in C is known

Ours says |⟨u|E\*(B⁺A)|v⟩|² ≤ ⟨u|E\*(A⁺A)|u⟩ ⟨v|E\*(B⁺B)|v⟩. Send half of an entangled pair through the channel E. If E can't entangle, what comes out has the ppt property. In Verch and Werner's definition take two terms. Let the helper's operators be |a₁⟩⟨e| and |a₂⟩⟨e|, scaled by any two numbers. Let the output's operators be B and A. The sum becomes a 2 × 2 matrix that can't be negative, with entries ⟨a_β\*|E\*(B_α⁺B_β)|a_α\*⟩. Its determinant is our inequality.

*This mapping is ours. We did it by hand and [checked it by computer](#checks-we-ran) on random maps. Nobody has refereed it.*

The one-operator form is older than our joint-kicks notes say. Størmer ([0904.0103](https://arxiv.org/abs/0904.0103), proof of Lemma 5) has "ψ(x\*x) ≥ ψ(x)ψ(x)\*" in 2009, nine years before Rahaman, Jaques and Paulsen. `no-entangling/PROOF.md` already says so.

## Verdicts in full

**A.** KNOWN: relativistic noise gives zero or infinity (Pearle 1990, Ghirardi, Grassi and Pearle 1990, then Myrvold and Piccione). KNOWN: a linear response needs a least noise (Clerk and others, Miao, Kafri and Taylor). Published as a tentative argument: a causal response can't avoid timelike momenta, so a record that sources gravity must glow (Caponi). We found no earlier example of joining them, so that a relativistic *average* is enough on its own.

**B.** KNOWN: the rate inequality for simple systems (Benatti, Gebbia and Pisoni; Angeli and Carlesso; Mari, Zippilli and Vitali). KNOWN: least noise for slow masses. We found no field-theory version with drag and vacuum pairs. A 2022 community paper, [2203.11846](https://arxiv.org/abs/2203.11846), asks for detailed theories here.

**C.** KNOWN: the inequality, in both forms. KNOWN: joint kicks for slow matter that don't entangle (Carney and Taylor). Foreshadowed: effects rare in vacuum and violent elsewhere (Unruh and Wald), and rare successes that buy more gain (probabilistic amplifiers: Chiribella and Xie). We found no earlier example of the mode counterexample, of the bounded-heat condition for bosons, or of the floor that grows as the cube of the top boost. The volume of boosts itself is standard: Garriga and Vilenkin use it.

**D.** We found nobody who separates a frame in the noise from a frame in the average law. The nearest are Caponi, whose model has a frame throughout and a finite glow, and Oppenheim and Sajjad, who put one in the noise. Other ways out exist: dropping positivity (Piccione), a law that isn't linear, or a small breach of causality (Pearle 2005). So D shouldn't say that the frame "has to" be there.

## What we searched

All on 27 December 2026, unless a paper's own date is given.

- **Papers citing the closest ones, read by title** (count of citing papers): 2403.19748 (31), 2301.10261 (48), 1801.05542 (21), 1709.03219 (19), 2301.08378 (12), 2603.26075 (10), 2501.16253 (10), 2502.04996 (9), 2504.05998 (8), 2602.19377 (4), 2507.06954 (4), 2605.05375 (2), 2512.19346 (1), 2610.10980 (0) and 2305.05008 (0). Also hep-th/9503024, 0902.2361, 0908.2415, 2206.05701, 2511.10738 and quant-ph/0611212.
- **Reference lists, scanned for relevant titles:** 2610.10980, 2603.26075, 2605.05375 and Caponi's note.
- **The last eight weeks** (from 25 October): arXiv sweeps in quantum physics, relativity and theory. Nothing has the claims. The nearest are Layton and Panella [2612.39828](https://arxiv.org/abs/2612.39828), Miki and others [2611.17642](https://arxiv.org/abs/2611.17642), and Fedida and Kent [2611.24227](https://arxiv.org/abs/2611.24227).
- **INSPIRE full text**, about 20 searches: the volume of the Lorentz group, not entangling with Lorentz invariance, preferred frame with the decoherence-diffusion trade-off, partial transposes with vacuum pairs.
- **arXiv**, about 40 searches, including quantum optics, amplifiers, benchmarks, moment tests, positive maps, stochastic gravity, and measurement with feedback.
- **Zenodo**, about 22 searches. Uchida ([21149421](https://zenodo.org/records/21149421)) has a relativistic average response with noise, and leaves the least noise in a general frame open. There's no vacuum rate.
- **GitHub**, 11 repository searches. Two hits on noise from classical gravity, both for slow masses: `bochencs/pc0004-quantum-gravity-multipartite-noise-bounds` and `ipitchford/classical-feedback-gravity-phase-gate`.
- **OpenAlex**, about 10 searches. **The web**, 5. **Theses**: Panella and Weller-Davies, searched for "vacuum" and "preferred frame". Panella's notes an "infinite rate if no UV cutoff exists", for the classical field.

### What we couldn't do

- **Semantic Scholar** refused us (too many requests).
- **Not opened:** Pearle's 1990 chapter, and Ghirardi, Grassi and Pearle 1990. We know what they say only from later papers. Choi 1974, Størmer 1982 and Robertson 1983 and 1986 were behind paywalls or blocks. For Diósi 1990 and Caves 1982 we saw only the abstracts.
- Books on positive maps and quantum optics, and papers not in English. GitHub was searched by repository, not by code.
- Several narrow arXiv searches gave no hits at all. That may mean the words were wrong, not that nothing exists.
- We read abstracts and key passages. A claim buried in a long paper under other words could have escaped us.

## Are our folders' references right?

**All 142 arXiv numbers cited in the folders exist.** We compared authors and quoted titles with arXiv's records, and found no wrong number. Small things to fix:

| Where | Problem |
| --- | --- |
| `no-entangling/SEARCH-FINAL.md`, line 70 | Tilloy's title is shortened inside quotation marks. It's "Ghirardi-Rimini-Weber model with massive flashes" |
| `no-entangling/joint-kicks/PRIOR-WORK.md` | "We didn't find it written out" is out of date. See Verch and Werner. It also credits only Rahaman and others for the one-operator form. Størmer is earlier |
| `glow/PRIOR-WORK.md` | The boost argument is credited to 1999. It goes back to 1990 |
| Pearle, quant-ph/0611212 | **A trap when making the bibliography.** arXiv's record gives the DOI of a different paper, "How stands collapse I". Part II is a 2009 book chapter |
| Three published titles differ from arXiv's | 1709.03219: "Relativistic Markovian dynamical collapse theories must employ nonstandard degrees of freedom". 2206.05701: "Is there a relativistic Gorini-Kossakowski-Lindblad-Sudarshan master equation?". 1907.02370: "Impossibility of extending the GRW model to relativistic particles" |
| Caponi, 25095780 | This number always leads to the newest version. The one we read is 25095781 (7.9, 11 December 2026). For a quotation, cite the version |

We checked that numbers, names and titles are right. We didn't recheck every sentence that the folders write about all 142 papers.

## Checks we ran

- The mapping to Verch and Werner's definition, on 200 random maps that can't entangle and 200 that may, to rounding error. It's an identity, so both agree. Only the *sign* needs "can't entangle". The script was throwaway, and isn't in the repo.
