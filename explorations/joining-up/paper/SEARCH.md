# Has anyone made these claims before?

**27 December 2026. AI work, by an agent that wrote none of the claims.** No specialist has checked it. "Opened" means we downloaded the paper and read the parts quoted here, not always the whole thing. A script checked the quotations against each paper's text. Three that it couldn't match, because of two-column pages, were checked by eye. References: [REFERENCES.md](REFERENCES.md).

## The short answer

Four claims here, A to D. Three later ones, E to G, are in [the second search](#second-search-the-final-wordings).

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

## Second search: the final wordings

**27 December 2026, later the same day.** Three more claims, same rules, same agent. We read the README pages of the [exact theorem](../exact/README.md), [causal flashes](../causal-flashes/README.md) and the [way out](../way-out/README.md) for what they claim, and parts of the proofs of the first two. We didn't check any proof.

| Claim | Verdict |
| --- | --- |
| **E.** Any strength: if it can't entangle, and the change it makes looks the same at every boost and isn't zero, the vacuum makes at least T^d particles per unit volume. Robust form: the sum over boosts of response²/(1 + heat) is finite | **We found no earlier example of either form.** The inequality is KNOWN (2005). So is the endless sum over boosts (1990). That a response costs false alarms in the vacuum is KNOWN for *local* detectors, from a different cause |
| **F.** Causal flashes whose vacuum false alarms get as rare as you like by looking back longer, if there's a mass gap, and their price | **Split.** The look-back fact is KNOWN, without our energy weight: Sadowski and Woronowicz, 1971, as credited by Buchholz and Roberts. We found no earlier example of the flash model or the price |
| **G.** A pull delayed on a cosmic clock can't keep the vacuum dark and also fit the double pulsar | **Split.** The braking and the pulsar test are KNOWN: Yang and others, 2015. We found no earlier example of a *least* delay set by vacuum heating, or of the clash |

### What the paper should change

1. **E: cite Falcone and Conti,** and say how ours differs. Their cause is locality. Ours is "can't entangle". A reader who knows theirs will ask.
2. **E: don't present "a response costs vacuum clicks" as the insight.** It's in a 2004 review. Ours is the sum over boosts, for an agent that can't entangle.
3. **F: call the look-back fact KNOWN,** and claim only the weight and the use.
4. **F: don't credit the timelike tube theorem for it.** It's a different theorem. [Why](#the-look-back-fact-and-the-tube-theorem)
5. **G: credit Yang and others for the braking formula, the binary-pulsar limits, and the link between delay and noise.** Claim only the least delay and the clash.
6. **G: keep it apart from Laplace's argument.** His is about two bodies circling each other. Ours is a star braking itself.

### E. The exact theorem

**1. Verch and Werner, [quant-ph/0403089](https://arxiv.org/abs/quant-ph/0403089), Lemma 3.4.** It has the inequality. [See above](#why-the-inequality-in-c-is-known). It has no boosts and no count of particles.

**2. Falcone and Conti, [2509.11599](https://arxiv.org/abs/2509.11599), introduction and equations (8) and (9).** For any detector confined to a finite region, they bound the chance of a click by the chance of a false alarm in the vacuum.

> "We thus unveil a fundamental correlation between responsivity (i.e., the efficiency in converting particles into signals) and dark counts (or false positives), stemming directly from the requirement of locality in the underlying quantum measurement."

- **What it has:** a response paid for in vacuum clicks, for a detector of any kind, with no approximation in its strength.
- **What we'd add:** a different cause (can't entangle, so the agent may be as non-local as it likes), two kinds of matter, real particles made, and the sum over boosts. Their bound is for one region, so it gives no infinity.

**3. Peres and Terno, [quant-ph/0212023](https://arxiv.org/abs/quant-ph/0212023), the section with the Reeh-Schlieder theorem.** The older root:

> "if a local operator is used to model a detector, that detector must have "dark counts": it has a finite probability to "click" in a vacuum."

- **What we'd add:** a size for the price, and a reason other than locality.

**4. Clifton and Halvorson, [quant-ph/0001107](https://arxiv.org/abs/quant-ph/0001107), abstract.** They join relativity to limits on *removing* entanglement: in many regions "no local operations can be performed that will disentangle that region's state from that of its spacelike complement".

- **What we'd add:** they ask what local operations can't undo. We ask what an agent that can't entangle must create. No response or glow there.

**5. Namiki and Azuma, [1404.2643](https://arxiv.org/abs/1404.2643), and Piccione, [2610.10980](https://arxiv.org/abs/2610.10980).** Both are above. The first has response against noise for channels that can't carry entanglement, without relativity. The second has "nothing or infinitely much" for a relativistic glow, without a response.

**The robust form.** It follows in a few lines once the inequality and the sum over boosts are side by side. We found nobody who had put them there. Expect a referee to call the pieces standard. The joining is what we'd claim.

### F. Causal flashes

**1. Buchholz and Roberts, [1304.2794](https://arxiv.org/abs/1304.2794), introduction.** They have the look-back fact *and* its failure for massless matter:

> "In the massive case, the unital C*–algebras A(V) generated by the local observables in any given light cone V are generically irreducible"

> "In the presence of massless particles, however, the algebra A(V) of observables localized in V is highly reducible"

Their reason is ours too: "by Huygens principle, outgoing massless particles created in the past of a given light cone V will never enter that cone".

- **What we'd add:** the energy weight, and the use in a flash.

**2. Sadowski and Woronowicz, "Total sets in quantum field theory" (1971).** *Abstract only.* The journal refused us, and we found no free copy. The abstract says that for certain "total" sets the algebra of the set "coincides with the Haag algebra assigned to the whole Minkowski space", and that the paper gives a general test for it. That a light cone is such a set when there's a mass gap, we have only from Buchholz and Roberts.

**3. Falcone and Conti, 2509.11599 again.** They have the same trade from the other side. False alarms can't be zero, and a small detector must respond weakly if its false alarms are rare. They look at finite regions and work examples with a massless field. They don't let the region grow into the past.

**4. Anastopoulos and Savvidou, [2611.02135](https://arxiv.org/abs/2611.02135), Theorem 1, Corollary 2 and the discussion.** From November 2026. Clicks with a time stamp, in a law that's the same at all times, can't be local to any bounded region. They say of a local model that its false-alarm rate is one "whose accumulated contribution grows linearly with recording duration". And: "particle detectors are often represented by approximately local observables, in order to reconcile macroscopic localization with zero vacuum response".

- **What it means for us:** the usual cure for false alarms is a detector with faint tails in *every* direction. Ours has tails only in the past, so it stays causal. That's the point to stress. Our flash rates aren't chances that add up to at most one, so their theorem doesn't seem to forbid our model. *That's our reading, and nobody has checked it.*

**5. Unruh and Wald, [hep-th/9503024](https://arxiv.org/abs/hep-th/9503024), and Piccione, 2610.10980.** Both are above. The first has "rare in the vacuum, violent elsewhere". The second has relativistic flashes for quantum fields. Neither has two species, a pull, or a price in heat or damage. Tumulka's flash model with interaction ([2002.00482](https://arxiv.org/abs/2002.00482), text searched, not read through) has a fixed number of particles, so it has no vacuum to disturb.

**The price.** We found no earlier example. The nearest idea is Unruh and Wald's trade.

#### The look-back fact and the tube theorem

Strohmaier and Witten, [2303.16380](https://arxiv.org/abs/2303.16380), introduction, state the tube theorem: "the algebra of observables in an open set U is the same as the corresponding algebra of observables in its "timelike envelope" E(U)". They say that it was "originally proved by Borchers [1] and Araki [2] for quantum fields in Minkowski space."

- **It isn't our lemma.** The envelope is what you reach by bending timelike curves with fixed ends. For a past light cone, that's the cone itself. So the theorem gives nothing outside the cone. The mass gap does that.
- **It may still help.** A thin tube around someone's whole past has the past cone as its envelope. So with a mass gap, the two theorems together suggest that a flash could watch one thin tube, not the whole cone, and still get false alarms as rare as it likes. *CONJECTURE: this is our reading, and nobody has checked it. The tube theorem has conditions, and our lemma's energy weight would need its own proof.*

### G. Delay against pulsars

**1. Yang, Price, Smith, Miao, Chen and Adhikari, [1504.02545](https://arxiv.org/abs/1504.02545), sections III.A and IV.A.** They delay Einstein's equation in a preferred frame. Equation (3.1) is the braking, a = -(GM/R³) v ∫ t K(t) dt:

> "This self-gravitational force is dissipative for the object's motion, as it generates acceleration anti-parallel to the direction of motion"

They then use binary pulsars, the double pulsar included: "systems give really stringent upper bound on φ at low frequencies". They also call delayed gravity "the dynamical consequence of the coupling" and collapse noise "the stochastic back action".

- **What it has:** the braking, the pulsar limit, and the idea that delay and noise belong together.
- **What we'd add:** the least delay, from the glow of empty space, and so the clash.

**2. Diósi, [1209.2110](https://arxiv.org/abs/1209.2110) and [1406.1338](https://arxiv.org/abs/1406.1338).** Newton's pull takes a time to appear, about 1 ms, a size suggested by collapse theory. The second paper says that its rule "is irrelevant for purely gravitational many-body systems as long as the bodies are distant and/or in slow motion".

- **This matters for our wording.** In 1406.1338 the delay is counted in the frame that moves and falls *with the source*. So it has no cosmic clock, and a star in free fall doesn't brake. Our clash doesn't touch it. The paper should say so.
- **What we'd add:** a least delay, not a suggested one, for delays on a cosmic clock.

**3. Carlip, [gr-qc/9909087](https://arxiv.org/abs/gr-qc/9909087), introduction and section 1.** The old argument: with a central pull that arrives late, the "tangential accelerations make orbits drastically unstable". "Laplace concluded in 1805 that the speed of (Newtonian) gravity must be at least 7×10^6 c", and Van Flandern "raised this limit to 2 × 10^10 c". Carlip shows that in Einstein's theory the effect "is almost exactly canceled by velocity-dependent terms".

- **What we'd add:** nothing on orbits. These are upper limits on a delay. None gives a least one.

**4. Will, [1403.7377](https://arxiv.org/abs/1403.7377), section 4.4, and Gibbons and Will, [gr-qc/0611006](https://arxiv.org/abs/gr-qc/0611006).** They use the binary pulsar against theories in which a pair of stars pushes itself along. The second kills Whitehead's theory that way: precise timing "rules out this effect by a factor of a million".

- **What it has:** "self-push against pulsars" as an established test.
- **What we'd add:** the least delay. Theirs is a pair pushed by its own orbit, not a star braking against a frame.

**5. Fadel and Vinante, [2611.06893](https://arxiv.org/abs/2611.06893).** From November 2026, and not in our notes. They propose to measure gravity's delay at megahertz rates with spinning magnets, down to about 10⁻⁸ s. They say that a delay of this kind "requires a preferred frame", and that theories of emergent gravity "do not themselves predict its value, which we therefore treat as a free phenomenological parameter".

- **Who could use G:** these authors. They cite Diósi. A text search for "pulsar" and "Yang" in their paper found nothing. If the delay is on a cosmic clock and is the same at every frequency, or is a simple relaxation, the pulsar limits rule out what they could see. If it moves with the source, as Diósi's does, or appears only at high frequency, they don't. *Open the paper in full before suggesting an email.*

**One more thing, for the sound-cone law.** We weren't asked to search it, and it needs its own search. Start with Moore and Nelson, [hep-ph/0106220](https://arxiv.org/abs/hep-ph/0106220): if gravity is slower than light, "one expects particles moving faster than the speed of gravity to emit "gravi-Cherenkov radiation"", and cosmic rays limit that. The [way out's proof page](../way-out/PROOF.md) has a rough estimate for one cosmic-ray proton, which we didn't check, but doesn't cite this paper.

### What we searched the second time

Counts are approximate.

| Where | What |
| --- | --- |
| arXiv abstracts | About 45 searches: dark counts, local detectors, separable and entanglement-breaking channels in field theory, light cones and mass gaps, relativistic flashes, delayed or non-local gravity, preferred frames and pulsars |
| INSPIRE | About 30 title and full-text searches, such as "lower bound on the delay" with gravity and collapse, and "flash" with "past light cone" and "vacuum" (32 hits, all titles read) |
| Papers citing | 2509.11599 (4), 1504.02545 (3), 1209.2110 (7), 1406.1338 (2), 1312.6404 (9), 1304.2794 (61). Titles read, and the likely ones opened. We saw only some of those citing quant-ph/0403089 |
| Zenodo, GitHub, OpenAlex, open web | Four, three, three and two searches. Zenodo's and OpenAlex's results were mostly unrelated, so treat these as weak |

**Gaps.** We couldn't open Sadowski and Woronowicz (abstract only), Borchers 1961 (paywalled), or Araki 1963, "A generalization of Borchers theorem" (the archive asks for a human check, and we left it there). Van Flandern's paper is known only through Carlip. We didn't look in books on algebraic field theory, where the look-back fact is likely to be set out too.

## Third search: Proposition 4 and the slow sound cone

**27 December 2026. AI work, by an agent that wrote none of the claims.** No specialist has checked it. H and I are claims in [section 6 of Gravity 23](../../../papers/gravity/gravity-23/manuscript.tex). J and K are questions that we may log as open.

| | Verdict |
| --- | --- |
| **H1.** The identity in Proposition 4 | **KNOWN.** It's the once-subtracted dispersion relation at fixed Q², a standard tool in electron scattering and the Cottingham formula. For a relativistic medium at rest, [2012.07522](https://arxiv.org/abs/2012.07522), equation (37), has it with the same imaginary momenta |
| **H2.** A causal response that's never stronger than the vacuum one, and is small for fast pairs, must dissipate for something slower than light | **A short corollary of H1. We found no earlier example of this use.** Two cousins need credit: Bros and Epstein, and Kiritsis |
| **I.** A filter with a slow sound cone, or a slow gapless medium, to make a classical-record or collapse theory finite without drag on slow bodies | **We found no earlier example.** Landau's threshold, a frame as the cure for the glow, and breaking relativity only in gravity's sector are each KNOWN |
| **J.** How much entangling must an agent be capable of, if the vacuum is to stay dark? | **Asked and partly answered for slow masses.** We found nobody who asks it for relativistic fields and the vacuum |
| **K.** A real medium that does what the filter does | **We found no answer, and nobody who asks it in this form.** The parts have been studied apart |

### H. The identity is a known one

**How it maps.** *This step is ours. It's short algebra, checked by computer, and nobody has refereed it.* Put ν = ω, the energy in the rest frame, and Q² = k² − ω² = M². With ν' = M sinh θ, the weight in Proposition 4 simplifies:

> 2 coth θ − tanh(θ − α) − tanh(θ + α) = 2γ² cosh θ / [sinh θ (sinh² θ + γ²)]

So Proposition 4 says

> g(0, Q²) − g(iMγ, Q²) = (2M²γ²/π) ∫₀^∞ dν' Im g(ν', Q²) / [ν' (ν'² + M²γ²)]

That's the textbook relation at fixed Q², subtracted at ν = 0 and read at imaginary ν. In this form the weight is plainly positive. For the sound-cone law in case (2) of the paper, with c = 0.4, a = 0.7, M = 1 and α = 0.9, the left side, our integral and the standard one agree to 14 figures. The script was throwaway, and isn't in the repo.

**1. Gasser, Hoferichter, Leutwyler and Rusetsky, [1506.06747](https://arxiv.org/abs/1506.06747), section 1.1, equations (2) and (3).** For a photon scattering forwards off a proton at rest, with q² < 0:

> T₁(ν, q²) = S₁(q²) + 2ν² ∫₀^∞ (dν'/ν') V₁(ν', q²) / (ν'² − ν² − iε)

They say that S₁ "represents the value of the amplitude T₁(ν, q²) at ν = 0", that Im T₁ = πV₁, and that the formulae "hold in the cut ν-plane". Put ν = iMγ and it's our identity. The use is older: they build on Gasser and Leutwyler's work of 1975 and on Cottingham's formula, which we know only through them.

- **What it lacks:** a medium, or gravity. The target is a proton, but the proton's rest frame plays the part of our cosmic frame.

**2. Cè, Harris, Meyer and Toniato, [2012.07522](https://arxiv.org/abs/2012.07522), section IV and Appendix A, equations (33) to (37). The closest.** The response of a hot plasma at rest to a slower-than-light disturbance:

> H(ωₙ; Q²) − H(ωᵣ; Q²) = ∫₀^∞ (dω/π) ω σ(ω, Q²) [1/(ω² + ωₙ²) − 1/(ω² + ωᵣ²)]

Here Q² = k² − ω², σ is twice the imaginary part of the response, and H is the response at imaginary frequency, with "imaginary spatial momentum". Take ωᵣ = 0 and it's Proposition 4. They say "We now assume that, at fixed Q²" the response is analytic, and that it's known for the nucleon.

- **What ours adds to the mathematics:** very little. We get the analyticity from causality in one line, for bounded, isotropic responses. Bros and Epstein use the same region.

**3. Meyer, [1807.00781](https://arxiv.org/abs/1807.00781), section 2.2, equations (15) to (20).** The same relation at Q² = 0, derived from causality in a medium. Meyer calls it the "standard derivation" and cites Weinberg's textbook. Also in [2112.00450](https://arxiv.org/abs/2112.00450) and [2309.09884](https://arxiv.org/abs/2309.09884), and used by Parnachev, [2611.21127](https://arxiv.org/abs/2611.21127), Appendix D, in November 2026.

**4. Bros and Epstein, [hep-th/0204118](https://arxiv.org/abs/hep-th/0204118), Properties B and C. The closest to the conclusion.** They give a new proof of a result of Borchers and Buchholz (1985, abstract only). Take a causal two-point function in a theory whose rest frame shows. If nothing is absorbed at any slower-than-light momentum, it extends to all complex momenta except those with ω² − k² ≥ 0, and the borders of its spectrum are "necessarily represented by mass-shell hyperboloids (or the light-cone)".

- **What it means for us:** no absorption below light speed forces a relativistic shape. For a *bounded* response that's isotropic, a line more gives our case: on each hyperbola it's then analytic and bounded in e^ζ, so it's constant. *That line is ours, and unrefereed.*
- **What ours adds:** one hyperbola at a time, a sign, and a size.

**5. Kiritsis, [1207.2325](https://arxiv.org/abs/1207.2325), section 6.** "Energy dissipation/Cerenkov radiation is shown to be a generic feature of LV in QFT", where LV is Lorentz violation. The argument is about particles with different top speeds, and about strongly coupled theories with a gravity dual. There's no general theorem and no static limit.

**6. Creminelli, Longo, Salehian and Zahed, [2512.10843](https://arxiv.org/abs/2512.10843), section 5.** The imaginary part of a causal response "cannot have compact support", and must obey sum rules along straight lines (their 5.6 to 5.10). They have no fixed-Q² relation in the parts we read. Neither do Creminelli, Janssen, Salehian and Senatore ([2405.09614](https://arxiv.org/abs/2405.09614), section 4) or Llosa and Salvat ([1905.06069](https://arxiv.org/abs/1905.06069)). We read the titles of the 22 papers that cite the first and the 37 that cite the second. The two nearest, on causality bounds for sound-like waves, assume no dissipation: [2611.17407](https://arxiv.org/abs/2611.17407) and [2611.38176](https://arxiv.org/abs/2611.38176).

**What's left to claim.** The use: |g| ≤ 1, the measured sky and Newton's law at a millimetre together force some drag. We found nobody who links a dark vacuum to drag in this way. The sentence in the paper that says we found no earlier example of the identity is now wrong and should go.

### I. A slow sound cone as the cure

**1. Caponi, [Zenodo 25095781](https://zenodo.org/records/25095781), version 7.9.** A finite glow from smearing in space and time in a preferred frame, and the clash between delay and pulsars. We searched its text for sound, superfluid, Landau, medium and drag, and found none. The filter doesn't depend on ω/k, so it brakes slow bodies unless its average delay is zero.

**2. Pearle, [quant-ph/0502069](https://arxiv.org/abs/quant-ph/0502069).** A finite collapse model with a preferred frame, as [covered above](#the-ten-closest-papers). No pull and no sound.

**3. Oppenheim and Sajjad, [2605.05375](https://arxiv.org/abs/2605.05375), Appendix C.** For classical gravity, one can "construct a PSD noise-kernel by introducing a preferred frame, or additional field". PSD means that no probability is negative. The frame is in the noise, not in the pull.

**4. Pospelov and Shang, [1010.5249](https://arxiv.org/abs/1010.5249), abstract and introduction. Not in our notes on this paper.** The nearest thing for *quantum* gravity. Gravity breaks relativity above an energy Λ, matter doesn't, and what leaks into matter is held down by Λ²/M_pl². They also warn that some instant modes leave large leaks until extra terms are added.

- **What it means for us:** "break relativity only in gravity, and use it as a regulator" is KNOWN. Classical gravity, a glow and drag aren't there. Leaks into matter are a cost that our paper doesn't mention, and we haven't worked them out for our law.

**5. Elliott, Moore and Stoica, [hep-ph/0505211](https://arxiv.org/abs/hep-ph/0505211), abstract and introduction.** Gravity with a dynamical frame (Einstein-aether). If any of its waves is slower than light, cosmic rays lose energy, and that limits the theory. With Moore and Nelson, already cited, it's the standard limit that our law escapes only because its pull stops at short wavelengths.

**6. Berezhiani, Cintia, De Luca and Khoury, [2505.23900](https://arxiv.org/abs/2505.23900), section 2.** Landau's rule in a real gravitating medium, superfluid dark matter: "subsonic inertial motion is dissipationless". For quantum friction, Maghrebi, Golestanian and Kardar, [1304.4909](https://arxiv.org/abs/1304.4909), have the same kind of threshold: friction starts "beyond a threshold velocity", the speed of light in the material. Neither filters gravity's response or concerns collapse.

**7. Yang and others, [1504.02545](https://arxiv.org/abs/1504.02545).** They compare their preferred frame with the one set by the field in Einstein-aether theory. Their filter is a delay, so slow stars brake.

**What we'd add:** the filter itself, its two cones, and the balance of glow, Newton's law and pulsars. *A sound-cone response isn't new physics by itself, and the paper is right to call it "written by hand".*

### J. How much entangling for a dark vacuum?

**1. Fabiano, Fujita, Matsumura and Carney, [2603.26075](https://arxiv.org/abs/2603.26075), section on two-state systems, equations (32) onwards.** For two slow masses, how fast the negativity can grow (how far the partial transpose fails to be positive), given the pull and the excess noise. Below a threshold, gravity must entangle.

**2. Panwar and Chaturvedi, [2611.21546](https://arxiv.org/abs/2611.21546), Theorem S3.** From November 2026. For the full Newtonian pull with white random forces, a proved upper limit on the rate of entangling for every strategy, as a function of the noise. Above a threshold, the leading pull "can be imitated by classical signals".

**3. Near misses.** Li, Miki and Chen, [2605.26215](https://arxiv.org/abs/2605.26215): when *any* entanglement can form with bilinear forces and white noise. Braccini and others, [2611.38148](https://arxiv.org/abs/2611.38148): pull, noise and the exact condition to entangle, for memoryless classical gravity. Namiki, [1511.03321](https://arxiv.org/abs/1511.03321): how good a channel can be if it carries only k levels of coherence, for every k from 1 (classical) to infinity. *That last one is the nearest to "how much entangling is needed for this response".*

**Where that leaves it.** All of these are for slow masses or for a few modes of light. None counts particles made from the vacuum or sums over boosts. *The question for fields looks open. Whoever starts should try a version of Verch and Werner's inequality with an allowance for negativity, as Namiki does for k.* That's our suggestion, not a result.

### K. A real medium that does it?

**1. Pearle, [0804.3427](https://arxiv.org/abs/0804.3427), abstract.** A collapse noise with its own energy and momentum, conserved in total. But the field "obeys no dynamical equation and has no Lagrangian". So it has half of what K asks for.

**2. Smirne, Vacchini and Bassi, [1408.6115](https://arxiv.org/abs/1408.6115), abstract.** A collapse noise with a finite temperature, so that heating stops. It's for slow particles, and has no pull and no sound.

**3. Salcedo, Colas, Dufner and Pajer, [2507.03103](https://arxiv.org/abs/2507.03103), abstract.** A general framework for gravity in an unknown medium, with dissipation and noise. It's a place to look for K's medium, not an example of one. The gravity is Einstein's.

**4. Real media with sound:** Einstein-aether, khronon and superfluid models, as in I above. They have equations of motion, energy and known tests of stability. We found none coupled to a collapse or classical-record law. Pospelov and Shang's leaks into matter are the likely trouble.

**5. Miki and others, [2611.31247](https://arxiv.org/abs/2611.31247), abstract.** Gravity sourced by what's been measured in the past, made to conserve energy and momentum by adding a "corrector tensor". The corrector isn't a medium.

**Where that leaves it.** We found no example and no no-go. H is a constraint on any answer: such a medium must brake something slower than light.

### What the paper should change

**1. Replace the last two sentences of section 6** ("Dispersion relations of this family…" and "We found no earlier example of (17)…") with:

> \emph{The identity \eqref{eq:hyper} is known.} In terms of $\nu=\omega$ and $Q^2=k^2-\omega^2$ it's the once-subtracted dispersion relation at fixed $Q^2$, evaluated at imaginary $\nu$, which is standard for electron scattering and the Cottingham formula~\cite{gasser}. C\`e and co-authors~\cite{ce} use it for a relativistic plasma with a rest frame, at the same imaginary momenta. Bros and Epstein~\cite{bros} showed that a causal two-point function that absorbs nothing at slower-than-light momenta must have a relativistic spectrum, even if its theory has a preferred frame, and Kiritsis~\cite{kiritsis} argued that dissipation is a generic feature of broken Lorentz symmetry. What we add is the use: with $|g|\le1$, a dark sky and Newton's law force some of the braking. We found no earlier example of that.

**2. After "Proposition 4"** add "(a known identity in new clothes)", or call it a lemma. The proof can stay, or shrink to a reference.

**3. In case (2),** after "as in Landau's argument for a superfluid", add:

> Breaking relativity only in gravity's own sector, as a regulator, is an old idea for quantum gravity. Pospelov and Shang~\cite{pospelov} worked out how much then leaks into matter. We haven't done that for \eqref{eq:sound}.

**4. In "How this was checked",** change "Lemmas 1 and 4 and the infinite sum over boosts are known" to "Lemmas 1 and 4, the identity in Proposition 4 and the infinite sum over boosts are known".

**5. New entries for the reference list:**

> \bibitem{gasser} J. Gasser, M. Hoferichter, H. Leutwyler and A. Rusetsky, ``Cottingham formula and nucleon polarisabilities'', Eur. Phys. J. C 75, 375 (2015), \arx{1506.06747}, equation 2.
>
> \bibitem{ce} M. C\`e, T. Harris, H. B. Meyer and A. Toniato, ``Deep inelastic scattering on the quark-gluon plasma'', JHEP 03, 035 (2021), \arx{2012.07522}, equation 37.
>
> \bibitem{bros} J. Bros and H. Epstein, ``Microcausality and Energy-Positivity in all frames imply Lorentz Invariance of dispersion laws'', \arx{hep-th/0204118}. They credit Borchers and Buchholz.
>
> \bibitem{kiritsis} E. Kiritsis, ``Lorentz violation, gravity, dissipation and holography'', JHEP 01, 030 (2013), \arx{1207.2325}, section 6.
>
> \bibitem{pospelov} M. Pospelov and Y. Shang, ``Lorentz violation in Ho\v{r}ava-Lifshitz-type theories'', Phys. Rev. D 85, 105001 (2012), \arx{1010.5249}.

The [slow-branch report](../way-out/slow-branch/REPORT.md) also says that we found no earlier example of the identity. That should be marked out of date.

### What we searched the third time

Counts are approximate. All on 27 December 2026.

| Where | What |
| --- | --- |
| INSPIRE | About 75 title and full-text searches: fixed virtuality, fixed-mass sum rules, Leontovich, tubes, Cherenkov and Landau damping sum rules, collapse with aether, khronon, superfluid or preferred frame, entangling against noise |
| arXiv abstracts | About 65, the last six weeks swept separately. Many narrow ones returned nothing, which may mean that the words were wrong |
| Papers citing | 2512.10843 (22), 2405.09614 (37), 1807.00781 (21), 2012.07522 (10), hep-th/0204118 (1), hep-ph/0106220 (219), 1311.4558 (65), 2603.26075 (10), 2402.17844 (17), 1709.03219 (19), 2502.04996 (9), 2605.05375 (2), 1504.02545 (3), 2509.11599 (4), 1404.2643 (7). For the longest lists we read only the recent titles and those that matched our words |
| Web, Zenodo, OpenAlex, GitHub | Ten, eight, five and six. The last three gave almost nothing useful, so treat them as weak |

**Gaps.** We didn't open Cottingham 1963, Gasser and Leutwyler 1975, Borchers and Buchholz 1985 (abstract only), Leontovich 1961, or the 1970s papers on fixed-mass sum rules (titles only). We cite Weinberg's textbook only through Meyer. We looked for no books on plasma or superfluid response, where the "must dissipate" step could sit in other words. Hydrodynamic causality bounds were searched lightly, because they concern poles, not static limits. The I search depends on people using words like ours, so an analogue in condensed matter could have escaped us.
