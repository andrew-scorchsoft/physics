# Has anyone already shown that gravity that can't entangle must make empty space glow?

> **Correction, same day, by the agent who wrote the proof.** The unequal threshold *is* published. Mari, Zippilli and Vitali, supplement equations S.25 and S.33, give λ² > γ₁γ₂ N₂(N₁+1), which is F² > G_b A_a. So the lines below that say we didn't find it are out of date. Also, Benatti, Floreanini and Piani's equation 24 is the "only if" test for one input state, with the direct force left out.

*27 December 2026. AI work. A separate agent did this search and had no part in the claim. It didn't referee anything, and no specialist has checked it. It builds on [the glow search](../glow/SEARCH-FINAL.md) and doesn't repeat it.*

**The claim searched.** If gravity's effect on matter is linear in the quantum state, can't entangle two kinds of matter, and has a causal, relativistic average law (pull and drag), then the vacuum makes matter at an infinite rate at lowest order.

## Verdict

**We found no earlier example of the headline.** But **the key lemma isn't ours to claim**, and the headline's shape will look natural to anyone who knows both halves.

| Piece | Status |
| --- | --- |
| A force that can't entangle needs a least noise | **KNOWN** since Kafri and Taylor, 2013 |
| The lemma: G_a A_b ≥ F² and G_b A_a ≥ F² | **KNOWN in substance.** "If" is one line from a published matrix that already includes damping. The equal, thermal case is published, for gravity, as an "if and only if" about a closely related channel. We didn't find the unequal case written out |
| Non-entangling and relativistic is impossible, or must heat, or must break relativity | We found no earlier example. **A 2022 community paper asks for a no-go theorem of this kind** |
| Entangling, relativistic and unitary means gravitons | **KNOWN**, Carney 2021. It says nothing about gravity that can't entangle |
| "Can't entangle" applied to making pairs from the vacuum | We found no earlier example |
| What "no entanglement" would mean | Published answers cover classical gravity, collapse and the meaning of the quantum state. We found none about relativity |

**What would be left for us, in one honest sentence:**

> Published work already fixes the least noise of an interaction that can't entangle, drag included, for slow masses and pairs of oscillators; we'd add that in a field theory with a causal, relativistic average law this least noise is the same at every boost, so at lowest order the vacuum makes matter without limit.

That's only left if the step from two oscillators to a field is proved. It isn't yet.

## The lemma is already out there

**The matrix.** Angeli and Carlesso ([2501.16253](https://arxiv.org/abs/2501.16253), equation 4) take any two oscillators with a quadratic coupling h and local noise k1, k2, which may include damping. Flip one oscillator (the partial transpose), and the noise becomes the matrix with k1 and k2ᵀ on the diagonal, and Re k12 + ih and Re k12 - ih off it. If that matrix is positive, no entanglement forms from separable Gaussian states. Benatti, Floreanini and Piani ([quant-ph/0307052](https://arxiv.org/abs/quant-ph/0307052), equation 12) had the same structure for two-level systems in 2003.

**Put in our case.** Swapping at strength F, with heating G and damping A, splits the matrix into two 2 x 2 blocks: one with A_a and G_b on its diagonal, the other with G_a and A_b, and F off it in both. Positive means exactly our two inequalities. We checked this at 20,000 random settings, with no disagreements. So the "if" half is a special case of their equation.

**The equal case.** Mari, Zippilli and Vitali ([2504.05998](https://arxiv.org/abs/2504.05998), equation 13) take two oscillators coupled by gravity, swapping energy at rate λ, each with decay γ and thermal number N. They find that the light channel through the pair is non-classical, at its best setting, exactly when **λ² > γ² N(N+1)**. With G = γN and A = γ(N+1), that's our F² > GA. Their test is "entanglement-breaking" for a light channel, not "can't entangle in a short step". The threshold is the same.

**What we didn't find written out:** the unequal case, and the "only if" half for swapping. Angeli and Carlesso prove "only if" when the force and noise involve positions only. Either would be a short appendix, not a result. Call it "a special case of" these papers.

## The closest works

"Opened" means we downloaded the text, searched it, and read the parts described.

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Fabiano, Fujita, Matsumura and Carney**, [2603.26075](https://arxiv.org/abs/2603.26075) | **The closest in spirit.** "For any such model to be non-entangling, a quantifiable, minimal amount of noise must be injected". Fixed by the average law, with few other assumptions | Slow masses and Galilean symmetry only. They just expect a relativistic model to reduce to theirs. Noise depends on positions only, so no drag. No vacuum |
| **Carney and others**, Snowmass white paper, [2203.11846](https://arxiv.org/abs/2203.11846), section II | **Asks the question.** "Construction of or no-go theorems on non-entangling gravitational models which are fully generally covariant will be extremely valuable" | Any answer. It means full general covariance. Ours is flat space and weak fields, so it would be a partial answer |
| **Kafri and Taylor**, [1311.4558](https://arxiv.org/abs/1311.4558) | The founding noise inequality, with an "if and only if" for two Gaussian modes. It opens with "Lorentz invariance requires local interactions" | Lorentz invariance is only the motivation. No field theory, no swap coupling with separate heating and damping |
| **Kafri, Milburn and Taylor**, [1404.3214](https://arxiv.org/abs/1404.3214) | Uses a matter field on a lattice, and gets heating from a 1/r force that can't carry quantum information. Extending to "relativistic domains" is "in principle straightforward" | The relativistic step. The field is non-relativistic and conserves particle number, so there are no pairs |
| **Li, Miki and Chen**, [2605.26215](https://arxiv.org/abs/2605.26215), theorem 3 and supplement V | A general matrix condition for any number of modes. The supplement adds friction: noise less friction must beat the coupling | Theorem 3 is only "if", and drops damping. The friction version needs extra matching conditions. Not relativistic |
| **Di Bartolomeo, Carlesso and Bassi**, [2106.13305](https://arxiv.org/abs/2106.13305) | Adds drag to measurement-and-feedback gravity, so the energy settles instead of growing for ever. **So "drag tames the heating" is known** | A least value. Relativity. The vacuum |
| **Miki, Li, Ma and Liu**, [2611.17642](https://arxiv.org/abs/2611.17642), equation 60 and section VI | A joint noise bound for gravity made from local records. A delayed, causal response, but only where shared quantum inputs are allowed | Uses the delay to copy quantum gravity, not to bound gravity that can't entangle. No vacuum |
| **Carney and Matsumura**, [2412.04839](https://arxiv.org/abs/2412.04839) | Relativistic scattering through a classical field. They warn that "the lack of friction ... may be fundamentally problematic" | Doesn't impose "can't entangle". No vacuum rate |
| **Carney**, [2108.06320](https://arxiv.org/abs/2108.06320) | Unitary, relativistic and entangling means massless force carriers. Leaves the non-unitary case as "a difficult problem left to future work" | The other side: gravity that can't entangle |
| **Kashiwagi and Matsumura**, [2312.04069](https://arxiv.org/abs/2312.04069), and Matsumura, [2301.01451](https://arxiv.org/abs/2301.01451) | Relativistic master equations for a particle, with drag and no particle creation | An interaction. **A useful check:** drag alone can be relativistic and dark, so our F must not be zero |

**Opened, with nothing on the claim.** Belenchia and others [1807.07015](https://arxiv.org/abs/1807.07015) and Danielson, Satishchandran and Wald [2112.10798](https://arxiv.org/abs/2112.10798): both start from gravity that does entangle. Galley, Giacomini and Selby [2012.01441](https://arxiv.org/abs/2012.01441) and [2301.10261](https://arxiv.org/abs/2301.10261): classical gravity can't entangle through local steps, and must be irreversible, but with no amount given and no relativity. Fragkos, Kopp and Pikovski 2206.00558. Mitrakos and others 2601.03214. Lami, Pedernales and Plenio 2302.03075. Diósi and Tilloy 1710.04565. Tilloy and Diósi 1706.01856. Carney and Taylor 2301.08378. Matsumura 2112.09369. Kashiwagi and Matsumura 2412.08154. Anastopoulos and Hu 2202.02789. Benatti and Floreanini quant-ph/0602045. Panwar and Chaturvedi 2611.21546. Fedida and Kent 2611.24227 (not linear in the state). Bédard and others 2611.37379.

**Skimmed only,** by abstract or a few word searches: Marletto and Vedral 2510.19969, their review 2410.07262, Marletto and others 2511.07348, Feng and Vedral 2611.12229, Biswas and others 2209.09273, and Toroš and others 2405.04661. The last two are on entangling gravity.

## Two traps in the wording

**1. "Classical gravity" and "gravity that can't entangle" aren't the same thing.** Trillo and Navascués ([2411.02287](https://arxiv.org/abs/2411.02287)), Angeli and Carlesso, and Layton and Panella ([2612.39828](https://arxiv.org/abs/2612.39828), four days old) show that a well-known classical model can entangle nearby masses. Braccini and others ([2611.38148](https://arxiv.org/abs/2611.38148)) find that, for masses a plane can separate, this needs Newton's law to be smeared out. So the new claim covers some theories that the glow result doesn't, and misses some that it does. Neither replaces the other.

**2. A null result isn't "gravity can't entangle".** Lami, Pedernales and Plenio say it flatly: "the failure to observe entanglement generation does not imply the classicality of the gravitational interaction". A lab would have to show that the noise is above the threshold, or that no input works. Even then it covers slow masses, and our claim needs it at every energy.

A smaller point: in field theory, what counts as "the two systems" is disputed (Aziz and Howl [2510.19714](https://arxiv.org/abs/2510.19714), against Diósi [2511.00852](https://arxiv.org/abs/2511.00852) and Gundhi and others [2604.19696](https://arxiv.org/abs/2604.19696)). Using two *kinds* of matter avoids most of that. Say so.

## What do experiments say a null result would mean?

Very little, and nothing about relativity in what we read.

| Source | What it says |
| --- | --- |
| Bose and others, white paper, [2610.07422](https://arxiv.org/abs/2610.07422), October 2026 | "A null result for gravity-induced entanglement could open a new interpretation of gravity", and points to collapse models |
| Adlam, [2204.08064](https://arxiv.org/abs/2204.08064) | The fullest treatment we found. A convincing negative result would suggest that the quantum state isn't a complete description |
| Lami and others, [2302.03075](https://arxiv.org/abs/2302.03075) | No entanglement seen doesn't mean gravity is classical |
| Bose and others [1707.06050](https://arxiv.org/abs/1707.06050), Marletto and Vedral [1707.06036](https://arxiv.org/abs/1707.06036) | They argue from seeing entanglement. A text search found no statement about a null result |
| Fabiano and others, [2603.26075](https://arxiv.org/abs/2603.26075) | Turns it round: noise below the threshold would show that gravity entangles |

So "what a null result would mean for relativity" is an open slot. That's the best thing about this idea.

## How likely is "that's obvious"?

These are judgements, not measurements.

- **The lemma: about nine in ten.** Specialists would call it a standard calculation.
- **The headline, for someone who hasn't seen our glow result: about one in two.** They know the noise floor and they know the boost argument. As far as we found, nobody has joined them.
- **The headline, for someone who has: about three in four.** It swaps one noise floor for another.
- **What isn't obvious:** showing that "can't entangle" gives the floor for pairs made from the vacuum, in a field, with drag allowed.

**The likelier complaint is "so what?"** A theory that can't entangle and isn't relativistic in its noise was already odd. The answer is that the average law is what we've tested, and the Snowmass paper asked.

## Who would act differently?

- **People building models that can't entangle,** perhaps five to ten groups. They'd have to give up a relativistic average law, linearity, or a dark vacuum.
- **People writing up entanglement tests.** They could say what a null result, plus relativity, would cost. **They wouldn't change the experiment.**
- **People who measure noise instead.** They'd get a reason to care about drag, which most bounds drop.

## Worth a paper? (5 is best)

| Version | Score | Why |
| --- | ---: | --- |
| The lemma alone | **1** | Known in substance |
| The headline alone, proved for a field and refereed | **3** | Answers part of a question that a community paper asked, for a bigger audience than the glow result. But it leans on known noise bounds, and it's lowest order only |
| Merged with the glow result | **3.5** | One theorem, two routes in: "gravity is a classical record" or "gravity can't entangle". A cleaner story, and it covers cold monitors and noise tied to the record |
| Either, without a proof of the field step | **1.5** | An idea with a known lemma |

**Advice: merge, don't split.** On its own it would look like a second slice of the same argument. It doesn't meet the project's bar.

**What would raise the score:** covering ordinary matter with spin as well as light, or a bound that needs "can't entangle" only up to a stated energy. **What would lower it:** a relativistic follow-up from Fabiano's group, which has all the parts, or from Miki, Li and Chen.

## Fixes the write-up needs

1. Call the lemma a special case. Credit Kafri and Taylor, Benatti and others, Angeli and Carlesso, and Mari and others.
2. Credit Di Bartolomeo and others for drag taming the heating.
3. Quote the Snowmass request, and say plainly that flat space and weak fields answer only part of it.
4. Never write "a null result would mean". Write "if gravity can't entangle, at any energy".
5. Keep "classical" and "can't entangle" apart.
6. Define "can't entangle" carefully. Swapping two systems outright creates no entanglement, yet isn't a classical operation (Lami and others; Matsumura). Say whether outside helper systems are allowed.

## What was searched

All on 27 December 2026.

- **INSPIRE.** Citing papers read by title, after a keyword filter: 1401.0946 (215), 1311.4558 (65), 1404.3214 (68), 2302.03075 (73), 2108.06320 (114), 2412.04839 (11), 2301.10261 (48), 2012.01441 (96), 2501.13030 (17), 2411.02287 (25), 1612.07735 (62), 2101.11629 (137), 1807.07015 (the newest 250 of 308), 2112.10798 (204), 2603.26075 (10), 2404.07723 (14), 2301.08378 (12), 2203.11846 (17), 2510.19714 (51), 2202.02789 (15), 2106.13305 (11), 2501.16253 (10), 2605.26215 (3) and 2504.05998 (8). About 30 title, author and full-text queries as well. The newest records were dated 23 December 2026.
- **arXiv.** 13 abstract searches, newest first.
- **Zenodo.** Eight searches, June to December 2026, by title. Descriptions read for six records. None has the claim. Two are neighbours: [24763416](https://zenodo.org/records/24763416) (when classical feedback can copy an entanglement test) and [21852746](https://zenodo.org/records/21852746) (bounds for non-entangling Newtonian dynamics). Neither description mentions relativity.
- **GitHub.** Eight repository searches. Nothing.
- **Web.** Nine searches, eight in the deeper mode.

**Gaps.** The title filter could hide a paper with an unhelpful title. INSPIRE's full-text search misses some papers. We didn't open Holevo's papers on entanglement-breaking channels, and read about them only through Mari and others. The swap-coupling threshold may well be in the older optomechanics or quantum optics literature under another name: we ran three web searches for it and found nothing. We didn't read theses, or talks and interviews by the experimental groups. We didn't open Miki and Yamamoto's earlier work on optomechanical entanglement, or Angeli's October 2026 thesis.
