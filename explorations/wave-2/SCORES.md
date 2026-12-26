# Scores for the wave 2 ideas

Scored on 26 December 2026 by an AI agent that wrote none of these ideas and did none of the wave 2 work. No specialist has read this. The registry hasn't been changed.

## The short version

- **Two of the 12 ideas are false as worded.** One is the expanding-half question from T05-106, which its referee answered. The other is the energy-books idea from T05-08, which I can break with a short example.
- **A third looks nearly settled.** Noisy scalar gravity and light bending, from break-t05-34, seems to follow from a one-paragraph argument, at least for bell-curve noise.
- **One idea stands out: gravity whose noise depends on matter (T05-107, second proposal).** It needs changing first. It misses a 2017 theorem about collapse models that bears directly on it.
- **T05-48:** the challenge is fair, but the idea is now settled, so it's capped at 40.
- **Nothing here meets the project's bar, and nothing in wave 2 has either.** I give each of my five picks about a 1 in 20 chance, or less, of changing what physicists think.

My own arguments below are marked "my argument". **Nobody has refereed them.**

## The scores

Order: payoff, chance, kill test, checkable, novelty, importance, value if it fails, building block. The total follows [the rubric](../thousand-directions/RUBRIC.md).

| # | From | Idea | Scores | Total | Kind |
| --- | --- | --- | --- | ---: | --- |
| 1 | T05-107, second | Can noise that depends on matter drag frames? | 3 4 4 4 3 3 4 3 | 71 | Quick win |
| 2 | break-t05-34 | Can a noisy scalar gravity bend light? | 2 5 4 5 3 2 3 2 | 69 | Quick win |
| 3 | Data matches, first line | Cluster redshifts and the Sloan fault | 1 4 4 3 3 3 3 2 | 59 | Quick win |
| 4 | T02-103, second | Does good high-energy behaviour finish the job? | 2 3 4 3 3 3 3 2 | 59 | Core bet, by default |
| 5 | T05-48 | How quiet can a non-quantum mediator be? | 3 2 3 3 3 4 3 3 | 58 | Core bet, by default |
| 6 | T02-103, first | What exactly does three quarters fix? | 2 3 4 3 3 2 3 2 | 57 | Core bet, by default |
| 7 | T02-102 | Can crossing hide a divergence at zero deflection? | 2 2 3 4 3 3 4 3 | 55 | Core bet, by default |
| 8 | T17-101 | SL(n,C), three families and the right spins | 3 2 3 4 3 2 3 2 | 55 | Core bet, by default |
| 9 | T18-103 | How often do printed Higgs points have no floor? | 1 3 3 4 3 2 3 2 | 51 | Core bet, by default |
| 10 | T05-107, first | Does a wild relativistic tensor field exist? | 1 2 3 4 3 2 4 2 | 48 | Core bet, by default |
| 11 | T05-08 | Exact energy books | 2 5 5 5 1 3 3 3 | **40** (72 uncapped) | Settled: false |
| 12 | T05-106 | The expanding half of de Sitter space | 2 5 4 4 1 2 4 3 | **40** (65 uncapped) | Settled: false |

"Core bet, by default" is the rubric's own label for ideas that fit no other kind. It isn't praise. Gaps under about 8 points mean nothing.

## Idea by idea

### 1. Can noise that depends on the matter let a local, relativistic classical gravity drag frames? (71)

**It's the right question, but it's asked about the wrong kind of matter.** The proposal uses prescribed classical matter. Real matter is a quantum field, and that changes the answer.

*What the search found.*

- [Myrvold, 1709.03219](https://arxiv.org/abs/1709.03219), opened. If the vacuum stays quiet, causes stay inside light cones and all fields are ordinary ones, a memoryless evolution can't be random at all. So it can't leave a record. The reason is the Reeh-Schlieder theorem: something local that does nothing to the vacuum does nothing to anything.
- [2610.10980](https://arxiv.org/abs/2610.10980), introduction and abstract. It says relativistic collapse models seem to be a necessary ingredient of this approach to classical gravity. It keeps the vacuum quiet, but its map isn't positive on every ordinary state.
- [2512.19346](https://arxiv.org/abs/2512.19346), abstract. It claims a covariant equation with memory that avoids heating the vacuum, using a physical clock field.
- [2608.26474](https://arxiv.org/abs/2608.26474), its section on Myrvold's theorem. It argues the theorem needs flat space and evolution that doesn't depend on the state.
- [Tilloy, 1709.03809](https://arxiv.org/abs/1709.03809), search summary only. Newtonian gravity made by collapse flashes. We found no relativistic gravity version, and no paper that applies Myrvold's theorem to classical gravity.

*What I think happens to the claim (my argument).*

- **With noise that is always on, as in the "first step", the second half is true.** In empty space the record's noise is Lorentz invariant. Any linear average of it with finite noise then has no spin-2 part at spacelike momentum, by the step already used in wave 1.
- **With flashes that only happen where there is matter, the second half looks false.** Give each flash a velocity label v, let it make a field in proportion to `v_m v_n` plus a multiple of the flat metric, and set the flash rate by the local density. For dust, the average source can be made exactly the right one, frame dragging included. In empty space there is no noise at all.
- **But real matter is a quantum field, and Myrvold's theorem forbids a silent vacuum for memoryless theories.** So the escape exists on paper and may vanish for real matter. That is the question worth asking.

| Criterion | Score | Why |
| --- | ---: | --- |
| Payoff | 3 | A firm limit on relativistic classical gravity as worded. The quantum-field version could earn a 4 |
| Chance | 4 | Both halves can be settled with short sums |
| Kill test | 4 | The proposal names a failing result for each half |
| Checkable | 4 | Short proofs and an explicit example |
| Novelty | 3 | No gravity version found, but Myrvold has the key step and the proposal doesn't cite it |
| Importance | 3 | Matters to people working on classical gravity and collapse |
| If it fails | 4 | A working example would be news in itself |
| Building block | 3 | T05-105 and T05-109 would use it |

**Reword it before anyone starts.** See pick 1 below. It overlaps T05-109 (noise that lives only inside matter), so do them together.

### 2. Can a noisy, relativistic scalar gravity still bend light? (69)

**Probably not, and the proof looks short.** Payoff is low, because no published theory hides here.

*My argument, for bell-curve noise.* Finite decoherence keeps the source's push on the noise finite. So the first-order average response is linear in the source, however non-linear the metric is. It must also be Lorentz covariant, and it starts from a single scalar. The Weyl tensor is the part of curvature that bends light. You can't build one from a scalar source and a single momentum. So the average bending at first order in the mass is zero.

*What it leaves open.* "First order in the mass" means the mass's signal is weaker than the noise. For the Sun it could be far stronger, and there a non-linear metric might still bend light. So this wouldn't make light bending a clean test again, whatever the "why" line says. Other kinds of noise need a separate step.

*Search.* The proposal's closest papers are fair. One more search on noisy scalar gravity and light bending found nothing closer.

| Criterion | Score | Why |
| --- | ---: | --- |
| Payoff | 2 | Closes a corner that no published theory uses |
| Chance | 5 | A short argument already covers the main case |
| Kill test | 4 | An explicit metric would end it, though "first order" leaves room |
| Checkable | 5 | A short proof |
| Novelty | 3 | No earlier example found in one short search. The tools are standard |
| Importance | 2 | A few specialists |
| If it fails | 3 | A working example would be useful |
| Building block | 2 | One or two directions |

### 3. How much of the gravitational redshift in clusters is a software fault? (59)

**Worth doing as a service to others. It isn't a step towards unification.**

*Search.*

- [Sadeh and others, 1410.5262](https://arxiv.org/abs/1410.5262), opened: -11 km/s, with errors of +7 and -5. It already sees a shift of "a few km/s" between data releases and suggests template fitting as a cause.
- [2206.05313](https://arxiv.org/abs/2206.05313), opened: -11.4 ± 3.3 km/s from Sloan release 16. It uses the average position and redshift of members as the centre, not the central galaxy, so the fault should matter less there. **The proposal misses this paper.**
- [2505.01710](https://arxiv.org/abs/2505.01710), opened: template spectra alone cause a Sloan offset of about 37 km/s against another instrument.
- [2603.25339](https://arxiv.org/abs/2603.25339), opened: puts redshift errors into mock surveys as random scatter.

We found no correction by stellar age. The repo's own [DESI test](../data-anomalies/matches/old-sloan-redshifts/RESULT.md) found a smaller effect than predicted, 11 rather than 15 km/s, so the 5 km/s target is less safe than it was.

| Criterion | Score | Why |
| --- | ---: | --- |
| Payoff | 1 | Tidies one test of gravity. Says nothing about quantum gravity |
| Chance | 4 | Public data and a correction in hand |
| Kill test | 4 | Under 2 km/s ends it |
| Checkable | 3 | Reproducible, but depends on data choices |
| Novelty | 3 | Template trouble is known. This version wasn't found |
| Importance | 3 | Cluster tests of gravity use these numbers |
| If it fails | 3 | Clears a published measurement of doubt |
| Building block | 2 | One or two directions |

### 4. Does good high-energy behaviour finish the job for twelve supercharges? (59)

**The referee changed the ground under it.** The extra freedom at Tr D^12 F^4 was found only without reflection symmetry. With reflection, the same type of terms leaves nothing free, though the full problem is undecided. Ordinary gluon amplitudes have that symmetry. So the first job is to redo that order with reflection and every type of term. If nothing is free, this question may answer itself.

*Search.* [2609.29919](https://arxiv.org/abs/2609.29919) and [2610.02124](https://arxiv.org/abs/2610.02124), text-searched. Both use sixteen supercharges. The second says its method "motivates a search for analogous projections in theories with less supersymmetry", so others may be on it. No twelve-supercharge version found.

| Criterion | Score | Why |
| --- | ---: | --- |
| Payoff | 2 | String uniqueness for open strings without gravity. Sixteen is already done |
| Chance | 3 | The programme is small, but the input needs redoing |
| Kill test | 4 | A named function would end it |
| Checkable | 3 | Computer algebra and optimisation |
| Novelty | 3 | An obvious next step that others have flagged |
| Importance | 3 | One active field |
| If it fails | 3 | A rival to the string's formula would be interesting |
| Building block | 2 | T02-104 and T02-105 |

### 5. How quiet can a mediator be if it isn't quantum? (58)

**It aims at the right thing: a version of T05-48 that an experiment could use.** But "no approximate qubit" isn't defined, so a counterexample could be argued away. Define it first.

*Search.* [2603.26075](https://arxiv.org/abs/2603.26075) and [2605.26215](https://arxiv.org/abs/2605.26215) bound noise for gravity that doesn't entangle. [2611.37379](https://arxiv.org/abs/2611.37379), opened, says a quantitative bound for imperfect operation is still needed in its own problem. We found no noise bound for mediators of arbitrary shape. The referee's warning also stands: a finite mediator, tested by local measurements, may be nothing like gravity.

| Criterion | Score | Why |
| --- | ---: | --- |
| Payoff | 3 | A number for a wide class, but a finite one |
| Chance | 2 | Needs a stable version of an algebraic proof. No clear route |
| Kill test | 3 | The key phrase can be adjusted |
| Checkable | 3 | A proof if it works, otherwise optimisation |
| Novelty | 3 | No example found in two searches |
| Importance | 4 | Would tell experimenters what a null result rules out |
| If it fails | 3 | A quiet non-quantum mediator would be a useful toy |
| Building block | 3 | T05-47 and the noise-floor ideas |

### 6. What exactly does three quarters of the supersymmetry fix? (57)

**True or not, it describes amplitudes without reflection symmetry.** The spark was the term (stu)^2, which disappears in the referee's restricted test once reflection is imposed. The claim must say which case it means. No all-order version was found.

| Criterion | Score | Why |
| --- | ---: | --- |
| Payoff | 2 | A detail of string uniqueness |
| Chance | 3 | One more order would test it. All orders needs a proof |
| Kill test | 4 | A clear count at Tr D^14 F^4 |
| Checkable | 3 | Heavy computer algebra, though exact |
| Novelty | 3 | Not found, but close to active work |
| Importance | 2 | Weaker once reflection matters |
| If it fails | 3 | A corrected count |
| Building block | 2 | One or two directions |

### 7. Can crossing symmetry hide a divergence at zero deflection? (55)

**A technical point.** The referee found that the smeared version of the eleven-dimensional result already stands without this. So it wouldn't "remove the last technical condition". It would tidy an alternative route.

*Search.* [2506.03862](https://arxiv.org/abs/2506.03862), search summary only, avoids the forward limit with a different dispersion relation. That makes the question less pressing. No proof of the claim found.

| Criterion | Score | Why |
| --- | ---: | --- |
| Payoff | 2 | Firms up existing limits and gives no new ones |
| Chance | 2 | An infinite chain of conditions. Neither a proof nor a counterexample is in sight |
| Kill test | 3 | A counterexample is clear in principle, but a finite search can't find an infinite chain |
| Checkable | 4 | A proof or an explicit spectrum |
| Novelty | 3 | Widely assumed. No proof found |
| Importance | 3 | Matters to one field |
| If it fails | 4 | A counterexample would worry people who use forward limits |
| Building block | 3 | T01 and T02 |

### 8. Can SL(n,C) hold three families if every multiplet has the right kind of spin? (55)

**The plan has a hole.** The referee broke the claim "whole-number-spin gauge bosons mean no families" with SL(32,C), which holds 28. This proposal lets multiplets of even rank in, but its first step only checks odd rank. It must do both, or say that fermion multiplets have half-integer spin.

*Search.* The live programme is [2511.19210](https://arxiv.org/abs/2511.19210), also in Physical Review D this year. It already moves to composite quarks to avoid wrong spins. So a no-go for elementary ones would mostly confirm that choice.

| Criterion | Score | Why |
| --- | ---: | --- |
| Payoff | 3 | Would rule out one type of gravity-plus-forces theory |
| Chance | 2 | Unlimited n and choices of V, up to rank five |
| Kill test | 3 | One example ends it, but "rank five" can always become "rank six" |
| Checkable | 4 | Exact branching |
| Novelty | 3 | No earlier search of this kind found |
| Importance | 2 | A small community |
| If it fails | 3 | A three-family example |
| Building block | 2 | T08 and T17 |

### 9. How often do printed Higgs benchmarks have no energy floor? (51)

**Useful housekeeping, below the bar.** It counts slips. It doesn't limit theories. Two parts of the claim need separate verdicts: with only 5 failures, "4 in 5" rests on 5 papers. We found no survey of this kind.

| Criterion | Score | Why |
| --- | ---: | --- |
| Payoff | 1 | Says nothing about how forces fit together |
| Chance | 3 | Reading 100 papers' conventions correctly is the hard part |
| Kill test | 3 | A clear count, but it depends on the selection rule |
| Checkable | 4 | Each failure has a one-line exact check |
| Novelty | 3 | No survey found in one search |
| Importance | 2 | Model builders only |
| If it fails | 3 | Reassuring |
| Building block | 2 | T07 and T18 |

### 10. Does a wild relativistic tensor field exist at all? (48)

**A nice maths question that wouldn't change physics.** Noise with no finite average, linked across all of space and time, isn't a theory anyone proposes. Searches found related work on heavy-tailed fields on free groups, such as [1608.03887](https://arxiv.org/abs/1608.03887) (search summary only), and nothing on the Lorentz group.

| Criterion | Score | Why |
| --- | ---: | --- |
| Payoff | 1 | Closes a corner no theory lives in |
| Chance | 2 | Open mathematics with no clear first lemma |
| Kill test | 3 | An explicit field ends it, but failing to find one proves nothing |
| Checkable | 4 | A proof or a construction |
| Novelty | 3 | Not found, briefly searched |
| Importance | 2 | A few mathematicians |
| If it fails | 4 | The field itself would be surprising |
| Building block | 2 | One or two directions |

### 11. If a classical field keeps exact energy books, can matter move it? (capped at 40)

**FALSE as worded, by my argument.** The first half is right and takes two lines. The conclusion, "matter can't change the field", doesn't follow.

*Counterexample.* Give the classical field a position z and a momentum. Let it move as if the particle sat in energy level n, pushed by the slope of that level's energy, while the particle stays in level n of the changed potential. Each branch swaps level n at the old field for level n at the new field. That is completely positive, keeps the total energy distribution exactly, and the field moves. In a tilted double well the lowest two levels sit in opposite wells, so the field is pushed one way or the other depending on where the particle is. That is the proposal's own kill condition. A quick numerical check gave opposite pushes, with energy steady to under one part in a million.

*What survives (my argument).* If a jump operator K obeys `K H(z) = H(z') K`, then K†K commutes with H(z). So an exactly energy-conserving classical field can learn only constants of the matter's motion, never where something is at a given moment. That is a better claim. It needs its own entry and another scorer.

*Search.* [2311.08971](https://arxiv.org/abs/2311.08971), opened. Its Theorem 1 says a conserved total stops the classical side changing the quantum one, assuming the total is a simple sum. [2504.10587](https://arxiv.org/abs/2504.10587), abstract, has thermal hybrid dynamics with the same energy-level picture. Chemists' "surface hopping" is the same idea.

| Criterion | Score | Why |
| --- | ---: | --- |
| Payoff | 2 | The false half carried the payoff |
| Chance | 5 | Settled |
| Kill test | 5 | It fired |
| Checkable | 5 | A few lines |
| Novelty | 1 | Settled gate |
| Importance | 3 | Conservation laws matter widely |
| If it fails | 3 | The surviving statement is useful |
| Building block | 3 | T11 and T16 |

### 12. If the universe had a beginning, could a classical metric feel spin? (capped at 40)

**The referee settled this: the claim is FALSE.** The [T05-106 report](t05-106/REFEREE.md) gives a causal, spin-2 response on the expanding half, with finite decoherence that shares the symmetry. It isn't suppressed at short distances for brief sources. So the proposal's line that any response is "limited to detail near the horizon scale" is wrong too. My one search found no earlier work on it. Nobody has checked the example. I rechecked only its causality step, by hand, and it holds.

**What's still open** is whether the *response* can share the symmetry as well as the decoherence. That is a narrower question. If someone wants it, write it as a new idea.

| Criterion | Score | Why |
| --- | ---: | --- |
| Payoff | 2 | Our universe isn't de Sitter space, and the no-go now has a gap where it matters |
| Chance | 5 | Answered |
| Kill test | 4 | An explicit response, which now exists |
| Checkable | 4 | An explicit formula |
| Novelty | 1 | Settled gate |
| Importance | 2 | Specialists only |
| If it fails | 4 | It shows the whole-space theorem doesn't carry over |
| Building block | 3 | T03 and T14 |

If a second reader breaks the example, lift the cap and score it again.

## The T05-48 challenge

**The reasons are right. The scores need two changes, and it must be marked settled.**

| | Scores | Total |
| --- | --- | ---: |
| Now in the registry | 4 2 3 4 3 4 3 2 | 63 |
| The author's challenge | 3 4 4 4 3 3 3 3 | 70 |
| My ruling | 3 5 4 4 3 3 3 3 | 74, **capped at 40** |

- **Payoff 3 is fair.** The proof needs a finite, exactly reversible mediator that local measurements can pin down. Gravity may be none of these.
- **Chance goes to 5.** There's a written proof, and one AI referee read it line by line.
- **Set `settled = true`.** The second sentence, "no non-quantum alternative theory of the mediator exists", is false. A non-quantum passenger or an odd ball with d of 5 or more shows it. The first is KNOWN from Han's work. The first sentence is proved in finite dimension. Without the settled mark, a finished idea would jump up the list.
- **Keep the referee's warning in the text.** Entanglement can appear without a signal if the mediator starts out entangled inside itself.

## What I'd put first

The aim is a step towards settling whether gravity must be quantum, or towards unification. I left out what other sessions hold: T05-113, T19-106, T11-105, and the all-caps and D11 and D12 work.

**The experiment that matters most isn't ours to do.** It's to measure two heavy, quiet masses and either see gravity entangle them or push the force noise below the floor that any non-entangling gravity must have ([2603.26075](https://arxiv.org/abs/2603.26075)). What we can do is make the result mean more, whichever way it goes.

"Answer" is my guess at the chance of a clear yes or no. "Bar" is the chance that the answer changes what physicists think.

| Pick | From | Answer | Bar |
| --- | --- | ---: | ---: |
| 1. Can classical gravity live with quantum fields and a quiet vacuum? | T05-107 second proposal, reworded, with T05-109 | 30% | 5% |
| 2. Gravity can't be half quantum, even with noise | T05-31, reworded | 25% | 5% |
| 3. Classical gravity and black hole thermodynamics can't share a universe | T05-61 with T05-13 | 40% | 4% |
| 4. How quiet can a mediator be if it isn't quantum? | T05-48 proposal | 20% | 4% |
| 5. Does tachyon-free graviton scattering hide supersymmetry? | T02-19 | 10% | 3% |

### 1. Can classical gravity live with quantum fields and a quiet vacuum?

- **The theorem.** Suppose matter is an ordinary quantum field, heating is finite and local, all inertial observers agree, and causes stay inside light cones. Then no classical record, with memory or without, depends on the matter. So gravity can't be classical unless it uses a field that breaks the usual energy rules, as some collapse models do.
- **Why it's first.** Our no-gos for relativistic classical gravity all assume decoherence depends only on the difference between two histories. This drops that assumption and uses only the vacuum.
- **First step.** Take Myrvold's proof. Replace "memoryless" with "each outcome's operator commutes with everything far enough away", and see where it breaks.
- **What kills it.** The Bedingham and Pearle collapse models keep a quiet vacuum by using a "pointer" field. Try to source a linear metric from that field. If it drags frames with finite noise, relativistic classical gravity exists, at least in the linear theory. That would be the bigger result, so try it first.
- **Main risk.** The memoryless half is close to a corollary of Myrvold, so it may be judged known.

### 2. Gravity can't be half quantum, even with noise

- **The theorem.** If matter can emit and absorb single gravitons, and the theory is relativistic, then Newton's force between slow masses entangles them, unless extra noise is above a stated size.
- **Why.** [Carney, 2108.06320](https://arxiv.org/abs/2108.06320), opened, shows the reverse: with unitarity, Newtonian entanglement needs massless particles. He flags unitarity as the weak point. This way round, a null result on a bench would count against gravitons too. [2601.03214](https://arxiv.org/abs/2601.03214), abstract, disputes the thought experiment usually used, so a clean theorem has room.
- **Reword it first.** T05-31 splits the field into waves and a Newtonian part, and other observers split it differently. A quantum free field plus a classical *sourced* field may dodge the claim as written. Coupling the waves to matter should close that gap.
- **What kills it.** A relativistic, completely positive model where matter exchanges single gravitons but the static force stays classical, with noise as low as you like.

### 3. Classical gravity and black hole thermodynamics can't share a universe

- **The calculation.** A classical field that carries a force must be noisy. A field in thermal balance at temperature T has only so much noise for its friction. Together they demand a least friction, a lag of about `hbar w / 2kT` at frequency w. Put in the Hawking temperature and compare with binary pulsars.
- **A rough, unchecked sum.** For a hole of three Suns, the lag would shrink the Hulse-Taylor pulsar's orbit about 10^8 times faster than the room its timing leaves. I set the factors of order one to one.
- **Why it matters.** It would show that a classical spacetime can't be in balance with Hawking radiation. [2504.10587](https://arxiv.org/abs/2504.10587) shows that hybrid theories *can* have a proper second law, so this isn't obvious.
- **What kills it.** A classical-field model in balance at the Hawking temperature whose friction acts near the hole and not on distant orbits. Defenders can also say that nothing needs to be in balance. That is why the bar column is low.

### 4. How quiet can a mediator be if it isn't quantum?

- **The theorem.** A lower limit on noise for every non-quantum go-between, whatever its shape, given the force it carries.
- **Why.** Today's noise limits cover classical fields. This would let one experiment rule out stranger options too.
- **First step.** Define "no approximate qubit" with a number. Then find the quietest d = 5 ball with two clashing couplings.
- **What kills it.** A family of such mediators whose noise goes to zero while the signal stays.

### 5. Does tachyon-free graviton scattering hide supersymmetry?

- **The theorem.** Tree-level graviton scattering that is very soft at high energy and has no tachyon must obey supersymmetry's relations, even if the theory isn't supersymmetric.
- **Why.** It would tie quantum gravity at high energy to supersymmetry, and it's the one real unification pick here.
- **First step.** Write every allowed graviton structure times gamma functions, and test signs at the first massive level.
- **What kills it.** One tachyon-free example that breaks the relations and has positive couplings up to level 5.
- **Honest view.** The space of formulas is huge, and the first test may only exclude the easy ones. One search found close work on supergravity ([2406.12959](https://arxiv.org/abs/2406.12959), search summary only) and no such claim.

**If only one gets done, do pick 1, starting with the pointer-field example.** It could go either way, and both answers are worth having.

These are choices about what to work on, not new scores. T05-31, T05-61, T05-13 and T02-19 need a proper literature search before anyone claims them. Picks 1 and 2 change the wording, so another agent should score the new versions.

## Searches

All on 26 December 2026: 25 web searches, plus papers opened from arXiv. No GitHub search, and no walk through citation lists. "Opened" means I read or searched the parts named, not every page. A search that finds nothing proves nothing.

## Scores as JSON

```json
[
{"from":"t05-107","line":2,"territory":"T05","scores":[3,4,4,4,3,3,4,3],"total":71,"settled":false},
{"from":"break-t05-34","line":1,"territory":"T05","scores":[2,5,4,5,3,2,3,2],"total":69,"settled":false},
{"from":"data-anomalies/matches","line":1,"territory":"T13","scores":[1,4,4,3,3,3,3,2],"total":59,"settled":false},
{"from":"t02-103","line":2,"territory":"T02","scores":[2,3,4,3,3,3,3,2],"total":59,"settled":false},
{"from":"t05-48","line":1,"territory":"T05","scores":[3,2,3,3,3,4,3,3],"total":58,"settled":false},
{"from":"t02-103","line":1,"territory":"T02","scores":[2,3,4,3,3,2,3,2],"total":57,"settled":false},
{"from":"t02-102","line":1,"territory":"T02","scores":[2,2,3,4,3,3,4,3],"total":55,"settled":false},
{"from":"t17-101","line":1,"territory":"T17","scores":[3,2,3,4,3,2,3,2],"total":55,"settled":false},
{"from":"t18-103","line":1,"territory":"T18","scores":[1,3,3,4,3,2,3,2],"total":51,"settled":false},
{"from":"t05-107","line":1,"territory":"T05","scores":[1,2,3,4,3,2,4,2],"total":48,"settled":false},
{"from":"t05-08","line":1,"territory":"T05","scores":[2,5,5,5,1,3,3,3],"total":40,"settled":true},
{"from":"t05-106","line":1,"territory":"T05","scores":[2,5,4,4,1,2,4,3],"total":40,"settled":true},
{"rescore":"T05-48","scores":[3,5,4,4,3,3,3,3],"total":40,"settled":true}
]
```
