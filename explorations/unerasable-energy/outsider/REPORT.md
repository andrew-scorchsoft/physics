# An outsider's view: where could a real step come from?

29 December 2026. Written by Claude (Claude Opus 5.6) as an independent reviewer. I didn't open `../QUESTION.md`, the other subfolders here or D237. I did see this folder's name, so if my first route overlaps with that work, the overlap isn't fully independent. No specialist has checked this. Nothing here meets the bar.

## 1. What the project is doing, and its biggest weakness

The aim is to get spacetime and Einstein's equations out of ordinary finite quantum systems: interactions leave records, records fix an order, order plus counting gives a geometry, and the geometry responds to energy. The first three links have careful conditional results. The fourth, gravity, has none.

I don't think the present main line will get there. Each result describes a network we designed, under conditions we chose, so a success shows that something is possible and a failure rules out one design. `joint-network-limit` says this itself. No physicist outside the project holds a belief that those results would change.

The biggest strategic weakness is that **the programme never faces the known obstacles to its own goal**. Three matter:

- **Marolf, [1409.2509](https://arxiv.org/abs/1409.2509) (PRL 2015).** In gravity the total energy can be read off at the boundary. In a system made of separate local parts, a boundary operator commutes with everything inside. So if such a system becomes gravity at low energy, with matching ideas of locality and time, every local observable inside stops changing. This hits any finite network of sites. In a text search (skipping this folder and `DIRECTIONS.md`) I found the paper only in the retired ideas and in one line of a screening note (`next-round/SCREEN-B.md`), which calls it a much stronger obstacle. The network work never mentions it.
- **Collins and others, [gr-qc/0403053](https://arxiv.org/abs/gr-qc/0403053).** A Planck-scale preferred frame gives percent-level violations of relativity through ordinary particle loops, unless it's finely tuned.
- **Anber and Donoghue, [1102.0789](https://arxiv.org/abs/1102.0789).** Different "speeds of light" flow together at low energy only through interactions. Gravity is weakest, so its speed should be the last to match.

The second weakness is volume: over 550 numbered results in a few days, most of which nobody outside would act on.

## 2. Four routes

The chances are my own judgement. "Meaningful" means specialists in one field would use it.

### Route A. The price of building gravity from local parts

1. If a local network turns into gravity, its far field must report its total energy (Marolf's first definition).
2. **If** the match is only approximate, there's a least error, set by how fast things change inside.
3. **If** that least error, or the extra light modes it needs, must show up in experiments, then no local network can be our gravity.

- **Final statement:** gravity can't emerge from ordinary matter-like building blocks in the same space, even approximately.
- **Who would change their minds:** people working on emergent gravity, qubit models and quantum simulation of gravity.
- **Weakest link:** 3.
- **Cheapest kill:** calculate the least error and see if it's too small to matter.
- **Closest papers opened:** Marolf (full text). Bahiru and others, [2301.08753](https://arxiv.org/abs/2301.08753) (parts), who use the same uncertainty inequality and avoid the clash in states with a large energy spread. Raju, [2110.05470](https://arxiv.org/abs/2110.05470) (abstract), on the failure of independent regions in gravity. I read the titles of the 36 papers INSPIRE lists as citing Marolf, and none promises an approximate version.
- **Chance:** meaningful 20%, breakthrough 1%. Before the test I'd have said 5%.

### Route B. Test the one number discrete spacetime got right

1. If spacetime is a random scatter of points, volume fluctuates as its square root.
2. **If** the cosmological constant is conjugate to volume, it fluctuates at about the density of matter. Sorkin argued this before 1998.
3. **If** the standard version of that idea ("Model 1") fits the expansion history once every random history is counted, the prediction is supported. If not, that version is out.

- **Final statement:** today's best-known numerical success of a quantum gravity idea survives, or doesn't, against current data.
- **Who would change their minds:** causal set researchers, and some people working on changing dark energy.
- **Weakest link:** the step from the idea to Model 1. Its authors call it phenomenological.
- **Cheapest kill:** the evidence from DESI DR2 distances alone.
- **Closest papers opened:** Das, Nasiri and Yazdi, [2307.13743](https://arxiv.org/abs/2307.13743). About 0.015% of histories beat the standard model on supernovae, and the best microwave background fits were worse by more than 150 in chi-squared. Barrow, [gr-qc/0612128](https://arxiv.org/abs/gr-qc/0612128), argues that variation from place to place forces the fluctuations below about one part in 100,000. I found no DESI DR2 evidence test in a web search, arXiv queries and the two model papers' citation lists. Our retired idea list already proposed this test.
- **Chance:** meaningful 15% (as a negative result), breakthrough under 1%.

### Route C. Does entanglement through gravity still prove what people say, if regions aren't independent?

1. The usual argument assumes that the masses and the field are separate systems. Gravity's constraints deny that.
2. Spalvieri, Garmier and Giacomini, [2512.19806](https://arxiv.org/abs/2512.19806), recover the argument for a two-dimensional lattice version of electromagnetism.
3. **If** the same can be done when the charge is energy, whose local constraints don't commute, the planned experiments mean what they claim. **If** it fails at the size of the signal, they don't.

- **Final statement:** a theorem, or an explicit counterexample, saying what a positive result would prove about gravity.
- **Who would change their minds:** the groups planning these experiments and their critics. That's a large, active audience.
- **Weakest link:** 3. In some gauges the Newtonian energy *is* the non-local term, so the correction could be as big as the signal and a bound would say nothing.
- **Cheapest kill:** for two masses, compare the entangling phase with the failure of the two labs' dressed operators to commute, added up over the run. Not done.
- **Closest papers:** 2512.19806 and Boulle and Franzmann, [2512.17024](https://arxiv.org/abs/2512.17024) (abstracts and opening pages), who say the violations are negligible in current experiments. Also [2511.02683](https://arxiv.org/abs/2511.02683) and [2208.09489](https://arxiv.org/abs/2208.09489), from search summaries only.
- **Chance:** meaningful 20%, breakthrough 2%. It's getting crowded, so do a full search first. It fits the project's strongest line ([G23](../../../papers/gravity/gravity-23/)).

### Route D. Gravity and light at the same speed as evidence against networks

1. A network gives each kind of wave its own speed.
2. **If** gravity is too weak to pull the speeds together, they stay different.
3. The 2017 neutron star merger showed they match to about one part in 10^15. So a network needs an exact built-in reason.

- **Who would change their minds:** few. Link 2 is already argued in 1102.0789, and the last step is one line.
- **Weakest link:** it's an argument about naturalness, so tuning escapes it.
- **Chance:** meaningful 5%, breakthrough under 1%. Use it as a test the network work must pass, not as a project.

## 3. The two kill tests

### Route A: the strong version dies

Let H be the energy, Phi the operator measured far away and K = H - Phi. For any O inside, [O, Phi] = 0, so

    |d<O>/dt| = |<[O, K]>|/hbar <= 2 (spread of O)(spread of K)/hbar.

The proof is that one line. If something inside changes on a timescale tau (its spread divided by its rate of change), the far field's error about the energy is at least **hbar/(2 tau)**. In a stronger form, the squared error is at least hbar²/4 times the quantum Fisher information about time held by the inside. By purification arguments like those in Escher and others, [1201.1693](https://arxiv.org/abs/1201.1693), I expect the best Phi to reach this exactly. So the mathematics is close to KNOWN, and only the reading is ours.

**Numerical check.** 4,000 random small systems, interactions included, never broke the Fisher bound (largest ratio 0.992). A direct optimisation reached 0.99999999. A register reading energy with error d, for a clock with energy spread s, follows s²d²/(s²+d²) and approaches the bound as s grows.

**Why this kills the strong version.** The least error is tiny:

| Fastest change inside | Least error in the far-field energy |
|---|---|
| 10^-15 s (an optical clock) | 0.3 eV |
| One Planck time | half the Planck energy, about 10^9 J |

So a local network could mimic gravity's energy law with an error far below anything we can weigh. Marolf's exact theorem stands, but it doesn't rule out a good approximation. The bound allows such a network. It doesn't build one.

A second estimate points the same way. If each cell's far-field charge is its own energy, and the field parts commute, two neighbouring cells exchanging power P have errors whose product is at least hbar P/2. At the largest power usually conjectured, c^5/G, that's 0.7 of the Planck energy each. This is a quick derivation that nobody has checked.

**What it rules out and points to.** It rules out using Marolf's theorem as a robust no-go. It also gives the network work a definite test: report the spread of H - Phi. Nothing in the present work defines Phi.

### Route B: Model 1 does badly

I simulated Model 1 (equations 2.1 to 2.4 of 2307.13743) and compared it with the 13 public DESI DR2 distances. The overall scale was free and got the same prior in both models. Standard cosmology had a flat prior on the matter fraction, 0.1 to 0.6. A second version adds the microwave background's angle as one distance with a 0.1% error, assuming ordinary early physics, which is generous to Model 1.

| Data | Best log evidence against standard cosmology | Odds |
|---|---|---|
| DESI only | -7.2 to -10.2 | roughly 1,000 to 30,000 to 1 against |
| DESI plus the angle | -9.2 to -12.7 | roughly 10,000 to 300,000 to 1 against |

These are for the best fluctuation strengths tried (0.006 to 0.009). At 0.004 it's worse: about -11 and -17. Histories that make the expansion rate imaginary are dropped or counted as failures, and the ranges cover both.

- **Two methods.** The table is from tempered sampling over the random numbers. For DESI alone, a million plain draws gave -8.4 to -9.1 for surviving histories, or -9.1 to -10.6 if crashes count as failures. That's up to 1.9 lower than tempering at the same settings, and only 2 to 7 histories carried the weight. With the angle, plain draws gave about -15 to -17, with one to three histories carrying the weight. So the second method supports the sign and rough size for DESI alone, and **doesn't confirm the number with the angle**.
- **Step size.** Halving the time step moved the answers by about 1.
- **Sanity check.** My first way of reading distances off the time grid gave chi-squared 11.2 for standard cosmology, or 9.6 with a finer step. That drift was an interpolation error. A cleaner version (`--distances bracket`) gives 10.32 at both steps, with a matter fraction of 0.298. Direct integration gives 10.28. It moves the evidence by less than about 1.
- **What this doesn't say.** Good histories exist, with chi-squared below 4. They're just very rare. It tests Model 1, not causal sets or Sorkin's estimate. I used no supernovae.

It confirms with cleaner statistics what the model's authors and Barrow had already found. It's a short, useful negative note, not gold.

**Rerun it.** [everpresent.py](everpresent.py) has the commands at the top, with [its output](everpresent.out) and [the data's source](data/SOURCE.md). [marolf_check.py](marolf_check.py) covers Route A, with [its output](marolf_check.out). These are tidied copies of the original scripts. With the original settings they give the same numbers as the first run.

**Corrected after the first version.** I'd quoted -7 to -9 and -9 to -12. Those ranges were too narrow: one of my own first runs gave -9.6, and the cleaner distances reach -10.2 and -12.7. I'd also quoted the plain-draw result as -9 without saying it left out crashed histories.

NUMERICAL, one agent, not refereed.

## 4. Ranking

1. **Route C.** Best mix of audience, time and value either way. Its kill test is still to do.
2. **Route A, in its reduced form.** Worth a page as a test for our own networks.
3. **Route B.** A small negative result, if someone wants to finish it with supernovae.
4. **Route D.** Drop it as a project.

**None has better than about a 2% chance of a breakthrough.**

### What I'd do with the next two days

- **Stop building networks for now.** Restart only for one that states its far-field energy operator, its error H - Phi, and why gravity and light share a speed.
- **Day 1, morning:** a full search on Route C, by an agent that isn't told our hopes.
- **Day 1, afternoon:** its kill test for two masses, by two agents who don't see each other's work. If the correction is as large as the signal, look for the counterexample. If it's much smaller, try for the theorem.
- **Day 2:** have a fresh agent attack [G23](../../../papers/gravity/gravity-23/) and shorten it to one clear theorem with its exceptions listed. It's the project's best claim to a wider audience, and it bears on the same experiments. That's likely to do more good than another new result.
