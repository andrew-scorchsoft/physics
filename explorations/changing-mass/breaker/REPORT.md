# Trying to break the two links

*29 December 2026. One AI breaker, not the author of [PROOF.md](../joining/PROOF.md). No specialist has checked this. **[MINE]** marks proofs and numbers I added. **Nobody has checked those.** Poisson (random) webs only.*

## Verdict

| Link | Ruling |
| --- | --- |
| **Main:** a definite Planck-density web would record where atoms are | **SURVIVES, NARROWER.** Its formula was wrong for order alone, and one of its sources doesn't support it. I replaced both with a calculation, and the conclusion holds: the points would have to be 10¹⁰ times coarser than Planck. But it's a known principle with a new number put in, and I found nobody who holds the view it attacks |
| **Supporting:** following gravity makes pairs from empty space | **SURVIVES, NARROWER, as a small lemma.** The floor for one pair is right. The infinite total is [D121](../../one-cause/README.md) again, and the step to "infinitely many particles" has a gap |

**Neither meets the project's bar.** The main link deserves one open question, below. The supporting link isn't worth logging.

### What survives, exactly

> **Main.** *Suppose each run has one definite web. Suppose the law is linear in matter's quantum state. And suppose that when a mass M is on arm i, the web is Poisson with density ρ in the weak Einstein field of a mass on arm i, with everything else the same. Take a clock line that passes closer than R to arm 1 and further than R from arm 2, for a time T ≫ R/c. Then the web's order alone cuts the coherence between the arms to about e^(−X) or less, with X = qρ(GM/c²)²R·cT, q ≈ 0.016 if the line passes 0.2R from arm 1. At one point per Planck volume, a rubidium atom held 0.54 m apart loses all but 5 × 10⁻¹⁷ of its coherence in the first 3 nanoseconds. To keep the 28% that was seen for a second, the points must be at least 1.7 × 10⁻²⁵ m apart, about 10¹⁰ Planck lengths.*
>
> *The same bound holds when webs are added up in amplitudes, if different webs count as orthogonal states and later steps never change the past web.*

> **Supporting.** *On one definite Poisson web in 4D, take a law whose average answer to small changes of volume is right to first order for a pair of particles of invariant mass √s ≥ 2m (scalar, conformal coupling). Then empty space makes that pair with at least the chance (1/ρ)∫\|r_f\|²dV. That's a rate of (m⁴/64πρ)√(1−4m²/s) per volume, time and d⁴P/(2π)⁴, as long as the total chance is small. No such law can be right for a pair and all its boosted copies.*

## Attack 1. Gauge: a real hit, now repaired

**The volume formula isn't a fact about the web.** PROVED, one line. For a point mass √−g − 1 is 2GM/r in the usual (isotropic) coordinates, 4GM/3r for the part PROOF used, and **0** in Schwarzschild's own coordinates. So X = (8π/9)ρG²M²dT could have been 2πρG²M²dT, or nothing. The coordinates have moved the information into the light cones. In 2D the formula is sound, because there the cones never change.

**The 4D source doesn't support it.** PROOF 1c rests on Roy, Sinha and Surya ([1212.0631](https://arxiv.org/abs/1212.0631)). I opened it. Their counts see only R and R₀₀, and they say so: "if both R₀₀(0) = 0 and R(0) = 0, Q1 = Q2 = Q3" (section 4). *Outside an atom both are zero.* So small intervals near an atom read nothing at first order. The run in `order_info.py` used a bump of volume, not an atom's field, so it doesn't help either.

**The repair [MINE].** Use one interval as big as the experiment, and the fraction f of its pairs of points that are related. That's order only. It has no units, and in flat space its average is 0.1 whatever the interval's size, so the ends needn't be marked accurately.

- **An atom outside the ball of radius R changes f by exactly nothing at first order. PROVED.** The first-order change is an average of Φ over spheres round the clock line. Φ obeys ∇²Φ = 0 inside, so each average is Φ at the centre. A constant Φ is only a change of units. ∎
- **An atom inside changes it.** Its first-order size is one integral ([order4d.py](order4d.py)):

| Distance from the clock line, in R | Shift of f, over GM/R | q in X |
| --- | --- | --- |
| 0.05 | −0.0815(21) | 0.022 |
| 0.2 | −0.0689(10) | 0.016 |
| 0.3 | −0.0524(12) | 0.009 |
| 0.5 | −0.0204(9) | 0.0014 |
| 0.7 | −0.0042(6) | 0.00006 |
| 1.1, 1.5, 3 | −0.0002(4), 0.0000(3), −0.0002(1) | 0, as proved |

- **Checks.** The same average without expanding agrees below GM/R = 0.01 ([finite_e.py](finite_e.py)). Real webs of about 700 to 900 points, with a strong mass, shift f by −0.00093(18) against −0.00096 predicted. The spread is 0.0066 against 0.0067 ([web_check.py](web_check.py), [one_sided.py](one_sided.py)).
- **From f to coherence.** Reading less of the web can only make the arms look more alike, so any statistic gives a true upper limit on coherence. Intervals one after another are independent. That gives X = Σ(shift/spread)²/8 if the spread is bell-shaped. **It isn't that far out.** With Chebyshev's inequality instead, which needs only the spread, one interval still leaves less than 4/(shift/spread) of the coherence.

| | One interval | Whole second |
| --- | --- | --- |
| Rubidium, 0.54 m, 1.04 s, Planck density | 3 ns long. f shifts by 9 × 10¹⁶ spreads, so coherence < 5 × 10⁻¹⁷ | X > 10¹⁰ by Chebyshev, 3 × 10⁴¹ if bell-shaped |
| Smallest spacing that keeps 28% | | 1.7 × 10⁻²⁵ m by Chebyshev, 3.7 × 10⁻²⁵ m if bell-shaped |

So the scaling M²dT holds. The coefficient is about 200 times below the old formula. The guess of 10⁻⁴ was cautious enough. **Nothing depends on the region near the atom:** the interval is half a metre across, and f is smooth in the atom's position. This is a floor, since it ignores tides, which shape the order too.

**A web with only the atom in it records nothing.** Moving the only mass there is gives the same geometry. The clock line has to be picked out by the laboratory's own matter on the web. That's an assumption, and it's a mild one.

## Attack 2. Is the web doing any work?

**Partly.** Sort it by what is definite:

| What's definite in each run | What happens |
| --- | --- |
| A smooth geometry that follows the mass, arm by arm | All coherence goes at once, web or no web. **KNOWN.** [Oppenheim and others](https://arxiv.org/abs/2203.01982), introduction: if the classical field "is in a distinct state for each quantum state in the superposition", it causes the system "to decohere instantly" |
| Only the web, and matter's place shows in its odds | The web's graininess is the one thing that could hide the mass. **This is where the link says something:** it hides far too little |
| A web that follows the mass's average place | No record. The law isn't linear, as in semiclassical gravity |
| A fixed web that ignores matter | No record |

So the link closes a loophole: "my classical spacetime is grainy, and that's the noise you need". That's its whole content. It doesn't replace the old arguments of Penrose or Diósi, which don't use a web.

**Does anyone hold the attacked view? I found nobody.**

- **Causal set physicists don't.** [Brightwell, Dowker, García, Henson and Sorkin](https://arxiv.org/abs/gr-qc/0202097) call classical growth models "primarily … a (practical and conceptual) stepping stone to the quantum theory of causets". [Rideout and Sorkin](https://arxiv.org/abs/gr-qc/9904062) say percolation "is not viable as a theory of quantum gravity", one reason being that it lacks "quantum interference". [Surya's review](https://arxiv.org/abs/1903.11544), section 6, takes the quantum measure as the route. Its section 5 puts matter on a *fixed* web. None says how a mass in two places shapes a web.
- **Nearest neighbours.** [Kastner](https://arxiv.org/abs/1411.2072) has real events added in a Poisson way, but only when quantum exchanges happen, so a quiet atom adds none. [Erlich](https://arxiv.org/abs/2504.03084) sprinkles "stochastic events" as a causal set, but in a hidden-variable theory with a semiclassical geometry. The link reaches neither as they stand.

**An assumption nobody has tested.** It needs a single atom to source Einstein's field. The smallest source whose pull has been measured is about 90 mg ([Westphal and others](https://arxiv.org/abs/2009.09546)), some 10²¹ times heavier. PROOF says it "doesn't lean on gravity at tiny distances". True, but it does lean on gravity from tiny masses.

## Attack 3. Is it false decoherence?

**No, if the web is a fact.** In ordinary quantum gravity the static field follows the mass and comes back together with it, so nothing permanent is kept. A web is different: points already laid down stay. The bound uses the whole web, past included. It holds for the complete experiment with its last beam splitter, because the map from the starting state to (matter, web) is linear and positive for each web. PROOF doesn't say this, and should.

**But the "way out" is narrower than the reports say [MINE, PROVED].** They offer "add webs up in amplitudes". That isn't enough.

> *Let matter and web be in a joint state, with different webs orthogonal. Let later steps, and the final reading, never change or mix past webs. Then the interference between arms 1 and 2 is at most Σ_ω√(p₁(ω)p₂(ω)), the same bound as before.*

*Proof.* Let P_ω pick out past web ω. Then ⟨Ψ₁|M|Ψ₂⟩ = Σ_ω⟨Ψ₁|P_ωMP_ω|Ψ₂⟩ for every reading M that respects past webs. Each term is at most √(p₁(ω)p₂(ω)). ∎

It's the usual rule for an environment that keeps a perfect record. **So quantum growth that only ever adds points has the same trouble as classical growth.** The real way out is for webs with different *pasts* to interfere. The published toy model has that: complex percolation has D(α,β) = A*(α)A(β), with a one-dimensional space of histories ([Dowker, Johnston and Surya](https://arxiv.org/abs/1007.2725), section 4), so different webs aren't orthogonal. It has no matter in it.

**Two more ways out that weren't listed:** hidden variables steer the web, or the web's law depends on what happens later.

## Attack 4. Assumed, or already known?

**The conclusion isn't assumed, but the principle is known and so is the squeeze.** Oppenheim and others have the trade-off between a record's noise and lost coherence for any classical gravity, and they squeeze it between interferometers and balances. A web is that trade-off with the noise fixed at 1/ρ. Their statement that "discrete theories of classical gravity are not ruled out" isn't in conflict: there "discrete" means jumps where the matter is.

**What isn't in print, as far as I found:** the noise set by a web's density, the order-only number, and the point about adding webs up in amplitudes. I searched on 29 December 2026: eleven arXiv queries (causal set or discrete spacetime with decoherence, superposition, interferometer, classical gravity and so on), five INSPIRE queries (two of them ignored my filter, so count three), one Zenodo query and five web searches. I opened 21 papers and searched their text, but read only the relevant parts. INSPIRE has one paper with both "causal set" and "decoherence-diffusion" in it ([2407.13820](https://arxiv.org/abs/2407.13820)). It mentions causal sets only as a motive for Sorkin's fluctuating Λ. **This was quick, not a full search.** An expert in classical gravity could write the main link down in an afternoon.

**In this repo:** no earlier folder has it. Points-glow, one-cause, blurry-network, branch-tax and record-survival are about other things. Gravity 23 has the trade-off (Lemma 4) but never mentions webs.

## Attack 5. Numbers

- **The experiment.** The 54 cm and the 28% are in the abstract of Kovachy and others (Nature 528, 530), which I saw only through search results. The 1.04 s comes from [1604.07810](https://arxiv.org/abs/1604.07810), which also says the lost contrast agrees with the atoms lost, so real decoherence is less still. The paper itself is behind a paywall, so **these figures aren't checked at source**.
- **The dispute** ([1607.01454](https://arxiv.org/abs/1607.01454), [reply](https://arxiv.org/abs/1607.03485)) can be avoided. [Asenbaum and others](https://arxiv.org/abs/1610.03832) held packets 16 cm apart, T = 0.9 s, and read a repeatable phase of 1 rad from a lead mass. Any clear fringe there (I took 28% again, since I didn't find their contrast) needs a spacing of at least 1.2 × 10⁻²⁵ m by Chebyshev.
- **LISA Pathfinder.** The report's "2 fm s⁻²" from memory is fine. The abstract of *Beyond the Required LISA Free-Fall Performance* (2018, read on INSPIRE) has 1.74(1) fm s⁻² per √Hz above 2 mHz. I didn't recheck the 10⁻¹⁶ m that follows from it. It assumes that matter answers to the web's noise at every scale, so leave it as a rough ESTIMATE.
- **"By about 70 powers of ten"** uses the coordinate-dependent ψ, so it's only a scale. Drop it, or call it one.

## The supporting link

- **The derivation is right for one pair.** I redid it. The first-order part of a bounded c(ω) gives E|c|² ≥ (1/ρ)∫|r_f|²dV. With δH = ¼m²ψφ², and two-particle phase space (1/8π)√(1−4m²/s), the rate is m⁴/16ρ × 2 × (1/8π)√(…) = (m⁴/64πρ)√(1−4m²/s). ✓
- **2b has a gap.** p_f is the chance of ending in exactly the state f, so all the p_f together are at most 1. An endless sum of floors doesn't show "infinitely many particles". It shows that *no law meets assumption (iii) for all boosted copies at once*. A particle count needs number operators, as in Gravity 23's Lemma 1. There the bound is on E[n_h(1+n_g)] on each web, which isn't the average number.
- **The total diverges for the known reason.** Same floor, endless boosts. That's D121.
- **What it adds** is modest: a mass that jitters like a random web makes pairs, and an average answer that's right forces the jitter. It also needs gravity to hold for ripples at frequencies above 2m, far beyond any test. "Quiet wave, noisy vacuum" is a fair remark, not a second reason to believe the main link: both rest on the same assumption that the web is a fact.

## Scores (1 to 5)

| | Surprise | Evidence | Unpublished, as far as I found | Use |
| --- | --- | --- | --- | --- |
| Main link, repaired | 2 | 4, given its assumptions | 3. Principle KNOWN, number and web version not found | 2 |
| "Adding webs in amplitudes isn't enough" [MINE] | 2 | 4. One line, unrefereed | 2. Standard decoherence, not found said of webs | 3, for whoever writes quantum growth rules with matter |
| Supporting link | 1 | 3. One pair right, total not | 2 | 1 |

## What to do

1. **Correct REPORT and PROOF**: X's coefficient, the use of Roy, Sinha and Surya, "Ways out" 1 and 5, and 2b. Don't call the supporting link support.
2. **Log one question** in `registry/directions.toml`. Suggested wording: *"Which quantum rule for growing a causal set lets one mass be in two places? A rule that only adds points, and treats different webs as orthogonal, destroys the superposition within nanoseconds. So webs with different pasts must interfere. Can that be done with matter present, and still give Einstein's field?"* It gives a pass or fail test for any proposed rule.
3. **No paper.** At most a short remark, after a full search and a fresh referee for the parts marked [MINE].

## What would change my mind

- **Up:** a published model in which a definite random web carries gravity from quantum matter.
- **Down:** a paper with this number in it, or an error in the first-order shift of f.

## What this leaves open

- The question in step 2 above.
- How much better than f could one do? I used one number per interval. The best order-only record may be sharper by a lot.

## Files

[order4d.py](order4d.py), [finite_e.py](finite_e.py), [web_check.py](web_check.py) and [one_sided.py](one_sided.py), each with a `.txt` output.
