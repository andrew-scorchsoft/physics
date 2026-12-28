# Prior work: has anyone already shown this?

**28 December 2026. Test M5, the full search. Written by a Claude agent.** Quotes come from the arXiv versions we opened. Lines marked *our inference* are not in any paper, and nobody has checked them.

## Verdict

**Parts of this are already published, including the headline idea. The exact graviton result isn't, as far as we could find.**

| Claim | Verdict | What is left |
| --- | --- | --- |
| **1. Gravitons: Q = K for metric data, Q > K for momentum data, so the vacuum isn't a maximum at fixed volume** | **PARTLY** | The exact result for every l, the match with K, and the quantum conclusion. We found no earlier example of those *at the time*. **Corrected 28 December 2026:** Iizumi has K for a flat ball and the mismatch at fixed volume, so both are KNOWN. See [the second pass](PRIOR-WORK-V4.md#second-pass-finishing-the-search). The states that raise the entropy still weren't found |
| **2. The scalar: Q = K − (π/R)∫u²** | **KNOWN** | At most, one sentence putting two published facts together |
| **3. No maximum-entropy state on an ordinary slice** | **We found no earlier example** on an ordinary slice. The light-cone version for a massless scalar is **KNOWN** | The slice result, for gravitons and the minimally coupled scalar |
| **4. Something better than volume to hold fixed** | **PARTLY** | We found nobody with one quantity that works for matter and gravitational waves alike. The question is asked in print |

**The four finds that hurt most**

1. **"The vacuum isn't the maximum" is already in print, as a general point.** Jensen, Sorce and Speranza said in 2023 that a different state takes the vacuum's place ([2306.01837](https://arxiv.org/abs/2306.01837), sections 5.4 and 6.1).
2. **The scalar formula was published in 2020**, with our exact coefficient ([2012.00565](https://arxiv.org/abs/2012.00565), Corollary 5.5).
3. **The tiny-ball version of the graviton mismatch follows from a 2017 equation** by Jacobson, Senovilla and Speranza ([1710.07379](https://arxiv.org/abs/1710.07379), eq. 75).
4. **Jacobson's 2015 derivation already steps around it.** It covers first-order variations only, and sets gravitons aside.

**What helps us:** the standard repair for matter doesn't work for gravitons (see claim 2), and the 2023 replacement state is the one claim 3 says doesn't exist.

## Claim 1: gravitons

### What is already there

**The 2017 calculation.** Jacobson, Senovilla and Speranza worked out the area change of a small ball at fixed volume in empty curved space, to second order (section 6, eq. 75):

> "Hence, for no choice of shape deformation will the area change at fixed volume be proportional to W."

W is the Bel-Robinson energy density. For a uniform field, K is proportional to W. So Q ≠ K for tiny balls follows in one step (*our inference*). They compared the area with W as a kind of energy. They didn't compare it with the vacuum's modular Hamiltonian, and drew no conclusion about quantum states.

**The 2023 statement.** Jensen, Sorce and Speranza, section 5.4:

> "Instead of the vacuum state defining the maximal entropy state, we find that it is the KMS state associated with the boost flow within the diamond that determines the maximal entropy state."

This is a general argument that assumes such a state exists. They didn't work out whether the graviton vacuum is that state (section 4.3):

> "We relegate it to future work and do not consider it further."

### What we found no earlier example of

- The exact graviton comparison for general l, with its electric and magnetic split.
- The statement that Q equals the graviton vacuum's modular Hamiltonian for metric data and exceeds it for momentum data.
- A named graviton state (a squeezed wave) that raises the total entropy at fixed volume.

### Close, but different

- **Benedetti and Casini, [1908.01800](https://arxiv.org/abs/1908.01800).** The entanglement entropy of linearised gravitons in a sphere, mode by mode. This is where K comes from. No area change, no fixed volume.
- **Colin-Ellerin, Lin and Penington, [2501.08308](https://arxiv.org/abs/2501.08308).** The generalised entropy of gravitons in AdS-Rindler space. The region has a true Killing horizon, so the canonical energy is the modular Hamiltonian and the mismatch can't arise. No flat ball.
- **Casini and Saba, [2612.09766](https://arxiv.org/abs/2612.09766), 6 December 2026.** The same kind of mismatch for the Maxwell field away from four dimensions. In eq. 3.15 (d = 3) the modular Hamiltonian is the usual energy integral plus correction terms with a 1/R in front. It doesn't mention gravity's entropy.
- **"Dynamical entropy and thermodynamics of causal diamonds", [2610.22398](https://arxiv.org/abs/2610.22398), October 2026.** A second-order vacuum entropy balance along the diamond's null edges. We found no fixed volume, no modular Hamiltonian and no maximum in a keyword search.

**A trap in the literature.** Two papers say linearised gravity isn't conformal: Chandrasekaran and Flanagan ([2601.07915](https://arxiv.org/abs/2601.07915), section 8.3) and Satishchandran and Sorce ([2607.20678](https://arxiv.org/abs/2607.20678), appendix B.2). Casini and Saba say that in four dimensions the free graviton, treated through its curvature, "is CI" (conformally invariant). We follow Casini and Saba. Any write-up needs to deal with this openly.

## Claim 2: the scalar, and whether its repair also fixes gravitons

### The formula is known

Longo and Morsella, 2020, Corollary 5.5, for a massless wave Φ in a ball of radius R in d space dimensions, with D = (d−1)/2:

> S_Φ(R) = π ∫ (R² − r²)/R ⟨T₀₀⟩ dx + (πD/R) ∫ Φ² dx

In three space dimensions D = 1, which gives K = Q + (π/R)∫φ². They call the second part a "Born type term". They don't discuss gravity.

The related debate over φ² terms on the edge of the ball is in Casini, Mazzitelli and Testé ([1412.6522](https://arxiv.org/abs/1412.6522), section 5). Those are edge terms. Ours is spread through the ball.

### The problem is known too

| Paper | What it says |
| --- | --- |
| Jacobson, [1505.04753](https://arxiv.org/abs/1505.04753), eqs. 21 and 25 | Non-conformal matter adds an unknown scalar δX to the entropy. A local cosmological constant absorbs it. Without that there would be "the unphysical restriction that the scalar term δX be constant" |
| Casini, Galante and Myers, [1601.00528](https://arxiv.org/abs/1601.00528), eq. 3.10 | Low-dimension operators spoil the argument at second order. They list four ways out, under "Four Roads to Quantum Gravity" |
| Speranza, [1602.01380](https://arxiv.org/abs/1602.01380), section 5.1 | The same effect from field theory. The cosmological constant then depends on the ball's size |
| Bueno, Min, Speranza and Visser, [1612.04374](https://arxiv.org/abs/1612.04374), footnote 4 | The same repair should carry over to higher-curvature gravity, "if valid" |
| Carroll and Remmen, [1601.07558](https://arxiv.org/abs/1601.07558) | We found nothing on gravitons or minimal coupling, by keyword |

**The four ways out in 1601.00528:** keep to first-order changes; assume no such operators exist at high energy; absorb the term in a local cosmological constant (Jacobson's suggestion); or accept that Einstein's equations fail for some states. They call the third one's growth at small R an "uncomfortable feature".

**A fifth way, from 2023.** Jensen, Sorce and Speranza (section 6.1) suggest replacing the vacuum by the boost state, and say this "may lead to a resolution of these puzzles".

### Do those repairs cure the graviton case?

**The main one doesn't** (*our inference*).

- **A local cosmological constant: no.** It can only absorb a quantity that looks the same to every moving observer. Speranza says so: "It is crucial in the above derivation that C transform as a scalar under a change of Lorentz frame." The scalar's φ² passes that test. The graviton's excess doesn't. For a tiny ball Q is proportional to 3E² + 4B² and K to 3(E² + B²). The only invariant that could help here is E² − B², and removing it leaves 7/6 of K, not K.
- **Changing the entropy formula: only by hand.** The 2017 paper (sections 7.2 and 8) adds an extrinsic-curvature term that gives W for tiny balls, and says the choice "does not appear particularly natural, since it involves a coefficient that depends explicitly on the background radius of the ball".
- **Replacing the vacuum by the boost state: not on an ordinary slice**, if claim 3's proof holds. A second referee is checking that proof now.
- **Keeping to first-order variations: yes, by not asking.** This is Jacobson's own position.
- **Setting gravitons aside in tiny balls: also yes, by not asking.** Jacobson, section VI: "it would be double counting to include any graviton energy."

## Claim 3: no maximum-entropy state

**Who assumes one exists.** Jensen, Sorce and Speranza, assumption A4 (section 2.1):

> "The flow generated by H_ξ^g coincides with the modular flow for some state"

They support it with a conformal field theory, a weakly deformed one, and a general argument (section 4). They also invite a "proof of (or counterexample to) the conjecture" for matter and "free spin-2 gravitons separately" (section 6.3). **So a clean counterexample answers a question they asked.**

**Who is closest.** Satishchandran and Sorce, [2607.20678](https://arxiv.org/abs/2607.20678), July 2026. For a massless scalar on the light cone, Theorem 5.1 says the vacuum is the only state with such a flow. They leave three things open:

- **Ordinary slices.** The general existence of such states "is an open question" (section 1).
- **Gravitons.** Appendix B.2 builds the light-cone candidate. Section 6.2 leaves open whether it lives in the physical Hilbert space.
- **Massive fields.** They expect the state to exist in low dimensions, and cite an older proof for a time slice when D ≤ 4. So a non-conformal field doesn't always fail, and our result must not be put that way.

The test they use is in Caminiti, Capeccia and Sorce, [2604.19861](https://arxiv.org/abs/2604.19861), written partly for this conjecture. They could do our case quickly.

**Two limits on what claim 3 means**

- **It's a statement at leading order in Newton's constant.** Chandrasekaran ([2611.34924](https://arxiv.org/abs/2611.34924), November 2026) argues that the diamond's full Hilbert space is finite-dimensional once G is kept finite. A maximally mixed state would then exist. We read this paper only in part.
- **Type II₁ isn't everyone's assumption.** Chandrasekaran and Flanagan (section 8.3) get an algebra with no maximum-entropy state for a general diamond.

We found nobody who reports the log-squared growth.

## Claim 4: what else could be held fixed?

| Quantity or method | Where | Second order, with gravitational waves? |
| --- | --- | --- |
| Generalised volume W′ | 1612.04374 | First order only. It is the ordinary volume in Einstein gravity |
| York time, mean curvature, conformal Killing time | Jacobson and Visser, [1812.01596](https://arxiv.org/abs/1812.01596) | First order. They call 1710.07379 a step towards second order |
| Volume in a gravity path integral | Jacobson and Visser, [2212.10607](https://arxiv.org/abs/2212.10607), [2212.10608](https://arxiv.org/abs/2212.10608) | Leading saddle only |
| Isoperimetric ratio | 1710.07379, eqs. 78 to 84 | Yes. Same answer as fixed volume, so it fails |
| Deformed flat comparison ball | 1710.07379, section 6 | Yes, but the authors say it lacks an independent justification |
| Light-cone cut of fixed affine size | Wang, [1904.01034](https://arxiv.org/abs/1904.01034) | Yes. Proportional to W in four dimensions, but "the same relation with the stress tensor fails" for matter |
| Light-cone cuts, tracking area along the cone | Alonso-Serrano and Liška, [2411.07856](https://arxiv.org/abs/2411.07856) | Includes the Bel-Robinson term, and avoids fixing a volume at all |
| Unimodular or Weyl transverse gravity | Alonso-Serrano, Garay and Liška, [2409.06645](https://arxiv.org/abs/2409.06645) | Changes the equations derived. We found no graviton comparison |
| Canonical energy | Hollands and Wald's method | 1710.07379 (section 8) says the diamond is harder, because it has a conformal Killing vector and not a true one |
| Algebras on null surfaces | [2309.11932](https://arxiv.org/abs/2309.11932), [2405.00847](https://arxiv.org/abs/2405.00847), [2411.19931](https://arxiv.org/abs/2411.19931), [2412.01903](https://arxiv.org/abs/2412.01903), [2601.07910](https://arxiv.org/abs/2601.07910), [2604.02228](https://arxiv.org/abs/2604.02228) | Keyword search only. Nothing on a ball at fixed volume |

### The diamond's four-dimensional volume

[The gaps check](checks/gaps.md) is testing this while we write, so we searched for it too. **We found nobody who holds it fixed and compares the area with the vacuum's modular Hamiltonian.** The pieces are published:

- **Wang invites it.** Section VII: "It is still possible that one can directly connect area deficit with T₀₀ or W, with the size ambiguity X_m determined by holding some quantities fixed in any of the three causal diamonds". Wang gives the area and the four-volume of the tip-to-tip diamond in empty space, but doesn't combine them.
- **The matter half follows from Gibbons and Solodukhin**, [hep-th/0703098](https://arxiv.org/abs/hep-th/0703098), eq. 44. The ratio of the four-volume to the (4/3) power of the three-volume changes only through the Ricci scalar. So when that vanishes (traceless matter), fixing either volume is the same thing for a tiny diamond (*our inference*).
- **Wang's printed formulas don't give Q = K.** Put together in four dimensions at fixed four-volume, they give about +0.58 E² − 2 B², where −(E² + B²) is needed (*our arithmetic, not checked*). If the gaps check is right, one of Wang's coefficients is wrong. That has to be settled by a separate calculation before anyone says so.
- **Jacobson and Visser argue against a version of it.** In 2212.10607 they consider fixing the Euclidean spacetime volume in the path integral, and call it "not a physically valid way to implement the constraint that the ball has a particular 'size'", because a size limit should apply "at one time". That is a different setting, but anyone proposing the four-volume has to answer it.

**If this holds up it needs its own full search.** The people to check are Wang, Alonso-Serrano and Liška, and the unimodular gravity literature, where four-volume is the natural partner of the cosmological constant.

## Who asks this question, and who relies on the opposite

**Asks it**

- Bueno, Min, Speranza and Visser, 2016, on future work: "One such possibility would be proving that the vacuum entanglement entropy is maximal, as opposed to merely extremal." And: "One would expect that graviton contributions would appear at this order, and it would be interesting to examine how they play into the entanglement equilibrium story." The theses of Speranza ([1808.03973](https://arxiv.org/abs/1808.03973)) and Visser ([1908.05469](https://arxiv.org/abs/1908.05469)) repeat it.
- Wang, 2019, introduction: "It is then natural to ask what a higher order perturbation might imply according to the maximal vacuum entanglement hypothesis."
- Visser's thesis also calls fixed volume "an input of the derivation of the Einstein equation without a clear physical motivation".

**States or relies on the opposite**

- **Jacobson and Visser, 2212.10607, is the clearest, because it names gravity.** Their result "lends nonperturbative quantum gravitational support to" the hypothesis "that entanglement entropy of matter and gravity in small balls at fixed volume is maximized in the semiclassical, gravitationally dressed vacuum state". They add a fair caution: full justification "would require mastery of the corrections to the saddle point approximation". Our effect is one of those corrections.
- Bueno and others, 2016, their stated hypothesis: the entropy of a ball "with fixed generalized volume W′ is maximal in vacuum".
- Jacobson, 2015, abstract: "the entanglement entropy in a small geodesic ball is maximal at fixed volume". The derivation needs only that it's stationary, for first-order changes.
- Casini, Galante and Myers "will simply accept this postulate".
- Jensen, Sorce and Speranza rely on a maximum-entropy state (claim 3).

## Who is closest to publishing it

1. **Satishchandran and Sorce**, for claim 3. They have the method and name the open cases.
2. **Casini, Saba and Benedetti**, for claims 1 and 2. They have the graviton modes and published the Maxwell version three weeks ago.
3. **Jacobson, Speranza and Visser**, for claim 1. They asked the question and did the 2017 calculation.
4. **Wang, and Alonso-Serrano and Liška**, for claim 4.

## Would anyone do something differently?

**A small group would. Most physicists wouldn't.**

- **The people who use assumption A4** would have a concrete case where it fails for gravitons on an ordinary slice. They would restrict it, or move to light cones, where much of the field is already heading. This is the strongest use.
- **The people who quote the maximal vacuum hypothesis** would have to say "stationary at first order" and leave gravitons out, or change what is held fixed. Jacobson's paper already does the first.
- **Nobody would drop the derivation of Einstein's equations.** It doesn't rest on this.
- **A referee's likely reply:** "We knew non-conformal fields spoil it, we knew the vacuum isn't the maximum, and gravitons in tiny balls were set aside." The answer is that gravitons were the case nobody had worked out, they are conformal in four dimensions, and the matter repair fails for them.

**A mismatch on its own is a short technical note.** Two things would make it more useful: a checked counterexample to A4, or one natural quantity to hold fixed that works for matter and gravitational waves together. The second would matter most, because it would repair the hypothesis, not just dent it.

**It hasn't met this project's bar.** No specialist has seen it.

## What we must not say

- That the scalar formula is ours. Credit Longo and Morsella.
- That we discovered the vacuum isn't the maximum. Credit Jensen, Sorce and Speranza for the general point.
- That the tiny-ball mismatch is ours without citing 1710.07379, eq. 75.
- That gravitons fail because they aren't conformal.

## What we searched, 28 December 2026

- **Citations (INSPIRE).** Every paper citing 13 of the closest ones, 737 in all, filtered by title and abstract. That includes 364 for Jacobson 2015 and 197 for Jensen, Sorce and Speranza. We also went through the citing lists of 2012.00565, 1904.01034, 2411.07856, 2604.19861, 2501.08308, 2212.10607 and hep-th/0703098. Nobody cites 2612.09766 yet.
- **Papers they cite.** Followed from the text we opened, not listed in full.
- **arXiv and INSPIRE full text.** Entanglement equilibrium, second order, gravitons, canonical energy, causal diamonds, Bel-Robinson, modular Hamiltonians, spacetime volume and unimodular gravity, including September to December 2026.
- **Zenodo.** Public search only. Several 2025 and 2026 records use the entanglement equilibrium idea. We found none with a graviton calculation. A record by Ma and Zhang (17707704) proposes conditions at fixed "effective volume". We read only its abstract. Two searches returned errors.
- **GitHub.** Repository search only, nothing found. We didn't search inside code.
- **Web search.** Two general queries, nothing extra.

**Read in part, by keyword and key sections:** about 25 papers, including every one quoted here. We didn't read any of them end to end.

**Only searched by keyword:** 2404.16912, 2409.06645, 2509.08566, 2512.12138, 2512.17961, 2610.22398, Svesko's thesis (2006.13106), and the null-surface papers in the table.

**Not opened:** the theses of Kastikainen, Ruiter, De Vuyst, Ribisi, Liška and Andrade e Silva, and the published journal versions, which may differ from arXiv.
