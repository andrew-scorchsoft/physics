# Did the research answer Andrew's questions?

Written after the review was frozen. My calculations are in [`origins_check.py`](origins_check.py). Nobody has refereed them. Units G = c = 1 unless stated.

**Short answer.** Partly. The notes beside the papers answer several questions well in words. The five papers mostly swap them for theorems about purpose-built geometries. What someone inside an *ordinary* black hole measures was never worked out. It takes a page (section 2). The quantum questions were mostly declined, though an active literature exists.

## 1. The eight questions

| Question, in physics terms | What the work did | Verdict | Best existing answer (opened) |
| --- | --- | --- | --- |
| **1. Does a "full" horizon resist one more bit? Could limits on computing explain gravity or clocks?** | Notes rightly say area growth isn't a force. No information calculation | **Not addressed** as information physics | A full surface doesn't resist, it grows: the [generalised second law](https://arxiv.org/abs/1105.3445) and [quantum focusing](https://arxiv.org/abs/1506.02669). An old, fast-mixing hole soon returns the bit: [Hayden–Preskill](https://arxiv.org/abs/0708.4025). Interior growth as computation: [Stanford–Susskind](https://arxiv.org/abs/1406.2678), a conjecture |
| **2. Is any big enough sphere a black hole? The visible universe?** | Correct note: compactness alone doesn't decide | **Answered.** Textbook | [Davis and Lineweaver](https://arxiv.org/abs/astro-ph/0310808) on the different horizons |
| **3. Would infall look like cosmic expansion? Is there a maximum?** | G24–25: exact matches along one radial line, in special matter | **Replaced.** 2c/H and "three" are limits of a set-up, not of nature | [Doran, Lobo and Crawford](https://arxiv.org/abs/gr-qc/0609042) treat the ordinary interior as an uneven cosmology |
| **4. Can changing rulers and clocks mimic expansion exactly?** | Separates a change of units from two geometries fooling one instrument | **Answered** | [Wetterich](https://arxiv.org/abs/1303.6878): a universe without expansion, with growing particle masses |
| **5. Does an inner hole mark the outer surface? Is it extra storage?** | Area sums over nested spheres; G26's area records | **Partly.** Shows naive adding fails, then stops | [Engelhardt and Wall](https://arxiv.org/abs/1806.01281): area counts what can be hidden behind a suitable surface with its outside held fixed. [Bousso and Engelhardt](https://arxiv.org/abs/1504.07627): area law for such surfaces |
| **6. Is a fading photon the same as evaporation? Can an inner eternity pass first?** | Clear classical note. It gives the πM limit on time inside | **Answered classically.** Quantum half not attempted | [Penington](https://arxiv.org/abs/1905.08255) on recovery. [Engelhardt, Gesteau and Harlow](https://arxiv.org/abs/2507.06046) on inside and outside observers disagreeing |
| **7. Can horizons swap space and time repeatedly? Could one look like a beginning?** | Good note | **Answered**, in special solutions. See section 2 for the plain case | Doran et al. again |
| **8. Does sending the signal spoil the experiment?** | Led to G27, the one real advance, on a different question (absorption outside) | **Replaced, usefully** | [Eilon and Ori](https://arxiv.org/abs/1610.04355) compute the shock a late faller meets inside a charged hole |

## 2. The one-page answer

**Someone has fallen freely from far away into a Schwarzschild hole.** The formulas are textbook, or one step from it.

*What stretches and shrinks.* Neighbours along the radius separate at rate +√(M/2r³). Neighbours to the side approach at rate −√(2M/r³). At the horizon these are +1/(4M) and −1/(2M). So they obey a local "Hubble law", but with different constants along and across. Our Universe has one constant in all directions.

*What infalling matter does.* I sent a thin shell of light, mass ΔM, across this person:

| Reading | Change as the shell passes |
| --- | --- |
| Radial stretching rate | No jump. The radial tide rises by 2ΔM/r³ |
| Sideways rate | Jumps by −ΔM/[r²(1+√(2M/r))]. At the old horizon the shrinking speeds up by a fraction ΔM/4M |
| Time left | Adding 1% to the mass costs 0.0046M out of 1.33M |

So it isn't a burst of expansion: sideways contraction gets faster. A numerical integration agrees with the jump to 0.7%. Before the shell arrives nothing is felt, even if the horizon has already grown.

*Late matter never arrives.* From horizon to end, this person can receive infalling light only if it follows within 4M(5/6 − ln 2) ≈ **0.56M** of advanced time. For the Milky Way's hole that's about 12 seconds. Anything dropped later never reaches them.

*One extra bit.* Taking ΔM = ln 2/(8πM) in Planck units, the sideways rate changes by a fraction ln 2/(32πM²). For a solar-mass hole that's about 10⁻⁷⁸, as a classical estimate.

*Is there a maximum radial rate?* **No.** Classically it grows without limit towards r = 0. For observers at rest on the interior's uniform slices it's M/(r²√(2M/r − 1)). That has a *minimum*, 4/(3√3 M) at r = 3M/2, and is infinite at both ends. The infinity at the horizon isn't physical: those observers' clocks all start there, so a smooth horizon looks like a "beginning of time". (Question 7.) A true ceiling needs quantum gravity. One loop-quantum model gives a total expansion rate below about 2.78 per Planck time ([Joe and Singh](https://arxiv.org/abs/1407.2428), eq. 3.19). Other versions give no such bound.

*Could our expansion be this?* **Not in an ordinary interior.** Two reasons:

1. **Wrong sign.** Every sphere around the hole's centre shrinks for every traveller. In our Universe, very large spheres grow along both light directions, which is the time-reverse.
2. **Far too lopsided.** For these fallers the gap between radial and sideways rates is three times the average rate in size. For the uniform-slice observers it's at least three. Limits from the microwave background are of order 10⁻¹⁰ ([Saadeh et al.](https://arxiv.org/abs/1605.07178)). Those are for other anisotropic models, so this compares sizes only.

Serious "universe in a black hole" proposals, such as [Gaztañaga](https://arxiv.org/abs/2204.11608), avoid this by filling the inside with uniform matter and assuming a bounce.

## 3. Approaches that were missed

Speculation about where to look, ranked by closeness to the questions and chance of a clean answer.

1. **What does the insider know about the extra bit?** *Closest to questions 1 and 6.*
   - **Work:** Harlow, Usatyuk and Zhao ([2501.02359](https://arxiv.org/abs/2501.02359), section 5) put an observer of finite entropy inside a toy evaporating hole. It would feed Q0224 and Q0065, already registered here.
   - **First calculation:** in that random-circuit toy, add a message sent before or after the 0.56M window. Compare how well the insider and the radiation's owner can read it.
   - **Kill:** their eqs. (5.6)–(5.8) already contain the answer, or it depends only on the toy.
2. **Nested surfaces as hidden storage.** *Question 5.*
   - **Work:** Engelhardt–Wall above; [Bousso, Nomura and Remmen](https://arxiv.org/abs/1812.06987) on nested surfaces; the ["Python's lunch"](https://arxiv.org/abs/1912.00228), where a bulge between two throats sets how hard the inside is to decode.
   - **First calculation:** test the project's nested spheres against Engelhardt–Wall's conditions, then compute the outer entropy of each.
   - **Kill:** it's immediate from their theorems, or fails without a holographic boundary.
3. **How even must a black-hole-born universe become?** *Question 3.*
   - **Work:** [Easson and Brandenberger](https://arxiv.org/abs/hep-th/0103019); Gaztañaga; [Casadio et al.](https://arxiv.org/abs/2407.14130). One search found no direct test against observed isotropy.
   - **First calculation:** start from section 2's lopsidedness, add a regular core that starts to inflate, and find how much growth meets the observed limit.
   - **Kill:** enough inflation hides everything, leaving nothing to observe.
4. **Can a quantum observer tell "expanding" from "crunching"?** *Questions 3 and 6.* G24's solutions already live in two-dimensional de Sitter (JT) gravity. There the sphere's size is a separate field that ordinary matter doesn't feel. That is the project's ambiguity, in a theory that can be quantised.
   - **Work:** [Maldacena, Turiaci and Yang](https://arxiv.org/abs/1904.01911); [Levine and Shaghoulian](https://arxiv.org/abs/2204.08503); [Mirbabayi](https://arxiv.org/abs/2311.07724).
   - **First calculation:** work out whether gravity's constraints let an observer's own clock and energy reveal the sign of that field's slope.
   - **Kill:** the slope is trivially measurable or trivially hidden. Q0066, on counting states, is related but separate.

**Not proposed.** Computing limits (already Q0791, Q0275) and observer algebras (Q0013, Q0747). Shock waves and quantum focusing already answer question 1.

## 4. The six follow-ups

The branch `research/horizon-fixed-load` has just claimed all six, starting with D81 and D84. It should see this section.

| | Advice | Why |
| --- | --- | --- |
| D81 | **Change** | Numerics point to yes: at fixed energy the excess over the minimum falls like (3–6)·I/d, so π² survives. Prove that inside the G27 revision, for *finished* pulses. |
| D82 | **Keep, low priority** | The only one that removes G28's inaccessible set-up. Use one source and one receiver outside |
| D83 | **Drop** | A refinement inside an invented matter model |
| D84 | **Close** | Quick test below settles it as worded, subject to a referee |
| D85 | **Drop, or restate** | G26's rate bound can vanish if the starting state isn't restricted. So its kill condition looks met, unless the hole must form from a regular centre |
| D86 | **Drop** | Optimises a rate nobody can measure, in a chosen clock |

**D84's quick test.** For any spherical metric, with U the wave coefficient,

(∇R)² = 1 − R²[U + 4π(ρ − p_r)].

This is one Einstein equation, checked symbolically. If the null record gives R and one non-zero derivative, the other follows once ρ − p_r is known. The senior's stress identity leaves exactly ρ − p_r free, so alone it doesn't fix the sign. The matter theory decides:

- **Sign fixed:** massless scalar (ρ = p_r exactly); vacuum with known Λ; any radially moving perfect fluid with ρ + p ≥ 0 (ρ − p_r follows from the matched data).
- **Sign not fixed:** a cloud of radial strings, Letelier's solution (described in [1408.4611](https://arxiv.org/abs/1408.4611)). **G28's own opening pair, R = 1 − v/8 ± tu, is exactly this one theory** with string constants a = 1 ∓ t/4. One sphere is untrapped, the other trapped, and all D84's data agree.

So D84's answer is "yes for some theories, no for the common ones": a useful paragraph in the merged note, not a project. Without the absolute radius even simple theories are ambiguous: in de Sitter space, spheres centred at different places share the matched coefficients but not the trapping.

## Confidence

High on section 2's classical numbers and section 4's identity and string example. Moderate on section 3, which rests on a few searches on 27 December 2026. I opened every source, but read abstracts and cited sections, not every page.
