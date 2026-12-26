# Referee 6: the paper, read cold

An AI agent, 26 December 2026. No human specialist has checked this. Parts 1 to 4 were written after reading only `paper/note.pdf` and its sources, before opening anything else under `ligo/`. Code: `scripts/referee6_floor.py` and `scripts/referee6_friction.py`.

**Verdict: ready for a specialist after the fixes listed below.** I couldn't break any of the three theorems' numbers. The friction paragraph is wrong in substance. The credits miss the best-known limits on this very noise, and one number the paper gives as its own was published in 2021.

## 1. Theorem 3 and Table 2

| Quantity | Paper | Mine |
|---|---|---|
| Trade-off, floor on the sum | ħ²\|χ\|²/4, ħ\|χ\| | same, derived from the kernel for two histories |
| Floor for Newton's law | 4πħG/k² | same. It's the Diósi–Penrose strength, as 1706.01856 finds |
| Heat, nuclei within 6 fm | 0.049 W/kg | 0.0489 (closed form), 0.0488 (integral over k) |
| Over what's allowed | 5 × 10⁸ | 4.9 × 10⁸ |
| Carbon-12 rate | 7 × 10⁻¹⁶ /s | 6.8 × 10⁻¹⁶ |
| Borexino | 7 × 10⁻³⁶ /s | 7.0 × 10⁻³⁶ (1,329 events, 488 live days, 100 t, 4.5 × 10³⁰ nuclei) |
| Blur that saves it | about 2 pm | 2.15 pm |
| Decay of the carbon state | 10¹³ /s | 1.7 × 10¹³ |

**What holds**
- *Trade-off.* For steady Gaussian noise, positivity splits into one condition for each frequency and wavelength, so the step is right. It isn't in [1], though: that paper assumes no memory ("We will also require the map to be Markovian"). The condition for kernels with memory is in arXiv:2604.06891, which the paper doesn't cite.
- *Thermal state.* A classical field drives each pair of levels up and down equally, and the lower level is fuller. So every pair gains energy, and more noise means more heat. Checked with two noise shapes on a two-nucleus model.
- *Infinite solid.* The cross terms between nuclei do vanish. [ρ_k,H] contains each nucleus's momentum once, and it commutes with every other nucleus's density. The model gives k²(M₁+M₂)/2 to six figures, with binding and temperature in place.
- *Below ck.* A typical kick has k near 1/a, energy about 9 keV and frequency about 10¹⁹ rad/s. ck there is 5 × 10²². Fine. The part of the sum above ck is negligible.

**What's missing**
1. *Velocity.* "Forces that don't depend on velocity" rules out real nuclei, because the forces between nucleons do depend on it. It can be repaired: leave out every jump that excites a nucleus. That only lowers the heat, because each pair of levels adds to it. What's left is whole nuclei with their average shape, held by ordinary forces.
2. *First order.* For noise with memory, the rates are first order in the noise. The paper doesn't say so.
3. *Steady noise, the same everywhere.* Implied by "spectrum", but it should be said.
4. *Neutrons.* B(E2) measures protons. The carbon rate assumes the neutrons move the same way. That's sound for this state, but unstated. Without it the rate falls by up to 4.
5. *Edges.* Real nuclei have no sharp edge. A few per cent of copper lies beyond 6 fm, so "within 6 fm" is false as stated. The number is still on the safe side (0.083 at the 5.03 fm equal ball).
6. *Friction is described in the wrong place.* See part 2.

## 2. Friction

**The arithmetic is right and the conclusion isn't.** Heat ÷ 3kT is 0.0125 per second at 0.01 K. That's the drag that would drain the heat *if* the copper were a classical gas *and* the bath were at absolute zero. With a bath at the copper's own temperature it drains nothing. At 0.01 K the vibrations hold only 5 × 10⁻¹³ of 3kT, so draining the heat after it arrives would take about 10¹⁰ per second.

**What positivity says.** For each frequency and wavelength, (rate up) × (rate down) is at least the floor squared.
- *Drag from any separate bath doesn't lower the heating at all.* The trade-off holds separately for upward and downward jumps, so such a bath only adds downward ones. Theorem 3 survives this kind of friction.
- *Drag in the field's own delayed response can.* If the delayed part of the response is b times Newton's, the upward rate can fall to √(1+b²) − b of the floor. This is what Layton and Miller do: "including friction in the stochastic field driving collapse, rather than in the quantum system itself".

**So what would hide copper?** Drag in the field's response, growing in step with frequency past 10²¹ rad/s, because that's where the kicks are.
- The least drag is then 2 to 5 × 10⁻⁴ per second, with a bath below about 0.2 K.
- At 0.0125 per second, 2 × 10⁻¹² W/kg is left and the bath must be below about 0.08 K. It needn't be as cold as the copper.
- If the drag stops at the solid's vibrations, or anywhere below 10¹⁹ rad/s, it hides almost nothing.
- The field's response would have to be mostly drag above about 10¹⁰ to 10¹¹ rad/s: a lag of picoseconds or more. That's no longer Newton's law at those frequencies.
- A drag like this needs a rest frame. If that frame is fixed, iron moving at the Earth's orbital speed would slow in about a year. This last estimate is rough, and mine alone.

**Carbon.** "10⁴ to 10⁵ extra downward jumps" is right for drag in the field: 7 × 10⁴ in all, 10⁴ for each excited state. With a separate bath it's wrong.

**Against 150 per second.** Both come from the same formula. 580 W/kg gives 148. But the paper says "150 per second *or more*" there and "*only about* 0.01" here. It's a floor in both places, and enough in neither by itself.

## 3. Abstract and shape

- Every number in the abstract matches the body. I get 589 W/kg, 59, 1.4 × 10⁴ and 0.107 µm with H₀ = 67.7.
- "*If it does*, and matter feels no added friction": "it" could be the noise or Newton's law. It also leaves out the linked-noise way out, which the body calls the third.
- "Assuming only that a cluster's mass stays inside the cluster" isn't fair to the reader: assumptions 1 to 3 are needed too.
- Theorems 1 and 3 don't clash. Theorem 1 is for any strength, and "equally strong at every scale" is used only to carry LIGO's limit down to atoms. Theorem 3 swaps that for Newton's law inside nuclei.
- The "Not covered" box says Theorem 3 drops the last two of three conditions. It drops all three: it doesn't need local noise either.
- The paper does two jobs. The first is about this theory and LIGO. The second is about any classical gravity of this type, with nuclei. Eight pages is bearable. A specialist would want the second job in half a page.

## 4. Sources

**Must add.** I found no earlier limit on this noise from exciting carbon-12, oxygen-16 or any nucleus in Borexino, KamLAND, SNO or Super-Kamiokande. But the paper leaves out the strongest published limits on it:
- Donadi and others, arXiv:2111.13490: R₀ > 0.54 Å from X-rays that shaken charges would give off. It also says nuclei of 10⁻¹⁵ m would heat matter "in contradiction with experimental evidence".
- XENONnT, arXiv:2506.05507 v2: R₀ > 4.9 Å (90%).
- Both assume white noise. At those lengths the X-ray frequency is above ck, so Theorem 3's floor doesn't carry them over. That's a good reason for using copper, and the paper should give it.
- Vinante and Ulbricht, the paper's own reference [8], already print the copper answer: "R₀ ≳ 4.6 × 10⁻¹² m" at 10 pW/kg. The paper's 2 pm is that number with ten times more heat allowed. It must be credited.

**Credit to correct.** Layton and co-authors' sentence about 10⁻¹⁵ m reports Tilloy and Diósi: "it was shown in [27]".

**Checked and right.** The quotations from [2], [3], [4], [9], [12], [14] and [18]. LIGO's 7.5 and 2.6 × 10⁻¹⁰. Copper's 3.9022(14) fm. Carbon's 0.00397 e²b². Borexino's 1,329, which comes after the muon, neutron and volume cuts. Miki's Regime II ("The single-object CGN is then unrestricted"). Pearle and Squires' abstract. The SNO and germanium papers.

**Close, and fairly treated.** Miki and co-authors give a one-object floor and a condition at each frequency, but no heating. Fabiano and co-authors assume no memory. The Borexino search for forbidden carbon-12 jumps (arXiv:2604.08950) looks for other gamma rays.

Searched on 26 December 2026: arXiv, the web, and INSPIRE's lists of papers citing 1706.01856, 2109.14980, 2203.01982, 2603.26075 and the SNO paper, by title.

## 5. Against the earlier reports

I then opened `REFEREE-5.md`, `scripts/verify.py` and `../running/REFEREE.md`. `verify.py` passes in 21 seconds, and its numbers agree with mine wherever they overlap. The differences:

- **580 or 589 W/kg.** `verify.py` has 584. I used a slightly larger Hubble constant. No matter.
- **Friction in copper.** `verify.py` divides the heat by 3kT and nothing more, so it can't show that drag at that rate would hide anything. `REFEREE-5.md` had already warned that "a real lattice holds far less energy, so it needs far more". That warning didn't reach the paper.
- **Where the friction sits.** `running/REFEREE.md` shows a detector that records an oscillator without ever heating it. That's right, but its record and its kicks are linked, so it belongs to the paper's third way out. With no link, which Theorem 3 assumes, extra drag in the loss doesn't help.
- **Carbon.** They get 1.7 × 10⁴ and 9 × 10⁴ jumps a second. I get 1.3 × 10⁴ for each excited state and 6.6 × 10⁴ in all, from a stricter rule. "10⁴ to 10⁵" covers them all.
- **4.6 pm.** `verify.py` notes that it reproduces Vinante and Ulbricht's number. The paper doesn't tell the reader.
- **6 fm.** `verify.py` finds 3.4% of copper outside 6 fm, and 0.075 W/kg for a soft edge. The paper says only that 6 fm is "on the safe side".
- **Velocity.** `REFEREE-5.md` gave the cure for Theorem 1: treat each nucleus as one particle. Theorem 3 needs the same words.

## 6. The repairs in `running/PROOF.md`

Added afterwards, at the coordinator's request. Parts 1 to 5 and the verdict were saved first. Afterwards I changed three things in them: the least drag went from 2 × 10⁻⁴ to 2 to 5 × 10⁻⁴ per second, the frequency it must reach went from "about" to "past" 10²¹ rad/s, both after trying a soft-edged nucleus, and the wording on 6 fm in part 1 is now plainer. Code: `scripts/referee6_edges.py`, and the last lines of `scripts/referee6_friction.py`.

**1. The floor and its two tail bounds are right.**
- *Tail cut off.* A share f inside the radius gives f² of the bound. Correct.
- *No edge.* Testing the density against 1 − r²/R², with R² = 7s²/3, gives ∫m² ≥ 15M²/(14πR³), so 15ħG/(7(7/3)^1.5 s³) = 0.601 ħG/s³. I get 0.071 W/kg at 3.9 fm and 0.0490 at 4.42 fm, as they do. 3,000 random shapes stay above it, and 1 − r²/R² reaches it.
- *Fermi shapes.* 2.2 to 4.1% beyond 6 fm, and 0.075 to 0.080 W/kg. As theirs.
- *One gap.* "Forces that don't depend on velocity" is still there, and nuclear forces do. Leaving out jumps inside nuclei cures it, and then only the average density is needed.

**2. Yes, the paper needs the bound with no edge.** "Within 6 fm" is false for real copper, so Theorem 3 as printed says nothing strict about it. The number survives: 0.049 W/kg holds up to a root mean square radius of 4.4 fm, and the measured value is 3.90.

Carbon needs it too. Simple soft shapes put 13 to 40% of the jump's strength beyond 4 fm. The same method works. If the transition density has one sign and its strength, weighted by r⁴, has root mean square radius s, then its self-energy is at least 0.830 (4π/5)Q²/s⁵, reached by a density growing as r² out to an edge. I found s = 3.2 to 4.05 fm for three simple shapes. At s = 4.5 fm the rate is 3.1 × 10⁻¹⁶ per second, which is 4 × 10¹⁹ too much. I have no measured s, and nobody else has checked this bound.

The wording is under "Required fixes", items 1 to 3.

**3. The repaired Theorems 1 and 2 are right as worded,** within their stated setting.
- *Theorem 1.* I rebuilt the factor K/10π² (conservation, 2/5 for the wave part, golden rule). Cutting to a band W is sound because every term is positive. "Down − Up = A" is the condition it needs, and it's now stated. One small point: kL is "well below 1", not zero, so it's proved to leading order in kL. It should say so. I didn't rebuild equation (2) with expansion. The text says it leaves that out.
- *Theorem 2.* Both integrals and the last Cauchy–Schwarz step hold, including when N has spikes.

**4. Friction in copper: one answer.** Neither is quite right. The paper is wrong that about 0.01 per second would do by itself. The proposal is right that copper is harder to hide.
- *Drag from a separate bath, not linked to the noise:* no strength works. It can't stop the kicks, and the heat settles in picoseconds, long before drag could remove it.
- *Drag in the field's own response:* the least is 2 to 5 × 10⁻⁴ per second, if it grows in step with frequency past 10²¹ rad/s, where the kicks are. If it stops at 10²⁰, or at the solid's vibrations, more than 0.01 W/kg is left.
- *The bath* must be below about 0.2 K at that least drag, or 0.08 K at 0.01 per second. Otherwise it heats the copper by itself. It needn't be as cold as the copper, because a drag this weak carries so little heat. A bath at 1 K fails, which fits Vinante and Ulbricht's remark.
- *Noise linked to the kicks as well:* the drag can be far smaller still. That's the paper's third way out, not friction alone.
- *It's been tried.* Bahrami, Smirne and Bassi (arXiv:1408.6460) added friction to this noise. "Even with dissipative effects, the DP model contradicts known physical facts, unless either the cut-off is kept artificially large", or it's kept for large bodies only. The paper should cite it.

This rests on one AI's rule that upward and downward jumps obey the trade-off separately. I tested it on random kernels, but nobody else has checked it.

## Required fixes

**1. Theorem 3**, from "Let the noise n have" to the end of the assumptions:

> Let the noise n be steady and the same everywhere, with spectrum S_φ(ω,k) of any form. Let S_f be the extra loss of coherence once the field's history is given, not linked to n. Then S_φS_f ≥ ħ²|χ|²/4, and so S_φ + S_f ≥ ħ|χ|. For slow matter under Newton's law, that is at least 4πħG/k² at every frequency below ck. To first order in the noise, a cold solid whose nuclei have root mean square radius s then gains at least 0.60 ħG/s³ watts per kilogram, however the noise strength runs.
>
> *Assumptions: linear theory; Newton's law down to s, with no delay or drag; a solid in a thermal state.*

**2. Its proof**, from "The first inequality":

> The first inequality is the known trade-off [1], taken at each frequency and wavelength. (Reference [1] assumes noise with no memory. For noise with memory see [arXiv:2604.06891].) Without it some states would get negative probabilities. The second follows from S_φ + S_f ≥ 2√(S_φS_f), and Newton's law has χ = 4πG/k². In a thermal state, each pair of levels gains energy on balance from such noise, whatever its frequency. So lowering the noise to its floor, and leaving out jumps inside nuclei, only lowers the heat. That leaves whole nuclei with their average density. At the floor, the sum over levels is half the average of [[ρ_k,H],ρ_k†], where ρ_k is the mass density at wavevector k. Binding and cross terms between nuclei drop out. Summed over k, this is 2πħG∫f² d³x per kilogram, where f is a nucleus's average density scaled to a total of 1. Cauchy–Schwarz against 1 − 3r²/7s² gives ∫f² ≥ 15/(14π(7/3)^{3/2}s³). □

**3. Table 2 and the paragraph under it:**

> | Heat in copper, nuclei of rms radius up to 4.4 fm | 0.049 W/kg | 10⁻¹⁰ W/kg | 5 × 10⁸ |
> | Carbon-12 lifted to 4.44 MeV, transition radius up to 4.5 fm | 3 × 10⁻¹⁶ per second | 7 × 10⁻³⁶ per second | 4 × 10¹⁹ |
>
> Copper's measured charge radius is 3.90 fm [20], so 4.4 fm is on the safe side. For carbon, the same noise would lift nuclei into their first excited state, and each would then give off a gamma ray. The strength of that jump is measured [21]. We take the neutrons to move as the protons do, and the transition density to have one sign. Simple shapes for it have radii of 3.2 to 4.1 fm, weighted by r⁴. We haven't found a measured one. We blame carbon for all 1,329 events that Borexino saw above 3 MeV in 488 days and 100 tonnes, before its later cuts [22].

**4. Friction** (replace the paragraph):

> **Friction** is the next, but it has to be in the field's own response. Drag from anything else only adds downward jumps, and doesn't stop the upward ones. In the field, some 10⁴ to 10⁵ extra downward jumps a second would hide carbon, whose excited state already drops 10¹³ times a second. Copper would need a drag of at least a few times 10⁻⁴ per second that keeps growing with frequency past 10²⁰ hertz, from a bath below about 0.2 kelvin. Drag that stops at the solid's own vibrations hides nothing. Theories with friction in the field can be built [23]. Bahrami and co-authors added friction to noise of this kind, and found that it still contradicts known facts unless the cut-off is large or it applies only to large bodies [arXiv:1408.6460]. The published gravity theory has none.

**5. "What it means"**, last sentence:

> Gravity's pull must then also fade below about 2 picometres (a Gaussian width). Vinante and Ulbricht already found 4.6 from the same copper, allowing ten times less heat [8].

**6. Credits.** After "excess heating''" add "reporting Tilloy and Diósi". Before "What's ours is small" add:

> The strongest published limits on this noise come from X-rays that shaken charges would give off: a cut-off above 0.54 ångströms [arXiv:2111.13490], and above 4.9 [arXiv:2506.05507]. They assume noise that's equally strong up to X-ray frequencies. At those lengths that's above ck, so Theorem 3 doesn't carry them over.

**7. Abstract**, from "It may also pass" to the end:

> It may also pass if its noise grows enough at short distances, which its authors think may happen. That isn't enough if Newton's law holds inside nuclei. Cold copper should then gain at least 5 × 10⁸ times more heat than we allow, however the noise changes, unless gravity also drags on matter or its noise is linked to its kicks. Nobody has tested gravity there.

**8. Status box.** Say that this referee checked Theorem 3, that items 1 to 4 are new wording checked by nobody else, and that the friction paragraph was wrong before.

## Optional

- Abstract: "assuming only that" → "assuming also that".
- "Not covered" box: "Theorem 3 drops the last two, but needs" → "Theorem 3 needs none of the last three, but does need".
- "Other ways out", friction: the 150 per second is right as a least value. Add "and a real solid needs far more".
- Cut the section to half a page, or move the proof to an appendix.
- Newer carbon strength: 7.63(19) e²fm⁴ downwards (arXiv:2005.04072), 4% lower.
- A drag with a fixed rest frame would slow the Earth in about a year by my rough sum. If someone checks it, it nearly closes that way out.

## Should the section stay?

**Yes, shortened.** Without it, "the strength changes with distance" ends the discussion, and the authors already expect that. With it, they also need gravity to fade inside a few picometres. But it's known in substance, so it's a remark with a proof, not a second headline.

## What I didn't check

- The conversion from LIGO, Pathfinder's cap and the sodium simulation, beyond quick sums and `verify.py`.
- Assumption 5's 10⁻¹⁹ per second, and the blur paragraph's 10⁴ and 10¹⁶.
- PROOF.md's Theorem 3, its hydrogen, xenon and deuterium numbers, and its second remarks.
- Gloos's copper measurement, Pearle and Squires' full paper, Layton and Miller beyond searching its text, and the experimental shape of carbon's jump.
- Titles and page numbers in the reference list, except where I opened the paper.
- Whether any known gravity theory could have the drag described in part 6.
