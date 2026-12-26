# Does the theory's loss term heat atoms more than we see?

**Yes, by a huge margin, if the noise is equally strong at every scale.** At the strength LIGO forces on it, the two-constant theory must heat ordinary matter by at least 1.4 × 10⁵ watts per kilogram, even if each atom's mass is spread as kindly as possible over 1 Å. Real matter shows less than 10⁻¹⁰. The gap is about 10¹⁵. If the mass may sit anywhere within 3 Å, it's still about 580 watts per kilogram, and a gap of 6 × 10¹². Lead with that one.

*Corrected on 26 December 2026 after [the referee's report](REFEREE.md). The author of the draft paper made the changes, not this report's author, and nobody has rechecked them. Old wordings that were wrong are kept and marked. The figures here use LIGO's cap rounded to 2.4 × 10⁻⁶⁷. With the unrounded 2.44 × 10⁻⁶⁷, 590 becomes 584. The draft paper uses that.*

**The famous picokelvin experiment is not the right test.** Its limit assumes many tiny kicks. Here the kicks are rare and violent, so the atoms would vanish from the picture instead of warming up. Counting lost atoms in a trap (gap 2 × 10⁶ at 1 Å) or measuring heat in solids is sounder.

**Heating trouble for this kind of theory is well known, and LIGO has been set against a limit from the other side before.** We found nobody who had put a number on heating for the two-constant theory at LIGO's strength. Searched 26 December 2026.

This was worked out blind, from equation (1) and LIGO's cap only. The last section compares it with an earlier referee. Run `scripts/verify.py` (about 7 seconds).

## 1. The heating

Equation (1) is the master equation dρ/dt = −(i/ħ)[H,ρ] − Kγ∫d³x [m(x),[m(x),ρ]], with γ = α−β and K = 8π²G²/c³. The mass density m(x) commutes with itself and with every potential, but not with momentum: [P, m(x)] = iħ∇m(x). So

- d⟨P²⟩/dt from the loss term = 2ħ²Kγ ∫d³x ⟨|∇m|²⟩
- for an atom of mass M, the centre gains energy at **ħ²Kγ ∫⟨|∇m|²⟩ / M**.

**For many particles** the total energy grows at ħ²Kγ Σ_j ⟨∫|∇_j m|²⟩ / M_j, a sum with no cross terms. **KNOWN:** Piccione (2511.00644, Section II) says the energy gain "can be computed (in all three cases) as a sum of single particle contributions", and Table I gives the formula for this loss term, for a fixed blur shape per particle. An earlier version of this report credited him only with the best shape.

Status: PROVED within the slow-matter equation, given a finite ∫|∇m|². For point masses the rate is infinite. Two simulations agree with it: an exact density matrix (to 0.02%), and random kicks on two bound, moving parts (to within 5% noise).

LIGO's 1/α ≤ 2.4 × 10⁻⁶⁷ and α ≥ 3β give γ ≥ 2.8 × 10⁶⁶. The stricter LIGO prior multiplies every gap below by 2.8.

**Can anything cancel it?** No loss or noise term can, within this equation. **But the field could carry heat away.** "Heats every solid" would be too strong as a theorem: a damped classical field can drain a quantum oscillator beside it (2510.07402). Here the drain works only through gravity's own pull. To hold a solid at 10 mK, atoms would have to lose speed at about 200 per second (0.007 at 300 K). Gravity's radiation drag is about 10⁻³³ per second, and even a day's build-up leaves it more than 10 powers of ten short. That is the heating referee's estimate. **Superseded:** [REFEREE-5.md](../REFEREE-5.md) shows that for matter that conserves energy and momentum the field's pull is exactly Einstein's, so there is no build-up and only gravitational radiation is left, at most about 10⁻¹⁹ per second at 10¹³ Hz. The author of the draft paper read that argument and agrees.
- *Metric noise.* Averaging over a noisy field adds JA⁻¹J ≥ 0 to the loss. Section V D of 2605.05375 finds the same: the final loss is "always larger than the original decoherence term". Its own heating is 10³⁸ times smaller at 1 Å (β = 0).
- *Correlation of noise and state.* It belongs to the state given one history of the field. Averaged over histories, it leaves the equation above **for slow matter**. (FALSE as first written, without "for slow matter": equation (99) of 2605.05375 has a term in the average density that vanishes only as (speed/c)². The fifth referee adds that it vanishes exactly for matter that conserves energy and momentum.)
- *Feedback and Newtonian pull.* The cross term is ½(aSa − bSb), a pure phase. That is the ordinary Newtonian energy. It moves energy between motion and potential but adds no loss and no cooling.

## 2. The least heating

**Bound A (PROVED).** If all the mass lies within a of the centre, then ∫|∇m|² ≥ (45/4π) M²/a⁵.
Proof: let w = (a²−r²)/6, so −∇²w = 1 in the ball and w = 0 on its edge. If ∫|∇m|² is finite, m vanishes on the edge, so M = ∫m = ∫∇m·∇w ≤ ‖∇m‖‖∇w‖, and ‖∇w‖² = 4πa⁵/45. Equality holds for m ∝ a²−r².

**Bound B (PROVED here, but KNOWN).** If only the average squared mass radius s² is given, ∫|∇m|² ≥ 35/(18√3 π) · M²/s⁵ ≈ 0.357 M²/s⁵. The best shape is (1−r²/3s²)². Piccione has this shape and constant already (2511.00644, Table I and eq. B13). It needs no sharp edge. Averaging over positions of the parts keeps it true, because x^(−5/2) is convex.

**Bound C (PROVED).** Kicks harder than ħk_c come at a rate of at least 2KγM²[1/V − k_c³/6π²], with V = 4πa³/3.

- **Moving parts:** the bounds hold for each arrangement of the parts, so for any average over them, whatever binds them.
- **Heat taken up inside:** total momentum doesn't care about internal forces, so the centre still gets the full amount. Anything inside is extra. By Cauchy–Schwarz it's never negative.
- **Size of the wave packet:** it doesn't matter. The loss depends on two positions, not on the packet, and the simulation shows the same rate for packets five times wider. Spreading the mass over the packet would need a non-linear rule, which isn't this equation.

| a | J/s per atom | rise per axis, K/s | kicks per second | W/kg |
|---|---|---|---|---|
| 5 fm (nucleus) | 67 | 3 × 10²⁴ | 3 × 10¹⁵ | 5 × 10²⁶ |
| 1 pm | 2 × 10⁻¹⁰ | 1 × 10¹³ | 4 × 10⁸ | 1 × 10¹⁵ |
| 1 Å | 2 × 10⁻²⁰ | 1 × 10³ | 360 | 1.4 × 10⁵ |
| 3 Å | 9 × 10⁻²³ | 4 | 13 | 590 |
| 1 nm | 2 × 10⁻²⁵ | 0.01 | 0.36 | 1.4 |

The top rows are absurd. They mean the linear theory has already failed, not that atoms do this.

**Which a?** All but about 0.02% of rubidium's mass is in a nucleus a few fm across, so 5 fm is the honest value, and there the gap is about 10³⁶. Don't lead with that: the authors say "the short distance behaviour of the theory is not well understood" (2511.10738). The electrons don't rescue it: with a generous 100 (Bohr radii)² for their summed ⟨r²⟩ (our estimate, not sourced), s is only 1.3 pm. A very cautious a is the whole atom, up to 3 Å. Anything larger adds a new blurring length, and then the noise is no longer equal at all scales.

## 3. Which measurement?

**Free-falling rubidium, 1407.6995.** The paper says the refocused cloud "constrains the heating rate for ⁸⁷Rb to 20 ± 30 pK/s". The supplement shows this is M d⟨v²⟩/dt / k_B for one axis, from a width of 120 ± 40 µm. We recover 20. At 95% (198 µm, the range used in 1605.01891) we get 103 pK/s. Allowing no starting width gives 130, which is the fair ceiling.

*Would it have seen this heating?* Not as warming. At 1 Å one kick carries about 3 K of energy, and the atom flies off at metres per second. The fitted cloud is 0.1 mm wide. If you divide the predicted rate by 130 pK/s you get 8 × 10¹², but at the strength that limit "allows", an atom is kicked 2 × 10⁻¹⁰ times during the flight. No atom would show it. **So the 10¹² figure should not be quoted.** This holds for any layout of the mass: kicks gentle enough to stay in view (0.5 mm/s) come at most 8 × 10⁻¹² times a second per atom, because |m(k)| ≤ M.

What the experiment does show is that atoms survived 2.9 s. At LIGO's strength each would be kicked about 1,000 times at 1 Å, or 39 times at 3 Å. So it does clash with LIGO, but the loss would only have to fall by about 1,500 (1 Å) or 56 (3 Å) for half the atoms to survive, and by 150 or 6 for one in a thousand. The paper doesn't give a count of missing atoms.

**Trapped single atoms (cleanest with cold atoms).** 2106.07414 holds ⁸⁷Rb in tweezers 0.8 mK deep with a 1/e lifetime of 6,050 s at 4 K. Any larger kick loses the atom, so the loss rate is below 1.7 × 10⁻⁴ per second, whatever causes it. Laser cooling pulses every 10 s can't bring back a lost atom. Caesium tweezers in 2403.12021 last 22.9 minutes.

**Heat in solids (strongest).** 1801.06857 says rates of "10⁻¹⁰ W/kg are attained in low temperature experiments" and puts the unexplained part at "roughly 10⁻¹¹ W/kg". Earth as a whole gives off 6.4 × 10⁻¹² W/kg. A solid keeps all the energy, so rare kicks don't matter. We use the raw 10⁻¹⁰. We read these through that paper and didn't open the cryogenic source it cites.

**A traceable source for it.** 2109.14980 names the experiment: a 17 kg copper stage (Gloos and others), cooled to a few microkelvins. Its steady heat leak was "of the order of 1 pW/mol, corresponding to about 15 pW/kg". Cosmic muons and radioactivity should give about the same, and the paper takes 10 pW/kg as unexplained. It also argues that such tests probe the noise at "the THz scale", about 10¹² Hz. So the equal-strength assumption has to reach that far in frequency too.

**Others.**
- Trapped condensates: 1409.5388 finds 0.6 ± 0.5 nK/s left over in caesium. It needs a full energy audit, so it's less clean.
- Cantilevers and LISA Pathfinder (2002.09782, 1606.03637): they sense a force on a large body, where the answer depends on surfaces and atomic layout.
- Neutron stars (1901.05477): strong but model-dependent, because the matter is nearly uniform and only upper limits on temperature exist.

## 4. The contradiction

Factor by which LIGO's least noise loss exceeds what is seen:

| a | lost atoms (tweezer) | heat in solids (10⁻¹⁰ W/kg) |
|---|---|---|
| 5 fm | 2 × 10¹⁹ | 5 × 10³⁶ |
| 1 pm | 2 × 10¹² | 1 × 10²⁵ |
| 1 Å | 2 × 10⁶ | 1 × 10¹⁵ |
| 3 Å | 8 × 10⁴ | 6 × 10¹² |
| scaling | a⁻³ | a⁻⁵ |

The tweezer factor falls to 1 at a = 4.4 nm. The solids column needs a to be about an atom's size or less. The interference limit from sodium clusters is a factor of 640 (our note, Section 3; not rechecked here). Both columns beat it at any sensible a, and neither needs a superposition.

**What it rests on**
- *Equal strength at every scale.* This is the weak point. LIGO's waves are 10⁷ m long and atoms are 10⁻¹⁰ m. If the matter loss weakened as length^0.9 over that range, the solids gap at 1 Å would close. The tweezer gap needs only length^0.4.
- *The tie α−β ≥ ⅔α.* It comes from positive transverse noise. It is special to the two-constant theory.
- *Linear theory, slow matter.* The authors expect non-linear effects at short distances. At 5 fm that objection is serious. At 1 Å the field is very weak, but the noise at 1 Å may still depend on what happens lower down.
- *Averaging over the field gives a linear equation.* True for equation (1). Oppenheim questions it for the full theory (below).

## 5. Has someone done this?

**In parts, yes.** Exact passages from sources we opened:

- **Oppenheim's group expects it.** 2511.10738, Section 4: "Here, we expect anomalous heating bounds in the quantum degrees of freedoms [34] to give the most stringent bound." It adds: "It is unclear to what extent measurements from the LHC, or from considerations of anomalous heating, directly constrain D (the coupling to tensor modes)." No number is given.
- **Heating plus noise as a squeeze.** 2307.02557, end of Section 7: "coherence and heating experiments can be used to upper bound the inverse Lindbladian coefficient D₀⁻¹, which gives a lower bound on D₂ via the decoherence diffusion trade-off. Hence, when combined, it is possible to get an experimental squeeze on CQ theories." And: "theories with a cut-off below 10⁻¹⁵ m are inconsistent with experiments due to excess heating". That second line is for the Diósi–Penrose kernel.
- **The same idea earlier.** 2203.01982, Discussion: "heating constraints which place bounds on D₀(x,x′) place additional constraints on D₂(x,x′)". It also says these are "not in themselves very strong, since fundamental decoherence effects can be made arbitrarily weak". LIGO's cap removes that freedom, if strength is equal at all scales.
- **LIGO against another limit.** Geoff Penington, public thread, 7 March 2024, set an LHC argument (D₂ at least 10⁻⁶⁴) against LIGO (10⁻⁶⁵): "So there doesn't seem to be any parameter space that isn't excluded." He called it handwaving. **The words quoted here from his later posts are unchecked:** the referee could open only the first post, and we haven't seen the rest. The report of his argument in 2511.10738 is right. 2511.10738 sharpens LIGO's side to 10⁻⁶⁸ and says this "leaves little apparent room". **This is the closest earlier work, and it has our conclusion.**
- **2402.17844, Section VI.** For caesium: "at best we should imagine that the mass of the Cesium atom can be localised to within the diameter of the atom in each arm", so V = 10⁻⁴⁰ m³, with the nucleus at 10⁻¹⁵ m in two directions. This is coherence, not heating. Section VIII says of the older models: "Without a cut-off, which in some models can be as large as the proton radius, such models are ruled out."
- **2605.05375, Section V.** It keeps "a viable window of roughly four and a half orders of magnitude" and never mentions heating of matter. "With scale-independent couplings, this would rule out the theory" is said there of the total energy in waves.
- **Oppenheim's blog, 1 October 2026.** "Heating. The problem I worry about most was first raised by Banks, Peskin and Susskind". "Whether this happens in PQG is unclear, because when you integrate out the classical system, you don't get Markovian or even linear evolution on the quantum system". "If the theory produces too much energy, it will be ruled out by observation." He names the ways out he sees: "There are several possible ways out, such as friction or a new length scale." Of Penington's argument, his chart says "if it holds, the window closes".
- **1811.03116, Section VI.** With a short-range kernel "there may be significant anomalous heating". It suggests turning the coupling down at short distance.
- **2603.26075, end of Section III.** "In [28], the bound a ≳ 10⁻¹³ m was given using roughly similar logic applied to anomalous heating." This is for its own lattice model.
- **2611.38148 (November 2026).** Limits the *blurring length* of related models from both sides, 5 Å to 1.7 mm for one shape, using emission of radiation and gravity tests. It doesn't use LIGO or the two constants.
- **2602.19377 and 2511.00644 (Piccione).** Least-heating shapes and neutron-star limits for related models. Bound B is his. So is the sum over particles, and equation (B13) evaluates the same integral for a²−r², which is 45/4π in other units, though not as the least value for a fixed radius.
- **2301.08378, Section on heating.** Uses "Lack of single lost atoms" for strong, rare kicks. Our lost-atom argument is that idea applied here.
- **2603.29230.** LIGO and LISA Pathfinder noise limits, set against an earlier interference limit: when they "are naively combined, one finds that the original Oppenheim et al. model is observationally excluded". So a clash with LIGO was already published, using coherence. It has no heating limit. (An earlier version of this report said only "LIGO and LISA Pathfinder noise limits. No heating limit", which undersold it.)
- **1605.01891.** Limits a different model (CSL) with the picokelvin data. No gravity theory.
- **Panella's thesis (INSPIRE), Section 4.3.7.** Says a toy version "would be ruled out by experiments", from LISA Pathfinder and coherence, and warns not to take the estimate at face value.

**What would be ours, if anything:** the numbers. A lower limit on heating for the two-constant theory at LIGO's strength, holding for any mass layout within a, and set against lost atoms and heat in solids. Also the warning that the picokelvin figure doesn't apply. The formula, the sum over particles, the best-shape idea, the lost-atom idea and the squeeze all have earlier owners. We found no earlier example of the combined number.

**Searched:** arXiv listings, the web, Oppenheim's blog, one GitHub project, and Semantic Scholar's citing papers for 2605.05375, 2511.10738, 2203.01982, 2603.29230, 2307.02557 and 1706.01856. Its lists for 2402.17844, 2403.08912 and 1605.01891 came back empty, so papers citing those could be missed. We read 2403.08912 only by word search: it covers noise ceilings, and never mentions heating.

## What would change our mind

- A calculation in the full theory showing the matter loss weakens faster than length^0.9 between LIGO's scale and 1 Å.
- A proof that averaging over the field does not give equation (1) for slow atoms.

## Compared with the earlier referee, afterwards

Everything above except the "any layout" sentence, the survival factors and the citation labels was written before I opened `blur/REFEREE.md`. I added those after reading it. That file has its own cold-atom bound.

**We agree on:** the recoil formula, the constant (its 15/4π for one axis is our 45/4π for three), the predicted rates (4 K/s at 0.3 nm, 10 K/s at 0.25 nm), that nothing cancels the kicks, that packet size doesn't matter, and that we found no earlier paper doing this for this theory.

**We disagree on what the picokelvin cloud shows.** The referee divides 4 K/s by 80 pK/s and gets 5 × 10¹⁰ at 0.3 nm, then says cold atoms "would need about 5 x 10^10" of growth. That treats the heating as a gentle warming. At 0.3 nm it is 13 kicks a second, each worth about 0.3 K. Weaken the loss by 56 and half the atoms are never kicked, so the cloud looks normal. **For that experiment alone the factor at 0.3 nm is between about 6 and 56, less than the 640 from sodium.** The 5 × 10¹⁰, and the 10³⁴ for nuclei, shouldn't be used. The 80 or 130 pK/s ceiling hardly matters beside this.

**The conclusion survives with other data.** At 0.3 nm, tweezers give 8 × 10⁴ and solids give 6 × 10¹², so sodium still isn't the strongest test.

**Its test without LIGO needs the same change.** 2605.05375 gives scalar noise × (α−β)/2 ≥ 25/18, and Pathfinder caps the scalar noise at 10⁻⁵⁵. Cold clouds and tweezers don't reach that. Heat in solids does: it passes the cap by about 60 at 3 Å and 10⁴ at 1 Å. So the theory clashes with Pathfinder and heat in solids without using waves, with less room at 3 Å.

**Bulk heating and "smooth jelly".** The referee says smooth jelly doesn't heat inside. True for a rigid continuum. For matter made of separate atoms the total energy gain is a sum over atoms with no cross terms, because each atom's momentum shifts only its own share of m(x). Neighbouring atoms can overlap into a smooth total and still heat. So the solids bound needs only that each atom's mass stays within a of its own centre.

**One credit it has that we lacked:** 1606.04581, recoil in Pathfinder for collapse models. We didn't open it.
