# Referee's report

**26 December 2026. One hostile AI referee, with its own code.** For part 1 I read only PROOF.md and the papers. No specialist has checked any of this.

**Verdict.** The algebra and nearly every number hold. The headline needs two repairs: Theorem 1's bracket is infinite as written, and "atoms jump by themselves" needs one more assumption than the README lists. It's a sound, short consequence of known pieces. It earns a paragraph or two in the note, not a paper.

## Part 1. The proofs

| Claim | Verdict | What I found |
| --- | --- | --- |
| Lemma 1, trade-off at each w and k | **KNOWN, correct** | Rebuilt K = 8 pi² G²/c³ from the action. A 512-point coloured-noise matrix gives 829.380 against 829.380 from the spectrum |
| Lemma 2, golden rule | **PROVED, for the stated response** | 2/5, 1/(10 pi²), the size of T_ij and "Im R is A/2" all come out. In a toy with coloured noise the rate follows the kick spectrum at the oscillator's own frequency, not its average |
| Theorem 1 | **FALSE as written, PROVED once repaired** | The bracket runs over all k and grows like k², so it's infinite. Both sides must be cut to one band of k |
| Theorem 1, level-noise version | **PROVED** | The same formula from scratch |
| Theorem 2, p² only | **PROVED, for undamped waves and N a positive measure** | See below. The growth can be as slow as a power of a logarithm |
| Theorem 3 | **PROVED** | C = 5.929 a⁴, J >= 3.329/a⁴ |
| Corollary, moving matter | **PROVED, if N depends on k alone** | 4/15 is right |

**Lemma 1.**

- It needs the whole history of the wave part of h to be a classical record. The published theory says so: its weights are over histories of the metric.
- It uses only (box h)^TT, which doesn't depend on coordinates. Initial data don't matter.
- For noise that changes in time the matrix form holds, but K |dT|²/N(w, k) doesn't. My example gives 894 against 590 from the averaged spectrum. "Steady" is a real assumption.
- For other noise with a finite spread it holds for small dT, and that's all the golden rule needs.

**Theorem 1: the bracket.** For a small system k² sqrt(F_t) grows like k, so the integral grows like k². At wt = 10⁴ it's 11, 40, 2,600 and 250,000 for k up to 2, 10, 100 and 1,000 times u. Matter isn't small at those k, so (1) fails there. The scripts already cut it to half to 1.5 times u, so the numbers are safe.

**Theorem 1: what it really limits.** The trade-off fixes the *average of the up and down rates*, (Up + Down)/2. It becomes a limit on Up only if Down - Up is Einstein's tiny graviton rate. If matter also loses energy in some other way at the same frequency, Up can be zero.

- This isn't a trick. Watch an oscillator's lowering operator instead of its position. The record has the same signal and the same noise, the trade-off holds, and the ground state never moves (`referee_friction.py`: 0.0 gained, against 0.15).
- Models that add such friction exist: classical-quantum dynamics that settle to a thermal state ([2504.10587](https://arxiv.org/abs/2504.10587), [2604.02484](https://arxiv.org/abs/2604.02484)) and collapse with friction ([1408.6446](https://arxiv.org/abs/1408.6446), [1408.6460](https://arxiv.org/abs/1408.6460)). The published gravity theory has none.
- How much friction would hide the kicks? For level noise about 10^37 per second in xenon and 10^54 in deuterium, which is absurd. **For any noise at all, only about 100 per second in xenon. Nobody would notice that.** For deuterium it's 10^17 per second.

**Theorem 1: other attacks.**

- *Damping.* A rate gamma replaces 1/t. The product falls by 21 at gamma = 10^-10 w and by 1,300 at 0.1 w. So the README is right that dying waves don't help unless they hardly oscillate.
- *Expansion.* Not proved. A wave's frequency drifts, so F_t isn't the right line over a Hubble time. Noise built from the curved wave operator could follow the drift, so I expect the flat result to within small factors, not better.
- *Do the waves gravitate?* **This is the weakest physical step.** Each wave's energy is positive, and in the full equations it gravitates at second order. But waves made from nothing need a matching term in the noise at that order, or the total isn't conserved. The published theory doesn't work out that term. The authors do use the summed energy themselves, and say it "would rule out the theory" at constant strength. So the step is fair, but it's an assumption.
- *Is q bounded?* q <= 3.58 is very generous.
- *Spikes and delta functions in N* can only add wave energy. The part of N that isn't a function doesn't weaken the trade-off.
- *Narrow lines.* For one sharp transition sqrt(g) integrates to zero. The any-noise bound needs a continuum, such as ionisation. The text should say so.

**Theorem 2.** N = 0 on the cone is covered. So are delta functions: one at p² = 0 makes the energy grow as t². So is N running as 1/log or log. A principal value, or an N that goes negative, isn't covered. It isn't the spectrum of any real noise, so the setting rules it out, but renormalised couplings can do exactly that. The quantity in (a) grows only like a power of a logarithm for N = |x| ln^1.5(1/|x|): from 18 to 11,000 as time runs from 10² to 10^34. **So Theorem 2 alone excludes nothing in practice.** Theorem 1 does that work.

**Theorem 3.** The electrons and nuclei in an atom heat separately, and the total is at least the rigid-atom figure used. The copper factor is right: 10^50.0 at 3 angstroms, and 10^38.0 for the wave part.

**Which assumption does the most work?** In order: (1) matter's only loss to gravity is Einstein's; (2) the waves gravitate; (3) Einstein's coupling holds at 10^-12 to 10^-14 m; (4) for "any noise", exact linearity to one part in 10^37 or so.

## Part 2. Numbers and quotations

| Number | Theirs | Mine |
| --- | --- | --- |
| Hydrogen, 14 to 100 eV: level, any | 29.7, -2.4 | 29.7, -2.4 |
| Hydrogen, 14 to 1,000 eV | not given | **35.5, +2.5** |
| Xenon | 63.7, 28.9 | 63.7, 28.9 |
| Deuterium | 74.9, 37.9 | 74.9, 37.9 |
| Least blur from the 28 micrometre line | 8 micrometres | **11 to 14** (8 to 10 on their reading) |

(Powers of ten too much.)

- **Hydrogen "passes" only because the sum stops at 100 eV.** Carry it to 1,000 eV, where k times the Bohr radius is still 0.3, and it fails by 10^2.5.
- **The event limits hardly matter.** For xenon and deuterium the ceiling used is half the graviton rate (7 x 10^-28 and 1 x 10^-21 per second), not the "limit used" column (3 x 10^-32 and 4 x 10^-36). Turned round, any noise makes each xenon K electron jump about 50 times a second, and each deuteron break up 10^17 times a second. **That deuterium exists at all is enough.** No detector is needed.
- **Hydrogen's 10^-16 per second** has a real source. Cosmic rays ionise diffuse clouds at (1.7 to 10.6) x 10^-16 per second per molecule, with upper limits down to 0.4 x 10^-16 ([1111.6936](https://arxiv.org/abs/1111.6936)). Noise can't do more. Use 10^-15 to be safe.
- **Xenon's 10^4 per tonne-year** is defensible. XENONnT's whole 1 to 140 keV fit has about 3,700 events in 1.16 tonne-years ([2207.11330](https://arxiv.org/abs/2207.11330), table I), so 41 to 60 keV must hold fewer than 3,200 per tonne-year.
- **SNO** is right: 3361 + 300 - 298 neutrons, 254.2 days, 40% efficiency, from [quant-ph/0411019](https://arxiv.org/abs/quant-ph/0411019).
- **The 28 micrometre line.** The heating rate is in [1108.1345](https://arxiv.org/abs/1108.1345), eq (2). The unblurred excess, 10^2.7, is right. The 8 comes from exp(-2k²l²), the noise "as blurred matter feels it", with everything at k = u. The field's own energy goes with exp(-k²l²). That gives 11 at k = u and 14 over the band used. So 8 is safe but not the best estimate. It also rests on level noise and on no friction.
- **LISA Pathfinder and the separate N(k).** The scaling holds: 10^-12.0, so 10^15.9 becomes 10^3.5 to 10^4.0, depending on which way the cubes pointed. It only closes the escape if N ignores frequency. A slow pattern with w = k v and a wave with w = c k are different points, so it's the still-against-travelling tie again.
- **Copper.** Vinante and Ulbricht take 10 pW/kg and get 4.6 x 10^-12 m. The 2.1 x 10^-12 here uses 100 pW/kg. Say so.

**Quotations.** All those I checked in 2605.05375, 2402.17844, 2511.10738, gr-qc/9302028 and the October post are word for word. Two readings need care.

- *Opposite directions.* Fair, but soften it. 2402.17844 says "can run to infinity" and that the direction "depends on the initial value". 2605.05375 gives no direction. "Seem to pull in opposite directions" is right. "The authors use running in two opposite ways" is too strong.
- *2611.17642.* PROOF.md says Regime III is needed to beat the floor. For one object Regime II is enough: its noise "is then unrestricted".

## Part 3. What's already known

No earlier example of the exact product found. I searched arXiv, INSPIRE citing lists (2203.01982, 2412.04839, 2511.10738, gr-qc/9302028, gr-qc/9304037) and the web on 26 December 2026. The pieces are all known, and three are missing from the README:

- **Pearle and Squires, PRL 73, 1 (1994), and [quant-ph/0001041](https://arxiv.org/abs/quant-ph/0001041).** Bound states excited by themselves as a test of classical noise, including K electrons in germanium. This is the closest relative of the matter half. I opened the second, not the first.
- **[Diosi and Lukacs, gr-qc/9304037](https://arxiv.org/abs/gr-qc/9304037)** (abstract only). Karolyhazy's waves make charges radiate, "excluded by common experimental situations". [2306.10094](https://arxiv.org/abs/2306.10094) then escapes by dropping the wave equation.
- **Quantum limits on measurement (Braginsky, Caves, Clerk).** Read-out noise times back-kick at each frequency is Lemma 1. The "energetic quantum limit" ([gr-qc/9907057](https://arxiv.org/abs/gr-qc/9907057)) is a similar product for detectors: less noise costs more light energy. Theorem 1 is that trade-off, plus the energy of a driven wave, plus Cauchy-Schwarz.

Stochastic electrodynamics is the useful contrast. There, classical noise of exactly the vacuum's strength is balanced by radiation loss, so Up = D - A/2 = 0. The record's extra kick is what upsets the balance here.

## Part 4. Verdicts and wording

| Claim in the README | Verdict |
| --- | --- |
| 1. A floor on wave energy times spontaneous excitation | **PROVED** with the wording below, not as it stands |
| 2. Its size | **NUMERICAL**, confirmed, but the hydrogen row is misleading |
| 3. p² only | **PROVED**, for positive N and undamped waves |
| 4. Shared N(k), 10^50 | **PROVED** bound, **NUMERICAL** size, confirmed |
| 5. Wave part's own N(k), 10^38 | **PROVED** for N of k alone, confirmed |
| 6. Heat alone, 2 x 10^-12 m | **KNOWN**, with the condition in PROOF.md, section 4. State it in the README too |
| "If three ordinary things hold" | **FALSE.** It needs a fourth |

**Fixes, with wording.**

1. Theorem 1: "Let W be any band of k in which the system is small (k times its size well below 1). Then q (Up + Down)/2 >= (R_H³/6 pi²)(K/10 pi²)(t/t_H) [ integral over w, and over k in W, of k² u² sqrt(g F_t) ]². If matter loses energy to gravity only at Einstein's rate A, the left side is q (Up + A/2)."
2. README, a fourth bullet: "matter doesn't lose energy to gravity faster than Einstein says". And in the escapes table: "**Friction.** A record that also cools matter can leave ground states alone. For a noise with a sharp hole, about 100 per second would hide xenon's kicks. For level noise it would take 10^37."
3. Hydrogen: extend to 1,000 eV or write "misses by 10^2.4 if we stop at 100 eV".
4. Replace the "limit used" column with "ceiling used", and add: "Any limit would do. Unless the noise is this quiet, deuterium couldn't exist."
5. Theorem 2: add "for N a positive measure", and "the growth may be only logarithmic, so this isn't a limit by itself".
6. Least blur: "about 11 micrometres (8 if only the noise that blurred matter feels is counted)".

**Is it worth anything?** Modestly, yes. A specialist would find each step familiar. What they might not have noticed is that a wave's own noise and a nucleus's stability meet at one frequency, so scale-dependent strength doesn't separate them. **It belongs as one short paragraph under "Strength that changes with distance" in the note, using the level-noise numbers,** with the any-noise case mentioned as needing more assumptions. Not its own note.

## Part 5. The blind report, and how the two fit

Parts 1 to 4 were finished and saved before I opened `blind/`. I read and ran its script (it passes), then redid the main numbers in `scripts/referee_blind.py`.

### Verdicts on the blind report

| Claim | Verdict | Why |
| --- | --- | --- |
| Its Theorem 1, S_phi + S_f >= hbar \|chi\| | **PROVED**, with its assumption 3. KNOWN in substance | Its time-local form is Tilloy and Diosi's. It's the arithmetic-geometric step on the product trade-off |
| Its Theorem 2, heat in any thermal state | **PROVED**, for forces that don't depend on velocity | Each pair of levels gains energy on balance from classical noise, so extra noise only adds heat. The step that lets noise depend on frequency is the useful addition |
| Copper, 0.049 W/kg at 6 fm | **NUMERICAL**, confirmed | 0.049. KNOWN in substance: Vinante and Ulbricht already "rule out the earlier Diósi guess" of 10^-14 m |
| Carbon-12, 1.6 x 10^-15 per second | **NUMERICAL**, confirmed | 0.8 to 1.6 x 10^-15 for my shapes. **Quote 6.8 x 10^-16**, the least for any shape inside 4 fm |
| Light-cone row, 5.3 x 10^-22 | **FALSE as derived.** The number is still a safe lower limit | See below |
| "Gamma/(16 n)" | **FALSE unless n is well below 1/8** | See below |
| "No Lorentz-invariant version survives" | **PROVED only after the repair below,** and only if the response is smooth near p² = 0 | It used the light-cone row |
| Carbon needs a blur above 3.9 nm | **NUMERICAL**, reproduced, but fragile | It rests on Einstein's response at nanometre wavelengths and gamma-ray frequency together. Cut the response in frequency too and it goes |
| The 1 micrometre survivor | **NUMERICAL.** It passes every test listed, but not a neutron star test nobody has done | See below |

**The light-cone slip.** The floor limits the average of the up and down rates. On the cone the floor equals half Einstein's emission rate, and that's exactly what the ordinary quantum vacuum has. So Up can be zero. The report left out the "- A/2" that PROOF.md keeps. With n quanta per mode in the waves, the right formula is

Up >= Gamma [n + 1/(16 n) - 1/2] = Gamma (4n - 1)²/(16 n).

It's zero at n = 1/4. The conclusion survives another way: just beside the cone the response is real and large, like 1/p². That part alone gives 6 x 10^-21 per second or more, ten times the figure quoted.

**What this says about PROOF.md.** Quiet atoms need roughly the energy of zero-point waves. The "any noise" rows are, within a factor of about 100, a quarter of a quantum per mode at nuclear or X-ray frequency. A sceptic will say that nobody knows why ordinary zero-point energy doesn't gravitate either. That's the best objection to Theorem 1, and the note must raise it.

**Borexino.** The limit is right and safe.

- 1,329 events is the count after muon, neutron and position cuts, in 488 live days and 100 tonnes. That gives 7.0 x 10^-36 per nucleus per second.
- The state decays by a 4.44 MeV gamma, far above the 3 MeV threshold. The energy scale was set with gammas at 2.2 and 4.9 MeV, which sit either side of it, to 1% at the centre and 4% at 3 metres. So quenching for gammas is already in the scale, and it's small.
- Carbon count: 4.5 x 10^30 per 100 tonnes of C9H12. Correct.
- Cuts that could remove a steady signal cost a factor of about 1.4 in time, already counted. Even an efficiency of 1% leaves a gap of 10^18.

**Linked noise (2611.17642).** The floor on the *sum* fails if the kicks are linked to the field's noise. The *product* form, for the total loss, still holds. The published action has no such link. Once the metric's history is fixed, what's left is exp(-dT D0 dT/2) and a phase, with no term that joins the kick to the noise. So the floor holds for the published theory, and for one whose strengths run. It doesn't hold for every classical theory.

**Friction.** Same hole as in part 1. If the field's own noise is kept below Borexino's limit, about 10^5 extra downward jumps per second would hide carbon (10^6 on the tighter limit). The state's own rate is 1.7 x 10^13. So carbon-12's gap of 10^20 is much easier to hide than it looks. Copper is different: friction there must balance the kicks at millikelvin temperatures, which means a bath at least as cold.

### Where the two answers disagree

**1. "Running can't help is FALSE" against "10^50 and 10^38". Both are right, about different things.** The blind report counts LIGO, Pathfinder, interference and heat, and not wave energy at that point. Then strength that goes as k² does fix LIGO against angstrom blobs (heat 4 x 10^-16 W/kg). PROOF.md adds wave energy. If the waves share that k² strength, I get 10^55 times the critical density, in line with its floor of 10^50. If the waves have their own N(k), motion leaves 10^38. If the wave strength also depends on frequency, neither applies. Then Theorem 1 or nuclei must do the work. The sentence to use:

"Letting the noise strength run removes the clash between LIGO and heat if atoms are only known to be smaller than 3 angstroms. It doesn't remove the clash with wave energy, if waves share that strength. And it doesn't remove heat at all if Newton's law holds inside nuclei."

**2. The survivor (1 micrometre) against "8 to 37 micrometres". No contradiction.** The first limit assumes level noise near the light cone. The survivor's noise has a hole there: it falls as |p²| towards the cone, and is a further 10^17 quieter at 28 micrometres.

| Test of the survivor | Result |
| --- | --- |
| 28 micrometre hydrogen line | Passes: 1.2 x 10^-27 per second against 1.4 x 10^-14 |
| Theorem 1 | Obeys it, with travelling waves at 5 x 10^-9 of critical |
| Motion at 370 km/s | Passes. The corollary needs N(k) alone, and this N depends on frequency |
| Energy of still-field noise | **Undecided.** Its size is 7 x 10^4 times critical, but in Newtonian gravity (grad Phi)² counts as *negative* energy. Neither agent's rules settle it. PROOF.md counts only waves, so on equal terms it passes |
| **Coldest neutron star** ([1901.07998](https://arxiv.org/abs/1901.07998), below 42,000 K) | **Unresolved, and dangerous.** Its loss peaks at 3 micrometres. By the report's own copper formula the star could absorb up to 4 x 10^25 W, against 3 x 10^20 W given off. It passes only if collisions inside are slower than about 10^-9 seconds. My pressure (10^34 Pa) is a round figure |

So it survives the tests both agents used. It isn't shown to be viable. Write "a survivor of these tests", never "passes every test".

**3. 10^-11 or 10^-10 W/kg.** The source says 10 pW/kg, which is 10^-11. PROOF.md allows ten times more. Keep 10^-10 as "ten times what the source quotes", because the note already uses it, and say so each time. Blur limits: 4.6 against 2.1 picometres. Copper's gap: 5 x 10^9 against 5 x 10^8. Nothing turns on it.

### Which argument to use

**The heat floor in copper.** It's one line, needs one measurement and one length, and uses no cosmology, no wave energy, no golden rule and no sharp-hole reasoning. It's also the one most nearly known already. Carbon-12 has a bigger number, but friction hides it more easily. Theorem 1 of PROOF.md needs the most assumptions, so it comes last, for the gap between picometres and micrometres.

**Theorem, for the note:**

> *Suppose matter feels gravity only through a classical field phi = chi T + n, linear in the matter T. Let the noise n have spectrum S_phi(w, k), of any form. Let S_f be the extra loss of coherence once the field's history is given, not linked to n. Then S_phi S_f >= hbar² |chi|²/4, and so S_phi + S_f >= hbar |chi|. For slow matter under Newton's law, that is at least 4 pi hbar G/k² at every frequency below ck. A cold solid whose nuclei lie within a radius a then gains at least 3 hbar G/(2a³) watts per kilogram, however the noise strength runs.*
>
> *Assumptions: linear theory; Newton's law down to a; the loss is noise and not friction; forces that don't depend on velocity.*

**Table, for the note:**

| Test | Least effect, for any noise function | Seen | Too much by |
| --- | --- | --- | --- |
| Heat in copper, nuclei within 6 fm | 0.049 W/kg | under 10^-11 W/kg; we allow 10^-10 | 5 x 10^8 |
| Carbon-12 lifted to 4.44 MeV, any shape within 4 fm | 7 x 10^-16 per second | under 7 x 10^-36 | 10^20 |

Then one sentence: "So running alone doesn't help. Gravity's pull must also fade below about 2 picometres, where nobody has tested it. Between there and about 10 micrometres, noise that is level near the light cone still fails, if gravitational waves gravitate and matter has no extra friction."

The 6 fm radius for copper needs a source. So does the claim that the noise isn't linked: cite the action.

**Credit due.** Tilloy and Diosi for the floor. Oppenheim, Sparaciari, Soda and Weller-Davies for the trade-off. Vinante and Ulbricht for the copper limit and for excluding a nuclear-sized cut-off. Layton and co-authors, who say in 2307.02557 that heat already excludes cut-offs below 10^-15 m. Fabiano and co-authors for time-local floors. Jones, Pearle and Ring, and Pearle and Squires, for nuclei and atoms as tests. What's ours is small: any dependence on frequency and wavelength, any thermal state, and the carbon-12 number.

**Not proved to be absent from the literature.** We found no earlier example of the frequency-independent heat floor or the carbon-12 number in the searches listed in part 3. Those weren't aimed at carbon-12, and the blind agent calls its own search thin.

## What I didn't check

- Penington's thread, Pearle and Squires' own paper, and the full text of gr-qc/9304037.
- The blur folder's force limits and its 10^15.9.
- The survivor's copper viscosity beyond repeating the formula, and any real neutron star calculation.
- Relativistic or many-electron corrections for xenon, and a real deuteron wavefunction. Expect small factors.
- Any calculation of how the strengths really run.
- The fixes proposed here. They're new text, and nobody has refereed them.
