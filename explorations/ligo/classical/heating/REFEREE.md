# Referee's report on the heating claim

**26 December 2026. A hostile AI referee. Part 1 was worked out, and its code written, before I opened `REPORT.md` or `blur/REFEREE.md`. No specialist has read it.**

## Verdict

**The heat in solids holds. The contradiction with LIGO is real if the noise is equally strong at every scale. A short paper led by heat is sound, and is better than one led by sodium.** Four things must change:

1. **The formula isn't new.** The sum over particles with no cross terms is in Piccione's 2511.00644, Section II and Table I, for the same loss term. What's ours is the number for this theory at LIGO's strength.
2. **"Heats every solid" is too strong as a theorem.** The loss term always puts energy in. Whether the solid ends up hotter also depends on what the field carries away. That drain exists on paper, and I estimate it's far too small.
3. **"Rubidium mass; rescale for the material" is wrong.** Watts per kilogram don't depend on the material at all.
4. **The picokelvin figure of 5 x 10^10 must not be used.** The author of `REPORT.md` is right and `blur/REFEREE.md` is wrong.

I also confirm a second route, which needs no gravitational waves: LISA Pathfinder's noise limit against heat in solids.

| Item | Theirs | Mine | Verdict |
| --- | --- | --- | --- |
| Heating formula | ħ²K(α−β) Σ ∫\|∇m_i\|²/M_i | the same, and checked numerically to 6 figures | Holds |
| 45/(4π) | 3.581 | 3.580986 | Holds |
| 3 Å, LIGO's cap | 590 W/kg | 594 W/kg | Holds |
| 1 Å, LIGO's cap | 1.4 x 10^5 W/kg | 1.44 x 10^5 W/kg | Holds |
| Gap at 3 Å and 1 Å, against 10^-10 W/kg | 6 x 10^12, 1.4 x 10^15 | 5.9 x 10^12, 1.4 x 10^15 | Holds |
| Pathfinder's cap instead of LIGO's | 60 and 10^4 | 59 and 1.4 x 10^4 | Holds |
| Noise fall-off needed, LIGO to 1 Å | length^0.9 | length^0.89 (3 Å: 0.77) | Holds |
| Picokelvin cloud at 3 Å | 5 x 10^10, or 6 to 56 | 37 kicks per atom in 2.8 s, so tens | 5 x 10^10 is wrong |

## Part 1. My own derivation

### (a) The heating

The loss term is −Kγ∫d³x [m(x),[m(x),ρ]], with γ = α−β. The mass density m(x) is a function of the positions of all the particles. So it commutes with every potential, and with every magnetic term. Only kinetic energy feels it, and [f,[f,p²]] = −2ħ²|∇f|². For any interactions and any state:

**d⟨H⟩/dt from the loss = ħ²Kγ Σ_j (1/M_j) ⟨∫|∇_j m(x)|² d³x⟩**, summed over every particle j, with ∇_j the slope with respect to that particle's position.

- **Atoms closer than 2a.** No cross terms, because kinetic energy has none. I checked two interacting particles with overlapping masses on a computer: 0.828915 both ways.
- **Electrons and nuclei moving separately.** Every term is positive, so any can be dropped. For a group of particles A whose mass m_A moves with the group, Cauchy–Schwarz gives a sum of at least ∫|∇m_A|²/M_A, with M_A the group's total mass.
- **Centre defined by the nucleus.** This only raises the heating, to ∫|∇m_A|²/M_nucleus. Checked: 0.7140, against 0.6347 for the group bound.
- **Electrons shared between atoms.** Count the nuclei alone. They hold 99.97% of the mass. If instead the mass sat on the electrons, it would sit on particles that are lighter and just as point-like, so the heating would be larger.
- **A bound from total mass density alone doesn't exist.** If atoms overlap into a perfectly smooth total, that total has no slope, yet each atom still heats. The bound needs m(x) to be a sum of shares, each moving with its own nucleus. That assumption must be stated.

**The cleanest statement is per kilogram, and has no material in it.** If each share stays within a of its centre, the loss puts in at least ħ²Kγ(45/4π)/a⁵ watts per kilogram.

### (b) Does the field reduce it?

**In the linear theory, no loss or noise term can. Only friction could, and gravity's is far too weak.** Four separate points:

- **Matter and field together always gain energy, unless something is added to drain it.** The joint evolution is linear and has no memory. The back-reaction conserves the total on average. The loss term adds the formula above, and field noise adds more (if the field's kinetic energy is positive). My toy model agrees: 101.00 gained against 101.00 predicted.
- **Integrating out the field only adds loss.** Equation (99) of 2605.05375 gives the loss at each frequency and wavelength. The extra term is never negative when α > 3β. This includes the memory effects. Extra random forces can't cool a body in a thermal state.
- **Matter can hand heat to the field, and a damped field can get rid of it.** 2510.07402 shows a quantum oscillator settling down beside a damped classical one. So "unavoidable" is false as a general theorem. But the drain works only through gravity's own pull. To hold a solid at 10 mK against this heating, atoms would have to lose speed at about 200 per second (0.007 per second at 300 K). Gravity's radiation drag, GMω²/c³, is about 10^-33 per second. The theory's waves can build up over time, which could raise that. Even a build-up over a whole day of cooling, at the frequency of a solid's vibrations, leaves the drain more than 10 powers of ten short. This is an estimate. I didn't derive it. An added friction of 200 per second would stop free atoms within milliseconds, and clouds coast for seconds.
- **Damping the waves doesn't rescue LIGO's side either.** LIGO's cap assumes waves have piled up since the early universe. If waves died within about 20 hours the cap would be loose enough at 3 Å. But LIGO sees mergers whose waves travelled for a billion years.

**On Oppenheim's worry.** His words: "when you integrate out the classical system, you don't get Markovian or even linear evolution on the quantum system (it is only linear and Markovian on both systems)". The bracket answers most of it. The energy rate can be read off the joint evolution at each moment, without integrating anything out. If the field starts out independent of the matter, the matter's own evolution is linear too, though it has memory. His worry stands for the full theory, where gravity acts on itself. We have no result there.

**One gap in equation (99).** It has a term in the average density that doesn't cancel for fast motion. It vanishes for slow matter, by about (speed/c)². So the claim must stay within slow matter.

**What the papers say about energy:**

| Paper | What it says |
| --- | --- |
| 2203.01982 | Heating limits "are not in themselves very strong, since fundamental decoherence effects can be made arbitrarily weak". But "one trades energy production in the classical system with energy production in the quantum system". "On expectation, the total energy could be preserved, and the back-reaction can even slow down the flow of energy, but it's unclear if this is enough." It suggests a friction term in the field, and warns it "could run afoul of precision tests" |
| 2307.02557 | Constant couplings with the least-loss kernel are "in tension with heating experiments" if Newton's law holds below 10^-15 m. It says friction can be added, and doesn't |
| 2402.17844 | Without a cut-off, measurement-based models "are ruled out". Theirs "does not reduce to a Lindblad equation if the gravitational degrees of freedom are integrated out" |
| 2511.10738 | "we expect anomalous heating bounds in the quantum degrees of freedoms [34] to give the most stringent bound". Energy isn't conserved, and needn't be. |
| 2605.05375 | Never mentions heating of matter. Integrating out the field leaves a loss "always larger than the original decoherence term" |

No version conserves energy.

### (c) The bound

**Holds.** Let u = (a²−r²)/6, so −∇²u = 1 and u = 0 at the edge. Then M = ∫m = ∫∇m·∇u ≤ ‖∇m‖‖∇u‖, and ‖∇u‖² = ∫u = 4πa⁵/45. A density that jumps at the edge has an infinite left side, so it's covered. Equality needs m ∝ a²−r². The density needn't be positive.

### (d) The measurement

- **1801.06857** measured nothing. It quotes Pobell's textbook for "100pW/kg" and takes off radioactivity and muons (Nazaretski et al., 2004) to get "roughly 10^-11 W/kg".
- **A traceable source:** 2109.14980 names it. It's a 17 kg copper stage (Gloos et al., 1988) cooled to microkelvins. The steady heat leak was about 1 pW per mole, or 15 pW/kg. Muons and radioactivity should give about the same. They take 10 pW/kg as unexplained. I didn't open Gloos, Pobell or Nazaretski.
- **What's fair:** 10^-10 W/kg. It's ten times looser than the unexplained part.
- **Would it notice 10^12 times more?** Yes. At 3 Å the copper stage would make 10 kW. It would never have cooled.
- **Limits nobody can argue with:**

| Object | Limit on extra heat | Gap at 3 Å |
| --- | --- | --- |
| Copper lump that warms less than 1 K an hour | 0.1 W/kg | 6 x 10^3 |
| CUORE: 742 kg of crystal near 10 mK, 3 µW of cooling at 10 mK (1904.05745) | 4 x 10^-9 W/kg | 1.5 x 10^11 |
| Whole Earth, 47 TW | 7.9 x 10^-12 W/kg | 7.5 x 10^13 |

At 594 W/kg a copper lump would warm by 1.5 K every second.

### (e) Which size of atom?

- **Rutherford scattering** puts an atom's charge, and the inertia that recoils, within femtometres.
- **Neutron diffraction** sees nuclei as points that wobble. In cold copper the wobble is 4.3 picometres (value quoted in 2109.14980). The wobble doesn't matter anyway, because the formula doesn't depend on the spread of a wave packet.
- **X-rays** see electrons, which are only 0.02% of the mass.
- **None of these measure where gravity acts.** Gravity itself is tested only down to tens of micrometres. A theory could blur it over larger distances, but that adds a new length.

So **3 Å is a safe upper limit, 1 Å is reasonable, and 5 femtometres is the honest value.** Lead with 3 Å. Don't headline 10^36: the authors expect the linear theory to fail at such short distances. The gap closes only if a exceeds **0.11 micrometres** (LIGO) or **0.7 nanometres** (Pathfinder).

### (f) The released cloud

**The 5 x 10^10 is an average that the experiment couldn't see.** At 3 Å each atom gets at least 13 kicks a second, about 37 in 2.8 s, each worth metres per second. The atoms would vanish from a millimetre-sized picture. So the real test is whether atoms survive. The gap is tens at 3 Å and about a thousand at 1 Å. The paper gives no count of lost atoms. `REPORT.md` has this right, with 6 to 56 at 3 Å.

Lost atoms in a trap are a better cold-atom test. I confirm 8 x 10^4 at 3 Å, from the 6,050 s lifetime in 2106.07414.

## Part 2. The folder and the sources

`verify.py` runs and passes. Its physics agrees with mine. Its author worked without the referee's answer, so this is a real second check.

**Fixes needed in `REPORT.md`:**

1. **Credit for the sum.** 2511.00644 says the energy gain "can be computed (in all three cases) as a sum of single particle contributions", because the potential commutes with the loss. Its Table I gives the formula for our loss term. The formula there is for a fixed blur shape per particle. Call the many-body formula KNOWN. Its equation (B13) also evaluates the same integral for the shape a²−r². That gives 45/4π in other units, though not as the least value for a fixed radius.
2. **2603.29230 is understated.** The report has "LIGO and LISA Pathfinder noise limits. No heating limit." The paper says that when its limits are "naively combined, one finds that the original Oppenheim et al. model is observationally excluded". This is an earlier published clash with LIGO, using coherence. The draft paper credits it properly. The report should too.
3. **Name the copper stage** and add 2109.14980. It also argues that this formula works in solids, and that the test probes noise up to about 10^12 Hz.
4. **"Can anything cancel it? No, within this equation."** Add that the field could drain heat, and why it's too weak.
5. **"Averaged over histories, it leaves the equation above."** True only for slow matter. Say so.
6. **"With the mass in the nucleus, where it really is, the gap is about 10^36."** Move it out of the opening.
7. **Penington.** His thread is dated 7 March 2024, and I could open only its first post. The two sentences quoted from later posts need a second check. 2511.10738's report of it is right.
8. **Oppenheim's blog** also names the ways out he sees: "friction or a new length scale". Quote that. His chart carries a line for Penington's argument, and "if it holds, the window closes".

I checked 24 quotes and numbers by machine against the papers' text. 22 matched. I confirmed the other two (the "5 Å" of 2611.38148) by eye, as the symbol is encoded differently.

**Fixes needed in `blur/REFEREE.md`, "The draft paper":**

- 5 x 10^10, 1.3 x 10^11, 1.2 x 10^8 and 10^34 don't stand as experimental gaps. Nor does "short by".
- "Smooth jelly doesn't heat inside" is wrong for matter made of atoms.
- "It nearly works without LIGO", using cold atoms, falls too. Heat in solids replaces it, and does work.
- Its suggested wording for the draft must not be used.

**Has anyone published this?** We found no earlier example of a heating limit on this theory set against LIGO's cap or Pathfinder's. I searched on 26 December 2026:

- arXiv's listing (nine searches) and the web (three searches).
- Semantic Scholar's citing papers for 2511.10738 (8 papers), 2605.05375 (1) and 2603.29230 (3). Its limit blocked me for 2511.00644 and 2203.01982. INSPIRE's search returned nonsense.
- The newest: 2612.39828 (23 December), 2611.38148, 2611.17260, 2605.12172 and 2604.08024. None does it. 2611.17260 uses the same 10^-11 W/kg on three other models of decoherence.
- Oppenheim's posts of 10 August, 1 October, 26 November and 23 December 2026, and his test suite on GitHub. The suite lists "anomalous heating" and "gravitational wave detectors" as tests, and has no result for this theory that mentions heating.

The idea is in plain sight, and the authors say they expect it. Someone may be writing it now.

## Part 3. What the paper should say

**Lead with heat in solids. Keep sodium as the direct test of interference.** Heat wins even with sodium's own assumption: if mass may sit anywhere within 4 nm, the gap is still 10^7, against 640. Sodium still earns its place. It tests superposition directly and doesn't use a sum over atoms. It also needs less change in strength to escape.

It's worth writing, as a short note. It settles how the published window depends on the choice of volume, for constant strength. It isn't a refutation of the authors' theory, because they don't expect constant strength.

**These words need no new claim, but the two routes together deserve one fresh check before release.** The drain estimate in (b) is mine and nobody has checked it.

### Title

> **Heat in solids and the two-constant theory of postquantum gravity**
> *If its noise is equally strong at every scale, solids should give off hundreds of watts per kilogram*

### Abstract

> Oppenheim's postquantum theory keeps gravity classical by adding random noise. LIGO limits that noise from above. In this theory, quieter gravity must disturb matter more, and the disturbance gives matter energy. We put a number on that heat for the theory's local, linear, two-constant version, for slow matter. We assume that the noise is equally strong at every scale, and that each atom's mass lies within 3 ångströms of its centre. LIGO's limit then makes any solid gain at least 590 watts per kilogram. Cold copper shows less than 10⁻¹⁰, so the two disagree by a factor of about 6 × 10¹². LISA Pathfinder's limit, which involves no gravitational waves, disagrees by about 60, or 10⁴ at 1 ångström. The interference of sodium clusters disagrees with LIGO by about 640, assuming only that a cluster's mass stays inside the cluster. The authors have said they expect heating to give the strictest limit, and the heating formula was known. We found no earlier example of these numbers. The theory survives if its noise grows enough at short distances, which its authors think may happen, or if gravity can't feel mass on scales below about 0.1 micrometres.

### Theorem

> **Theorem (heat from the loss term).** *Let particles of mass M_j have the energy H = Σ_j (p_j − q_j A(x_j))²/2M_j + V, where V is any function of the positions and spins. Let the mass density m(x) be a function of the positions. Then the loss term in (1), with α > β, changes the mean energy at the rate*
> ħ²K(α−β) Σ_j (1/M_j) ⟨∫|∇_j m(x)|² d³x⟩, *which is never negative.*
> *Suppose also that the particles split into groups, that m(x) is a sum of shares, and that each share depends only on its own group's positions and moves with them. Let each share hold its group's whole mass M_A and vanish beyond a distance a from some centre. Then the rate is at least* ħ²K(α−β) · (45/4πa⁵) · Σ_A M_A.
>
> *Proof.* m(x) commutes with V and with A, so only the kinetic energy counts, and [f,[f,(p−qA)²]] = −2ħ²|∇f|² for any function f of position. This gives the first formula. Kinetic energy is a sum over particles, so there are no cross terms. Within a group the slopes add up to minus the slope of m_A in x, since the share moves with its group and no other share depends on it. By Cauchy–Schwarz, Σ_j|∇_j m|²/M_j ≥ |∇m_A|²/M_A. Last, let u = (a²−r²)/6 about the centre, so −∇²u = 1 and u = 0 at r = a. If ∫|∇m_A|² is finite then M_A = ∫∇m_A·∇u, and Cauchy–Schwarz with ∫|∇u|² = 4πa⁵/45 gives ∫|∇m_A|² ≥ 45M_A²/(4πa⁵). If it's infinite there's nothing to prove. ∎
>
> We assume states for which these averages are finite. The rate per kilogram doesn't depend on the material. In a solid each group can be one nucleus. The electrons can only add heat, and they hold 0.03% of the mass or less.

### Assumptions

> 1. The theory is the local one with two constants, taken to first order, and matter is slow.
> 2. Its strength is the same from LIGO's 10⁷ metres (or Pathfinder's few centimetres) down to 1 to 3 ångströms, and from 25 hertz up to the vibrations of a solid, about 10¹³ hertz.
> 3. For LIGO: the transverse noise is positive, so α−β ≥ ⅔α, and waves have built up since the early universe. For Pathfinder: only positive transverse noise, through equation (102) of 2605.05375.
> 4. Each nucleus's mass, as gravity feels it, lies within a of the nucleus, and the total is the sum.
> 5. Nothing drains the heat. The theory's own route is gravity acting back on matter. We estimate that it is more than 10 powers of ten too weak. That's an estimate, not a proof.

### Credits

> The authors saw this coming. In 2022 they noted that small losses need large noise, so that limits on heating limit the noise too (2203.01982). In 2023 they wrote that heating and noise together give "an experimental squeeze" (2307.02557). In 2025 they wrote that they expect heating "to give the most stringent bound" (2511.10738), and in October 2026 Oppenheim called it "the problem I worry about most". Banks, Peskin and Susskind raised the problem in 1984. The heating formula for this kind of loss is known from collapse models, and Piccione states it as a sum over particles and finds the blur shapes that heat least (2511.00644). Adler and Vinante (1801.06857) and Vinante and Ulbricht (2109.14980) set heat in cold solids against collapse models. Hirotani and Matsumura (2603.29230) found the original model "observationally excluded" when interference and gravitational-wave limits are "naively combined". Penington set LIGO against particle collisions in 2024. We add the least heat for this theory at the strength LIGO and Pathfinder allow, for any arrangement of mass within a.

### Ways out

> **Strength that changes with distance.** This is the main one. The disturbance of matter must be weaker at atoms than at LIGO's wavelengths by 6 × 10¹² at 3 ångströms, or 1.4 × 10¹⁵ at 1 ångström. As a steady power of distance that is length^0.8 or length^0.9, over 16 to 17 powers of ten. From Pathfinder's few centimetres down to 1 ångström it is 10⁴, or length^0.5. The authors argue that the noise may grow at short distances, which is the helpful direction, and say that "further work is needed". Known one-loop running is far too small.
>
> **Blurred gravity.** If gravity feels only mass smeared over more than about 0.1 micrometres, the heat fits LIGO's limit. For Pathfinder's limit 0.7 nanometres is enough. The theory then has a new length and isn't local.
>
> **Friction.** Oppenheim mentions it. To hold solids at 0.01 kelvin it would have to slow each atom at about 200 per second, and free atoms coast for seconds.
>
> **Separate strengths.** If the noise in waves and the noise in the Newtonian pull are unrelated, LIGO says nothing about solids. Pathfinder still does.
>
> **The full theory.** Gravity acting on itself may change the answer at short distances. We have no result there.

### Changes to the present draft

- "A growth of about 640 would be enough" is **FALSE** for the theory as a whole. It's enough for sodium only.
- "Heating. We haven't used it" goes.
- "More than about 15 nm" is for sodium. Heat needs about 0.1 micrometres.
- Don't write "closes the window" or "ruled out" without "if the noise is equally strong at every scale" in the same sentence.

## Remaining doubts

- **The jump in scale.** LIGO to atoms is 17 powers of ten. This is the whole weakness of the paper, and it's bigger than for sodium. Pathfinder's route shortens it to about 9.
- **Pathfinder at 3 Å has a gap of only 59.** It holds against 10^-10 W/kg and is 590 against 10^-11. My own rough value for its cap is half theirs, which would double the gap. I used theirs.
- **The drain.** My estimate uses ordinary radiation drag. The theory's response to matter has a stronger resonance than Einstein's, and I didn't solve it.
- **CUORE's figure** divides one stage's cooling power by the crystal mass. Good to a factor of a few.

## What I didn't check

- Gloos et al., Pobell's book and Nazaretski et al. I read them only through 1801.06857, 2109.14980 and an abstract.
- Whether equation (99) is right. I used it as printed.
- LIGO's conversion from wave energy to 1/α. I confirmed only that 2608.23477 has 7.5 x 10^-10 and 2.6 x 10^-10.
- The sodium factor of 640, the one-loop running, and Bound C in `REPORT.md`.
- Panella's thesis, and Penington's thread after its first post.
- Oppenheim's test-suite paper, beyond a word search of its repository's text files.

## Code

- `scripts/referee_checks.py`: the formula for two interacting particles, the least value 45/4π, and the oscillator pair. About 2 seconds.
- `scripts/referee_numbers.py`: every number above.

One slip: I ran a git version query by accident. It changed nothing.
