# Referee's report

**26 December 2026. A hostile AI referee. Part 1 was worked out before I opened this folder. No specialist has read it.**

## Verdict

**The numbers hold, and so does Pathfinder's part. Four wordings need fixing, one escape is missing, and one earlier paper needs more credit.**

I also found something bigger, about the draft paper rather than this folder. See "The draft paper".

| Claim | Verdict | Theirs | Mine |
| --- | --- | --- | --- |
| Quiet noise makes Pathfinder's cubes jitter | Holds | assumed | derived, and simulated |
| Loss is R²/N at each k | Holds with a definition added | R²/N | R²/N, if N is the noise matter feels |
| Gaussian, 37 micrometres, sodium | Holds | 10^6.2 | 10^6.2 (10^6.6 if waves simply add energy) |
| Gaussian, 37 micrometres, Pathfinder | Holds | 10^17.0 | 10^17.0 (10^17.4) |
| Gaussian, 10 micrometres | Holds | 10.8 and 19.2 | 10.8 and 19.2 |
| Gaussian, 1 micrometre | Holds | 18.8 and 23.2 | 18.8 and 23.2 |
| Any shape, 40 steps | Holds, and more widely than claimed | 10^4.2 and 10^15.9 | the same, even for R from -10 to 10 |
| No blur, Pathfinder, mass in nuclei | Holds | 10^30 | 10^30.8 |
| Largest Gaussian blur | Holds | 34.7 to 37.1 micrometres | 33.2 to 35.9, separate code |
| Largest 1/(1 + k²l²) blur | Holds | 28.3 to 30.9 | 26.8 to 29.9 |
| The old "39 micrometres" was wrong | Holds | 27 published | 27, read from Table 11.4 of the thesis |

The two readings differ by 2.55, from their two ways of counting the waves. For the any-shape row I used their force templates, which my own force fit supports for two shapes. I didn't rerun the 160-step floor (10^4.1 and 10^15.9).

## 1. Does quiet noise shake Pathfinder's cubes?

**Yes.** Let P be a body's total momentum and m(x) its mass density, as operators. The loss term in the action gives

d<P²>/dt = 2 ħ² K (alpha - beta) x the average of the integral of (dm/dx)².

This is exact for a free body in any state, with any motion inside it. The loss term has no memory, so the force noise is white, down to millihertz.

- **The field's own noise doesn't cancel it.** The authors integrate the fields out and get a loss "always larger than the original decoherence term" (2605.05375).
- **Feedback and back-reaction don't cancel it.** I simulated two bodies that measure and pull each other. The recoil and the field noise add up, to 1%.
- **Comparing two cubes doubles it.** The noise is local, so separate cubes shake independently.
- **The data are fair to use.** The 1.74 fm/s²/rtHz is the measured total, so it's a ceiling.

**What the authors say.** 2605.05375, 2402.17844 and 2511.10738 use Pathfinder only as a ceiling on the metric's noise. They don't mention the recoil. Three things are already published:

- 2603.26075, equation for S_FF and its figure on classical-quantum gravity: both halves, with Pathfinder's limit on each. It smooths the mass over the whole 46 mm cube.
- 2603.29230, equations 19 to 24 and 49, and figure 5: recoil in the gap between two bodies, with limits from both sides for LIGO and Pathfinder.
- 1606.04581: the same recoil for collapse models.

## 2. Is R²/N right?

At each k, positivity needs loss x noise to be at least (source strength)². Suppose matter sources the field with strength a and feels it with strength b. Then R = ab. If the field's true noise is n, the noise matter feels is N = b²n, and the loss is a²/n = R²/N. So it's right **if N is the noise as matter feels it**. The true wave noise is N/b². For b up to 1 that's larger, so the energy bound still stands. If b could exceed 1 at short wavelengths the bound would weaken, but matter would then feel short waves more strongly than Einstein's theory says.

Under version (b), "blurring the field that matter feels, both ways", the field itself keeps white noise. Its own energy has no limit. The table counts only the part that matter can feel. The README must say so.

## 3. Is the energy limit fair when the excess is this big?

**Yes, as a contradiction. No, as a real energy.** At 10^17 times critical density the waves are still tiny ripples, so the linear wave sum is safe. What fails is the assumed expansion. Solving for it:

- If waves add energy, today's expansion rate would be 4 x 10^5 times too fast.
- If only their pressure counts, expansion would stop within about 10^-8 of a Hubble time.

Either way the theory fails.

## 4. Attacks on the any-shape bound

- **R above 1, or negative:** gains at most 5%. The balance and the bound are both linear in R, and a negative stretch costs as much as a positive one.
- **Changes between 1 mm and 1 m:** those lengths supply 0.4% of the sum. Nothing to gain.
- **Long tails:** covered, since any R on the grid is allowed.

## 5. Which escapes are real?

**The tie between wave noise and still noise isn't forced once the noise depends on wavelength.** From the action's appendix, the loss for still matter is

16 pi² G² [alpha/3 + (alpha - 3 beta)/6] = 8 pi² G² (alpha - beta).

The first term belongs to a constraint that doesn't travel. The second belongs to the scalar part, which can. **Neither is the gravitational-wave part.** That part has the same alpha only because the plain theory has two constants. Give it its own N(k) and it can be quiet at short wavelengths. The price is lost interference between different sideways stresses, which are minute in slow matter. That's a separate escape from "travelling is quieter than still", and the README has it only as a line.

Scalar waves would remain, with noise at least 1/3 of 1/(alpha - beta). Whether they carry positive energy isn't settled (`classical/README.md`, claim 5). So the energy argument isn't complete for them.

| Escape | Real? |
| --- | --- |
| Noise that depends on speed as well as wavelength | Yes. The main one |
| Separate noise for the wave part | Yes. Understated |
| Waves die within seconds | Yes, on paper. I get 4.5 s and k^1.7 too |
| Waves don't gravitate | Yes, on paper. I didn't check the magnetic-field estimate |
| The noise only just began | Yes. About 300 years |
| Shape, separate lengths, running with wavelength alone | No |

## 6. Fixes needed

1. **Define N.** Add: "N is the noise as matter feels it. If matter also feels the field through a blur, the field's own noise is larger, and its energy is larger still. We count only the part matter can feel, which favours the theory."
2. **Escape 5.** Replace with: "**The wave part has its own noise.** The loss for still matter comes only from the scalar and constraint parts of the action, never from the gravitational-wave part. The plain theory ties them through one constant. A theory whose noise depends on wavelength needn't. Scalar waves would remain, and the sign of their energy isn't settled."
3. **Size of the excess.** Add: "These factors extend today's expansion to energies where it couldn't hold. They measure how badly the theory misses. They aren't a real energy."
4. **Any shape.** "any blur shape that only ever weakens gravity" can become "any blur shape, even one that strengthens or reverses gravity at some lengths".
5. **Credit.** In the table, 2603.29230 also has "jitter from the loss term, and limits from both sides with LIGO and Pathfinder". Add 1606.04581 (recoil in Pathfinder, for collapse models) and 2511.00644 (which blur shape heats least).
6. **"The same paper limits that to 27".** The arXiv paper gives only 38.6. The 27 is in its supplement, the thesis (Table 11.4) and 2611.38148. Say which.
7. **`prediction.toml`.** The lower edge, 0.07, holds only if the noise is cut off by the same function as the pull (N = R). Louder short-wavelength noise removes it, because LIGO sees only long waves. Add "and noise cut off by the same function" to `expect` and `fails_if`.
8. **`classical/README.md` claim 9** needs its correction there too.

**Credits I opened:** gr-qc/9302028 does have the same squeeze in outline, for Karolyhazy's model. It's described fairly. So are 2602.19377, 2611.38148, 2603.26075, 2511.10738 and 2605.05375.

**Earlier work on the final claim.** I found no earlier example. I searched arXiv's listing and the web on 26 December 2026 for postquantum or classical-quantum gravity with heating, cold atoms, smearing, LISA Pathfinder, wave energy and short-range force.

## The draft paper

**Sodium isn't the strongest test of the unblurred theory, even with no assumption about where the mass sits.**

**Pathfinder can't show that.** If the mass may sit anywhere inside the cube, its bound is empty, by a factor of 10^7. If the cube is a smooth solid with faces 0.1 nanometres sharp, the contradiction is only a factor of about 1.3, and vanishes for softer faces. The 10^30 needs mass in nuclei. Bulk heating has the same gap: smooth jelly doesn't heat inside.

**A cloud of cold atoms can.** Take a free atom of mass m, with its mass anywhere within a distance a of its centre. Then

d<P_x²>/dt is at least 2 ħ² K (alpha - beta) x 15 m² / (4 pi a^5).

*Proof.* Along each line in the x direction the density is zero at both ends. Integrate by parts against half of (l² - x²), where l is half the chord, and use Cauchy-Schwarz. If the density jumps at the edge, the left side is infinite. The parts may move, because the formula in section 1 is exact and the bound holds for every arrangement.

A 2015 experiment (1407.6995) found that rubidium-87 heats at 20 +/- 30 pK per second. I allow 80. At LIGO's largest noise the theory gives:

| Where the atom's mass is | Heating | Short by |
| --- | --- | --- |
| Anywhere within 0.25 nm | 10 K/s | 1.3 x 10^11 |
| **Anywhere within 0.3 nm** | **4 K/s** | **5 x 10^10** |
| Anywhere within 1 nm | 0.01 K/s | 1.2 x 10^8 |
| In the nucleus | 10^24 K/s | 10^34 |

So **640 becomes about 5 x 10^10**, with an assumption of the same kind: the mass stays inside the object. It needs no superposition, no grating model and no wave-packet volume.

**It nearly works without LIGO.** 2605.05375 shows that the scalar noise times (alpha - beta)/2 is at least 25/18 for every beta, and that Pathfinder caps the scalar noise at 10^-55. The cold atoms need at least 5 x 10^-56 (0.3 nm) or 1.3 x 10^-55 (0.25 nm). With mass in nuclei, Pathfinder contradicts itself by 10^20. That uses no waves and no tie between parts.

**Is it published?** I found no paper that does this for this theory. The pieces are known. 1605.01891 uses the same experiment against collapse models. 2301.08378 has the recoil formula and mentions cold atoms, for a related model. 2602.19377 says heating "would be divergent" without smearing. 2511.10738 expects heating "to give the most stringent bound". 2402.17844 got a floor of about 10^-54 from caesium atoms, with a volume of 10^-40 m³, which is already 10^13 above LIGO's limit now.

**What the draft must change:**

- "A growth of about 640 would be enough" is **FALSE** for the theory as a whole. Use: "A growth of about 640 would satisfy the sodium clusters. Cold atoms would need about 5 x 10^10 at 0.3 nanometres."
- "**Heating.** We haven't used it." Use: "**Heating is stronger.** The same loss term kicks free atoms. Wherever an atom's mass sits within 0.3 nanometres of its centre, a rubidium cloud would warm at about 4 K per second at LIGO's limit. The measured rate is 20 +/- 30 pK per second. That is a gap of about 5 x 10^10. One AI derived this, and nobody has checked it."
- "Blurred gravity" should add: "Heat in cold matter needs more than about 70 nanometres."
- The introduction shouldn't suggest that sodium gives the strongest limit. What it does give is a direct test of interference, and of the authors' wave-packet rules.

Theorem 1 and the 640 aren't affected.

**The cold-atom bound is mine, so it needs a fresh referee before anyone uses it.** Attack these first: whether 80 pK/s is a fair ceiling, the size of 0.3 nm, and whether anyone has published it.

## What I didn't check

- The X-ray limit, the magnetic-field conversion and the neutron-star method.
- The force limits for the other four shapes, and the 160-step floor.
- The fit that sets how much wave energy today's expansion allows. I used about 0.3 of critical density from `classical/fit.csv`.
- The sign and size of the scalar waves' energy.
- Whether the full nonlinear theory behaves like its linear action.
- `proposals.jsonl` beyond the third entry, which holds: the kick is real, and the factor is 10^30.8.

## Code

- `scripts/referee_numbers.py`: Pathfinder, sodium, wave energy, best shapes. Written blind.
- `scripts/referee_jitter.py`: the recoil simulation, and positivity.
- `scripts/referee_atoms.py`: cold atoms, the scalar-only test, and the expansion check.
- `scripts/referee_force.py`: my own torsion-balance fit. Needs `THESIS`. Takes 85 seconds.
- `scripts/referee_anyshape.py`: R above 1 and below 0. Uses their templates.
