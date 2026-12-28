# Scout D: tabletop gravity tests, and the fine-structure constant

**28 December 2026.** One agent, one method each, unrefereed. Nobody else has checked any of this.

| Verdict | Fair chance | Problem | Fails | Why |
| --- | --- | --- | --- | --- |
| **SMALLER** | about 85% for a short note; under 5% for anything big | [Q0506 · Is electromagnetism's strength different across the sky?](../areas/early-universe.md#q0506) | 2 (and 3) | We traced the "about 4" against "about 2" in an afternoon, reproducing both to two figures. It comes down to how significance was counted and a few modelling choices. Specialists already distrust the dipole. |
| **SMALLER** | about 60% for a short design paper | [Q0278 · Can a gravity entanglement test put up with wobbles?](../areas/gravity-quantum-tests.md#q0278) | 3 | A textbook echo removes the run-to-run position demand completely. The source's own group published that tool in 2020. |
| **NO** | under 5% | [Q0941 · Do rival quantum gravity theories predict different entanglement?](../areas/gravity-quantum-tests.md#q0941) | 1 and 3 | Being done theory by theory, by several groups. For most rivals the answer is set by the ordinary force law. |
| **NO** | under 5% | [Q0305 · Does gravity make large objects pick one place?](../areas/gravity-quantum-tests.md#q0305) | 2 and 3 | The source's own equation has no critical mass. A short argument extends that to any rigid body. |

**None is a GO.** The best is Q0506, as a small finished note, not as days of work.

## Q0506: SMALLER, and mostly answered here

**Where it is asked.** 2203.06142, "Current Status of the α Dipole": one group gets 3.9σ, another 2.3σ from "essentially the same dataset", and "the origin of the difference between these significance levels is unclear".

**Done already**
- King and others (1202.4758) found 4.1σ in 293 archival systems from the Keck and VLT telescopes.
- Martins and Pinho (1701.08724, section VI and table VII) added 20 newer, purpose-made measurements with much smaller errors. They say themselves that the old data alone still give over 4σ, the new data alone give nothing, and the two together give 2.3σ.
- Wilczynska and others (2003.07627) combined the old set, a 2015 reanalysis, the same newer list and 4 X-shooter values. The arXiv version says 3.68σ. The review quotes 3.9σ, which we could not check against the published version.
- The bigger question, how good the evidence is, already has published answers. 1207.6223 did a Bayesian comparison allowing opposite biases in the two telescopes, and found weak support for that sceptical reading. 1409.4467 found that long-range wavelength errors can explain the VLT values, though correcting them only moved the VLT-only dipole from 2.3σ to 2.1σ. 2112.05819 says 27 better-calibrated measurements disagree with the dipole at about 4σ, or about 2.5σ without the single most precise one. 2207.05765 says the two datasets are "discrepant". 2512.14441 uses radio lines towards two objects to limit any dipole to about 1 part per million, against the claimed 8 to 10.

**What's left.** Only the bookkeeping question as worded. We found no published trace of it.

**Who else.** The authors of 2203.06142 promised a complete reanalysis of nearly all the spectra "soon". We found no sign it has appeared. A Zenodo record of 12 December 2026 (10.5281/zenodo.25087923) says the dipole "survives an independent out-of-sample test" from VLT to Keck. See below.

**Killer test, run.** `D-alpha-dipole.py`, on the public table of 295 values (293 used), the 20 newer values and the 20 values from 1510.02536. We left out the X-shooter values: their average has an error of 73 parts per million, so they carry almost no weight.

| Data and choice | Size (ppm) | Significance | Published |
| --- | --- | --- | --- |
| Old 293, dipole only | 10.2 ± 2.0 | 4.1σ (likelihood curve), 4.4σ (chi-squared) | 10.2, 4.14σ |
| Old 293 + 20, likelihood curve for the size alone | peak 5.7 | **2.33σ** | 5.6 ± 1.8, 2.3σ |
| The same 313 numbers, usual chi-squared test (3 parameters) | 6.5 ± 1.7 | **3.15σ** | |
| The same, plus a constant offset | 6.7 ± 1.7 | 3.37σ | |
| The same, plus the 2015 reanalysis | 7.1 ± 1.6 | **3.69σ** | 7.0 ± 1.6, 3.68σ |
| As the last row, but with King's extra 9 ppm error on the 20 | 9.2 ± 1.9 | 4.25σ | |

- **So the gap is not hidden in the data.** About 0.8σ is how the σ was counted. Averaging the likelihood over all directions and then reading off zero is not the same test as chi-squared. The rest is a constant offset (0.2σ) and the 2015 reanalysis (0.3σ).
- **Even the 2.3σ is not a calibrated number.** In 4,000 simulated skies with no dipole, that statistic came out as high 1.15% of the time, which is 2.5σ. Shuffling the same data over the sky and using chi-squared gives 0.2%, or 3.1σ.
- **The review's suggested reason doesn't fit.** It points to the extra error allowance in the 2020 paper. Putting King's allowance on the new points moves us away from the 2020 numbers. Quoted errors reproduce them.
- **How good is the evidence?** Poor. Along the old dipole's axis the 20 newer values give −1.9 ± 2.4 ppm, against 10.2 ± 2.0. Let each telescope have its own zero point, and the old dipole drops from 4.1σ to 1.6σ. Add the 20 newer values and it is 0.9σ.
- **That isn't proof of a telescope error.** With offsets and no dipole, a dipole this strong turns up 6.5% of the time. With a true dipole, a drop to 1.6σ or less happens 5.9% of the time. The old data cannot tell the two apart, as 1207.6223 said.
- **The 12 December claim looks weak.** We get the same improvement when the VLT dipole is carried to Keck (chi-squared 158 down to 142). A Keck offset alone does better (133), and adding the VLT dipole to it makes things worse (141). We ignored the error on the VLT dipole.

**If it comes out each way.** A bookkeeping cause (about 95%, and what we see): reviews that list the dipole at "3.9σ" beside other sky anomalies should give both numbers, the test used and the telescope-offset result. A real signal (under 2%) would be enormous, but this data can't show it, and the radio limit already leaves it little room.

**Strongest argument against.** Specialists stopped relying on these data years ago, so nobody changes a telescope plan. It fails condition 2, and the interesting answer was foregone.

**Sharper version?** None that passes. A real advance needs new or refitted spectra, which others hold.

**Opened:** 2203.06142 (α dipole section), 1701.08724 (section VI, tables II and VII), 2003.07627 (update section), 1202.4758 (tables 2 and A1, parts of section 5), 1510.02536 (tables 3 and 4), 1207.6223 (abstract, conclusions), 1409.4467 (section 5.1), 2112.05819 (introduction and discussion parts), 2207.05765 (α section), 2512.14441 (introduction, section 5), 2410.07281 (dipole section), the Zenodo abstract. Citation lists checked on INSPIRE for the four main papers, plus arXiv, Zenodo and GitHub searches.

## Q0278: SMALLER

**Where it is asked.** 2604.22593, section VI: positions must repeat to about 4 × 10⁻¹⁵ m and angles to 10⁻⁹ rad. It suggests choosing the orientation, curving the shield, cooling it, or measuring positions and correcting afterwards. The words "echo" and "decoupling" do not appear in its text.

**Done already.** 1906.00835, by two of the same authors, moves the two branches so that slow or static forces cancel, and names Casimir forces. 2006.06931 and 2307.07536 introduced the single shield. 2007.05762 shows that acceleration noise sets a very hard limit anyway. 2007.15029 suggests a falling capsule. We found no paper applying an echo, or a shield on both sides of each particle, to this position demand.

**Killer test, run.** `D-echo.py`: the source's two-branch model, its silica numbers and its Casimir formula. Entanglement (log-negativity) averaged over 4,000 runs:

| Setup | Static errors | One shield | Shield on each side | One shield + echo |
| --- | --- | --- | --- | --- |
| Linear | 4 × 10⁻¹⁵ m | 0 | 0 | 1.00 (full) |
| Linear | 10⁻⁹ m and 10⁻⁶ rad | 0 | 0 | 1.00 (full) |
| Parallel | 10⁻⁹ rad | 0 | 0.77 (full) | 0.77 (full) |
| Parallel | 10⁻⁸ m and 10⁻⁷ rad | 0 | 0.37 | 0.77 (full) |

- **Echo:** swap each particle's two branches halfway. Any phase that depends on one particle and is constant during the run cancels exactly. The gravity phase depends on both particles, so it survives. This is exact in the model, not a tuned result.
- **Shield on each side, branches parallel to it:** the pull cancels at the centre, so only tilt times offset is left. In the linear layout it makes things worse.
- **What is left is real.** With the echo, the linear layout still fails if the gap changes by about 10⁻¹⁴ m between the two halves of one 0.13 s run. The parallel layout with one shield starts to fail at about 10⁻⁹ rad of tilt change. Parallel plus both shields survived every change we tried, up to 10⁻⁸ m or 10⁻⁷ rad.
- **It isn't the worst problem.** A steady push differing by only 7 × 10⁻¹⁶ m/s² from run to run gives one radian of phase. The echo removes steady pushes too, but not ones that change during the run.
- **Left out:** how to swap the branches of a 10⁻¹¹ kg particle quickly and cleanly, patch charges, the finite size of the wave packets, and shield vibration.

**If it comes out each way.** It works on paper (about 90%, near certain for static errors): the group should quote a vibration limit during a run, not a repeatability limit between runs. It fails once real pulses are included (about 50% at present-day skill): the demand stands for a different reason.

**Verdict.** It fails condition 3 as worded. **Sharper version:** find the best mix of parallel layout, two-sided shields and echo timing against measured lab vibration and patch-charge spectra, with imperfect swaps. We found none published, but it is an engineering paper and the Ulm and QGEM groups could do it quickly.

**Opened:** 2604.22593 (sections I to III, VI, VII), 1906.00835 (introduction, section I), abstracts and keyword searches of 2006.06931, 2307.07536, 2307.09354, 2007.05762, 2007.15029, 2611.07153, 2611.26755, 2609.10697, 2610.22097, 2610.04471, 2611.38148. All 8 papers citing the source were checked by title.

## Q0941: NO

**Where it is asked.** 1707.06036, supplementary information: comparing models "might lead to different predictions". The authors promised a follow-up themselves.

**Done already, piece by piece.** 2609.22501 does quadratic gravity. 2605.00749 compares three extra-dimension models side by side. 2306.14938 does modified gravity as an alternative to dark matter. For classical gravity, 2510.20991 finds none in several models. 2612.39828 (23 December 2026) finds a classical model that does entangle, at 0.41 times the quantum rate, and 2611.38148 sets the general limits. 2511.02683 asks for exactly this kind of number-by-number comparison.

**Killer test, by hand.** For slow masses the entangling phase comes from the second derivative of the potential between them. So any theory with the same force law gives the same entanglement at this order.
- Quantum corrections to Newton's law are of order (Planck length / distance)². At 40 µm that is about 10⁻⁶¹.
- An extra short-range force can be much bigger. The published torsion-balance limit (2002.11761) allows one as strong as gravity at a range of 38.6 µm. That would change the phase by up to 91% at 40 µm and 11% at 200 µm. But an ordinary force measurement sees the same thing, more easily.

**If it comes out each way.** No difference (about 95% for full quantum theories): expected, and nobody changes course. A difference: it is a force-law test, already run elsewhere. The live question is classical against quantum, and strong groups have published on it in the last few weeks.

**Fails** conditions 1 and 3. No sharper version that isn't taken.

**Opened:** 1707.06036 (supplement), 2002.11761 (abstract), and the abstracts of the other papers named above.

## Q0305: NO, because the premise is wrong

**Where it is asked.** 2604.16144, discussion: extending its "critical mass" to many particles is "left for future work".

**Killer test, run.** `D-self-gravity.py`.
- **The source has no critical mass.** Its energy (eq 12) is A/σ² − B/σ + C/σ³ with A, B and C all positive. Stationary widths obey Bσ² − 2Aσ − 3C = 0. The roots multiply to −3C/B, so exactly one is positive, at every mass. The two conditions in its eq 14 can never hold together, so the critical mass in its eq 15 does not exist. PROVED, in three lines, not refereed.
- **This was in the literature.** 1103.2050 (2011) treats the same energy with the same Gaussian shape. With repulsion, a stable state exists at any mass. A maximum mass appears only when the short-range force is attractive.
- **Many particles do not bring it back.** Take any rigid body with a round Gaussian for its centre of mass. Then σ³ dE/dσ equals a negative constant plus a term proportional to σ ∫ A(x) exp(−x²/2σ²) d³x, where A is the overlap of the body's density with a shifted copy of itself. A is never negative, so that term always grows with σ. There is one stationary width for every mass, and it shrinks smoothly. Repulsion of the source's kind does not change this. This is an argument in this file, checked numerically on four crystal balls of 123 to 515 atoms (one stationary width at each of 2,001 masses). It does not cover other shapes, or changes inside the body.
- **A different "critical mass" is known.** 1404.0624 (section 5) works out when a packet of a given starting width begins to shrink rather than spread, for bodies of many particles. That depends on the starting width. It is not a threshold in the theory.

**If it comes out each way.** No threshold (about 97% now): one paper with one citation needs correcting, and few would notice. A threshold: it would need a shape or force the source does not use.

**Fails** conditions 2 and 3. It could be a two-page comment at most. No sharper version found.

**Opened:** 2604.16144 (all sections up to the conclusions), 1103.2050 (abstract), 1404.0624 (sections 5.1 to 5.3).
