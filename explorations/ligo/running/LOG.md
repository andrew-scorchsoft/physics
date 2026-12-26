# Log

**26 December 2026.** One AI agent, started by the LIGO round. Times are in order, not to the minute.

1. Read the idea, the draft paper, the blur folder, its referee's report and T05-34.
2. Opened the authors' papers in full text, from arXiv's source files: 2605.05375v2, 2402.17844v3, 2511.10738v1.
   - 2402.17844 says the couplings "can run to infinity in the UV, so that the diffusion becomes larger at shorter distances". Louder noise at short distances helps heat and makes the wave energy worse.
   - 2605.05375 names the same asymptotic freedom as something that may cut the wave energy down. That needs quieter noise at short distances. The two uses pull in opposite directions.
   - 2402.17844 also says covariance "appears to demand that the two-point function depends only on p^2". Every wave has p^2 = 0.
3. Idea for a stronger kill than the shared N(k) sum: apply the trade-off to the waves themselves, at w = ck. If the waves are quiet there, matter must be shaken hard there, so atoms should jump to higher levels by themselves. That needs no link between waves and still fields. To be checked.
4. Literature so far (INSPIRE citing lists for 2605.05375, 2511.10738, 2402.17844, 2603.29230 and gr-qc/9302028; arXiv sources; web). Nobody sets heat against wave energy for noise that runs. Closest: Diosi and Lukacs 1993 (outline, for Karolyhazy's waves), Oppenheim's 1 October 2026 post (lists heat and waves side by side as "closely related"), Penington 2024 (LIGO against the LHC, one strength).
   2511.10738 says the tensor trade-off gives the loss "in the strain components of the stress-energy tensor", and points to "experiments which are sensitive to strain noise". It gives no number.
5. Realised that a known result already covers part of the question. Total noise on matter can't be less than the size of gravity's response at each (w, k): that's Tilloy and Diosi's least decoherence, and T05-34 section 4 has it with memory. So if Newton's pull holds below about 2e-12 m, cold copper kills every noise function, with no waves needed. The open question is what happens if nothing is assumed below some length a.
6. The on-shell idea works. Proved it with Cauchy-Schwarz for any N(w, k). First run left out half the graviton emission rate, which weakens the deuteron bound from 10^54.5 to 10^37.9. Fixed.
7. Checked the claim that total noise is at least gravity's response. 2611.17642 shows a way round it, so it's used only as a side remark.
8. Rebuilt the shared N(k) sum. The rough 10^54 is 10^50 when any layout of the mass is allowed.
9. Second methods in scripts/verify.py: all pass. The strength of hydrogen's quadrupole transitions was checked against a sum rule and against the published graviton rate (gr-qc/0605052, opened: 5.7 x 10^-40 per second).

**Searches, 26 December 2026.** INSPIRE citing lists: 2605.05375 (2), 2511.10738 (5), 2402.17844 (17), 2603.29230 (3), gr-qc/9302028 (10), quant-ph/0411019 (13), 2506.05507 (16), 2412.04839 (11), 2602.19377 (4), 2604.06891 (5). Title searches: postquantum, Karolyhazy, least decoherence, stochastic gravity and heating, running coupling and decoherence, classical gravity and spontaneous emission. Web: trade-off for tensor modes, spontaneous excitation, vacuum production, Penington's thread, classical gravity forcing matter to absorb energy. Word-searched the source of 2611.24227, 2306.10094, 2412.04839, 2403.19748, 2603.05731, 2302.07283, 2604.08024, 2605.12955, 2608.26474, 2610.10980, 2611.38148, 2612.39828, 2603.26075, 2602.19377, 2611.17642, 2611.31247 and 2608.08803. Not opened: Penington's thread itself, known here through 2511.10738.

**Slip.** The searches came before the final theorem. We searched for its idea (spontaneous excitation against wave noise) by title and on the web, but a deeper search on the final wording is still to do.

## Round 2, after the referee and the blind report (26 December 2026)

1. Tried to show that the referee was wrong. The bracket: for a small system k² sqrt(F_t) grows like k, and the integral from 100 to 1,000 grows by 98. The referee is right. The friction escape: worked out by hand for a record of x + i lam p, then checked with the exact equations for the spreads (the referee used a density matrix). Same signal, same noise, (Up + Down)/2 above the trade-off, and at lam = 1 nothing gained. Right again. Hydrogen to 1,000 eV: 35.5 and 2.5 with our own code. Right.
2. Opened the action in 2605.05375 (eq (5)). At a fixed metric it holds matter's own phase and -(1/8) dT D0 dT, and nothing that joins dT to T+ + T-. So the published theory has no friction and no linked noise.
3. Rewrote README.md around the noise-plus-loss floor. Waves come second.
4. Copper's radius. The IAEA file charge_radii.csv opened: 3.8823(15) fm and 3.9022(14) fm. The IAEA's web page itself refused us, so we haven't seen its text. The table is usually credited to Angeli and Marinova (2013), whose paper we didn't open. Fermi fits from the source of 2505.04876 leave 2.3 to 4.1% outside 6 fm. Added a bound with no edge, which keeps 0.049 up to a root mean square radius of 4.42 fm.
5. Carbon-12: 23 to 40% of the strength lies beyond 4 fm for soft shapes, but their full rate is above the 4 fm floor.
6. Opened only the abstracts of 1408.6446, 1408.6460, 2504.10587, 2306.10094, gr-qc/9907057, quant-ph/0001041, 1111.6936 and 1901.07998. Took the XENONnT table, the Borexino count and the neutron star estimate from the referee.
7. Found a misreading of our own: the authors call their bounds "preliminary", not the linear theory.

**Not done:** nobody has checked round 2's new text or proofs. Pearle and Squires (1994), Penington's thread and copper's neutron radius weren't opened or found.
