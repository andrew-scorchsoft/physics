# Log for T05-101

All entries are dated 2026-12-26, in the order they happened.

## 1. Reading

Search terms are listed in README.md. Text extracted from the arXiv PDFs and searched or read in part, unless noted:

- Khosla and Altamirano 1611.09919v1 (pages 1 to 4). The mean redshift from a clock's partner "can be absorbed into the frequencies". Decoherence comes from "measurement and feedback". They conclude that dephasing "would not be identifiable in any gravitational redshift measurements".
- Tilloy and Diosi 1509.08705. Monitoring gives decoherence and feedback gives the Newton potential. A word search found no mention of redshift.
- Kafri, Taylor and Milburn 1401.0946, equations 11 to 16. Kafri and Taylor 1311.4558, equations 17 and 22.
- Kimura, Ajisaka and Watanabe 2011.10346, equations 3 to 5. Muratore-Ginanneschi, Kimura and Chruscinski 2409.00436, introduction and section II. Word searches for "frequency", "oscillat" and "imaginary" found no limit on frequencies.
- Facchi and Pascazio quant-ph/0201115. Zanardi and Campos Venuti 1404.4673, equation 3.
- Itano and others 1990, Table I.
- Li and others 1205.0675, abstract and first page. Altamirano and others 1605.04312, word search only.
- Clocks: 2502.06104 section 4.2, 2505.06444, and Bothwell and others 2109.12238, which gives the predicted 1.09e-19 per mm.
- Added late, from the scoring note in score.json, which another agent wrote: 1109.0954 (equations 2 to 4), 2108.08316 (introduction), 1811.11562 (abstract, introduction and a word search), quant-ph/9902029 (abstract and introduction). Our own search had missed all four.
- Milburn gr-qc/0308021, first four pages. His 1991 paper wasn't opened.
- Abstract only: 1807.02036, 2101.05708, 2604.00051 (relativistic mass shells from Zeno watching, no clocks), quant-ph/9607011.

The first attempt to read several PDFs through the web tool returned unreadable binary, so nothing was taken from that.

## 2. Known result

The calculated column of Table I in Itano and others (1, 2, 4, 8, 16 looks) is reproduced to the four decimals printed.

## 3. Kill tests, and what they said

**KT1, two levels.** Push (scrambling)^2 / (w^2 - w'^2) as low as possible over random traceless jumps. The claim dies below 1.
- Planted violation: hide 10% of the energy as "feedback". Caught.
- Honest search: smallest ratio 1.000000. **Survives**, then proved.

**KT2, three or more levels.** The registry's own kill: a finite clock with no feedback whose transitions all slow alike while scrambling less than the limit.
- Pencil and paper: at second order a transition's shift is limited by its rate *times its partner's rate*. That suggested passing the cost to a partner.
- Spin-1 example at G = 0.1 to 10,000: the top transition's scrambling falls as 1/G while its slowdown stays at 1%. **The claim is dead.**
- In fairness: transitions to the sacrificed level are destroyed. If "the clock" means every transition at once, a weaker averaged version survives (Theorem B).

**KT3, the budget.** 5,000 random processes with 2 to 5 levels. The identity holds to about 1e-13 and the constant is never exceeded. A planted hidden shift breaks it, as it should.

## 4. Orchestrator's hints, checked

- Two-level formula: right when the scrambling lines up with the energy axis. The limit holds for every orientation, but needs complete positivity.
- Hidden energy term: fixed by defining no feedback as Hermitian jumps.
- Diagonal traceless jumps can't give a common slowdown: right, proved in one line.
- Near-degenerate levels: they do break the law for a single transition, but not the budget.
- Oscillators: linear watching never slows the average swing.
- Speed-up: steady looking alone can't speed the clock up on average.
- Universality: one hidden switch slows every clock alike, but only because the slow setting was built in.

## 5. A false alarm

The first run of check 2a failed by a rounding error, because it worked out the constant from a small difference of two large sums. It now uses the traces directly. The identity linking the two is still checked separately.

## 6. Not done at that stage

- No second agent had refereed this.
- Best constant for non-Hermitian jumps.
- Best trade-off when every transition must stay sharp.

## 7. Settling after the referee's report

The settling agent reran the referee's scripts r5 to r8 and worked through each point. r1 to r4 were read, not rerun. In r4's place, a separate weak-watching search was written.

| Referee's point | Decision |
| --- | --- |
| "Timed looks cost about ew" isn't the least cost | **Right. Corrected.** Worked out again by hand: the full-strength step has eigenvalues -cos u and 0. Table row, clock column, DEAD-ENDS.md and E4 changed |
| A brief stop isn't "looking alone" | **Right. Corrected.** The repair with N "go" settings reduces to the same 2 x 2 equations. Checked in verify.py |
| Kill condition can be met with nothing destroyed | **Right, and strengthened.** The referee's example was NUMERICAL. The tie condition turns out to be a polynomial with fractions as coefficients, which gave an exact example and a proof (Theorem E) |
| Add levels 0,0,1 and the group of N atoms | **Added.** Both rechecked by hand |
| The "100 billion" mixes two clocks | **Right. Replaced** by two matched comparisons, 2e7 and 1e13. The old figure assumed that the 118 second clock is slowed at least as much as the Skytree difference |
| E1's modes can fail when levels coincide | **Right. Proof rewritten** |
| The averaged budget includes population modes | **Right. Reworded.** The 99.94% figure is now checked in verify.py |
| Extra papers | **Added.** Opened and the quoted words found in the text, except 1410.3826 (abstract and word search) |

We didn't disagree with any point. One of the referee's figures needs care: "no violation at small e for three different levels" is a search, not a proof. Our own search agrees (worst ratio 1.031 with one, two, three or four jumps) and is labelled NUMERICAL.

**Found while settling**
- 2506.12679, equation 28, is the exact case that reaches the two-level limit. So the equality case is KNOWN.
- 1706.08577 is the turning-axis escape, done in the lab.
- At s^2 = 0.01 and above, Theorem E's example grows a tiny frequency between its two equal levels, because two decay rates merge. The theorem is for small enough s, and verify.py now tests s^2 = 0.003 and 0.001.

**Searched on 2026-12-26 while settling:** anisotropic Bloch relaxation and frequency shift; Zeno dragging, turning axis and stroboscopic locking; Torrey, transient nutation and NMR damping; sums of squared Lindblad frequencies and rates. Nothing found that states Theorems A, B or E. 1704.00826, 2505.24467 and 2611.09540 were word-searched only.

**Proposals.** The T11 proposal was rewritten. Its lower limit, taken over all modes, already follows from Theorem B, so the open part is now stated for clocks whose transitions all differ in frequency.

## 8. Settling after the second referee's report

[REFEREE-2.md](REFEREE-2.md) covers the statement and proof of Theorem E only. Verdict: the theorem holds, with three fixes. A different AI agent worked each one out again, with its own code, before changing anything.

| Second referee's point | Decision |
| --- | --- |
| "Every transition at once" is too wide | **Right. Corrected** in PROOF.md, README.md, DEAD-ENDS.md and proposals.jsonl. The row in section 7 above that says "Kill condition can be met with nothing destroyed" has the same slip: it's met only for the two transitions that tick |
| The equal pair "loses its coherence at about 4 s^2, faster than the ticks do" | **Not applied as worded.** That's true for states 1 and 2 as labelled. For the two mixtures the ticks use, 0.76 of the real part (by squared size) fades at only 0.075 s^2. PROOF.md now says both |
| Put the exact polynomial in place of "worked out numerically" | **Right. Applied.** The same polynomial came out of a separate route, the block of five still modes. Now check 3j in verify.py |
| Say why q is close enough | **Right. Applied.** Slope 25/36 and gap 1/9 worked out again by hand |
| Optional: errors are smaller than stated | **Right. Added**, with the reason. The tie also sits closer than fix 3 needs: q - sqrt(17/45) is about 29.7 s^4 |
| Optional: merging at s^2 = 0.00916 | **Right. Added** |
| Optional: say which transitions "both" means | **Right. Added** |
| Splitting the equal levels doesn't help | **Right for gaps much smaller than s^2. Added.** At s^2 = 0.003, gaps up to 0.0001 left no frequency at all |

**Still not checked by any referee:** the text of E1, E4 and the complete stops remark since they were corrected, the searches with several jumps or more than three levels, and the changes made in this section. The second referee didn't search the literature. No specialist has read any of it.
