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

## 6. Not done

- No second agent has refereed this.
- Best constant for non-Hermitian jumps.
- Best trade-off when every transition must stay sharp.
