# Cold read of Foundations 02, "Free choice costs half"

Written by an AI on 26 December 2026. It was new to this work and formed its view from the paper before opening the project's own notes. No specialist has checked this report.

## Verdict

**The mathematics holds. Don't publish until findings 1 to 4 are fixed.** I found no error in the proofs of Theorems 1, 2 and 3 or Corollary 3, and every table figure matches the results files. My own simulation gives the same win rates. The problems are in what the paper says around the results:

- It claims a limit for its game that it only proves for half the sizes.
- It compares itself with a weak rival, although the authors' own results file has a stronger one.
- Its noise check depends on an unstated choice, and the predicted range has no stated basis.
- The title is stronger than the theorem.

All of these can be fixed with changes of wording.

## Findings that need fixing

### 1. "This game alone can't lift the lower end past S/4" isn't proved. Major

*Where: page 1, result 2, and the last paragraph of Section 3.*

Theorem 3 needs q = r², so k must be even. The paper itself says "We have no strategy like Theorem 3's for odd k". With many copies, the players can choose odd k every time, so nothing proved stops this game passing S/4. The sentence at the end of Section 3 also has a slip: a better *ceiling* can't get anyone past S/4.

*Page 1, replace the last sentence of result 2 with:*
> When k is even, this game can't give more than n/4 bits. We don't know whether that holds for odd k.

*End of Section 3, replace the last sentence with:*
> For even k, getting past S/4 needs a different game. For odd k it's open.

### 2. The stronger rival is left out. Major

*Where: Table 1, the end of Section 4, and open question 3.*

The only comparison is with CHSH. `results/hardware.txt` also lists magic squares played on the same pairs, under the same noise. They use independent settings, and they do much better than CHSH:

| Pairs | Clifford game, A and B | Magic squares, A and B | CHSH |
|---|---|---|---|
| 16 | 2.5, 2.9 | 1.2, 1.2 | 0.7 |
| 20 | 2.7, 3.3 | 1.5, 1.5 | 0.9 |
| 24 | 2.6, 3.4 | 1.8, 1.7 | 1.1 |
| 30 | 2.1, 2.9 | 2.3, 2.2 | 1.4 |
| 40 | 0.9, 1.7 | 3.0, 2.9 | 1.8 |

This changes three things a reader takes away:

- At 20 pairs the Clifford game's lead is about 2 times, not 3 to 4. At 30 pairs under model A, and at 40 under both, magic squares win.
- "Only 1.1 bits per run, against 0.6 for CHSH" at 14 pairs is really 1.1 against 1.0 to 1.1 for seven magic squares. The new game has almost no advantage there.
- Open question 3 asks for a game with independent settings that clearly beats CHSH at 20 pairs. Ten magic squares give 1.5 bits against 0.9, so the paper's own files answer it.

*Fixes:* add the magic square column. Then:
> The game of Section 3 allows independent sources, but at 14 pairs its proved evidence on this hardware is only 1.1 bits per run. Seven magic squares give about the same, and 14 CHSH tests give 0.6.

> 3. Is there a game with independent settings that clearly beats separate magic squares at 20 pairs on real hardware?

It's also fair to add that small tests can be repeated faster, so bits per run isn't bits per hour.

### 3. The fidelity check and the 45% to 65% range are weaker than they look. Major

*Where: the paragraph under Table 1, and the prediction.*

**The range has no stated basis.** The simulation gives 52% and 59%. `registry/predictions.toml` says "We widened the range for what the models leave out", but the paper doesn't. It reads like an error bar.

**The fidelity check depends on a choice the paper doesn't state.** `ghz_check.py` charges the idle error to all the qubits in every layer, even those not yet entangled. I repeated it charging only entangled qubits:

| Qubits | A, as in the paper | A, entangled qubits only | B | Measured |
|---|---|---|---|---|
| 48 | 0.75 | 0.83 | 0.85 | 0.79 |
| 60 | 0.70 | 0.80 | 0.82 | 0.78 |
| 94 | 0.54 | 0.69 | 0.74 | 0.64 |

On the second reading the measured values are *below* both models each time. The truth is probably in between, because much of the idle error is leakage, which can also hit waiting qubits. Either way, "between the two each time" isn't robust.

**The check doesn't test long waits.** That circuit has 6 or 7 layers and most qubits join late. The 20-pair game has about 14 layers of two-qubit gates per player. The Helios paper (Table II and Section III B 4) fits the idle error as a linear part, 5×10⁻⁴ per layer, plus a part that grows with the *square* of the number of layers, 0.7×10⁻⁴. Model A adds the two and treats the sum as linear. My simulation of 20 pairs gives:

| Idle error in model A | Win rate |
|---|---|
| As in the paper | 52% |
| Growing part included, nothing done to cancel it | 26% |
| Same, each layer taking half as long | 55% |
| Same, each layer taking a quarter as long | 70% |

Shorter layers are likely, since the published figure is for layers in which all 98 qubits are paired. The two effects pull opposite ways, so 45% to 65% is a reasonable guess. It isn't a derived range, and a result outside it is quite possible.

The prediction is registered, so don't change its numbers quietly. Say what it rests on:
> The simulation gives 52% and 59%. We widened that by hand to 45% to 65% for what the models leave out. They ignore leakage, and the part of the idle error that grows with the square of the waiting time. Without pulses to cancel that part, the win rate could be well below 45%.

*For the check:*
> As a rough check, the same models give [...]. This assumes that waiting qubits pick up errors before they're entangled. That circuit is also much shallower than ours, so it doesn't test long waits.

### 4. The title says more than the theorem. Moderate

*Where: title, "Why it's half", and the closing lines of Section 2.*

Theorem 1 is an upper bound. The evidence lost for many copies of a pure state is at least a half and at most five sixths. Nobody knows that it's exactly a half. Also, to a physicist "free choice" normally means settings that are independent of the *hidden variable*. Here it means settings that are independent of *each other*. The paper separates the two only at the end of Section 2.

*Suggested title:* **Independent settings cost at least half**

*If the title stays, add to the first paragraph:*
> By "free choice" we mean here that the two settings are also independent of each other. That's more than the usual assumption, which is only that they're independent of the hidden variables.

*Rename* "Why it's half" *to* "Why there's a loss", *and end the section with:*
> For many copies of a pure state, the second freedom costs at least half of the evidence that correlated settings could give.

### 5. "Can't give more than n/4 bits" skips a step. Moderate

*Where: after Theorem 3.*

Theorem 3 bounds the classical *win chance*. The evidence E is the distance to the best local model, and in general it can be larger than log(1/ω). It's equal here, but the paper doesn't say why. I checked the argument by hand. The same step is needed for "worth 0.136 bits". Add:
> For this game the evidence is exactly log(1/ω), where ω is the classical value. Shared random shifts α → α + Mu, β → β + Mᵀw keep the rule and spread the answers evenly over all the winning ones. Shared random changes of basis for u and for w keep the rule, up to terms the players can absorb, and make every pair of questions equally hard.

### 6. "With everything included" is wrong for model B. Moderate

*Where: Section 4, model B.*

Helios's 2.0×10⁻³ covers two-qubit, one-qubit and idle errors. Preparation and readout are fitted separately, and the authors' code adds them. The figure also comes from circuits where every qubit has a gate in every layer, so it undercounts waiting in this game.
> Model B uses the machine's whole-device figure, 2.0×10⁻³ per two-qubit gate, which includes one-qubit and idle errors. We add the same readout error as in model A. The figure comes from circuits in which no qubit sits out a layer, so it may be too kind here.

In model A, "per idle qubit per layer" should be "per qubit per layer", because the code charges every qubit.

## Smaller points

7. **Page 1, results 1 and 2.** "Bits of evidence" needs "per run, on average". Without it, "no Bell test gives more than half" sounds false, since you can always run more. Suggest: "no Bell test on any state gives more than half of min{S(A), S(B)} bits of evidence per run against local models". *Minor, but it's the headline.*
8. **Budget section.** The formula is right, including for correlated settings, because the hidden variable's information is counted about the pair of settings together. But it needs the *true* win rate. With 100 runs, 55% has a margin of about 10 points, and 45% rules out only 2.3 bits. Add: "This is for the true win rate. With 1,000 runs and 55% wins, the limit would be about 2.8 bits after allowing for chance." It should also repeat that the two halves are assumed not to influence each other.
9. **"The Clifford game of Foundations 01, due to Bankston".** Bankston's two games are close, but not the same. In one the sets share exactly n/2 products (Definition 15). In the other a single product is hidden (Definition 20). Suggest "a variant of two games of Bankston".
10. **"Got no closer than 0.17 of the limit"** can be read two ways. Suggest "the most evidence it found was 17% of the limit". The search was also narrow: that figure comes only from the neighbourhood of the magic square.
11. **"Bigger isn't better: beyond about 24 pairs".** Under model A the peak is at 20. Suggest "beyond 20 to 24 pairs".
12. **Corollary 3's proof is a sketch.** N is already the number of questions, so use another letter for copies. Add: "D is fixed in advance, the concentration fails with a chance that tends to 0, and winning with chance w gives at least w log(1/ω) - 1 bits."
13. **Numbering.** Theorem 3 is followed by Corollary 3, although the corollary follows from Theorems 1 and 2. Theorem 3 of Foundations 01 is also cited. Suggest "Corollary 4".
14. **Two half-sentences missing.** In Theorem 1: "outcomes c of zero probability never occur, so they can be ignored". In Theorem 3, where u and w are rescaled to norm 1: "rescaling u or w only rescales the answers".
15. **"The numbers suggest an exponent nearer 1/4 than 1/6".** Four small sizes are thin evidence. Suggest "The few sizes we can compute hint at".
16. **Noiseless runs up to 60 pairs.** I reran the authors' script and it's true, but the output isn't saved in `results/`. Save it.
17. **For the general reader.** Section 1 never says what a bit of evidence means. Suggest: "One bit means that, on average, each run doubles the odds against the local model." Holevo quantity, Pauli product and depolarising noise are also unexplained.
18. **Earlier hardware work isn't mentioned.** See the search below. One sentence would be enough.

## What I checked

### Proofs, line by line

- **Theorem 1.** Both models are local, Alice's marginal is exact, and Bob's state given a is as stated. Independence is used once, to average I over (x, y0). Corollary 4.2 needs a normalised first argument, the support condition and a trace-preserving map, and all three hold.
- **Theorem 2.** Operator signs, the symmetry of T, the square root step, the 3×3 argument, the convexity step and the constants are right. My code confirmed the operator identities for q = 2, 4 and 8, and that none of the 7,157 possible 3×3 blocks can be won.
- **Theorem 3.** Each step is right: the norm form, the absorbed terms, y^r = uw^r, the trace down to the field with r elements, and the average. My own code gives 20 of 25 and 136 of 289.
- **Corollary 3.** It holds, with the details in point 12.
- **Counting.** 8/9, 20/25, 52/81 and 150/289 reproduce.

### Numbers

Table 1, the budget table, the fidelity figures and the scores all match the files. My simulation shares no code with theirs:

| Pairs | Mine, A and B | Paper, A and B |
|---|---|---|
| 16 | 66.0%, 71.6% | 66%, 71% |
| 20 | 51.9%, 59.7% | 52%, 59% |
| 24 | 39.4%, 47.5% | 39%, 47% |
| 30 | 23.6%, 31.2% | 23%, 31% |

The conversions from average infidelity (5/4 for two qubits, 3/2 for one) are right for Stim's error channels. The readout error is applied once per qubit, as the source's figure intends.

### Citations

I opened all twelve arXiv papers at the relevant parts, and the OEIS data.

| Source | Does it say what the paper says? |
|---|---|
| quant-ph/0307125 | Yes. It calls uncorrelated settings the "right" definition, and raises joint measurements on many copies |
| 1209.3745 | Yes. Appendix B, Theorem 1, proved for each fixed setting distribution |
| 1407.6999 | Yes. Theorem 2, through the relative entropy of entanglement |
| 1012.5043 | Yes. Its Hidden Matching game has independent questions and perfect quantum play |
| 2505.16457 | Yes. Lemma 7 |
| 1604.03023 | Yes. Corollary 4.2 |
| quant-ph/0210053, 1810.05627 | Yes. Theorem 2 and Theorem 16 |
| 2112.07741 | Yes. It gives only an upper bound on the quantum value and "speculates" that it might be reached |
| 2212.09933 | Mostly. See point 9 |
| 2511.05465 | Component figures yes, model B's description no. See findings 3 and 6. The idle figure of 5.7×10⁻⁴ is the sum of two fitted terms, and Table A5 measures 6.0(3)×10⁻⁴ |
| 2602.22211 | Yes. Table VI: 0.79(2), 0.78(2), 0.64(2) |
| OEIS A001198 | Yes. The entry for 17 is 139, so 138 is the most. Added on 27 November 2026 from a GitHub repository |
| Kővári, Sós and Turán 1954 | Not opened. The counting method is the standard one under their names |

### Literature

Nine web searches on 26 December 2026. I found no earlier example of the half bound, or of the finite-field square with its classical bound. That's a light search, not proof that none exists. Worth citing or knowing about:

- [2603.18323](https://arxiv.org/abs/2603.18323): a graph-colouring game that beats its classical bound on a trapped-ion computer. This is the closest hardware precedent I found.
- [2101.10307](https://arxiv.org/abs/2101.10307): Bell inequalities for graph states of up to 57 qubits on IBM machines. I saw only the search summary.
- [2005.13418](https://arxiv.org/abs/2005.13418): Bell tests that give strong evidence in a single run. Foundations 01's notes already list it.
- [2609.20746](https://arxiv.org/abs/2609.20746): magic rectangles modulo odd primes. I read the abstract. It's a neighbour of the finite-field square, but its abstract doesn't cover fields with 2^k elements or small classical values.

## What I didn't check

- The value 46/81 for six pairs, because its second search was still running.
- The proof behind the classical limit ω(n,m), which is in Foundations 01, and the proofs in the cited papers.
- Leakage as a separate error, or Quantinuum's own compiler. My idle-time cases are estimates.
- The 40-pair row of Table 1, or q = 64 in Theorem 3, with my own code.
- The magic square figures in finding 2, beyond turning the authors' win rates into bits again.
- Whether the prediction was public before any run.

The code and its output are in `reviews/code/`. Run `noise_check.py`, `game_check.py` and `extras.py`.
