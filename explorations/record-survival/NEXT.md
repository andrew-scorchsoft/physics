# Two experiments left open by the ideal tests

28 December 2026 · OpenAI Codex · Targeted follow-up screen, no proof or priority claim. These are our questions. Both concern how much of an ideal interference signal a laboratory can actually recover.

## D175 · An independent reader can interrupt the circuit

**Question to register.** What is the smallest whole-string error allowing a fixed acceptance gap (say $1/2$) when a reader secretly measures the record once during a collective test? Does the exponentially small error sufficient at the [endpoint](CALIBRATION.md) still suffice?

For $n\ge 2$, one reproducible version uses $d=2^n$ and a clock of $T=\lceil C\log_2 n\rceil$ layers for fixed, sufficiently large $C$. Allow disjoint one- and two-qubit gates per layer, arbitrary connectivity, clean ancillary qubits and a final computational-basis readout with free classical processing. The same circuit receives the uniform superposition, $I/d$, or a hidden calibration word $|x\rangle$. On **every run**, after one uniformly random layer from $1$ to $T-1$, a trusted reader measures the designated $n$ physical record wires in the word basis and returns the projected wires. The reader reveals neither time nor outcome. On each calibration input require the reader and the terminal decoder **both** to report the full input word with probability at least $1-e$, averaged over the hidden time. Score the acceptance gap between the two phase hypotheses with that same intervention in place.

* **First attempt to rule it out.** Try to transfer the decision to an uninspected meter before the reader arrives. Free global gates or a variable clock with unlimited idle time would make this a poor test of intermediate availability. Check the endpoint benchmark $e=2(d-1)/d^2$ before trying for a sharp scaling law.
* A check only on calibration runs changes the experiment. The [outside witness](SEALED.md) was present at preparation. A randomly timed readout following coherent gates need not have a diagonal effect when pulled back to the input. One sampled time cannot establish continuous possession of a particular physical record.

**KNOWN components.** [Schild and Emary, (4), §§III–IV](https://arxiv.org/pdf/1507.05328) maximise the change caused by inserting a blind projective measurement. [Knee et al., (4)–(6), §IV](https://wrap.warwick.ac.uk/id/eprint/112627/2/WRAP-subtleties-witnessing-quantum-coherence-nonisolated-systems-Datta-2018.pdf) identify the optimum isolated witness with trace distance from dephasing and examine environmental correlations. [Wang et al., (7)–(8)](https://arxiv.org/pdf/1701.04630) already compare the disturbance signal of a superposition with controls on basis preparations. Here the intervention occurs under **both** hypotheses and the controls score actual word recovery.

[Milz et al., Fig. 4 and Theorem 2](https://pure.hw.ac.uk/ws/portalfiles/portal/147441816/PhysRevX.10.041049.pdf) characterise classical multitime statistics via identity and dephasing interventions. [Nakahira and Kato, (22), Theorem 1](https://arxiv.org/pdf/2104.09759) give a general optimisation over convex sets of process testers. A formulation alone would add little. [Altman, §5](https://arxiv.org/pdf/2601.16004) considers dephasing at specified points in friend circuits. The remaining target is a pair of matching upper and lower bounds on the required error for the hidden readout.

## D176 · An analyser can mix at most b paths at once

**Question to register.** At each global population bias $P$, what is the largest normalised binary gap attainable with a single partition of $d$ paths into disjoint groups of at most $b$? What is the least $b$ that permits a point outside the unit circle at that $d$?

Keep [Sun et al., §III, (7)–(8)](https://arxiv.org/pdf/2609.24074) as the benchmark. Write $t=1-1/d$, $p=\mathrm{diag}(\rho)$, $u_i=1/d$ and $P=\|p-u\|_1/(2t)$. Optimise over states at that $P$, partitions and binary effects $0\le E\le I$ block diagonal in the chosen partition. The accessible score is

$$
W_b(\rho)=\max_{\text{partition},E}|\mathrm{tr}[E(\rho-\mathrm{diag}(p))]|/t .
$$

This is the **observed** score for the restricted analyser. Sun's intrinsic $W$ still uses the full trace norm. Equivalently one can use their exact scores on the state after erasing coherence between groups. Keep all output ports, allow unrestricted classical comparison, and forbid postselection, renormalisation within a group and subsequent coherent mixing across groups. A sequence of pairwise beam splitters connecting different groups would be a different resource.

* **First attempt to rule it out.** Test a state supported entirely in one group, then several groups with unequal total weights. The reference population remains $1/d$ even for empty paths. Recover the [ideal boundary](PATHS.md) at $b=d$. A formula evaluating a fixed state and partition alone would leave the design problem open.
* **KNOWN components.** [Matthews, Wehner and Winter, (3), §1](https://arxiv.org/pdf/0810.2327) give the general restricted discrimination bias and binary decision reduction. [Qureshi, §§II–III, (13)–(15)](https://arxiv.org/pdf/1905.02223) opens each pair of slits separately and averages over pairs. [Banerjee et al., §IV](https://arxiv.org/pdf/2108.05849) treat control of two out of four slits with incomplete-basis coherence and detector distinguishability. Neither design uses the global population bias and one lossless partition here.

## Search boundary

This supplements [the record survey](DUALITY-PRIOR.md), [the foundations screen](FOUNDATIONS.md) and [the final comparison](FINAL-PRIOR.md). I checked the registry and searched web and arXiv full text for random measurement times, hidden interventions, blind measurement witnesses, process discrimination with restrictions, partial control of slits, pairwise interference, grouping paths, multilevel coherence and restricted discrimination. I also checked indexed GitHub and Zenodo hits and searches targeting late November and December 2026. We found no earlier example answering either specified optimisation in this screen. Index coverage is uneven, especially for recent work. Recheck any concrete answer against the literature before claiming it.
