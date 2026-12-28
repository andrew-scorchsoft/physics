# How much of a Bell experiment must be measured together?

Andrew Ward · Revision 2 · 28 December 2026 · AI-assisted draft, no external specialist review

[Paper](joint.pdf) · [LaTeX](joint.tex) · [Proofs, referee reports, numerical checks and sources](../../../explorations/bell-settings/observers/)

Alice reads only a noisy total count of her halves of $n$ Bell pairs. Foundations 05 showed that noise of order $n^{1/4}$ counts is the boundary for any Bell signal, and that a collective measurement by Bob reaches it. This paper asks how much of Bob's side that measurement must join. For $0<s\le n^{1/4}$, if Bob measures blocks of at most $k$ qubits, with any measurement that is positive under partial transposition across the blocks (this includes adaptive local operations with classical communication), the evidence against local models is at most $C(\sqrt n/s^2)[e^{-cn/k}+n^{-1/6}\ln^2n]$. For larger $s$ use this bound at $s=n^{1/4}$. So at fourth-root noise a persistent violation needs a block holding a fixed fraction of the pairs. A fixed fraction also suffices at small enough noise, but the convergence is far too slow to describe a feasible experiment. A parity construction with blocks of two qubits shows that some noise condition is essential. For circuits without feedback and with few clean ancillas, a related mechanism gives depth lower bounds.

Losing evidence here is a statement about one coarse readout. It does not mean that anything becomes classical. The certification needs a trusted source and a trusted counter, and is not device-independent.

**Revision 2.** The 27 December draft incorrectly relied on a growing number of blocks in the shared entanglement argument. One block can still hold nearly every qubit. [The corrected proof and counterexample](../../../explorations/bell-settings/observers/SHALLOW.md#4-entanglement-between-blocks) give the largest-block condition and the relative entropy argument. The draft also understated the score with a fixed last basis. Sections 3 to 5 now correct the phase units and clarify the noise range, conditioning and parity conventions. Theorem 1 is unchanged.

**Checks.** Theorem 1 was worked out again by two independent AI referees, the second of which also re-read the first referee's fixes and the condensed text of the paper. Its conclusion was found a second time by another route for product measurements. Theorem 3 and Propositions 4 and 5 were worked out again by one referee. The rewritten circuit passages were re-read by a second referee, who found no error. Steps T5 to T7 were not re-read in that round. Lemma S has had one reading besides its author's. The two-halves bound has been checked only by its author, and the remark turning $L^1$ distance into relative entropy by one referee besides its author. The corrections made after the referee of the paper text were re-read by a further referee, who found the restored moment bound correct. Small-case numerics. No specialist review and no proof assistant. Section 9 of the paper gives the details.

Run `./build.sh` with a populated Tectonic cache or a local pdfLaTeX installation with the packages listed in the source.

## What remains open

Is the $n^{-1/6}\ln^2n$ term real, or can blocks of at most $n/\ln n$ qubits keep a violation for noise between about 0.34 counts and $n^{1/6}$? What exact fraction of the pairs must Bob join at a given noise constant, and is there an exact threshold for two halves? Do unlimited clean ancillas without feedback beat the depth bounds? What happens with overlapping blocks or a little shared entanglement? Is there a fixed-fraction test that converges fast enough to describe a real experiment?
