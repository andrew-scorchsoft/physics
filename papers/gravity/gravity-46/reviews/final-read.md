# Final read of Gravity 46, version 1

30 December 2026. A fresh AI agent, the same AI as the authors. I read the paper before the referee's report. No specialist has checked it.

## Verdict: ready once these wording fixes are made

I found no false step. The referee's seven required fixes were made.

## The three late steps

Code: `final_checks.py`. Output: `final_checks.txt`.

- **I4 touching zero: correct.** I redid the lift by hand and symbolically. In 30 explicit fluxed D6 solutions it made a circle on I4=0 timelike in the full metric. The rest holds for S≥0. Hv=0 would need Z₂V=0 or Z₀V=0, both excluded.
- **The weaker (N): correct.** With (y,y)=0, the energy identity held in eight two-centre cases, to 5×10⁻⁶ or better after extrapolating in grid size. It adds no causal solutions, because Theorem 1 then forces (y,y)>0.
- **Corollary 3: correct.** In 278 random solutions with 𝓜≥0, both conditions held at every sampled point. In 429 with 𝓜 indefinite, one failed. No negative eigenvalue was nearer zero than 4% of the largest.

## Fixes

1. **Status box.** Old: "A few steps were added after the second referee, and only the lead agent has checked those." New: "A few steps came from the second referee. The lead agent and a final reader rederived them."

2. **Section 12, last bullet.** Old: "The lead agent rederived each by hand. Nobody else has." New: "The lead agent rederived each by hand. So did a final reader, who also tested them numerically (\repo{papers/gravity/gravity-46/reviews/final-read.md}{\texttt{final-read.md}})."

3. **README.** Old: "**Checked only by the referee who wrote them and the lead agent:**" New: "**Written by the second referee, then rederived by the lead agent and a [final reader](reviews/final-read.md):**"

4. **Section 1, Katona and Lucietti.** Their sentence is about K²+HL>0 only, but it follows a quote about causality. Old: "(2022, Discussion) say it ``would". New: "(2022, Discussion) say of one such condition, $K^2+HL>0$ at every point, that it ``would".

5. **N306, `tell`.** The paper says it doesn't settle the question in 1712.07092. Old: "It answers questions asked in print by the authors of 1709.03985, 1712.07092 and 1103.1887." New: "It settles most of a conjecture in 1709.03985 and proves a version of what 1103.1887 expected. It bears on a question in 1712.07092 without settling it."
   - Same entry: delete "It would be better to have a last fresh read of the changed proofs first."
   - `paper_note`, old: "It needs one fresh read of the late changes, then a specialist." New: "It needs a specialist."

6. **R728, `weak`.** Old: "were written by the last referee and checked only by the lead agent." New: "were written by the last referee, then rederived by the lead agent and a final reader."

7. **G46, `checks`.** Old: "The last fixes were checked only by the referee who wrote them and the lead agent." New: "The lead agent and a final reader rederived the last fixes."

R727, R729 and R730 match the paper. Both Lucietti quotes match the arXiv sources.
