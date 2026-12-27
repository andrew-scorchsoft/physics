# Final checks before the noise paper

On 27 December 2026 we rechecked R100 and R101 before writing them up as [Gravity 13](../../../papers/gravity/gravity-13/README.md). AI agents did all of this. No specialist has checked it.

| Folder | What was done | What came out |
| --- | --- | --- |
| [search-r100](search-r100/REPORT.md) | A full search for the growth theorem in its final wording | Not found. Kaneko saw the growth first. One 1981 theorem on permutations is a special case |
| [search-r101](search-r101/REPORT.md) | A full search for the mass result | Not found. Bhatt and Kastrati need credit. Two side results had close published versions, so we left them out of the paper |
| [referee-growth](referee-growth/REPORT.md) | A fresh agent tried to break the growth proofs | The main theorem held. **The proof of the √ε bound had a gap**, and the agent wrote a new one. One side remark was false |
| [referee-mass](referee-mass/REPORT.md) | A fresh agent tried to break the mass proofs | The main theorems held, with extra conditions. **In four dimensions "same average" is only approximate** |
| [numerics](numerics/README.md) | The main numbers, worked out a second way | All agreed |
| [kaneko-definitions](kaneko-definitions/README.md) | Kaneko's published run, and our own runs with their exact settings | Single elements grow in Kaneko's own data at weak noise |

The finished paper then had two more referees and a source check: see its [reviews folder](../../../papers/gravity/gravity-13/reviews).

## Double check before writing to Kaneko

Andrew asked for one more check. Three agents each got a question, but not our answer. Their reports are in [double-check](double-check).

- [Kaneko's run](double-check/kaneko-run.md): the rise in single elements is real, and it's in the noise. The run can't tell an exponential from a power of time. One number in our paper was rounded unfairly, and is corrected.
- [The rate with true volumes](double-check/volume-rate.md): there's an exact formula, now Proposition B4 in the paper. A [third referee](../../../papers/gravity/gravity-13/reviews/referee-3.md) found no error in it, and pointed out that the form of the rate is standard in other fields. The paper now says so.
- [Whether weak noise must grow](double-check/does-weak-noise-grow.md): yes. The agent proved it for a point source and for a compact source, at every noise strength, with a block argument of its own.

**Follow-up after Gravity 13.** The [audit of Section 7](typical-values/AUDIT.md) supports its point-source conclusion. A [separate proof](typical-values/README.md) bounds the probability of any fixed interval by a constant times the inverse two-thirds power of proper time. This is for exponentially decaying count weights in four dimensions. It also handles several source points. [Appendix F of version 4](../../../papers/gravity/gravity-13/typical.tex) goes further and gives a stretched exponential lower scale in probability. [Appendix G of version 5](../../../papers/gravity/gravity-13/rate.tex) gives a positive exponential lower bound in probability. [Appendix H of version 6](../../../papers/gravity/gravity-13/limit.tex) proves convergence to a deterministic positive rate in probability for the signed point response. [Appendix I of version 7](typical-values/d48.md) gives improved pointwise upper bounds at fixed smearing. Tight two-sided brackets remain open. Only AI has reviewed this work.
