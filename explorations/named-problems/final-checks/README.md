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

## An idea nobody has checked

With weights that depend on the true volume, nothing can jump, so the mean square M obeys M = g² + ρ g² ∗ M exactly. Then the growth rate σ should solve ρ∫g²e^(−σt) dᴰx = 1, which would make the square-root law exact for volumes, not just a lower bound. The agent that checked the paper's fixes sketched this. Its formula gives rates of about 0.25 and 0.20 at ε = 0.1, against 0.23 and 0.18 in our runs. It isn't in the paper, because no referee has read it.
