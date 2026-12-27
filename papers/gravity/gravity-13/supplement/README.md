# The working proofs that Theorem 15 rests on

[Appendix J](../weak.tex) uses estimates from these five notes, so they're part of the proof. We've copied them here so that the paper doesn't depend on branches that could disappear.

| Note | What Appendix J takes from it |
| --- | --- |
| [MEAN](MEAN.md) | How fast the averaged response falls off, and why its regular part is smooth enough |
| [INTERIOR](INTERIOR.md) | The effect of one changed count between two steps |
| [PROOF](PROOF.md) | The weighted recursion, the first-mark estimate and the two-shell formula |
| [COUNTS](COUNTS.md) | The bound at every order on paths that skip added points, used in (J3) |
| [POINT](POINT.md) | The Gaussian limit at a random displacement, used in J.5 |

They were written on 27 December 2026 for questions [D49](https://github.com/andrew-scorchsoft/physics/tree/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/smearing-limit) and [D51](https://github.com/andrew-scorchsoft/physics/tree/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/typical-smearing). The text is unchanged from that commit, apart from the links and one space in a formula. The parts about detectors and pulses aren't needed here.

The notes are written for six layers. Section J.2 of the paper says why the same estimates hold for eight. AI wrote and checked them. No specialist has.
