# The most compact stable star, for every sound speed cap at once

**In progress.** Working notes for [D12](../../DIRECTIONS.md#d12). AI-derived, and not reviewed by a specialist.

The question: if the squared speed of sound in a star never passes a fraction `s` of light's, is the star made of the stiffest allowed matter, `p = s(eps - eps_0)`, always the most compact stable one? [Urbano and Veermäe](https://arxiv.org/abs/1810.07137) conjectured it in 2018. [G08](../../papers/gravity/gravity-08) proved the exact limit at `s = 1/3` only, by computer.

Where it stands on 26 December 2026:

- The argument from [critical-cloud](../critical-cloud) extends to relativity if a star is compared with the whole family of stiffest stars and not just one. It reduces the conjecture to a sign condition on that family. One AI referee re-derived it and found no fatal error and no gap ([reviews](reviews)).
- The sign condition holds by a wide margin in ordinary numerics. It has also passed an interval arithmetic check for every cap from 0 to 1 ([certificate](certificate)). **That check isn't refereed yet**, so treat the condition as unproved for now.

What would kill it: a gap in the reduction, a stiffest star that breaks the sign condition, or an earlier proof.
