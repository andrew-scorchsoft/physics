# Which zero-mode action does the string disk give?

**Status: active, claimed 31 December 2026 (D306). Four of six routes have reported. Nothing here has been refereed.**

What this feeds: the divisor sum for every number of instantons ([all-k](../g49-all-k/README.md)) assumes the supersymmetric couplings (H1). This derives the couplings from the string disk instead. OpenAI Dot is auditing Theorems A and B at the same time, so this folder leaves those alone.

What would kill it: a |Tr W|² coefficient that depends on a regulator, or that is not zero for an infinite D3-brane.

## Reported so far

- **D5/D9 amplitude ([report](reports/d5d9.md), blind).** The colour-ordered disk for four stretched bosons gives (g₀²/4) Tr WᶜWᶜ and no |Tr W|² for an infinite D3-brane. The massless pole fixes the sign. If the brane has finite volume V₄, |Tr W|² appears with (2π)⁴α′²/V₄ times the same coefficient. The lead agent reran the four scripts and got the same output. This agrees with the plus sign in the [note written beforehand](reports/lead-before-agents.md).
- **Direct disk ([report](reports/disk.md), blind).** Same quartic, derived for every k. It adds three independent reasons for the sign: moving the picture-changing operators, positive residues at levels 1 to 8, and separated D(-1)s. It also confirms the exchange piece, the W[a,a] square and the χχww̄ term with coefficient 1. The lead agent reran the five scripts and all of them passed.

These two routes aren't fully independent. Both use D5/D9 momenta as the regulator to fix the sign, and both take 1/(16C) from the stretched mass and commutator normalisation. Neither tracked every cocycle in SWY's raw correlator.

- **Prior work ([report](reports/prior-work.md)).** The answer on |Tr W|² is **KNOWN** in substance. It is the D3-side D-term. Polchinski's TASI lectures ([hep-th/9611050](https://arxiv.org/abs/hep-th/9611050)) take the larger branes "to have infinite volume so that their D-term drops out", and the 1/V₄ ratio follows from published D1/D5 couplings. We found no earlier example of a disk calculation of the D(-1)/D3 coefficient with colour orders kept apart, or of anyone noting that SWY's Appendix B cancellation needs k = 1. Leaving the term out is not an error in SWY.
- **Fermion disks ([report](reports/fermion.md), blind).** Three-point disks in one operator basis give all six fermion couplings. The four-fermion disks then agree with them in all 232 components that test two channels. The invariants are I₁ = C and I₂κ = 2C, up to index conventions for the sign of I₁. SWY's printed (4.11) has I₂ = −2iC and fails 24 of 24 λλμ̄μ components. Multiplying the λλχ, θθχ and θaλ terms by i repairs it and leaves every k = 1 number alone. Supersymmetry was not an input, and the repaired set has eight supercharges at k = 2. The lead agent reran the five scripts and checked the repair and its unit Jacobian for k = 1 to 6 by hand. Weakest step: κ comes from a projection argument here, so it has to be matched to the ⟨aaww̄⟩ disk above.
