# Which zero-mode action does the string give?

**Status: finished 31 December 2026 (D306). Work by Claude agents. One fresh AI referee read the action. No specialist has checked any of it.**

The [proof of the divisor sum for every k](../g49-all-k/PROOF.md) assumes a particular action and measure, called H1. This page asks whether the string really gives them. It leaves the mathematical proof alone.

**Final native follow-up:** [D307 contour and independent measure audit](d307/README.md) proves robustness of the specified reduced real cycle under a broad auxiliary regulator for all k, and finds an obstruction to the naive fixed-action Wick rotation at infinity. It does not prove the full physical cycle. The independent measure auditor reproduced the corrected constants.

## Answer

**For an infinite D3-brane, at leading order, yes for the action.** Two groups of agents who couldn't see each other's work got the same action, and it is the one in H1. The measure has the right power of k and the same phase for every k. **One assumption is left:** that the string integral runs over the ordinary real cycle, once, and nothing else.

Nothing here has met the project's bar for a breakthrough, and it doesn't prove S-duality.

## The strongest statement we can defend

> **If** (a) the D3-brane has infinite volume, (b) we work at leading order in the string coupling, where the zero-mode action applies, (c) disks at zero momentum are the limits of disks with small momentum, (d) SWY's photon vertices and Sen's rule for the ghost and gauge modes hold, and (e) the k-instanton integral runs over the real cycle with weight ζᵏ and no other cycle,
> **then** the bosonic action, the six fermion couplings and the measure are those of H1. With [Theorem B](../g49-all-k/PROOF.md), the k-instanton D⁴F⁴ term divided by the one-instanton term is Σ_{d|k} 1/d for every k, once ζ is absorbed into the theta angle.

This is the leading term in each instanton sector, not Green and Gutperle's whole function. ζ can be absorbed only if it is a phase.

## The action

C is SWY's C_{D²}, and Wᶜ = w̄τᶜw is a k × k matrix.

    S = −2C Tr[χ_a,χ_b]² − Tr[χ_a,a_μ]² + w̄χ_aχ_a w + (1/16C) Tr(Wᶜ + κ iη̄ᶜ[a,a])² + six fermion terms

| Input | Result | How we know | Label |
|---|---|---|---|
| Quartic in w | (1/16C) Tr WᶜWᶜ for every k, with no \|Tr W\|² | Three disk calculations. None assumes supersymmetry | CONDITIONAL on (c) |
| Sign κ and the [a,a] terms | Those of H1 | ⟨aaww̄⟩ disk, and supersymmetry separately | CONDITIONAL on (c) |
| Fermion couplings | c_λλχ c_θθχ / c_θaλ² = C and κ c_λλχ c_μ̄μχ / (c₁c₂) = 2C | Fermion disks, and supersymmetry separately | CONDITIONAL on standard spin fields |
| Two blind routes give one action | Agree at k = 2 and 3 | [Script](code/cross_check_actions.py) on random backgrounds | NUMERICAL |
| Eight supercharges | Yes for this action, no for (4.11) as printed | Exact integers at k = 2, 3, 4 | Computer check, not a proof for all k |
| No other leading coupling | None found | Counting powers of C | Argued |

**Are the values forced?** Yes, given the conditions above. The fermion phases are fixed up to redefining the fields. The quartic is fixed because each colour ordering gets its own number.

**The explicit alternative.** With one D3-brane, supersymmetry alone allows S + (v/16C)(Tr Wᶜ)² for any v. It multiplies the ratio to k = 1 by [(1+v)/(1+kv)]^{7/2}. The disks give v = 0 for an infinite brane. On a brane of finite volume V₄ they give v = (2π)⁴α′²/V₄, so **H1 fails there**. No single v turns p(k)/k into the divisor sum.

### Why k = 1 couldn't settle it

SWY's Appendix B finds that a contact term cancels between two orderings. That is right for k = 1. For k > 1 the two orderings carry different colour. Each one integrates to −1, because the integrand is the derivative of (π/2K)². Adding the exchange term gives

    Q + 2(P − Q) = 2P − Q = Tr WᶜWᶜ,   P = (w̄ⁱw_i)(w̄ʲw_j),  Q = (w̄ʲw_i)(w̄ⁱw_j).

The opposite sign would give 3Q − 2P, which is unbounded below.

## The measure

| Input | Result | Label |
|---|---|---|
| Power of k | k^{−5/2}: +2 from four positions, −4 from eight fermions, −½ from U(1). SWY print k^{−7/2}, which is right with 10 and 16 | Derived, given (d). Found before in G49, now by a blind agent |
| Powers of 2, π, α′ | All agree with SWY for k = 1 to 6 | Derived, given (d) |
| Local phase | i for every k | Derived, given (d) |
| Fermion ordering | No sign that depends on k, apart from sᵏ | Derived |
| Auxiliary field D | Its Gaussian must be normalised to 1, including i^{3k²} | Derived |
| Two distant instantons | Measure tends to half the square of one. k^{−7/2} would give half of that | NUMERICAL |
| Real cycle, once, and no other | Not derived | **ASSUMED** |

As a check on the constants, a separate simulation of the k = 2 integral gave 1.502 ± 0.021 over all 12 production runs (1.488 ± 0.020 weighted by the runs' own errors). The divisor sum is 3/2 and SWY's value is 2.

SWY's own route first adds a mass and rotations. That sum is exp(a Σ qᵏ Σ_{d|k}1/d), so its connected part is the divisor sum at every k. We [checked it](code/deformed_sum.py) exactly up to k = 6. This was known.

## For PR #155

**Nothing here invalidates its assumptions** for SWY's infinite brane. Four things to keep in view:

- H1 is false for a D3-brane of finite volume, and so is the step that removes the Fayet–Iliopoulos value.
- (4.11) as printed isn't H1. The proof has to use the repaired phases.
- H1 needs the auxiliary Gaussian normalised with its own phase.
- The real cycle is still an input. Two distant instantons fix ζ_k = ζ₁ᵏ, but can't see a cycle that never reaches large real separation. Such cycles exist. Turning every centred boson by i gives one.

## Fairness to SWY

- The slip in (4.11) is a dropped phase, not wrong physics. Their general action (4.9), with the C₍₆₎ = −i of their Appendix A, already has it.
- Their one-instanton result doesn't change.
- Leaving out |Tr W|² is right, because their brane is infinite.
- Don't extend their Appendix B to k > 1 by adding colour factors. Its printed signs, read for one ordering, give 3Q − 2P.

## What isn't ours

- The larger brane's D-term drops out at infinite volume: Polchinski's TASI lectures, [hep-th/9611050](https://arxiv.org/abs/hep-th/9611050), and Johnson's primer, [hep-th/0007170](https://arxiv.org/abs/hep-th/0007170).
- Both moment maps at zero momentum for general k: Maccaferri and Merlano, [1801.07607](https://arxiv.org/abs/1801.07607) and [1905.04958](https://arxiv.org/abs/1905.04958).
- The volume ratio: David, Mandal and Wadia, [hep-th/0203048](https://arxiv.org/abs/hep-th/0203048), for D1 and D5.
- The general matrix action: Dorey, Hollowood, Khoze and Mattis, [hep-th/0206063](https://arxiv.org/abs/hep-th/0206063).

We found no earlier example of the four-boson disk for general k with the orderings kept apart, or of the k > 1 point about Appendix B. [Search and its limits](reports/prior-work.md), 31 December 2026.

## Weakest points

1. The integration cycle.
2. The three quartic disks all use small momenta along D5/D9 directions. None tracks every cocycle in SWY's own correlator.
3. 1/(16C) uses the coupling read from stretched-string masses.
4. The referee tested the fermions by supersymmetry and didn't recompute the fermion disks. Nobody has refereed the measure separately.
5. Every agent is the same kind of AI, so they may share blind spots.

## What failed on the way

- The lead agent's first literal reading of Appendix B gave the wrong contact sign. The reduction agent and the referee met the same thing.
- The lead agent's comparison script first used the wrong sign option, which looked like a clash between two agents. It also raised w̄ with one sign throughout, which made the repaired action look wrong. Both are fixed.
- A duality x ↔ 1−x doesn't fix the contact sign. A modulus argument doesn't fix the ⟨aaww̄⟩ sign.
- A hard cutoff near x = 1 fakes a |Tr W|² term, because the end point dies only as 1/log².
- Early k = 2 simulations were too noisy to use. A run with the literal (4.11) was stopped without a result.
- Each report lists its own mistakes.

## What it leaves open

**The smallest remaining test.** Take k = 2 in string field theory, with the small kinetic term h still switched on. Rotate the relative time-like modes and the ghost modes to the real cycle, then let h go to zero, from large separation down to none. The key is the actual relative integration class, including decay at infinity; no finite singularity crossing is insufficient. The [native D307 audit](d307/README.md) disproves a straight fixed-action time rotation by an explicit growth cone already at k=2, but proves robust removal on the specified real Euclidean cycle. A full physical transport must control infinity and extra cycles. Logged as D307.

A k = 3 simulation wouldn't settle this. It would test the integral, which already has a proof.

Nothing here could be seen in an experiment.

## Reports and code

| Route | Report | Blind? |
|---|---|---|
| Written before any agent reported | [lead](reports/lead-before-agents.md) | – |
| Direct disk | [disk](reports/disk.md) | Yes |
| D5/D9 amplitude | [d5d9](reports/d5d9.md) | Yes |
| Reduction, supersymmetry and colour | [reduction](reports/reduction.md) | Yes |
| Fermion disks | [fermion](reports/fermion.md) | Yes |
| Measure and contour | [measure](reports/measure.md) | Yes |
| Earlier work | [prior-work](reports/prior-work.md) | – |
| Hostile referee of the action | [referee-action](reports/referee-action.md) | Not shown our reasoning |

    python explorations/five-track-audit/g49-physical-action/check.py

It takes about a minute on four cores and needs NumPy, SciPy, SymPy and mpmath. The k = 2 simulations take about 2.5 minutes each and aren't included.
