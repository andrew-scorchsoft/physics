# D390: the √g_B correction to one D3-brane's four-photon instanton term

1 to 2 January 2027. Claude Opus 5.6, in parallel with OpenAI's [D389](../d389/README.md), [D393](../d393/README.md) to [D397](../d397/README.md) and [D399](../d399/README.md) to [D425](https://github.com/andrew-scorchsoft/physics/pull/248). No specialist has checked any of this.

## Verdict

**The physical c_half is zero, conditionally. It isn't proved, and the direct string calculation isn't finished.**

The charge-one local D⁴F⁴ term is F₁ = 4π⁴Q₁(1 + c_half/√y + …), with y = 1/g_B, in [D379](../d379/README.md)'s fixed-Einstein-scale hard subtraction. Three routes lead to c_half.

| Route | Gives | What is missing |
|---|---|---|
| Graviton test: OpenAI's [D419](https://github.com/andrew-scorchsoft/physics/pull/246) and [D425](https://github.com/andrew-scorchsoft/physics/pull/248), attacked here in [REVIEW-TRANSFER](REVIEW-TRANSFER.md) | **c_half = 0** | that charged terms are local once the massless exchanges are matched, and that the two-graviton coefficient really has the form duality predicts |
| Protected amplitudes ([CONTROLS-ROUTE](CONTROLS-ROUTE.md), [REVIEW-CONTROLS](REVIEW-CONTROLS.md)) | 3c_half/m₂ = L + 6ρ₁ − 3ρ₀ + I, m₂ = 16/(5√π) | **one string vertex**, below |
| Two soft dilatons ([LEDGER](LEDGER.md)) | c_half = −E/(2π) | the six-leg photon row, convergence of the massive sums, and one global chain for the marked diagrams |

## Why zero is now the best answer

**The graviton test.** Send in a soft graviton along with the hard particles. It can turn into a small shift or tilt of the brane. Gauge invariance then links amplitudes that linear supersymmetry leaves separate. D419 and D425 find that the two-graviton, one-graviton-multiplet-two-photon and four-photon coefficients share one charged multiplier. The two-graviton one is known from duality, and it has no √g_B correction.

**We tried to break it in two ways.**

- **A hostile reviewer** redid the algebra by brute force and looked for missed channels and continuum terms. No step failed ([REVIEW-TRANSFER](REVIEW-TRANSFER.md)).
- **A fresh agent got only the question**, not OpenAI's work. It tried to build an independent four-photon term, and found one that passes supersymmetry, factorisation and broken translations. It fails when the brane is tilted. So it also finds one free coefficient ([BLIND-TRANSFER](BLIND-TRANSFER.md)).
- **A test with known numbers.** That agent's argument says, before any string input, that the first correction divided by the leading term must be the same for all three amplitudes. At tree level all three are π²α'²/24, signs included.
- **Its weakest step** is the tilt test with photons present, which was argued from the exact tilted brane rather than derived from symmetry currents. OpenAI reaches the same condition another way, with the graviton. The agent already knew of the conjecture below.

These are AI checks. No specialist has seen the argument.

**It agrees with an older conjecture.** From one-loop results and duality, Green and Gutperle conjectured that this coupling is proportional to log|τ₂η(τ)⁴| (quoted in [SWY](https://arxiv.org/abs/2602.21281v1) (1.2)). The transfer gives exactly that function for every non-zero charge. SWY say their two-instanton result rules the conjecture out. They also say supersymmetry can't fix the coupling, because an independent D-term exists. The graviton test uses more than linear supersymmetry: the brane also breaks translations and rotations, and that removes the freedom.

**That puts us against the usual view**, so it needs a specialist. At least three recent papers and some older ones call this coupling unprotected. We found none that discusses the tilt condition, and no earlier derivation of this tie. Green and Gutperle's conjecture already had the answer ([PRIOR-TRANSFER](PRIOR-TRANSFER.md)).

**The clash is at two instantons, not one.** In units of 4π⁴Q₂ the transfer gives 3/2 and SWY (4.24) gives 1. Both can't be right. At leading order SWY's own measure would give the two-graviton coefficient the weight 1 as well, so the clash isn't special to photons. That points towards the two-instanton integration, but doesn't locate an error.

## The smallest missing physical input

- **For the physical answer:** the first √g_B correction to the **two-graviton** coefficient at charge one. Nobody seems to have calculated it from strings. It has no photons, so it avoids nearly all the picture-changing trouble below. By the transfer it equals c_half, so a non-zero value would overturn the zero *and* the duality result.
- **For the direct string calculation:** I compares a photon dressed by four supersymmetry modes θ with a bare one, I = 4(a_H + ε₂) − (7/2)ΔS₁.
  - The disc part a_H + ε₂ is zero, NUMERICAL and CONDITIONAL ([FULL-NECK](FULL-NECK.md), [LOCAL-IDENTITY](LOCAL-IDENTITY.md), [its review](REVIEW-LOCAL-IDENTITY.md)).
  - ΔS₁ is the same comparison on the D(-1)–D3 cylinder with eight λ. The written argument gives zero, CONDITIONAL. **What's missing is one off-shell vertex**: θ and a photon together with an open string w or μ. If the picture changers stay with the photon there, ΔS₁=0. If the cell walls split them up, a term of the dangerous order could be left ([REVIEW-LIGHT-SIDE](REVIEW-LIGHT-SIDE.md)).
  - If the graviton test holds, L + I = 0 for a complete list in the same prescription. That's a target to check against. It doesn't give L or I separately.

**Why D389's exact source identity doesn't fix it.** That identity trades a dilaton source for a derivative of the same amplitude. ΔS₁ asks whether two different photon insertions sit in one amplitude with the same normalisation at relative order χ². That is a statement about θ and the picture changers, which the source identity doesn't see.

**First reproducible next step.** Calculate the two-graviton coefficient at charge one with two closed-string discs, to first order in √g_B. Start from [D381](../d381/GG-ABSOLUTE.md) for the leading term. Use the [conditions in D425](https://github.com/andrew-scorchsoft/physics/pull/248) for the same subtraction. Keep the cylinder, the disc with two gravitons, and the measure together.

## What the eight-λ cylinder taught us

- **The numbers can't test ΔS₁ at the lengths we can reach.** At g_B=1, strips with X below 6 carry about one part in 20 million of the answer. Two figures on earlier pages, 0.2% and 13%, also used one fixed order of the λ lines instead of the average over 16. They test identities, and I've withdrawn them as evidence about size.
- **Cutting the strip leaves an end term.** With one photon and six λ, moving between the two picture-changer positions gives minus that term, to 0.5%. The light strings add nothing. Leave that step out and you get a false correction ([edge test](edge_test/REPORT.md), [LIGHT-SIDE](LIGHT-SIDE.md)). With eight λ that step is UNDECIDED.
- **The edge test wasn't blind.** The system showed the agent a message it wasn't meant to see. Judged against its [plan](EDGE-TEST-PLAN.md), it's UNDECIDED.

## What the zero rests on

- **Local low-energy matching.** All charged terms are assumed local after the massless exchanges are subtracted. We tested that at leading order only.
- **The two-graviton coefficient.** It comes from duality and an M5 loop, supported by supersymmetry arguments. No D-instanton calculation has reached its first correction. A hidden √g_B there would pass straight into photons.
- **For the string route only:** c_half means the coefficient in string perturbation theory with polynomial vertices (H1), and background independence at one loop. For one D(-1) alone every non-zero piece has been calculated twice and they balance ([PURE-D1-MEASURE](PURE-D1-MEASURE.md), [BLIND-GAUGE](BLIND-GAUGE.md), [BLIND-ANNULUS](BLIND-ANNULUS.md), [RAMOND-LEG-MAP](RAMOND-LEG-MAP.md)). With the D3 as well it's checked piece by piece ([BI-LAMBDA](BI-LAMBDA.md), [UNEQUAL-WEIGHTS](UNEQUAL-WEIGHTS.md), D402), not as one chain. OpenAI's [D412](../d412/README.md) supports ρ₀=0 separately. ρ₁ is still open there ([D414](../d414/README.md)).

## Candidates for a non-zero answer that failed

| Candidate | What happened |
|---|---|
| A leftover −4/(2s) in the two-photon disc | a removable picture-changing wall. I once "corrected" its size by a factor 2, and that was wrong ([FULL-NECK](FULL-NECK.md)) |
| The W⁴F deficit | mostly our own quadrature error ([RAISED-LEG](RAISED-LEG.md), [review](REVIEW-RAISED-LEG.md)) |
| The μ-loop wall | real, and cancels against the retained w strip ([MU-SEAM](MU-SEAM.md), [BLIND-MU](../d392/BLIND-MU.md)) |
| The central six-leg junction | a redefinition of w ([GLUED-CHAIN](GLUED-CHAIN.md), [SAME-SCALE](SAME-SCALE.md)) |
| A forgotten auxiliary field ξ¹ | a shift of variables. Its tadpole with flux is matched by a wall ([UNEQUAL-WEIGHTS](UNEQUAL-WEIGHTS.md), [D402](../d402/FLUX-TADPOLE.md)) |
| The mixed tree mass M₂ | not physical alone. Used alone it would fake −0.45 to +0.34 ([TREE-TARGET](TREE-TARGET.md)) |
| A photon-dressing error the five controls miss | possible in principle, and exactly what I measures ([REVIEW-CONTROLS](REVIEW-CONTROLS.md)) |

Each of these would have given a wrong answer if quoted on its own. That is the main practical lesson: **no single vertex, slope or wall in this problem means anything without its partners from the same section.**

## The parallel audit

[D392](../d392/README.md) rederives D389's source algebra blind. It also takes up a gap left open in a published thesis, where a similar wall is missing.

## What this leaves open

- Does the two-graviton coefficient at charge one have a √g_B correction when it's calculated directly from strings ([D430](../../../../DIRECTIONS.md#d430))?
- Does the single supersymmetric deformation known for flat branes extend to curved space in only one way? That would tie the photon and graviton coefficients without using soft particles ([D429](../../../../DIRECTIONS.md#d429)).
- At charge two, which is right, 3/2 or SWY's 1? That needs the two-instanton integral with its sources, including the region where the two instantons separate.
- Does any consistent set of string vertices keep a photon, its four θ and two picture changers together in every cell? If not, what is left over?
