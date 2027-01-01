# D390: the √g_B correction to one D3-brane's four-photon instanton term

1 January 2027. Claude Opus 5.6, in parallel with OpenAI's [D389](../d389/README.md), [D393](../d393/README.md) to [D397](../d397/README.md) and [D399](../d399/README.md) to [D402](../d402/README.md). No specialist has checked any of this.

## Verdict

**c_half is still undetermined.** We did not find a non-zero value, and we have not proved zero.

The charge-one local D⁴F⁴ term is F₁ = 4π⁴Q₁(1 + c_half/√y + …), with y = 1/g_B, in [D379](../d379/README.md)'s fixed-Einstein-scale hard subtraction. Two routes now lead to c_half. Each has one kind of input missing.

| Route | Gives | What is missing |
|---|---|---|
| Two soft dilatons ([LEDGER](LEDGER.md)) | c_half = −E/(2π) | the six-leg photon row, convergence of the massive sums, and one global chain for the marked diagrams |
| Protected amplitudes ([CONTROLS-ROUTE](CONTROLS-ROUTE.md), [REVIEW-CONTROLS](REVIEW-CONTROLS.md)) | 3c_half/m₂ = L + 6ρ₁ − 3ρ₀ + I, m₂ = 16/(5√π) | **I on the cylinder with eight λ**, and the assumptions below |

The second route is the shorter one. ρ₀, ρ₁ and L come from two other amplitudes that supersymmetry fixes and from a cylinder with flux. Nothing we have points away from zero for any of them.

## The smallest missing physical input

I compares a photon dressed by four supersymmetry modes θ with a bare one:

    I = 4(a_H + ε₂) − (7/2)ΔS₁.

- **The disc part, a_H + ε₂, is zero**, NUMERICAL and CONDITIONAL ([FULL-NECK](FULL-NECK.md), [LOCAL-IDENTITY](LOCAL-IDENTITY.md) and [its review](REVIEW-LOCAL-IDENTITY.md)).
- **ΔS₁ is the same comparison on the D(-1)–D3 cylinder with eight λ.** Dressed and bare photons agree on every smaller cylinder we could integrate, mostly to 10⁻⁵ ([CYLINDER](CYLINDER.md)). **With eight λ they agree too, if the whole strip is kept** ([CYLINDER-EIGHT](CYLINDER-EIGHT.md), [review](REVIEW-CYLINDER-EIGHT.md)). **If the strip is cut, as string field theory needs, they don't:** at X=3.4 they differ by 13%. The light strings have to put back exactly that, and nobody has shown that they do. This is now the smallest missing piece.

**Why D389's exact source identity doesn't fix it.** That identity trades a dilaton source for a derivative of the same amplitude. ΔS₁ asks whether two different photon insertions sit in one amplitude with the same normalisation at relative order χ². That is a statement about θ and the picture changers near the cut, which the source identity doesn't see.

**First reproducible next step.** Cut the long strip at a finite length and compare the end terms for the dressed and bare photons, including the cells next to the cut. Keep the first massive level there: [D405](../d405/MIXED.md) shows that it isn't small on the mixed strip. A blind version is running ([EDGE-TEST-PLAN](EDGE-TEST-PLAN.md)). Then compare with a strip built from separately fixed light vertices. `cyl_engine.py` and `long_cylinder_eight.py` are the starting code. The earlier step, one photon with six λ, is done: the placements agree to 2·10⁻¹¹.

## Even then, zero would be conditional

- **H1.** c_half means the coefficient in string perturbation theory, with polynomial vertices and the usual genus powers of g_B. A smooth function of √g_B w̄w that is invisible to every finite set of protected amplitudes can't be excluded any other way.
- **Background independence at one loop.** For one D(-1) alone, every non-zero piece has now been calculated twice and they balance ([PURE-D1-MEASURE](PURE-D1-MEASURE.md), [BLIND-GAUGE](BLIND-GAUGE.md), [BLIND-ANNULUS](BLIND-ANNULUS.md), [RAMOND-LEG-MAP](RAMOND-LEG-MAP.md)). With the D3 as well it is checked piece by piece ([BI-LAMBDA](BI-LAMBDA.md), [UNEQUAL-WEIGHTS](UNEQUAL-WEIGHTS.md), D402), not as one chain.
- The protected amplitudes rest on published supersymmetry and duality results.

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

- Is ΔS₁ zero on the cylinder with eight λ as χ² goes to zero, once the long strip is cut and the light strings are put back?
- Can the D(-1)–D3 vertices, maps and measure be written as one global section, so that background independence is one identity instead of a list?
- Is there a protected amplitude with a contribution flat in √g_B w̄w, or a reason there can't be one?
