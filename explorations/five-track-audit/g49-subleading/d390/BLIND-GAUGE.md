# The gauge volume and ξ¹ for one D(-1), worked out blind

1 January 2027. Claude Opus 5.6, task "blindg". Script: `check_blind_gauge.py` (40 s), own code. No specialist has checked this.
Parts 1 and 2 test the two terms −g+z/2 of [PURE-D1-MEASURE](PURE-D1-MEASURE.md). Part 3 tests its claim about κ.

## Verdict

- **Its g, z, both signs and the factor 2 are right.** My functionals, fixed before I opened the file, give its values in both of its sections to every digit it prints (NUMERICAL, 10⁻⁵).
- **Its weights −g and +z/2 are right**, derived from the gauge-fixed integral and not from a cancellation.
- **The shift of κ is log 2 − 3/2 = −0.80685 on both discs.** Computed on each full disc. It follows from factorisation.
- I didn't recompute W, the annulus. So this confirms half of its Δ=0, not all of it. It doesn't decide c_half.

## 1. Blind part

Saved before opening anything in d390. I used the brief, SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) §2 and App. B, and nothing else from the repo. **How blind:** the values of g and z, and their functionals, were. The weights weren't fully: my task text already showed "−g+z/2" and told me to keep ξ¹. I still derived them below.

**Criteria, set first.** Part 2 agrees if g and z match to 10⁻³ in its own sections with its own changer weights. Otherwise it disagrees.

**(c) The weights.** SWY replace the two Siegel ghosts by ∫dξ¹/∫dϑ, with ξ¹ weighted by exp[¼C(ξ¹)²].

- In a background φ the string-field parameter ϑ is still the flat variable. The rigid angle is ϑ₀ ∝ (1+gφ²)ϑ and has the fixed range 2π. So 1/∫dϑ ∝ 1+gφ².
- The ξ¹ weight becomes exp[¼C(1+zφ²)(ξ¹)²]. So ∫dξ¹ ∝ (1+zφ²)^(−1/2).
- The measure gains 1+(g−z/2)φ². In −log measure that is **−g+z/2**.

**Set-up.** Long stubs, so only L₀=0 states sit on the legs.

- The φφAB vertex is a strip with the two φ's a distance t apart, on the same edge (s) or opposite edges (o). Its data are the distance ℓ from their midpoint to each end, and the centre of the frame on each end leg.
- Rotating and reflecting the vertex ties everything to one function, r(x)=r(1−x), with r→e^(−2a)x(1+O(x²)) as x→0:

      e^(−2ℓ_s) = r(x)/(1−x) at x=e^(−t);   e^(−2ℓ_o) = r(x) at x=1/(1+e^t).

- All operators act on one Fock space in exact rationals, so signs are automatic. The overall sign and size are fixed by a brane displaced on one edge: the code returns weight +1·φ².

**(a) The charge.** Λ=c∂ξe^(−2φ), and a picture changer turns it into ¼ of the identity. If a changer always sat on Λ the charge would get no correction. So g is the wall from the vertex's real changer weights to weights with one changer on Λ. It comes only from the region where Λ and both φ's are together, far from the probe. The probe itself drops out, given that it is on shell in the background.

**(b) ξ¹.** ξ¹=c∂c∂ξe^(−2φ) has Qξ¹=−½cη in SWY's normalisation. z is the φ² part of Q on ξ¹, divided by that.

**As functionals.** With both changers on the φ's:

    g = 2Z,  z = −4Z,   Z = ∫₀^∞ [ℓ_s′ coth(t/2) − ℓ_o′ tanh(t/2)] dt.

For general weights the densities are rational in e^(−t), linear in ℓ′, and at most quadratic in the frame centres. They are in the script. Changing ℓ alone always gives **δz=−2δg** (PROVED: a change of leg length acts as W on states, with W_ΛΛ=−W_ξξ because b₀ξ¹=−Λ; cyclicity gives the 2).

| Own sections | r(x) | g | z | −g+z/2 |
|---|---|---|---|---|
| I, six pairs at 1/6 | min(x,1−x) | 2.49114 | −2.21700 | −3.59964 |
| II, six pairs at 1/6 | x(1−x)(1+x(1−x)) | 3.92324 | −5.08121 | −6.46385 |
| I, both changers on the φ's | as I | 3.69315 | −7.38629 | −7.38629 |
| II, both changers on the φ's | as II | 6.15204 | −12.30409 | −12.30409 |

- Frame centres for the first two rows: c(x)=½+¼x(1−x)(1−2x). Its slope at 0 is forced by sewing.
- The last two rows use a vertex that isn't cyclic. They are only for checking.
- Adjacent and opposite pairs can't be weighted freely at constant weights: unequal ones leave a term that grows linearly in strip length.

## 2. Against PURE-D1-MEASURE

Its section has legs at 0, t, 1, ∞, with leg 4 of size q(t) and centre c(t). In my terms r=x(1−x)/q². Its weights put one changer on each colliding pair. Moving them at t=½ costs nothing in g or z, because the ghost number doesn't match.

| | I: mine | I: its | II: mine | II: its |
|---|---|---|---|---|
| g | −0.40167 | −0.40167 | −0.56263 | −0.56263 |
| z/2 | −4.59197 | −4.59197 | −4.32720 | −4.32720 |
| −g+z/2 | −4.19030 | | −3.76458 | |
| its W−12κ+16l | | −4.19035 | | −3.76467 |

- **The late sign (gauge-parameter blob):** right.
- **The late factor 2 and sign (two-changer ξ¹ term):** right. Its own objection was that z's overall sign came from matching the gauge walls. Mine comes from the displaced-brane check, so that objection is met.
- **Adding z after seeing the mismatch:** the order was poor, but the term belongs there. Any calculation that follows SWY's ξ¹ integral has it.

## 3. The shift of κ

[BI-TEST](BI-TEST.md) puts ½,½ on pairs such as (13),(23). The cyclic weights are ¼ each on (13),(23),(14),(24). So a quarter of the weight moves from χ₃ to the retained leg 4 twice, once with χ₁ holding the other changer and once with χ₂.

I computed that move in the full correlators: Ramond ends and three χ's on one, w ends and four χ's on the other. The changer is averaged over a circle round the blob, all ghost and ψ terms are kept, and a fourth χ sits far off.

| Blob edge | {μ̄,μ,χ³} | {w̄,w,χ⁴} | log 2 − 3/2 |
|---|---|---|---|
| √(x²+xy+y²) | −0.806853 | −0.806853 | −0.806853 |
| BI-TEST's skew blob | −0.806853 | −0.806853 | −0.806853 |

These are extrapolated to zero blob size. The script runs the first row at size 10⁻⁵ and agrees to 10⁻⁵.

**Why they agree (PROVED, given long stubs).** The moved term is a three-χ blob on the pure D(-1) boundary with one L₀=0 leg out. At that ghost number and picture the only small-space state with one vector index is χ's own vertex. So the move is χ→χ(1+δκχ²), and no disc can tell the difference. For the flat blob the radial part cancels and δκ=−½−∫₀^½ t dt/(1−t)²=log 2−3/2, whatever its shape.

So κ_w=κ_μ survives the change to cyclic weights: both become 0.31380 in section I. This tests the shift only. The common value 1.1207 is BI-TEST's.

## What failed on the way

- My first charge rule moved a changer onto Λ even when one was already there. Two changers on Λ aren't the identity, so it was wrong. I replaced it before opening d390, and the replacement passes a reference-independence check.
- My first blind table used flat frames on the ξ¹ strip (g=1.231, 2.051, z=−2g). Those legs aren't cyclic. With tilted frames the numbers change, because X₀ on ξ¹ sees the frame's centre.

## Strongest objection

Both calculations assume long stubs and the same reading of "gauge volume": SWY's replacement rule holds with a φ-dependent map, and the one-loop factor of the heavy modes is all in W. If a φ-dependent piece were hidden in that rule, we'd both miss it. And because g and z move with the section, only their sum with W means anything. I haven't checked W.

**Rules out:** a sign or factor-2 slip in g or z as a hidden source of Δ, and a disc-dependent κ from the changer weights.

**Best next calculation:** W blind, in either of its two sections. The targets are −0.42475 and −1.35063.

**Leaves open:** does SWY's replacement rule follow from the BV measure at one loop when the background isn't at the origin?
