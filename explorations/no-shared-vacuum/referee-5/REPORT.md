# Referee's report: the growth proofs, and the previous referee's own additions

*28 December 2026. A fresh agent, asked to break both sets. No specialist has checked any of this. My own additions, marked "mine", haven't been refereed.*

## Verdict

**Every numbered theorem in [growth/PROOF.md](../growth/PROOF.md) is PROVED.** I found no error in a constant. The repairs are about hidden conditions.

**[Referee 3's](../referee-3/REPORT.md) formulas mostly hold, but three things it says are FALSE:**

1. "Points that share a past link stay correlated in every finite state." There are finite states with no correlation at all between different points.
2. Its two numbers for past links in a big-bang universe are about 11% too high.
3. Its big-bang state doesn't grow in proportion to age. As written it grows like age squared. A small change fixes that.

**The 10 micrometre claim isn't proved, and the theorem can't reach it.** The arithmetic is right (6.9 to 12.5). But Theorem 3 holds the blob fixed while the region grows, and its method gives out for blobs wider than about T^{1/5} grains, or 10⁻²³ m. The rest is an extrapolation. My own webs support it, for blobs up to 3 grains wide.

## A. growth/PROOF.md

| Step | Verdict | Notes |
| --- | --- | --- |
| **Theorem 1**: Hölder, block cutting, second moment | PROVED | I get S = 2, 2.206, √6 and 4 ln T, 6.93 T, 5.13 T² |
| Retraced walks | PROVED | They count \|Δ\|⁴ twice when x = x' and y = y'. That only helps |
| Lemma, D = 4 | PROVED | ds ds'/4ρ is exact at fixed t. G ≤ 24πT/ρ |
| Lemma, D = 3 and D = 2 | PROVED | I redid each region and each Jacobian. Both are o(d²), which is all that's used |
| Loop counts 55.3, 148.8, 74.4 | PROVED | Mine: 55.27, 148.83, 74.42, by hand and by quadrature. All loop terms are positive, so the total is the true limit, not just a bound |
| Constants 0.348 and 1.133, D = 2, 3 | PROVED | On my webs the least average lies between floor and ceiling at every T from 3 to 8 ([t1.txt](t1.txt)) |
| Cubes, diamonds, convex bodies | PROVED | Say that you keep only points whose intervals lie inside the body. Then "whole web" and "region" links agree |
| **Theorem 2** | PROVED | Exact traces sit between the bounds ([analytic.txt](analytic.txt)). It's for a diamond only, where the second null order is a uniform shuffle |
| **Theorem 3**, Hölder for the spectral measure of f | PROVED | Fine for real f. Then f·iΔf = 0, so the variance is ½f·\|A\|f |
| Theorem 3, fourth moment, D = 4 | PROVED | One line is missing: B⁴ₓₓ is counted on a web that also holds x'. The extra walks through x' cost at most ∫∫\|ff'\|G², which is finite, as G² ~ T²/ρ² |
| Theorem 3, D = 2 and 3 | PROVED for slabs | The factor 1/√2 needs the neighbours of x to have no more links than x, on average. That's true in slabs, and at the centre of a diamond. In odd-shaped regions only the growth rate survives |
| Theorem 3, "whatever the shape of f" | Repair | For each fixed f, as T → ∞. **Not uniform in the size of the blob.** See below |
| **Proposition 4** | PROVED | See below |
| **Theorem 5** | PROVED | Four conditions to add, below |

The D = 4 rate in [the other blind agent's report](../../points-glow/blind/REPORT.md), item 1, is also **PROVED**.

### Theorem 3: two changes

**It's stated only for the average over webs. It holds web by web too (mine, PROVED).** For each fixed web, the variance is at least ½(f·A²f)^{3/2}/(f·A⁴f)^{1/2}. Number the few points in the support. The number of links at each, divided by its mean, tends to 1 in probability. The cross terms are O(T). By Markov, f·A⁴f ≤ K T⁴ except with probability C/K. So, if f isn't zero at every point of the web, the variance is at least c T/√K with probability tending to at least 1 − C/K. Rare webs aren't causing the growth.

**It says nothing about wide blobs.** For a blob of width σ, the ordinary low-energy waves have eigenvalues near Tσ, against T for the noise. They add about T³σ to the fourth moment, and the noise adds T⁴/σ⁴. Once σ⁵ > T the waves win, and Hölder gives nothing useful. At the crossing point σ ~ √T it gives only about 1/σ², the size of the ordinary vacuum. So a uniform version is a **GAP**.

*Route to a repair.* Use ⟨f,|A|f⟩ ≥ ⟨f,Ag⟩²/⟨g,|A|g⟩, with g = (A − mean of A)f. The mean part then drops out of ⟨f,Ag⟩ exactly. What's left is to show ‖Ag‖² ≤ C T⁴∫f² for σ up to √T. A rough count says that this just works. I haven't proved it.

**Test (mine, NUMERICAL).** Blobs that wiggle in space, tuned so the ordinary vacuum is down by e⁻¹² ([noise.txt](noise.txt)):

| T | W(x,x), middle | Noise per point, σ = 1 | 1.5 | 2 | 3 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 0.171 | 0.171 | 0.161 | 0.156 | 0.173 |
| 14 | 0.276 | 0.266 | 0.264 | 0.257 | 0.269 |
| 18 | 0.381 | 0.374 | 0.375 | 0.370 | 0.377 |
| 22 | 0.493 | 0.460 | 0.470 | 0.475 | 0.498 |

Errors are 0.002 to 0.013. So the noise is white to within about 10%, equals W(x,x), and grows with T at every width I could reach.

### Proposition 4

- **Can any finite list be kept quiet? Yes,** as quiet as its own commutators allow, plus δ. The sums over ε_j converge, the commutator is exactly iΔ, and each point is a finite sum of basis vectors. So it works on an infinite web. A web built this way passes ([states.txt](states.txt)).
- **Say what ½|iΔ_E| means.** Write it in a basis of E that is orthonormal on the web's points. For other choices the matrix is different.
- "In a fixed region" should be "in the causal hull of a fixed region". Links depend on the points in between.
- **It's weaker than it sounds.** A region holds finitely many points, so a long enough list pins down every point in it. The state is chosen by hand, web by web. It has no symmetry, and W(x,x) can be huge elsewhere (10⁸ in my test, with crude choices). It shows that the commutator doesn't force the noise, not that a sensible quiet vacuum exists.
- A single average can have variance δ, far *below* the ordinary vacuum. So "quiet" doesn't mean "like the ordinary vacuum".

### Theorem 5: conditions to add

1. The rule is measurable, and it's computed on the whole web, then cut down to the slab. For rules that look only between x and y, that makes no difference.
2. Q(T) is finite. If not, both bounds are empty.
3. "Strength" means root mean square strength.
4. For a = 1, use q ≤ C/(1+τ)². With τ^{−2}, Q is infinite at small τ.

"Exactly in step" means between two constant multiples of T.

## B. referee-3/REPORT.md

| Claim | Verdict | Notes |
| --- | --- | --- |
| Mended state: positive, right commutator, never larger, covariant | PROVED | Conjugation swaps J₊ and J₋. Say that W is jointly measurable. My webs agree, with commutator error 10⁻¹⁴ |
| Pure | PROVED | The new J is the sign of the old one, so its square is 1 off its kernel. Mending twice changes nothing |
| Converges in growing regions | PROVED | PₙJPₙ → J strongly, with norm ≤ 1, so the positive parts converge |
| "Fixed by its web alone" | Repair | It also depends on the starting state, so there's one for each a |
| Average of W over a set A ≥ κ²/4W(o,o) | PROVED | It's the uncertainty relation. y = y' has to be included |
| "So points sharing a past link stay correlated at any distance, in every finite state" | **FALSE** | See below |
| Smoothed fields diverge at mid-slab | PROVED | The condition ρc_D > (D+1)/2 is right too. Weights needn't be positive (mine, below) |
| Big bang: a finite state, the same everywhere in space, for links, ½C and chain sums | PROVED | It needs a finite mean number of points in each past. A finite conformal age isn't the condition to quote |
| Past-link counts (2π√(6ρ)/5)t² and (9π√(6ρ)/28)t² | **FALSE** | 2.785 and 2.225 times √ρ t², not 3.078 and 2.473 |
| "This state's W(x,x) grows in proportion to age" | **FALSE** as written | With one fixed a, W = a + κ²n/4a, and n grows like t² |
| Growth with age is forced if space flattens | PROVED, once reworded | Windows of fixed length L only force the average up to m(L). The windows must lengthen without limit, however slowly |
| Mode size √(Q_s/Q_c) at mid-slab, D = 4 conformal field | PROVED | It's the **variance**. The code's label says "amplitude". Diagonalising the kernel gives the same: 7.640 against 7.640 at T = 1.56, K = 1 |

I didn't check its claim that the mended state is nearly Bunch–Davies in the continuum, or its reading of the 2018 paper.

**The counterexample.** Take W = diag(r) + iΔ/2, so Re W(y,y') = 0 for every two different points. For x linked to a later y, share out ε(x,y) > 0 with Σ_y ε(x,y) ≤ 1, and put r(y) = 1 + Σ_x κ²/4ε(x,y) over the past links of y. Then Σ_links κ|c_x c_y| ≤ Σ r|c|², so W ≥ 0. It's finite wherever past links are finite, which includes the expanding patch. If ε depends only on how x and y sit, divided by its own sum over the future links of x, W keeps all the flat-slicing symmetries. (Theorem 4 of [the blind report](../blind/REPORT.md) is a state of the same kind.) The bound isn't broken: the terms y = y' carry it, as W(y,y) rises along the links. **Repair:** "in every state where W(y,y) stays bounded along A", or more loosely where its mean over A, divided by the size of A, tends to 0.

**The link counts.** The report's numbers follow if the volume of a long thin interval uses a(η)²a(η')². That's exact in de Sitter space only. The right weight is ∫6λ(1−λ)a⁴dλ along the light ray. Exact quadrature and my own webs agree ([bigbang.txt](bigbang.txt)). At ρt⁴ = 10⁶ for radiation: webs 2.757 ± 0.040, quadrature 2.746. This also explains why the report's webs were "closing in slowly".

**Weights of any sign (mine, PROVED).** For D ≥ 3, take fixed x ≠ x'. A far point y on x's light cone, in direction k, has Z(x',y) → ±∞ unless x'·k = 0, which holds only for a set of directions of measure zero. So shared links are a vanishing fraction of n_x, and ‖Δf‖² = κ²Σf²n_x(1 + o(1)) in probability. The rest of the proof is unchanged.

**The least growth in a big-bang universe is in proportion to age (mine, PROVED up to constants).** This answers referee 3's second open question, for links in D = 4 and scale factors that are powers of time.

- *At least.* Between ages t and 2t the scale factor changes by a fixed factor. So the moments in Theorem 1 change only by constants, and the average of W(x,x) over that window is at least c t in every state.
- *At most.* Let a vary with time: W = a + iΔ/2 + ¼L a⁻¹Lᵀ, with a(y) proportional to y's age. The mean of W(x,x) is then finite and proportional to t. (The sum of 1/age over past links converges.)

## The plain-words reading

*"In the standard (SJ) state with the published 4D link rule, even smooth averages have noise that grows without limit with the size of the region."* **Fair. PROVED** for flat space, a massless scalar field, and any one average held fixed. "Size" includes the region's future, as the SJ state depends on it.

*"At Planck density over our universe's age it would beat the ordinary vacuum below about 10 micrometres."* **Fair only as an extrapolation.**

- **My check.** T = 8.08 × 10⁶⁰, and w = 0.0226 T to 0.0736 T. The vacuum gives 1/(16π²σ²) and the noise w/(16π²σ⁴), so they cross at √w = 6.9 to 12.5 micrometres.
- **What it assumes.** That the noise stays white for blobs 10²⁹ to 10³⁰ grains wide, that it equals the slab average of W(x,x), and that a grain is exactly one Planck length.
- **Expansion changes it less than you'd think.** In a matter universe of the same age, if the region ends now, the ceiling ½κ√n gives 10 micrometres. There's no matching floor for a point today.

**Wording I'd accept:** "In this state the noise in any fixed smooth average grows in step with the size of the region (proved). If it stays white up to large scales, as it does in every test we could run, then at Planck density a flat region as old as our universe would be noisier than the ordinary vacuum below roughly 10 micrometres. That last step isn't proved."

**One more fix, in [growth/REPORT.md](../growth/REPORT.md).** It says W(x,x) is "about 2 to 6 × 10⁵⁹, for *any* state". Only the lower number holds for any state. The upper one limits the least average.

## What this leaves open

1. Does the SJ noise stay white for blobs as wide as √T? That's the step between the theorem and the 10 micrometres.
2. In a big-bang universe, does some state have both W(x,x) in step with age *and* quiet smooth averages?

Code: [web.c](web.c), [webs.py](webs.py), [t1.py](t1.py), [noise.py](noise.py), [states.py](states.py), [analytic.py](analytic.py), [bigbang.py](bigbang.py), [bigbang_exact.py](bigbang_exact.py). It shares nothing with the other folders.
