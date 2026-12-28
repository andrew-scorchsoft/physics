# Referee's report: expanding space

*28 December 2026. A fresh agent, told the claim and asked to break it. No specialist has checked this. My own additions, marked "mine", haven't been refereed. It covers [PROOF.md](../de-sitter/PROOF.md) and [REPORT.md](../de-sitter/REPORT.md).*

> **Credits added on 28 December 2026, after [the third search](../PRIOR-WORK-3.md).**
> - **The "mended" state is KNOWN.** It's the purification of W in Chmielowski's sense (1994), quoted and proved in Verch, [funct-an/9609004](https://arxiv.org/abs/funct-an/9609004), eq 2.10. We found nobody who has used it on a web.
> - **The calculation for a finite slab in smooth space is KNOWN too.** Mathur's thesis, [2308.06727](https://arxiv.org/abs/2308.06727), section 3.3.1, has it, and already calls the 2018 result inconsistent. What we add is the proof on webs.

> **Corrections from [another referee](../referee-5/REPORT.md), 28 December 2026.** The mended state, the mid-slab result for smoothed fields and the big-bang state all hold. Two sentences are FALSE:
> - **"Points that share a past link stay correlated at any distance, in every finite state."** There are finite states with no correlation between different points. The inequality itself is right.
> - **"This state's W(x,x) grows in proportion to age."** As written it grows like age squared. Letting *a* grow with age fixes that, and then it's the least growth possible, up to a constant.

> **Correction, 28 December 2026.** The mean numbers of past links in universes with a big bang, below, are about 11% too high at large age. [The real-universe report](../real-universe/REPORT.md) gives 0.181 where this one has 1/5 (radiation), and 0.1445 for 9/56 (matter). No conclusion changes.

## Verdict

**I couldn't break any of the four theorems.** Each needs small repairs, and none changes a statement by much. The 2018 paper is quoted correctly, but the comparison needs four changes.

| Claim | Verdict |
| --- | --- |
| Theorem 1: no finite de Sitter invariant state | **PROVED**, once "measurable" is added |
| Theorem 2: heavy tails don't help the link rule | **PROVED** |
| Theorem 3: finite states with less symmetry | **PROVED**. My own integral and my own webs agree with the counts |
| "No finite state looks the same everywhere and at all times", in the expanding patch | **FALSE**, as they say |
| Is the state of Theorem 3(a) a usable vacuum? | **No, only an existence proof.** PROVED (the test below) |
| Corollary: the slab average of W(x,x) in the Sorkin–Johnston (SJ) state stays bounded | **PROVED** |
| Theorem 4: the SJ state blows up at mid-slab | **PROVED**. It holds at slightly lower density, and for smoothed fields too (mine) |
| Pair averages at mid-slab grow with T | NUMERICAL, but most of the growth seen so far isn't the real divergence. See below |
| There's a better state with the same symmetry | **PROVED** (mine): finite, pure and never larger. In the continuum it's almost exactly the usual vacuum (NUMERICAL). On our small webs it isn't |
| Universe with a big bang: a finite state that looks the same everywhere in space | **PROVED** (mine), for all the usual rules. For links its spread must grow for ever if space flattens out |

## Theorem 1

- **The pattern.** Right. The order is strict, every relation is a link, and the singular values and the logarithm are correct. A piece of dS₂ inherits its order from the whole space.
- **Mixing.** Right. Only ergodicity under B is used.
- **"W(o,o) is a constant" needs W to be measurable. This isn't cosmetic.** Almost every web has no symmetry, and every web has some finite state. So the axiom of choice gives a finite "covariant" W that isn't measurable. **Repair:** put "jointly measurable" in the definition of a state.
- **Conditional mean.** Right. |W(x,y)| ≤ ½(W(x,x) + W(y,y)), so the mean exists. The result is covariant for each g almost surely, which is enough.
- **Chain sums.** Right. A linked pair has nothing in between, so only the first term survives, for any mass.

## Theorem 2

- **Howe–Moore.** Used correctly. H is simple and not compact for D ≥ 3, and equals B for D = 2. Say that the representation on 𝓛 is continuous (it's measurable, on a separable space).
- **Two-point homogeneity.** Right. Only timelike pairs are used, since K lies in the open future. So spacelike pairs, antipodes, and left and right in D = 2 never come up. The mirror image keeps o and volumes, and all future points with one Z form one orbit.
- **Step 3: repair the wording.** For D ≥ 3, "z₊ < 0 and z₋ < 0" isn't just the past of o and of −o. It also holds points that are spacelike to both. Say "contains". The proof treats every such z the same way, so nothing breaks. For D = 2 the wording is exact.
- **Say where o is.** The boost must fix o, so o has X⁰ = X¹ = 0.
- **Step 4.** Right, including z = o. A given z is met only for bounded r, and each term is at most ρ|K|.

## Theorem 3

**The formula.** W = a(1 + iL/2a)(1 + iL/2a)† is positive, has the right commutator, and W(x,x) = a + ΣL²/4a. Each row has finitely many entries, so it makes sense on an endless web. A de Sitter time step with a rotation and a shift changes nothing (error 10⁻¹⁵, [checks.txt](checks.txt)). If y is in the patch, so is all of its future. So links in the patch depend only on the patch's web.

**The count of past links**, from my own integral in conformal coordinates and my own webs ([patch_count.txt](patch_count.txt)). The webs have to stop at some early time, so I cut the integral at the same place.

| | Full integral | Theirs | Integral, cut | Webs, cut |
| --- | --- | --- | --- | --- |
| D = 4, density 0.5 | 3.451 | 3.451 | 2.69 | 2.74 ± 0.07 |
| D = 4, density 2 | 7.429 | 7.429 | 6.13 | 6.16 ± 0.12 |
| D = 4, density 9 | 17.495 | 17.497 | 13.12 | 13.12 ± 0.31 |
| D = 2, density 2 | 2.445 | none given | 2.42 | 2.44 ± 0.05 |

At high density the D = 4 count tends to π√(6ρ), in units of the de Sitter radius. The conditions in (b) and (c) are right.

**Two repairs.** The patch isn't a complete spacetime, and in (b) the group doesn't join the two halves of the whole space. So "everywhere" means everywhere in the patch. And "G isn't amenable" is a loose reason for why averaging fails. The exact one: G divided by the patch's group is a sphere, and G leaves no probability on that sphere unchanged. So there's no fair way to average over the frames.

### Is it a good vacuum? No

**The one-line test. PROVED.** If z is linked to y, and x lies between them, z isn't linked to x. So two *causally related* points never share a past link, and **Re W(x,y) = 0 exactly for every such pair**. The usual (Bunch–Davies) vacuum has −1/(8π²(Z−1)) there, which is large near the light cone.

**Spacelike pairs, D = 4** (derived for high density, and checked by direct integration). There, the mean is (ρ/4a) times the overlap of the two past light cones. For points at conformal times −η₁, −η₂ and comoving distance r it is

mean Re W = (ρ/4a) · η₁η₂ / (4πr(η₁ + η₂ + r)), against η₁η₂ / (4π²(r² − (η₁−η₂)²)) for Bunch–Davies.

- **Beyond the horizon** both fall as 1/r². But this state is too big by πρ/4a. That's 17 at density 9 with their a, and about 25 at that density by direct integration ([other.txt](other.txt)).
- **Inside the horizon** it falls as 1/r, not 1/r². That's the wrong law.
- **Mode by mode,** at physical momentum p inside the horizon, it has ρ/(8ap) times the vacuum's fluctuations. With a = ½√m that's 1.4ρ^{1/4}/p. So every mode below the grain scale is overfilled, like a gas at roughly the Planck temperature.
- Choosing a = πρ/4 fixes the long-distance size. It then puts independent noise of size πρ/4 on every point, far above the natural √ρ.

**In physical terms:** it's a field shaken at random at every point, with expansion draining the energy away. Finite and uniform, but not a vacuum.

### A better state (mine)

**Mending any finite state. PROVED.** Let W be any finite covariant state, for any symmetry group. Use the Hilbert space H_ω, vectors e_x and operator J of Theorem 2, so ⟨e_x,e_y⟩ = W(x,y) + W(y,x) and ⟨e_x,Je_y⟩ = iΔ(x,y). Put

**W′(x,y) = ⟨e_x, J₊ e_y⟩,** where J₊ is the positive part of J.

- It's positive. Its commutator is iΔ, because J₊ − J₋ = J and complex conjugation swaps J₊ and J₋.
- W′(x,x) = ½⟨e_x,|J|e_x⟩ ≤ W(x,x), because ‖J‖ ≤ 1. No choice was made, so it keeps every symmetry of W.
- It is pure in the SJ sense, J₊J₋ = 0. It's the SJ recipe with W's own inner product in place of the plain sum over points. In a finite region, starting from a multiple of the identity gives back SJ.
- Work it out in growing regions, with the fixed inner product of W. The answers converge at every pair of points, because compressions of J converge strongly and so do their positive parts. SJ has no such guarantee. (Our regions are too small to show the difference: 0.339 against 0.341 for SJ at 2,200 points, both still rising.)

So **the expanding patch has a finite, pure, SJ-like state with all the flat-slicing symmetries, fixed by its web alone.** By Theorem 3(c), the whole space has one with all rotations.

**In the continuum it's almost the usual vacuum. NUMERICAL.** For the D = 4 conformal field every mode gets the same squeeze, because of the de Sitter time step. It depends only on b = ρ/2a, and 1 means exactly Bunch–Davies ([continuum.txt](continuum.txt)):

| b | 0.3 | 1 | 3 | 10 | 30 |
| --- | --- | --- | --- | --- | --- |
| Squeeze | 2.54 | 1.33 | 1.05 | 1.002 | 1.0000 |

With their a, b is about 5.5ρ^{1/4}: 11 at density 9.

**On webs we can afford, it isn't. NUMERICAL** ([mended.txt](mended.txt), 800 to 2,800 points, density 9 to 400). W(x,x) falls by more than half (2.45 to 1.02 at density 60). But pair averages barely move from Theorem 3's state, and stay 2.6 to 6 times too big at density 60. With a four times larger, most spacelike pairs at density 60 come within about a third of Bunch–Davies, closer than SJ in the same region. That's one tuned choice in a small region, and it does less well at density 9. Causal pairs do get the right sign, but too small. **So don't call it a usable vacuum yet.** Whether it tends to Bunch–Davies as density grows is open.

**What any such state must do. PROVED (mine).** Take any finite set A of points in a point o's future, all linked to o. The average of W(y,y′) over all pairs in A, each point with itself included, is at least κ²/(4W(o,o)). (*Proof:* apply the uncertainty relation to φ_o and the average of φ over A, whose commutator is ±iκ.) In the patch A can be as large and as spread out as you like. So points that share a past link stay correlated at any distance, in every finite state.

### Universes with a big bang (mine)

Take any expanding universe with uniform slices that began a finite conformal time ago, where each point's past has finite volume. Radiation- and matter-dominated universes both qualify.

- **A finite state exists that looks the same everywhere in space and in all directions. PROVED,** for links, ½C, and every chain or path sum K(1+cK)⁻¹. *Proof:* use Theorem 3 with "earlier". A point has a Poisson number n of points in its past, with finite mean. Every entry of Δ is at most κ(1+κ|c|)ⁿ, so ΣΔ² has a finite mean. This is more than the patch gives, because there ½C fails.
- **The past-link count is finite at every age, but grows.** For links in D = 4 at large ρt⁴ the mean tends to (2π√(6ρ)/5)t² for radiation, and (9π√(6ρ)/28)t² for matter. My webs for radiation give 69 and 264 at ρt⁴ = 1,000 and 10,000, against 97 and 308, closing in slowly. So this state's W(x,x) grows in proportion to age.
- **Some growth can't be avoided, for the link rule. PROVED, given the blind agent's Theorem 3(a).** As the universe ages, a box of any fixed size looks like flat space. So the least possible average of W(x,x) in it tends to the flat value, which has no limit as the box grows. So in every state of this kind, the average of W(x,x) over time windows and space tends to infinity. The rate isn't known.
- **With dark energy** space tends to de Sitter space instead of flat space. The argument for growth then stops, and I'd expect W(x,x) to level off (CONJECTURE).

## Theorem 4

- **Step 1.** Right. ∫λ² = κ²n_o, ∫λ⁴ ≤ κ⁴n_oΣn_y, and Hölder with powers 3/2 and 3 gives the bound as written.
- **Step 2.** Right. The overlap of two intervals is one fixed shape against a boosted copy, so mixing applies, evenly over Z ≤ 2. This works for D = 3 too.
- **Step 3.** Right, including the two bounds on R² and the logarithm.
- **Probabilities.** Right. Markov's inequality only needs K_X → ∞.
- **The density condition can be weaker.** Split e^{−ρ max(V,V′)} as e^{−θρV}e^{−(1−θ)ρV′}. The first factor needs θρc_D > 1 and the second needs (1−θ)ρc_D > (D−1)/2. So **ρc_D > (D+1)/2** is enough: 0.60 in D = 4, not 0.72.

**It holds for smoothed fields too. PROVED (mine).** This answers the first open question in REPORT.md. Take fixed points x near the middle and weights f(x) ≥ 0, not all zero. Let φ(f) = Σf(x)φ_x. Then ⟨φ(f)²⟩ → ∞ in probability, at least as fast as X^{(D−2)/2}/√(K_X ln X). *Proof:* as in step 1, it's at least ½‖Δf‖³/‖Δ²f‖. The cross terms in ‖Δf‖² are positive, except for points lying between two of the x's, and their number stays bounded. So ‖Δf‖² ≥ κ²Σf(x)²n_x − O(1). And ‖Δ²f‖ ≤ Σf(x)‖Δ²δ_x‖, which step 3 bounds. ∎ So averaging over a fixed region doesn't cure it.

## The 2018 paper, arXiv 1812.10228

I read its source. **The quotes are exact and in context.** For mass √2 in 4D the rule is exactly the link rule, √ρ/(2π√6) L, because the correction carries the factor m² − 2. The paper calls this case "just the conformally coupled massless case". (If the runs used 1.41, not √2, the correction isn't zero, but its factor is only −0.012.)

**My own code gives the same numbers** ([slab.txt](slab.txt); new webs, conformal coordinates, the Hermitian matrix itself). D = 4, mass √2, density 9:

| | Theirs | Mine |
| --- | --- | --- |
| T = 1.2, mid-slab W(x,x) | 1.169 ± 0.009 | 1.165 ± 0.008 |
| T = 1.25, mid-slab W(x,x) | 1.465 ± 0.007 | 1.473 ± 0.009 |
| T = 1.2, spacelike pairs 0.5 to 1 apart, whole slab | 0.0180 | 0.0179 ± 0.0001 |
| T = 1.2, the same, both in \|t\| < 0.8 | 0.0391 | 0.0383 ± 0.0006 |

**Is "W(x,x) grows" in conflict with section 6? Not by itself.** The paper is about W for *pairs*, against distance. It never plots or discusses W(x,x), which is infinite in the continuum anyway. A pair function could settle while W(x,x) grows. So Theorems 1 and 4 for W(x,x) don't refute the paper. The conflict has to come from pairs or smoothed fields.

**And there is one, for mass √2.** Two things show it:

1. Smoothed fields diverge at mid-slab, as proved above.
2. The continuum SJ state of the same slab can be worked out exactly. At mid-slab, mode K has √(Q_s/Q_c) times its usual size, where Q_c and Q_s are ∫cos²(Kt)/cos²t and ∫sin²(Kt)/cos²t over the slab. For odd K this tends to √(2 tan T/(πK)), with no limit. PROVED, in the continuum. For the average of the field over all of space at t = 0, the variance is 7.6 times the usual one at T = 1.56.

**This matters, and REPORT.md misses it.** Aslanbeigi and Buck ([arXiv 1306.3231](https://arxiv.org/abs/1306.3231), section 3) had already found that the SJ state of this field "is ill-defined in even dimensions". The 2018 paper says the web's version is well defined, contrary to them. Theorem 4 is evidence on Aslanbeigi and Buck's side.

**But most of the growth in the pair table isn't that divergence.** At mid-slab, the continuum value for pairs 0.5 to 1 apart only goes from 0.047 at T = 1 to 0.063 at T = 1.45. The webs start well below and climb to it: 0.024 to 0.044 at density 9 (T up to 1.25), and 0.015 to 0.054 at density 0.5 (T up to 1.45). Only the author's largest slab at density 2 passes it, by 8% (0.065 against 0.060 at T = 1.42). The steep rise starts beyond T = 1.5: the continuum value is 0.12 at T = 1.55. No web run we know of for this mass has got there.

**How we might be misreading them**

- They may mean only slab-wide averages. Those do settle, in their plots and in both our codes.
- "Well-defined" may mean that nothing odd happens at any finite T. That's true.
- "de Sitter invariant" is based on scatter plots depending on distance alone. They may mean it for averages, not web by web. Theorem 1 doesn't touch that reading.
- For masses 0.7, 1.5 and 2.3, Aslanbeigi and Buck find a well-defined state. Pair averages may well settle at mid-slab there, and their conclusion may be right.

## Repairs needed

**PROOF.md**
1. Add "jointly measurable" to the definition of a state.
2. Theorem 2: say o has X⁰ = X¹ = 0. In step 3 change "is" to "contains" for D ≥ 3.
3. Theorem 3: say "everywhere in the patch", and replace the remark on amenability.
4. Theorem 4: the condition can be ρc_D > (D+1)/2. Add smoothed fields, once someone has checked my proof.
5. Open question 4 is answered: no. Say that Re W = 0 for every causally related pair.

**REPORT.md**
1. Row 6: add that, over the sizes run, pairs mostly climb up to the continuum value, which is itself nearly flat there. The real rise comes later.
2. "Is there a clash?": rest it on smoothed fields and pairs, not on W(x,x). Limit it to mass √2 in 4D.
3. Cite Aslanbeigi and Buck. Their result is the continuum version of ours.
4. The paper also ran mass 2.3 in 4D, at T = 1 and 1.2 (its figure of sample scatter plots).
5. "Masses 0 and 2.3 behave the same way" is about W(x,x) only. Say so.

## What this leaves open

1. Does the mended state tend to the Bunch–Davies vacuum on webs as the density grows? If so, webs have a usable vacuum in an expanding universe. Runs at much higher density, or a proof that the web's J tends to the continuum's, would settle it.
2. How fast must W(x,x) grow as a big-bang universe ages, at the least? The state here grows in proportion to age. If the least growth is that fast too, it might be something to look for.
3. For masses where the continuum SJ state exists, do mid-slab pair averages on webs settle to it?

**Not done.** I didn't do a full search. Two quick web searches found nothing on W(x,x) in de Sitter slabs or on the mended state. SJ states with changed weights do exist (Fewster and Wingham's "generalised SJ states", Brum and Fredenhagen's [arXiv 1307.0482](https://arxiv.org/abs/1307.0482)). I haven't read them, so check them before calling the mended state new.

Code: [patch_count.py](patch_count.py), [mended.py](mended.py), [continuum.py](continuum.py), [other.py](other.py), [checks.py](checks.py).
