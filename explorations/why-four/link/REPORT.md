# Are the two "four dimensions" facts linked?

**28 December 2026. One AI agent, told to show that they aren't. Nobody has refereed this, and no specialist has seen it.**

## Verdict: kill it

**The two facts are unrelated, and the second is already in print in another form.**

- **Fact 2, the wobble, is only units** (test W1). An edge has two fewer dimensions than spacetime, and random counts scatter as a square root. So the exponent is (D − 2) − D/2 = D/2 − 2. No field or equation of motion enters.
- **Fact 1, the most entangled state, isn't only units.** Its D = 4 comes from gravitons, which have conformal symmetry only there. The rest of the rule works in every dimension.
- **No calculation connects them** (test W2). They share one factor, dA/dV, and that has no special dimension. Change the field and fact 1 moves to D = 6 while the wobble stays at 4. Change the scatter and the wobble moves while fact 1 stays.
- **The scaling behind fact 2 is KNOWN** (part of test W4). Sorkin and Barrow each wrote in 2007 that an everpresent Λ works only in 3+1 dimensions. The wobble is exactly that ratio turned upside down.
- We found nobody who has linked the two facts.

Nothing here meets the bar.

> **Refereed, 29 December 2026.** The rule for traceless matter stands in every D ≥ 3, by a second route that also covers matter with a trace. That Gauss–Bonnet isn't needed is proved for matter only.

## 1. What makes D = 4 special in fact 1

Write D = n + 2, so the edge is an n-sphere. "G37" is [the manuscript](../../../papers/gravity/gravity-37/manuscript.tex).

| Ingredient | Where | Which D? |
| --- | --- | --- |
| Multiplier dA/dV = n(n+1)/2R² (3/R² in D = 4) | G37 §2, "The two rules". General D: [referee-4](../../most-entangled/checks/referee-4.md) §5 | **Every D.** It's always the Λ of a de Sitter space of radius R |
| Changing V is the area swept by the rays | G37 §3, Step 2, "The volume" | **Every D** |
| Λ enters the rays only as Λ × area | G37 §3, Step 1, third equation | **Every D** |
| The edge's total curvature is a fixed number (Gauss–Bonnet) | G37 §3, Step 1; "Why it works", item 2 | n = 2 only, **but the rule can hold without it.** See below |
| Traceless matter obeys the rule at first order | G37 eq. (matter), for D = 4 | **Every D.** PROVED below |
| Gravitons are conformal, through their curvature | G37 §3, Step 4; "Why it works", item 3 | **D = 4 only.** KNOWN |
| Mismatch for tensor waves, ∝ n(n+2)∫φ² | G37 §Limits, first item | Positive for every n > 2. A 2-sphere has no such waves |

**So the condition on D is that the graviton is conformal.** Casini and Saba ([2612.09766](https://arxiv.org/abs/2612.09766), section 5) say the free graviton in d = 4, as a field of curvature, is conformally invariant. For other even D, Fernando and Günaydin ([1511.02167](https://arxiv.org/abs/1511.02167), section 8.2) list the massless fields that are conformal. In D = 6 the spin group of a massless particle is SU(2) × SU(2). Conformal fields there carry spin (j, 0) or (0, j), and a graviton has (1, 1), so it isn't on the list. That last step is my reading, not their sentence.

This also explains the failure above four. Tensor waves there [are ordinary minimally coupled scalars](../../most-entangled/checks/referee-4.md), and those fail the rule in D = 4 too. So the failure is about the kind of field.

**Does it have any counting content?** For p-forms, such as light, yes: the trace of the stress tensor is proportional to D − 2(p + 1). For gravitons, no. Free massless gravitons are scale invariant in every D, so units alone can't pick out four. It takes the stronger symmetry.

### Traceless matter obeys the rule in every dimension

**PROVED here, by hand plus exact algebra with n as a symbol. Not refereed.** For a flat round ball and any conserved, traceless source, of any size and profile, at first order:

  −δA/4G at fixed V_D = 2π ∫ β T₀₀, with β = (R² − r²)/2R.

1. The left side is linear in the source and doesn't change under rotations. So only the source's average over directions matters, and spherical symmetry is enough.
2. Use the light cone of the lower tip, as G37 does. With κ = 8πG and r = u + ρ, the exact equations give ρ″ = −(κ/n) u T_ll and ∂_u(aθ_k) = −½a𝓡 + κ a T_lk.
3. Slide the ball as in G37's Step 2, and follow R²A − ½n(n+1)V_D. The energy side changes by d(R²ζ) = −½(R² − u²) l − R² k, where ζ is the conformal boost.
4. The T_lk parts cancel at once. The T_ll parts cancel for every power T_ll = u^m, with n and m as symbols ([script](traceless-every-D.py)).
5. Both sides vanish when the ball shrinks to nothing. ∎

Tracelessness is needed only so that the energy integral is the same on the cone as on the slice.

**What it shows about Gauss–Bonnet.** *(Corrected 29 December 2026 after [the referee's report](../referee/REPORT.md): this said "n ≠ 2" and had a minus sign.)* For n ≥ 3 the total curvature isn't fixed. It changes by +n(n−1)(n−2)uⁿ⁻³ρ, and the volume term cancels it. So Gauss–Bonnet makes G37's proof short, but isn't a separate reason for D = 4.

**Who had it before.** [gaps.md](../../most-entangled/checks/gaps.md) says the traceless statement holds in every dimension, by another route. Erices ([Zenodo 25606173](https://zenodo.org/records/25606173), eq. 4) has the geometry for tiny balls in any D, and it agrees.

**Other fields**

- **2-forms in D = 6** have a traceless stress tensor, so the rule holds for them there. That gives a maximum on the same assumption G37 makes for photons, that K = 2π∫βT₀₀. PROVED for the area, ARGUMENT for the maximum.
- **Conformal scalars, in any D.** The area matches the improved stress tensor. As in G37, the maximum also needs the extra entropy term at the edge. ARGUMENT outside D = 4.
- **Photons in D ≠ 4** aren't conformal, and Casini and Saba show that K for a ball isn't local.

So "the vacuum is the most entangled state at fixed V" isn't special to four dimensions. "Gravitons obey it" is.

## 2. What makes D = 4 special in fact 2

  δA = (dA/dV) √(V/ρ) = [n(n+1)/2R²] √(V/ρ) ∝ R^(D/2 − 2).

**Yes, it's only units.** For anything that grows as R^(D−c), with a scatter of V^α, the marginal dimension is D = c/α. An edge has c = 2 and Poisson points have α = ½, so D = 4. Ask about the volume of space instead (c = 1) and it's D = 2. In D = 4 the estimate is δA ≈ 4.34/√ρ, whatever R is. Whether it means anything is [another agent's job](../README.md).

**It's the everpresent Λ upside down. PROVED, one line.** Sorkin's estimate is ΔΛ = 8πG/ΔV, with ΔV = √(V/ρ). A de Sitter horizon of radius R needs Λ_R = n(n+1)/2R² = dA/dV. So

  δA/8πG = Λ_R/ΔΛ, in every D.

The wobble grows with size exactly when the everpresent Λ falls behind matter. That's the comparison Sorkin and Barrow made.

## 3. The best link I could build, and how it breaks

**The link.** Both facts use the same number, dA/dV = Λ_R. In fact 1 it's the weight of the volume term, and that term acts as a cosmological constant. In fact 2 it turns a scatter in V into one in A. The volume and Λ are conjugate. In D = 4 the wobble in A/4G is about one unit, if ρ is one point per Planck volume. That's the same order in G as the entropy change in fact 1. It looks promising.

**Why it breaks**

1. **The shared factor exists in every D.** D = 4 comes in later, from two different places: √V in one, the graviton's symmetry in the other.
2. **One changes without the other.**

| Change one thing | Fact 1 holds in | Wobble is the same size in |
| --- | --- | --- |
| Nothing: gravitons, Poisson points | D = 4 | D = 4 |
| Light instead of gravitons | D = 4 | D = 4 |
| **2-forms instead of gravitons** | **D = 6** | D = 4 |
| p-forms | D = 2p + 2 | D = 4 |
| Conformal scalar, with its edge term | every D (ARGUMENT) | D = 4 |
| **Points that scatter as V^α** | D = 4 | **D = 2/α** |
| Volume of space instead of edge area | not tested here | D = 2 |

  In D = 6 the vacuum rule holds for 2-forms while the wobble grows in proportion to R.

3. **The wobble cancels out of fact 1.** Fact 1 compares two states at the same V. The scatter depends on the web, not on the state, at this order. So it shifts both entropies alike.
4. **The scatter breaks what fact 1 holds fixed.** Fact 1 fixes the average of V. The wobble fixes the number of points and lets V vary.

**What's left** is that both 4s are "2 × 2". Light has p + 1 = 2, because its field strength has two indices. The wobble has c = 2, because an edge has two dimensions fewer. The p-form row shows that these are separate 2s.

## 4. Prior work, all opened unless marked

| Source | What it has | Fact 1? | Fact 2? |
| --- | --- | --- | --- |
| **Sorkin**, [0710.1675](https://arxiv.org/abs/0710.1675), page 11 | "In any other dimension but 4, Λ could not be 'ever-present'". Other D give "either matter dominance (d > 4) or Λ-dominance (d < 4)". Asks if this could be "a dynamical reason favoring 3 + 1". Cites a talk from March 1999 | No | **KNOWN, upside down** |
| **Barrow**, [gr-qc/0612128](https://arxiv.org/abs/gr-qc/0612128), abstract and introduction | The possibility "arises only in 3+1 dimensional space-times", with ρ_Λ ∝ t^(−(D+1)/2) for D space dimensions | No | **KNOWN, upside down** |
| Ahmed and Sorkin, [1210.2589](https://arxiv.org/abs/1210.2589), footnote 14 | Balance is "possible only in 3 + 1 dimensions", citing Barrow | No | Same |
| Review, [2311.14881](https://arxiv.org/abs/2311.14881), section 5.1 | Everpresent Λ "lends evidence and insight" to four dimensions | No | Same |
| Ahmed, Dodelson, Greene and Sorkin, [astro-ph/0209274](https://arxiv.org/abs/astro-ph/0209274) | The model. I found no remark on dimension | No | Mechanism |
| Zurek, [2205.01799](https://arxiv.org/abs/2205.01799), section III, eqs. 24 to 27 | Length wobble of a causal diamond, L/√S. It's about the Planck length in d = 4 and smaller in d > 4. **The nearest thing to both facts**, since it links an entanglement operator to a size-independent wobble | No gravitons, maximum or fixed V | A cousin: √ of an area, not of a volume |
| Ciambelli, He and Zurek, [2504.12282](https://arxiv.org/abs/2504.12282), abstract | (ΔA)² ≥ (2πG/d) A in d + 2 dimensions. That grows with size in D = 4, so it's a different wobble | No | No |
| Banks and Fischler, [2311.18049](https://arxiv.org/abs/2311.18049), abstract and introduction | Fluctuations of the modular Hamiltonian of diamonds | No | No |
| Kowalski-Glikman and Varrin, [2606.06372](https://arxiv.org/abs/2606.06372), abstract | Thermal area fluctuations of a diamond in four dimensions | No | No |
| Van den Berg, [Zenodo 24712926](https://zenodo.org/records/24712926), Remark 2 | Vacuum rule at fixed expected number of points, first order. "Fluctuations … are not treated". **Holds both halves and doesn't join them** | First order | Set aside |
| Erices, [Zenodo 25606173](https://zenodo.org/records/25606173), "Fixed volume by counting" | The same, with general-D geometry | First order | No |
| Ma, [Zenodo 25144326](https://zenodo.org/records/25144326), abstract and a word search | A third "unique d = 4": a logarithm in the average causal-set action of a diamond. It has no entanglement or gravitons | No | No |
| Jacobson and Visser, [1812.01596](https://arxiv.org/abs/1812.01596), abstract and a word search | First law of diamonds in general d, at fixed volume of space. I found no special dimension | No | No |

## 5. What to change elsewhere

**Gravity 37**

- **"Why it works" gives Gauss–Bonnet too much credit.** It says three facts "do the work" and that the last two are special to D = 4. The statement is true, but Gauss–Bonnet isn't needed in general (section 1). I'd say: the rule holds at first order for traceless matter in every D, and what singles out four is that gravitons are conformal there.
- **Credit Erices** for the general-D geometry of tiny balls if that sentence goes in.
- **Still missing:** Bianchi (1211.0522), and Chirco and others (1401.5262), as [quiet-principle](../../quiet-principle/README.md) asked. Neither number is in the manuscript.
- I found no wrong equation, but I read it for the role of D and didn't referee it.

**This folder's README.** "Nobody has checked it" needs a note that the scaling is Sorkin's and Barrow's, turned upside down.

## 6. Search log, 28 December 2026

- **arXiv:** 13 searches, on everpresent Λ, area fluctuations, entanglement equilibrium, diamonds with unimodular gravity or four dimensions, horizon molecules and "why four dimensions". Two covered only the last few weeks, and one ran from August.
- **INSPIRE:** about 20. The useful ones took everyone citing Sorkin 2007 (52), Barrow (30) and recent citers of Ahmed and others (11), by title. Papers citing both an everpresent Λ paper and Jacobson 2015: three. By title they're two reviews or essays and a thesis on phenomenology, and I didn't open them. Citing both Ahmed and others and Verlinde–Zurek: none. Several full-text searches were misread by INSPIRE and count for nothing.
- **Zenodo:** 16 public searches. One failed.
- **GitHub:** four repository searches. The six everpresent Λ repositories are about fitting cosmology, by title.
- **Web:** five searches. None gave a link.

**Not opened:** Siegel's 1989 paper on free conformal fields, Sorkin's 1999 talk, and Verlinde and Zurek's 1902.08207 beyond its first page. Horizon-molecule papers were checked by title and abstract only.

## 7. What it leaves open

Nothing worth its own direction. Whether anything natural works for gravitons above four dimensions is already listed in Gravity 37.

**What would change my mind:** a calculation where the graviton's conformal symmetry fixes how spacetime points scatter, or the other way round. I found no sign of one.

**Scripts:** [traceless-every-D.py](traceless-every-D.py) and [one-change-at-a-time.py](one-change-at-a-time.py). They need sympy and take seconds.
