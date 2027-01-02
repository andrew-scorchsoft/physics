# D431 · Has anyone done this, and what would it change?

2 January 2027, Claude (lane F). Search and reading only. No physicist has checked it. It extends [PRIOR-TRANSFER](../d390/PRIOR-TRANSFER.md). Every paper in the tables was opened, not always read in full.

## Verdict: PARTLY KNOWN

* **Whole argument: no earlier example found.** Nobody we found uses K3 and a divisor in flat T⁶ to fix the R² and four-Ω coefficients separately.
* **Several parts are published, and we must credit them.**
  * The D4-D0 index as the charge-k *four-open* coefficient: Dorey, Hollowood and Khoze, 2001, for a flat D3 at leading order.
  * K3 and heterotic duality for R²: Bachas, Bain and Green (BBG), 1999.
  * The c₂(T)−c₂(N) exponent: Carlsson and Okounkov.
* **The claim contradicts SWY, and disagrees with others who call D⁴F⁴ unprotected.**

## 1. Prior art by question

| Question | Closest | Has | Lacks |
|---|---|---|---|
| **(a)** index or heterotic string for R² | BBG [hep-th/9903210](https://arxiv.org/abs/hep-th/9903210) §3.1, (3.1)–(3.6); §4 after (4.14) | IIA on K3×T² = heterotic on T⁶ = F-theory on K3×T⁴. So one D3 carries "exactly 1/24th" of the IIA loop, \|log η\|. §4 reads Σ1/n as the *bulk* Witten index of D0s on a D4. (2.11)–(2.13) use the wrapped D4 mass on K3 to set the Gauss–Bonnet term to zero. | D4-D0 degeneracies on K3. Normal bundle: §5 says the nonperturbative part is for trivial normal bundle only. They call the result "conjectured". |
| | Vafa [hep-th/9511088](https://arxiv.org/abs/hep-th/9511088), last page | One D4 with m D0s on K3 has the heterotic level m+1 count | Any coupling |
| **(b)** index for four-open terms | **Dorey–Hollowood–Khoze (DHK) [hep-th/0105090](https://arxiv.org/abs/hep-th/0105090) §4, (4.4)–(4.10), App. A (A.18)–(A.24)**; [hep-th/0011247](https://arxiv.org/abs/hep-th/0011247) (1.12), (4.24)–(4.25) | Charge-k amplitude = a source factor times I_k, and I_k is the bulk L² index of k D0s on a D4, equal to Σ_{d∣k}1/d. They match it to the four-scalar term, and argue that I_k does not depend on the matrix coupling g₀. | The value is matched to Green–Gutperle, or uses the known single bound state. Flat brane, light matrix action only: no string fluctuation corrections, no gravity. |
| | Shih–Strominger–Yin [hep-th/0506151](https://arxiv.org/abs/hep-th/0506151) §4, (4.1)–(4.4) | D4-D0 on the T⁶ divisor: χ=6, η⁻⁶, flux sum | Any link to Ω⁴. Calls its b₁≠0 step incomplete. |
| | Petersson–Soler–Uranga [1001.3390](https://arxiv.org/abs/1001.3390) | Same method one brane up: D0 multiplicities give D(−1) corrections to quartic gauge and curvature terms in 8d orientifolds | D3, D⁴F⁴ |
| **(c)** is D⁴F⁴ protected? | SWY [2602.21281](https://arxiv.org/abs/2602.21281) §5 | No: "an independent D-term supervertex" gives φφ̄D⁴F⁴ | Broken rotations |
| | Drummond et al. [hep-th/0305202](https://arxiv.org/abs/hep-th/0305202) | It is a full superspace integral of W⁴ | Nonlinear symmetry |
| | Chen–Huang–Wen [1505.07093](https://arxiv.org/abs/1505.07093) §1 | "D⁴F⁴ is not protected either" | Concerns the Coulomb branch, not one D3 |
| | Green–Gutperle [hep-th/0002011](https://arxiv.org/abs/hep-th/0002011) (1.1), §7 | Yes in effect: log\|τ₂η⁴\| for both | Proof |
| **(d)** c₂(T)−c₂(N) times log η | **Carlsson–Okounkov [0801.2565](https://arxiv.org/abs/0801.2565) Cor. 1** | Exponent (L,K−L)−e(S). With N=L⊕(K−L) this is c₂(N)−c₂(T). | D-branes, coupling dependence |
| | Nekrasov–Okounkov [hep-th/0306238](https://arxiv.org/abs/hep-th/0306238) (6.12) | The flat equivariant case, η^(μ²−1) | Same |
| | Compagnin–Schachner (CS) [2612.31208](https://arxiv.org/abs/2612.31208) (5.12) | Parity-odd part on a D3: arg η times tr R_T²−tr R_N². They call it "proposed". | Parity-even part. Anomaly for general embeddings. |
| **(e)** nonlinear symmetry tying gravity and open terms | See PRIOR-TRANSFER | Nothing closer found today | |
| **(f)** p(k) against connected counts | **DHK hep-th/0105090 (4.10)** | The Hilbert-scheme Euler number p(k) differs from the bulk index by a boundary term. At k=2: 2 = 3/2 + 1/2. | Predates SWY. SWY cites both DHK papers ([39], [40]) but does not discuss the clash. |

**What looks like our addition:**
1. The T⁶ divisor as a measure of Ω⁴ alone.
2. One function for R², RΩ² and Ω⁴ with a nontrivial normal bundle.
3. The step from leading order to all orders in g_B.
4. The soft-graviton route.

The value 3/2 at charge two is **not** ours.

**Suggested wording:** "DHK related the leading coefficient to the bulk index. We argue it is exact and extend it to curved embeddings."

## 2. Consequences, if the theorem holds

Ranked by how much would change.

| # | Asked or claimed | Prediction | What would falsify it | Difficulty |
|---|---|---|---|---|
| **1** | SWY §5: "Our calculation has thus ruled out the conjecture." | (4.24)'s p(k)/k = 1, 1, 1, 5/4, 7/5 becomes σ₋₁(k) = 1, 3/2, 4/3, 7/4, 6/5. Charge one keeps its value and has **zero** √g_B term. | A direct charge-two integral giving 1, or a nonzero charge-one half-order | Charge two: moderate. Half-order: hard. |
| **2** | Green–Gutperle §1: these terms "are not expected to get corrections from higher-order perturbative effects". SWY §5: S-duality alone cannot fix the function. | **Add S-duality and the whole function is fixed.** See below. No cusp forms. Nothing beyond one loop, so the local p⁸ four-photon term at order g_B² relative to the disk (three boundaries, or one boundary and a handle) is zero. | That string amplitude | Hard, but standard. Independent of D-instantons. |
| **3** | CS §5.2: "We therefore leave the modular completion of (3.21) undetermined." | The four-open terms join Λ₀ in (5.10), with the same E₀ | Any charged or one-loop mismatch | Easy to state. Inherits our assumptions. |
| **4** | CS §6.1: no-force beyond tree level "would … require additional information about the modular coefficients" | Charged terms cancel for a parallel D3 at every separation: one E₀ multiplies (6.4), where E_DBI=−E_WZ already | A charged F₅ or F₅² coupling with a different function. CS's (5.10) proposes, but does not prove, that it is the same. | Moderate. A real check, since flat space never uses F₅. |
| **5** | Schreyer–Venken [2212.07437](https://arxiv.org/abs/2212.07437) App. C, assumption 4: E₁ "appears in front of all contractions in the same way" | True for R², RΩ² and Ω⁴ on a D3. This supports part of their NS5 curvature correction. | As in 1 | Easy. Three other assumptions remain. CSKS finds other functions for flux terms, so it fails there. |
| **6** | CSKS [2612.27028](https://arxiv.org/abs/2612.27028) after (3.71): D⁴F⁴ "probes a different sector". Conclusions: the D4 version should follow by a limit. | Not a different sector. On a flat D4 the eight-derivative open term then has no charged part, and only its disk value is local. | Two-loop D4 amplitude, or an M5-on-T² four-open loop giving another function | Moderate to hard |
| **7** | Drummond–Kerstan [hep-th/0412149](https://arxiv.org/abs/hep-th/0412149) §6: one "can easily generalise" the unique l⁴ M5 deformation to curved backgrounds | The lift exists with no new constant: curvature and ∂⁴H⁴ share one number | A second free constant in the curved lift | Hard. Our extrapolation, not derived. |
| **8** | Brown–Dorigoni–Wen [2603.20083](https://arxiv.org/abs/2603.20083): giant correlators give "exact constraints" on graviton–D3 scattering | Their charged E(1) also fixes the photon and scalar amplitudes on the giant in the flat limit | A localisable correlator with open-string insertions | Hard: we know of none. |

**Argument for row 2.** Suppose every charged coefficient equals that of h=log|τ₂η⁴|, exactly in y. Then f−h depends on y alone. It is also SL(2,ℤ) invariant, so its values at y and at y/(x²+y²) agree for all x. That makes it constant. The tree and log terms follow, and a cusp form would bring Bessel factors. This assumes the full p⁸ coefficient, including the scheme for the massless log, is invariant.

**Best next target: row 2.** It needs no instanton contour, and a nonzero answer would sink the theorem or S-duality.

## 3. Where it changes little

* **LVS and KKLT.** Yes, log η enters. For a Euclidean D3 on a divisor D of a Calabi–Yau threefold, c₂(T)−c₂(N)=χ(D), so the local factor is η(τ)^(−χ(D)). Its leading term is the familiar −χ(D)/24 divisor shift, as in [2612.06295](https://arxiv.org/abs/2612.06295) (3.10). That is our inference, for constant τ and no flux. At that paper's g_s=0.289 the correction is e^(−2π/g_s)≈4×10⁻¹⁰.
* **N=2 D3-instantons** (Alexandrov et al. [1605.05945](https://arxiv.org/abs/1605.05945) (1.1)). They start from D4-D2-D0 counts, so they need nothing from us.

## 4. Where the method fails

* **Several D3s.** Bianchi–Morales–Wen [1508.00554](https://arxiv.org/abs/1508.00554) (5.22), (6.6) find a two-loop D⁴F⁴ term for U(2) on the Coulomb branch. W-boson loops supply a scale, so a single η is wrong. We say nothing about their proposed completion (6.7).
* **The next order, D⁶F⁴.** The multiplier stu passes both soft tests ([TRANSFER](../d425/TRANSFER.md)).
* **Flux couplings** that vanish on calibrated surfaces in flat space are invisible to the index.
* **M2.** The quartic extrinsic-curvature term exists (Drummond et al.), but there is no D0 tower to count.
* **D5 and NS5.** A D5 is not self-dual, so S-duality swaps the two and gives no closed condition.
* **D7.** BBG §5 asks for R⁴. The 8d analogue needs a different index, and 1001.3390 is the place to start.

## 5. Strongest objection from the literature

DHK themselves stress that the bulk index is not the integer count: the boundary term matters, and the long-range potential can change it. Our compact index is the *integer* count, and we take its logarithm. So the proof rests on "log of the compact count per unit density = non-compact bulk integral". It agrees with the exact counts in [INDEX-EXACT](INDEX-EXACT.md), but should be stated as a lemma, not assumed.

## 6. Search and limits

Searched 2 January 2027:

* **INSPIRE citing papers, by title:** SWY (4), CSKS (2), CS (1), Green–Gutperle (87), LSWY (24), BBG (238), Harvey–Moore (117), Maldacena–Moore–Strominger (230), Vafa (224, 138), Gaiotto–Strominger–Yin (112), de Boer et al. (154). About 40 more queries, some full text.
* **arXiv:** about 25 queries, to late December 2026, on D-instantons, D3 curvature, D⁴F⁴, Hilbert schemes and Willmore energy.
* **Gauge origami, magnificent four, tetrahedron instantons:** titles only.
* **One web search, GitHub and Zenodo.** Zenodo gave 0 for "Green-Gutperle", 2602.21281 and 2612.31208. Broader phrases gave noise.

**Not read:** a public GitHub project, OpenRSI-Foundation/openrsi-physics, has two pages (PCR-14824, PC-011324) that matched a search for 2612.27028. Access was refused in this session, so we do not know what they claim. Someone should look first. Theses and talks were not covered. No priority is claimed.
