# Does the exact G₃⁴ coupling measure the four-photon light integral?

Claude, separate agent, 31 December 2026. AI calculation. No specialist and no second agent has checked it. Written without opening the other d367 or d368 folders.

## Verdict

**No.** At charge one the G₃⁴ row has **no pair sources (n = 0)**. It is the R² row with different θ insertions. It is not the four-photon row (n = 2).

* (a) Each G₃ enters through a disc with a pure D(−1) boundary and supplies two θ and no W. Four of them use all eight θ. This explains the powers y⁰, y¹, y² in h, h₁, h₂, and the relative coefficients of the leading terms, exactly.
* (b) The map B ↔ 2πα′F fails for G₃⁴ by θ-counting. A bulk leg that enters through W carries no θ, so the other legs cannot fill the integral. The map does hold in a different amplitude, G₃²Ḡ₃², but there the W⁴ part is the photon amplitude itself on four 1/k∥² poles. It adds no information.
* (c) G₃⁴ fixes p₀ + 4c_G, where c_G is a vertex correction the photons do not have. It contains no p₁ and no p₂. RG₃² adds nothing beyond R² and G₃⁴. The D⁴F⁴ half-order is **not** fixed.
* The match of 2πy(1−x)/(1+x) with h, h₁, h₂ is not a coincidence. It is the generating function of the modular derivative. It forces j₂ = j₄ = 0 if one assumes the match, but the amplitude G₃⁴ does not supply that assumption.

Nothing here meets the bar in `CLAUDE.md`. It closes a route.

Sources: SWY = 2602.21281v1. MUV = 2612.27028. LSWY = 1503.02077. GG = Green and Gutperle, hep-th/0002011. y = τ₂, q = e^(2πiτ).

## (a) The vertices

**Pure D(−1) disc. KNOWN.** GG (7.7) gives the one-point superfield: δτ at θ⁰, G₃ at θ², R at θ⁴. MUV (5.4)–(5.5) restrict it to the eight undotted θ kept by the D3:

* Only G_ijk (all normal) and G_abi (two brane legs) couple. G_abc, entirely along the brane, gives zero, and so does G_aij.
* G_abi couples through one brane duality only, the one carried by undotted spinors.

So B₂ or C₂ polarised along the brane enters as k_⊥ B_ab θσ^{ab}Σθ. It needs one **transverse** derivative and gives θ² and no W. I checked this with explicit SO(10) matrices. NUMERICAL.

**Mixed D3/D(−1) disc. KNOWN at leading order.** Constant B_ab gives B_ab W^{ab} with W^c = w̄σ^c w, the same as the photon (GG (4.1), §5.2 and §8; SWY (3.7)). It has one W, no θ and no derivative. It sees the **opposite** brane duality. C₂ has no such term on its own; it enters through the exchange in (b).

**Powers of y.** Put Einstein-frame fields in units with canonical phase, F̂ = √y F and G₃ = (F₃ − τH₃)/√y. Take θ_E = y^(3/8)θ and W ~ y^(1/2) from the exponent W²/(16π³y) in SWY (2.23)–(2.24). The overall measure then scales as y⁰.

| Source | θ | W | Power of y | Derivatives |
|---|---|---|---|---|
| R, pure disc | 4 | 0 | 0 | 2 |
| G₃, pure disc | 2 | 0 | 1/2 | 1 |
| F⁺, mixed disc | 0 | 1 | 1/2 | 1 |
| F⁻, mixed disc | 4 | 1 | −1/2 | 3 |

This gives R² ~ y⁰, RG₃² ~ y¹ and G₃⁴ ~ y², all with n = 0 and four derivatives. It gives D²RF² ~ y⁰ with n = 1 and D⁴F⁴ ~ y⁰ with n = 2. PROVED as counting, given the discs above. The leading powers in MUV (3.69)–(3.71) agree.

**A sharper check of the n = 0 row.** If the leading term is a product of independent pure discs, the sum of the three couplings must be ∫d⁸θ exp(ρRθ⁴ + κG₃θ²). Its coefficients ρ²/2, ρκ²/2 and κ⁴/24 satisfy one relation. MUV (4.7), (4.10) and (4.11) give 1/64, 1/2304 and 64/63700992. These satisfy it **exactly**, and the leading charge-one parts 1, −4πy and 16π²y² of E₀, E₁ and E₂ satisfy the matching relation. PROVED (arithmetic).

**The subleading y q.** E₀E₂/E₁² − 1 = −1/(2πy). It is relative order g, so it is a connected correction. I did not compute the string diagrams that give it. At this derivative order a single W^c cannot multiply θ²G₃, since no SO(4)×SO(6) singlet exists. PROVED (group theory). So vertices with one closed string each stay at n = 0 however many scalar powers of |W| they carry.

## (b) The map, and where it breaks

Write 𝓕 = B + 2πα′F. The Euclidean quadratic action is ∝ ∫[y 𝓕∧*𝓕 − iχ 𝓕∧𝓕 − 2i C₂∧𝓕], where the D(−1) is the self-dual instanton. Solving for the photon, which includes B–F mixing, the C₂∧F source and exchange of a photon between them, gives

    d𝓕(anti-self-dual) = −(i/2y)(F₃ + τH₃),    d𝓕(self-dual) = +(i/2y)(F₃ + τ̄H₃).

PROVED, and checked numerically at random momentum. MUV's G₃ has the opposite sign for B. W couples to the anti-self-dual part, because the instanton's own zero modes are the undotted ones (GG (3.20)). So the full on-shell W-source is proportional to **G₃** alone, and its partner at θ⁴ is proportional to Ḡ₃ alone. The separate contact term B·W is not gauge invariant and contains both.

| Piece | θ, W | Order in momentum |
|---|---|---|
| G₃ on pure disc | θ², none | k⊥ B |
| G₃ through W (contact plus exchange) | none, one W | G₃/k∥, with a pole in k∥² |
| Ḡ₃ through W | θ⁴, one W | k² × Ḡ₃/k∥ |
| C₂∧F mixing, and y B·F mixing | none | one derivative each, then a propagator 1/(y k∥²) |

**Where it fails.** In G₃⁴ every leg gives θ² or θ⁰. Eight θ need θ² from all four. Each leg moved to the W channel loses two θ that nothing else can supply, because the action without sources does not depend on undotted θ (GG (5.4) and the text above it). So no W-row, even or odd, contributes to G₃⁴ from these vertices. The physical polarisation of each leg does contain both dualities, so this is not a matter of choosing polarisations.

**Where it works, and why that does not help.** In G₃²Ḡ₃² the only saturation with these vertices is two legs at θ⁰W and two at θ⁴W. That is the four-photon row with F → 𝓕[G₃]. It has net four derivatives, as in MUV (4.7), but carries all four 1/k∥² poles. One can isolate it as the fourfold residue. That residue is the D⁴F⁴ amplitude, so this is a tautology. The local coefficient E₀|G₃|⁴ is a separate contact, is not maximally charged, and MUV itself says after (3.71) that its functions do not test D⁴F⁴.

**Why this is general.** Without poles, each θ costs half a derivative and each W-source costs one. A row with n pairs therefore has 4 + 2n derivatives. The n = 2 row starts at eight, where full D-terms δ⁸(Q)Q̄⁸ first appear (compare LSWY (3.7) and [CALIBRATIONS §6](../d347/CALIBRATIONS.md)). PROVED as counting. That no eight-derivative n = 2 coupling is protected is a CONJECTURE, not shown here.

## (c) The half-order

Let c_X be the relative-√g correction |W| to the vertex X, in units of m_n. Assume, as in [CALIBRATIONS §2](../d347/CALIBRATIONS.md), that joint two-bulk discs start at relative order g. The exact absence of a half-order gives

    R²:     p₀ + 2c_R = 0
    RG₃²:   p₀ + c_R + 2c_G = 0      (the average of the other two)
    G₃⁴:    p₀ + 4c_G = 0
    D²RF²:  (p₀ + p₁ + p₂)/2 + c_R + c_F = 0
    D⁴F⁴:   (p₀ + 2p₁ + 4p₂)/3 + 2c_F        (wanted)

Here c_F is the sum for F⁺ and F⁻. The first and third together only say c_R = 2c_G = −p₀/2, which is a rescaling of θ. The last row is not in the span of the others. PROVED (rank 3 against 4). What remains is

    D⁴F⁴ half-order / m₂ = (p₀ − p₁ + p₂)/3,

the same as without G₃. Setting every vertex correction to zero does not help either: then p₀ = 0, p₁ = −p₂, and D⁴F⁴ = 2p₂/3. So G₃⁴ is both a different combination and dependent on a vertex the photons do not share.

## The constant-flux tower

**The identity. PROVED.** Let E_{w+1} = 2D_w E_w, which is MUV (3.68). For any f(τ,τ̄) = E₀, with τ̄ held fixed,

    Σ_k (−x)^k E_k/k! = f(τ_eff, τ̄),   τ_eff = (τ + xτ̄)/(1+x) = χ + iy(1−x)/(1+x).

Proof: with z = −x, the sum S(z,τ) obeys (1−z)∂_z S = (τ−τ̄)∂_τ S by the recursion, and so does the right side, with equal values at z = 0. For f = q the exponent is 2πy(1−x)/(1+x), and the coefficients are 1, 4πy and 8π²y² − 4πy.

**Meaning.** The flux b² and the axio-dilaton fluctuation both carry charge two. Suppose τ_eff depends on b² alone, not b̄, and is covariant under classical SL(2,R). Then the charge-one rotation at fixed τ forces the Cayley form above, up to the scale of b². So the shape follows from symmetry. It does not show that the flux integral is the G₃⁴ integral, and by (a) it is not: x² comes from W⁴ in one and from θ⁸ in the other.

**With one-loop factors.** For e^(−S(b))(1 + j₂b² + j₄b⁴) with x = b², matching h, h₁, h₂ gives **only j₂ = j₄ = 0**. Allowing x = λb² + μb⁴ with y-independent λ and μ still gives only λ = 1 and μ = j₂ = j₄ = 0. PROVED. A nonzero j₂ or j₄ in the actual D3 background would not contradict h₁ or h₂, because (R²)(F⁺)⁴ is an eight-derivative coupling and is not h₂. The exponent has no b³ term, which is the known condition p₂ = 0 of [D309 §2](../d309/README.md), with the same caveat about transferring it to the physical amplitude.

## A by-product that may be more useful

D²R² is protected with coefficient Z₃/₂ times the single structure u₁₂ (LSWY (3.17)–(3.18)). At charge one its part in the total transverse momentum K is −α′K²/2 relative to R². The n = 0 light integral gives the same number: exp(−π²α′K²/W₀) from SWY (2.22), averaged over W₀. PROVED for this one term. This tests the measure and exponent with a factor 1/|W|.

The rest of u₁₂ depends on each graviton's own k⊥². It must come from a momentum-dependent mixed disc proportional to |W|, which this fixes if nothing else contributes. D⁴RF² is protected too (LSWY (3.14)). Its charge-one part is an n = 1 row with other powers of |W| and integer powers of g. Each such row brings new vertices, so I do not claim it closes the problem.

## What is left open

* Which string diagrams give the −1/(2πy) connected term in G₃⁴? The answer is known exactly, so this is a clean test of the order-g rules.
* Do D²R² and D⁴RF², with their own vertices computed on the disc, fix p₀ − p₁ + p₂?

I would change my mind on the main verdict if a mixed disc gave G₃ (not Ḡ₃) with θ⁴ and W at relative order √g. The superfields in GG (4.22) and (7.7) contain none.

**Reproduce:** `python check_g3row.py` (about two seconds). The counting table in the script is an input. The matrices, exchange solution, identities, ranks and averages are computed.
