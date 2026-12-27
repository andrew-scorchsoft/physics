# Phase 1: attacks made before opening `q0031/escape/`

Written before reading the escape folder. I read only `q0031/no-go/PROOF.md` and the claims as given to me.

| Claim | Attack | Outcome |
|---|---|---|
| 1 | Without decay, a link jumping m marked points no longer has an exponentially small weight. For U = k(n), though, D_A U averages to the m-th V-derivative of Ū. Splitting the Poisson law into m parts bounds that by M·min(2, C√(m/V))^m. V ≥ const·(mE)^D once m ≥ 3, so the m-sum still vanishes, and for m = 1, 2 the bound tends to 0 away from the light cone. (N) holds because Σk(n)Vⁿ/n! is not identically zero. | Could not break it |
| 2, entire | \|F(U)\| ≤ C_r Σ(rM)^k (chain count) for every r > 0. For the constant weight r, the second moment is an exact renewal sum. Its step is g_r², which has Laplace mass O(r) at rate const·r^{1/D}, so the rate is O(r^{1/D}) → 0. | True, short independent proof |
| 2, finite radius | Lacunary series and natural boundaries. A direct "take the largest coefficient" proof fails: with k steps each able to hold one extra link, corrections are k·δ, not δ, and can cancel. It works if you average each step independently (Cauchy–Schwarz) and use Σ_n tⁿ H(w)ⁿ, which carries any singularity of F to a finite t. | I believe it. The danger points are the jump terms and uniformity |
| 3 | f/(1−λf) is entire iff f ≠ 1/λ. Picard gives at most one such λ. If f(0) ≠ 0, λ = 1/f(0) has no power series at all, so it should be excluded by definition. | True, needs f(0) = 0 or that remark |
| 4 | L̄(z) = ∫e^{−cτ^D}(Bessel kernel) converges at every z ≠ 0 on every sheet, so F entire gives no pole. In 2D the massive pole sits on the cut of e^zE₁(z), so "pole" must be allowed on the cut or on a continued sheet. That is harmless. | True as "pole of the average". "Massive particle" is a reading |
| 5a | G = K − K V(…)K, every middle element lies in the region B, so \|G\| ≤ k(1+kM/ρ)^{N_B}. | True, a one-line proof |
| 5b | Links of two chains overlap, so they are not independent. Cauchy–Schwarz on the two products fixes it exactly. The Minkowski inequality then gives the stated constant. | True. **But q < 1 is a Birman–Schwinger condition: any V strong enough to bind, or many wavelengths deep, breaks it** |
| 5c | Thin box: rate μ[(1−g)²−1], g = V/2ρ. Simulation (`static_box.out`) shows both decay and growth. | Plausible |
| 6 | Pile up enough elements to pass the cubic map's threshold, then cube N times: Σ μ^N/N!·C^{3^N} = ∞. Implicit: \|φ\|³ ≤ (ρ/aλ)\|rhs\|, so the right-hand sides obey a linear recursion and stay bounded by (1+k/a)^N. Needs aλ > 0. | True |
| 7 | Own code, `entire2d.cpp`: a segment tree for links, and partial fractions over the zeros of 1−λ+λe^s. Checked against a 128-bit series. | Reproduced to τ = 1500. m = 1: least rms 0.0294–0.0302 at τ ≈ 210–240, then rises to 0.136 at 1470. m = 1.0597: 0.027 (150), 0.010 (490–510), 0.0058 (990), 0.0041–0.0049 (1400+). m = 1.1: ×10⁷ by 490 |
| 8 | Direct integral: A² = m⁴·R²·√6/(24π√ρ) = 3.8e-22 for a ball of radius 1 m (1.4e-22 for a 1 m cube). | Arithmetic right. **But q = 5e24 for the same potential, so 5(b) says nothing about it** |

Points to press in Phase 2: the q = 5e24 problem, uniformity in Theorem 2, and the mean at m = 1.0597, which is not a massive propagator with a pole.
