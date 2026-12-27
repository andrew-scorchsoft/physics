# Proofs

**How checked:** one agent answered the question blind, then checked the repo's argument against that answer and wrote this. The identities are machine-checked (`scripts/`). **Sections 3 and 4 are this same agent's own work, so nobody else has checked them yet.** No specialist has seen any of it.

## Set-up

Time-symmetric data: h = dℓ² + r(ℓ)²dΩ² + f(ℓ)²dφ², φ of period 2π, ℓ ≥ 0, bubble at ℓ = 0.

- **Smooth at the bubble:** r extends to an even smooth function with r(0)=r₀>0; f extends to an odd smooth function with f'(0)=1 (this is the period condition); f>0 for ℓ>0.
- **Far away:** r'² = 1−2m/r+…, f/f_∞ = 1+2μ/r+…. The circle's radius is R = f_∞. Horowitz and Lu's energy is **E = m+μ**.
- **Vacuum constraint** ⁽⁴⁾R = 0, linear in f:

  f″ + 2(r′/r)f′ + (2r″/r − (1−r′²)/r²) f = 0.  (1)

- **First push.** ∂ₜ²g_θθ = −2 ⁽⁴⁾R_θθ, and at the bubble ⁽⁴⁾R_θθ = 1 − 2r₀r″(0). So the bubble **starts out shrinking if and only if r″(0) < 1/(2r₀)**. (Same as Horowitz–Lu eq. for Ä and Corley–Jacobson eq. 6.)

## 1. An explicit counterexample — PROVED

In Horowitz and Lu's variables, ds² = dρ²/(αβ) + ρ²dΩ² + αdφ² with period 2πR. Let H = 4α+ρα′ and Y = ρH²β. The constraint is

  Y′ = 4H + (3α′/H) Y, Y(ρ₀) = 4ρ₀³/R², and −32E + 16α₁ = lim(Y − 16ρ).  (2)

**Theorem 1.** For ρ₀=1, R²=1/8, the function α = [3 − ρ⁻² − 2e^{−49(ρ−1)}]/3, with β=Y/(ρH²) from (2), gives smooth, complete vacuum data with E ≤ −0.49 and ⁽⁴⁾R_θθ(ρ₀) = +1/25. So its energy is negative and it starts out shrinking.

*Proof.* α(1)=0, α′>0, so α>0 and H>0 for ρ>1, and H(1)=α′(1)=100/3>0. Y solves a linear equation with smooth coefficients, a positive start and a positive source, so it is smooth and positive, and so is β on [1,∞). Then ℓ=∫dρ/√(αβ) makes ρ a smooth even function of ℓ and √α a smooth odd one, because α has a simple zero and everything is smooth in ρ. The starting value of Y is exactly the period condition β(ρ₀)=4/(R²α′(ρ₀)²).
⁽⁴⁾R_θθ(ρ₀) = 1 − 4ρ₀/(R²α′(ρ₀)) = 1 − 32·3/100 = 1/25.
For the energy, α₁=0 and α′≥0, so Y(ρ) ≥ Y(ρ₀)+∫4H. Since ∫_{ρ₀}^∞ρα′dρ = ρ₀+∫(1−α)dρ,

 −32E ≥ 4ρ₀³/R² − 12ρ₀ − 12∫(1−α)dρ = 32 − 12 − 12·(17/49) = 15.83…,

so E ≤ −0.4949. ∎

The actual value is E = −1.1454, from (2) and again from Horowitz and Lu's own formula (`blind_check.py`, `proof_check.py`).

## 2. Every negative-energy bubble can be dented — PROVED

**Theorem 2.** Take any smooth data as above with energy E₀, and any q < r″(0). There are smooth data r_δ, δ→0, with the same r₀, r_δ″(0)=q, and E_δ = E₀+O(δ²), R_δ = R+O(δ²).

*Proof.* Let φ be smooth, even, supported in [−1,1], with φ(0)=0 and φ″(0)=1. Put θ = r″(0)−q and **r_δ(ℓ) = r(ℓ) − θδ²φ(ℓ/δ)**. Then r_δ is smooth, even and positive, r_δ(0)=r₀, r_δ″(0)=q, and **r_δ = r exactly for ℓ ≥ δ**, so m is unchanged.
Let f_δ solve (1) with f_δ(0)=0, f_δ′(0)=1. It is odd and smooth, because (1) has smooth coefficients with the right parity.
On [0,δ], r_δ′=O(δ), r_δ″=O(1), f_δ′=O(1) and f_δ=O(ℓ), so (1) gives f_δ″=O(δ). So f_δ′(δ)−f′(δ)=O(δ²) and f_δ(δ)−f(δ)=O(δ³).
For ℓ≥δ both solve the *same* linear equation. So f_δ−f = O(δ²)·(bounded solution), uniformly up to infinity. (Bounded, because (r²f′)′=(1−r′²−2rr″)f with a coefficient that is O(ℓ⁻²).) So f_∞ and lim r²f′ change by O(δ²), and so do R, μ and E.
Positivity: on (0,δ], f_δ ≥ ℓ/2. On [δ,∞), f ≥ c·min(ℓ,1) while |f_δ−f| ≤ Cδ², so f_δ>0 for small δ. ∎

**Corollary.** Pick 0 < q < 1/(2r₀): any negative-energy bubble with r″(0)>0 can be made to start out shrinking, with its energy as little changed as you like. The bubble is still a smallest sphere. If r′>0 before, then r′>0 after, provided φ is chosen with φ′(x) ≤ x for x ≥ 0. Such φ exist.

**Fixing the circle exactly.** The dent moves R by O(δ²). If you want both r₀ and R exact, use the version in `blind.md`, where the starting value of Y doesn't depend on the dent. It needs H>0, which Horowitz and Lu's data satisfy. With their result, this gives: **for every r₀, every R and every E₀ there are data with E<E₀ that start out shrinking.**

### The original hand argument, line by line

| Step | Verdict |
| --- | --- |
| The constraint, linear in f | Right |
| The push, A″/A = −2(1/r₀² − 2r″(0)/r₀) | Right |
| "Flatten r″ within δ, and add it back just outside so r′ still tends to 1" | Right, but it also shifts r by O(δ²) far away. Perturbing r itself, as above, avoids that |
| "r, r′, f and f′ beyond the dent tend to their old values" | Right. It needed the uniform bound out to infinity, now given |
| f>0 | Wasn't argued. True for thin dents, and can fail for wide ones, as the report found |
| Circle's period | Wasn't mentioned. f′(0)=1 keeps the bubble smooth, but R moves by O(δ²) |
| r′>0 | Not needed. It also holds |
| E there | Is twice Horowitz and Lu's E |

So the hand argument holds. The gaps were small and are filled.

## 3. No trapped surface can surround it — PROVED (round, and the same all along the circle)

*In this section "round" means SO(3)×U(1) symmetry: spheres, with nothing changing along the circle. Round data that vary along the circle aren't covered, and there it's only a CONJECTURE. The fresh referee asked for this wording and the two assumptions below.*

Spherical symmetry makes spinors unnecessary. Look at the outside in four dimensions, in Einstein frame. The bubble becomes a negative-mass point singularity in ordinary gravity with a scalar field, ln f, and the usual mass function can only grow outwards.

Let the 5D vacuum metric be −W²du dv + r²dΩ² + f²dφ² (v outwards), with f→1 at infinity. Define

  **S = r√f,  M = (S/2)(1 + 4S_uS_v/(fW²)).**

4πS²·2πR is the volume of the symmetric S²×S¹, so the signs of S_v and S_u are the signs of its two null expansions. The vacuum equations give the identities (`mass_check.py`, exact)

  M_v = −(3/2) S²S_u (f_v/f)²/(fW²), M_u = −(3/2) S²S_v (f_u/f)²/(fW²).  (3)

**Assumed:** K falls as r⁻² at infinity. Then M → m+μ = E, as S = r+μ+… and K drops out.

**Why there's no mixed term.** The symmetry alone allows K_ℓφ. The momentum constraint then gives K_ℓφ̂ = Q/(r²f²), which blows up at the bubble unless Q=0. A magnetic twist would change the S²×S¹ at infinity. So both vanish here.

**Theorem 3.** Take a round, asymptotically flat × circle vacuum slice, at rest or not. If it holds a symmetric S²×S¹ that is trapped or marginally trapped, then **E ≥ S_h/2 > 0**, where S_h belongs to the outermost marginal one. So if **E ≤ 0**, every symmetric S²×S¹ outside the bubble has outgoing light growing and ingoing light shrinking.

*Proof.* Near infinity S_v>0>S_u. Go inwards along the slice until this first fails, at ℓ_h. Outside ℓ_h, (3) gives M_v ≥ 0 ≥ M_u. Going outwards along a spacelike slice v rises and u falls, so M doesn't decrease, and M(ℓ_h) ≤ E. But at ℓ_h, S_uS_v=0, so M(ℓ_h)=S_h/2. ∎

**Theorem 3′ (surfaces that aren't round).** In such a slice with E ≤ 0, no closed embedded surface, round or not, is outer trapped or marginally outer trapped (θ₊ ≤ 0 with the normal pointing to infinity at its outermost point).

*Proof.* Let p be the point of the surface with largest ℓ. There it touches the symmetric S²×S¹ through p from inside, with the same tangent space. So its mean curvature is at least that of the round one, and the K term is equal. So θ₊(p) ≥ θ₊(round) > 0. ∎

At rest, (3) becomes dM/dℓ = (3/8)S²S′f′²/f³, and Theorem 3 is a Penrose inequality: horizon volume ≤ 16πE²·(length of circle at infinity).

**What it means over time.** E is conserved, so while the evolution stays smooth and round, no round slice ever holds a trapped surface. Collapse to a black string always passes through one. So a negative-energy bubble can't become a black string the usual way.

**The edge of collapse.** If a sequence of data all form trapped surfaces, they all have E>0. So any limit in which E is continuous has **E ≥ 0**. Data with E<0 therefore never sit on the edge between bouncing and forming a black string. That matters, because fine-tuning to such an edge is the usual way to look for a naked singularity.

**A clash we resolved.** [Yoshino, 2501.11642](https://arxiv.org/abs/2501.11642), Fig. 5 (right) and Sec. III B, reports vacuum bubble data with horizon volume above 16πE², which Theorem 3 forbids. Putting their own formulas (F, Ω and M_ADM, eqs. in Sec. III) into a separate calculation gives at most 0.956, and no horizon with E ≤ 0. Their plotted contours match those formulas with the sign of a₂ flipped, to about 0.005 in r_B, at all eleven crossings we could read off. So it looks like a sign slip in that one plot (NUMERICAL, `yoshino_check.py`). The formulas aren't affected, but the text and the summary repeat the claim, so those are. The referee reached the same answer separately, having been told what to look for. We'd change our mind if their code shows a different definition of the area.

## 4. Without round symmetry

- **Only the circle symmetry, at rest — PROVED, given a published theorem.** Outside a U(1)-invariant surface that encloses every bubble, and every other point where the circle action isn't free, we can divide the circle out. ("The circle never shrinks" isn't enough: circles that close up early would leave cone points.) The 3-metric ĥ = f·h₃ is asymptotically flat with mass E and scalar curvature f⁻¹[(3/2)|∇ln f|² + f²|F|²/4] ≥ 0, F being the twist of the circle. If the surface is an outer-minimising minimal one, it is also one in ĥ. Bray's Theorem 19, the version with a boundary ([math/9911173](https://arxiv.org/abs/math/9911173)) then gives E ≥ √(A/16π) > 0.
- **Only the circle symmetry, moving — PROVED, given a published theorem.** The same reduction gives 4D gravity with a scalar and a Maxwell field, which obeys the dominant energy condition. The null expansions keep their signs. Galloway and Lee's Theorem 4 ([2105.11430](https://arxiv.org/abs/2105.11430)) says an outer-trapped inner boundary (θ₊<0) forces E ≥ |P|. So E<0 means no U(1)-invariant outer-trapped surface encloses all the bubbles. Their Corollary 6 also allows θ₊≤0 if each piece of the boundary has a point with θ₊<0. So only fully marginal boundaries are left out.
- **No symmetry — CONJECTURE.** The region outside a black string can carry spinors that are periodic round the circle, though the full bubble space can't, because there the circle bounds a disc. [Dai, math/0308249](https://arxiv.org/abs/math/0308249), Sec. 5, says exactly this: the end "has the wrong spin structure!". Witten's argument with a horizon boundary should then give E ≥ 0. We found no published theorem with both a circle at infinity and an inner horizon. Dai's Theorem 0.2 and its Lorentzian version ([math-ph/0406006](https://arxiv.org/abs/math-ph/0406006)) have no inner boundary and are stated for simply connected internal spaces, and Galloway–Lee need ordinary asymptotic flatness. The outside must also really allow the periodic spin structure: a second bubble left outside the surface would spoil it.

## 5. What isn't proved

- That negative-energy bubbles bounce. Theorem 3 rules out the black-string ending, not a naked singularity with no trapped surface.
- Anything about trapped surfaces that don't lie in a round slice.
