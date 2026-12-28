# Can one state keep every smooth mode quiet? Proofs

28 December 2026. Written by one agent, who was told the earlier results. **[A fresh referee](../referee-8/REPORT.md) has since checked it. Theorem 1 and Proposition 2 hold. Theorem 3 holds once a gap in "one a for every f" is filled, as the referee's report shows. The sentence saying the scatter of the points settles as T grows is FALSE as written.** Repairs aren't made here. No specialist has seen it. Numbers are in [REPORT.md](REPORT.md).

## Setting

- Web of density 1, so lengths are in units of ℓ. Link rule in D = 4: Δ(x,y) = κ if x is linked to a later y, −κ if to an earlier y, κ = 1/(2π√6). A = iΔ. V(w) = (π/24)(w²)² is the volume of an interval.
- A **state** is W ≥ 0 on the points with W − Wᵀ = iΔ. Its real part R obeys R ≥ ±A/2.
- A **blob** is a fixed real profile h, smooth or just continuous, zero outside a ball of radius r, with ∫h = 1. Φ(z) = Σ_x h(x−z)φ_x is the field averaged over the blob placed at z. H(ξ) = ∫h(x)h(x+ξ)dx, so H(0) = ∫h².
- The Gaussian of width σ has H(0) = 1/(16π²σ⁴), ∫H² = 1/(64π²σ⁴), and ordinary vacuum variance 1/(16π²σ²) = σ²H(0). It isn't zero outside a ball. Cut its tail off as far out as you like and every number below changes by as little as you like.
- The slab S_T is 0 < t < T, all of space. "Per volume" means the limit over large spatial boxes.

**The floor.** Let K send a function c(z) to Σ over z of h(x−z)c(z), so the blob's covariance as a function of (z,z') is K†WK. For every state, ∫_Z Var Φ(z)dz ≥ ½tr|1_Z K†AK 1_Z|, because K†RK ≥ ±½K†AK. This is a statement about smooth averages only. No point value enters.

## Theorem 1. No state on an endless flat web keeps all blobs quiet (PROVED)

*Let m_h(T) be the least possible average of Var Φ(z), over positions z in the slab whose blobs fit inside, over webs, and over all states. Then as T → ∞*

    m_h(T) ≥ c_h κT (1 − o(1)),   c_h = ½ (2π√6/3)^{3/2} H(0)² / √(55.3 ∫H² + 278.6 H(0)²),

*and m_h(T) ≤ C_h κT. For almost every endless web, every state has sup_z Var Φ(z) = ∞.*

*For wide Gaussian blobs, σ ≫ 1:*

    0.124 κT/σ⁴ ≤ m(T) ÷ (ordinary vacuum) ≤ 0.361 κT/σ⁴,   that is 0.0081 T/σ⁴ to 0.0234 T/σ⁴,   as T → ∞.

*Proof of the lower bound.*

**Step 1: throw away the longest waves.** Let ψ = w∗w̃ with w ≥ 0 smooth, zero outside a ball, ∫w = 1. Its Fourier transform lies between 0 and 1. Put ψ_ε(z) = ε⁴ψ(εz) and h' = h − h∗ψ_ε. Then ∫h' = 0. The blobs h' come from the blobs h by a convolution of norm at most 1 (its symbol 1 − ψ̂ lies in [0,1]). So for Z' a fixed distance inside Z, tr|1_Z' K'†AK' 1_Z'| ≤ tr|1_Z K†AK 1_Z|. As ε → 0, H'(0) → H(0) and ∫H'² → ∫H². So it's enough to bound D = 1_Z' K'†AK' 1_Z' from below for each fixed ε. T goes to infinity first.

**Step 2: moments.** As in [growth/PROOF.md](../growth/PROOF.md), step 1, E tr|D| ≥ (E tr D²)^{3/2}/(E tr D⁴)^{1/2}.

**Step 3: second moment.** tr D² = Σ H'(x−x')H'(y−y')Δ(x,y)Δ(x',y'), up to edges. Terms with x = x', y = y' give 2κ²H'(0)² × (number of links), which is (2π√6/3)κ²T²H'(0)² per volume. In every other term one link has its ends within 2r of the ends of another. Given a link of time length t, the chance that such a pair is also linked is O_r(1/t), since the cone's shell there has thickness of order 1/t. The number of links from a point grows as t dt. So the other terms total O_r(T) per volume.

**Step 4: fourth moment.** tr D⁴ is a sum over four links and four "corners". A corner is a pair of link ends joined by H', either one point (weight H'(0)) or two points within 2r (weight H'(ξ)).

- *Loops,* where the four corners are far apart. Bound the chance of four links by exp(−ΣV/4) as in growth/PROOF.md. For fixed offsets at the corners, the integral over one middle corner is exactly the function G there, with its argument shifted by the offset. G(z) ≤ 24πT/|ζ| and ∫G² ≤ CT⁴, so all loops together are at most C_h T⁴ per volume, with an integrable bound after scaling by T. So limits can be taken inside. In the limit the intervals don't overlap and contain no other end, offsets of size r are lost at scale T (the scaled G tends to a limit that is continuous almost everywhere, so a shift by r/T changes nothing), and each corner contributes H'(0) + ∫H' = H'(0). The unsmoothed count in growth/PROOF.md then gives at most (148.8 + 74.4) κ⁴T⁴ H'(0)⁴.
- *Links used twice.* If the first and second links are the same link, and the third and fourth are the same, the two outer corners join the same two points x, x'. The weight is H'(0)²H'(x−x')², summed over deg(x)deg(x'). For x ≠ x' at a fixed distance the two degrees are independent to leading order, by the overlap argument for deg² in growth/PROOF.md. With the second pairing this gives 55.3 κ⁴T⁴ H'(0)²(∫H'² + H'(0)²).
- *Everything else* has two different links whose ends lie within a bounded distance of each other, or two corners at a bounded distance without a shared link. By the count in step 3, and since ∫ G² over |ζ| < r₀ is O(T³), these are O(T³) per volume.

Put these into step 2, divide by twice the volume and let ε → 0. ∎

*Upper bound.* In any finite box some state reaches the floor (Proposition 2 below). For Gaussians, D has symbol g = e^{−σ²k²} on its two sides together, so D = g^{1/2}Ng^{1/2} with g^{1/2} the smoothing. By Cauchy–Schwarz tr|D| ≤ ‖g^{1/4}‖₂ ‖g^{1/4}Ng^{1/2}‖₂. The second factor is counted as in step 3. With ∫g^β d⁴k/(2π)⁴ = H(0)/β², this gives tr|D| per volume ≤ 4·√(2π√6/3) κT H(0)^{3/2}(1+o(1)), and H(0)^{1/2} = 1/(4πσ²). For other blobs use any weight that makes both factors finite. ∎

*For almost every web.* Cut the slab, spatially, into far-apart copies of one big box. The boxes' values of ½tr|D|/volume are independent, with mean at least half of c_hκT if the box is big. So almost surely some box has a value at least its mean. Any state on the whole web restricts to that box, so sup_z Var Φ(z) ≥ ½c_hκT. This holds for every T. ∎

**Why smoothing doesn't average the noise away.** A blob holds about σ⁴ points. But between two blobs a distance t apart on each other's light cones there are only about σ⁷/t links. Once t is over σ³ each point of one blob has at most about one link to the other. (Corrected: this said that most pairs of blobs share one link or none, which is only true past σ⁷.) The scatter is then like single random events, not an average. A blob has T³/σ³ partners, and the squares add up to κ²T²/σ⁴.

**What smoothing does buy.** Noise from every state is at least of order κT/σ⁴ times the vacuum. In the SJ state it's κT/σ² times. So a good state gains a factor σ².

**General rule.** For any family of averages with n independent modes per unit volume, the same count gives noise of about κT√n per mode, whatever the state. Averages that follow one wave for a long time τ have n ~ 1/(σ³τ), so they can be quieter still. (ESTIMATE.)

## The size of the random part (CONJECTURE for the constant)

Between far-apart blobs the entries of D are nearly independent. If they behave like a large random matrix with the same variances, the usual self-consistent equation (`dyson.py`) gives the constant: **0.0150 T/σ⁴** in a slab, between the proved limits.

**The averaged rule** κe^{−V} isn't exactly the ordinary response. With F(s) = κe^{−πs²/24}, the ordinary part comes from κ∫F/κ ds = 1/2π. The next term is −μδ'(s), with μ = κ∫s e^{−πs²/24}ds = 12κ/π. The Fourier transform of θ(t)δ'(s) has imaginary part ±π²/2 for timelike k and none otherwise. So for |k| ≪ 1

    iΔ̄(k) = sgn(ω)[2πδ(k²) − 12πκ θ(k² timelike)].

This is the known wrong-sign part. In absolute value it adds, for a Gaussian blob, ½·12πκ·(1/2 − 1/π)·H(0) = 0.223 H(0). That's **0.22/σ² of the ordinary vacuum**, whatever T is. (DERIVED, first order in 1/σ².)

**The scatter of the points themselves** (and of points that block many links at once) adds a further part. It's at most of order 1/σ² of the vacuum and settles as T grows, because the ordinary waves fill only a share σ/T of the smooth modes. (ESTIMATE.) So altogether

    floor ÷ vacuum ≈ 1 + O(1)/σ² + 0.015 T/σ⁴.

## Proposition 2. "Smooth first": a state that reaches the floor (PROVED, finite regions)

*On a finite web let Γ be a positive definite matrix, and*

    W_Γ = Γ^{−1/2} (Γ^{1/2} A Γ^{1/2})₊ Γ^{−1/2}.

*It's a pure state with commutator iΔ. If Γ = KK† for a smoothing K, then K†W_ΓK = (K†AK)₊. So the blob fields are in their own SJ state, and the average of their variance is exactly the floor.*

*Proof.* X₊ − (X₊)ᵀ = X for X = Γ^{1/2}AΓ^{1/2}, which is i times a real antisymmetric matrix. For the second part write K = Γ^{1/2}U† with U an isometry. Then K†W_ΓK = U X₊ U† = (UXU†)₊ = (K†AK)₊. ∎

This is SJ with a different inner product on the points. **The general idea is known.** The formula is Verch's, [funct-an/9609004](https://arxiv.org/abs/funct-an/9609004), eq 2.10, which credits Chmielowski (1994), with inner product cΓ⁻¹ ([fourth search](../PRIOR-WORK-4.md)). Manuceau and Verbeure (1968) get pure states from an inner product. Brum and Fredenhagen ([1307.0482](https://arxiv.org/abs/1307.0482), eq. 19–21) take the positive part of i f E f, with f a smooth cut-off in time. Wingham's thesis (York, 2018) does it with a changed volume form. Dable-Heath, Fewster, Rejzner and Woods ([1908.01973](https://arxiv.org/abs/1908.01973), Remark IV.3) point out that on a causal set the choice "is to some extent arbitrary and could be changed", and plan to use it. Those choices rescale each point. Ours mixes nearby points.

*What's put in by hand:* a time direction (to say what "nearby" means) and one length σ₀. The ordinary vacuum isn't put in. In smooth space Γ treats positive and negative frequencies alike, so the choice of positive ones comes from Δ.

*A pure smoothing Γ makes W_Γ(x,x) huge.* Γ = 1 + (kernel with 1 on the diagonal) costs little. For the random part N alone, Cauchy–Schwarz gives f·W f ≤ ½√(f·Γ^{−1}f) · |Γ^{1/2}Nf|, which is on average about ½κ√deg·√(2 f·Γ^{−1}f · f·f). For f spread over σ₀ or more this is of order κT/σ₀², against κT for SJ.

## Theorem 3. In the expanding patch one finite state does it all, as the density grows (PROVED)

*Take the expanding patch of de Sitter space (radius 1), D = 4, link rule, density ρ, strength κ√ρ. For each ρ there's a state W_ρ on the web of the whole patch such that*

1. *it's a covariant function of the web under all symmetries of the flat slicing, and W_ρ(x,x) is finite;*
2. *for all test functions f, g at once, with φ(f) = ρ⁻¹Σf(x)φ_x, W_ρ(f,g) → Bunch–Davies(f,g) in mean as ρ → ∞;*
3. *it can be chosen pure.*

*The same holds for a flat slab of fixed duration, with the usual vacuum in place of Bunch–Davies.*

*Proof.* Write E for the average over webs and dV for volume.

**The state.** For a length s let b_x be a smooth non-negative bump of proper size s around x, made from the cosmic time difference and the distance on the slice, with ∫b_x dV = 1. This is covariant. Let W_s(x,y) = BD(b_x,b_y) and iΔ_s its commutator. W_s is a state for Δ_s, with W_s(x,x) = O(s⁻²). Put N = Δ − Δ_s and U(y,x) = N(y,x) if y is earlier than x in cosmic time, 0 otherwise, so N = U − Uᵀ. For a > 0

    W_N = ½(a + UᵀU/a) + (i/2)N = (1/2a)(a + iU)†(a + iU) ≥ 0.

W_ρ = W_s + W_N has commutator iΔ. It's covariant.

**It's finite.** E(UᵀU)(x,x) ≤ 2κ²ρ·(mean number of past links) + 2ρ∫_{earlier}Δ_s(y,x)²dV(y). The first is finite, by [de-sitter/PROOF.md](../de-sitter/PROOF.md), Theorem 3. For the second use conformal time η: Δ_s is about ηη'/4πr on a shell of conformal width O(s|η'|), so the integral is of order ∫dη' η'^{−4}·r²·(ηη'/r)²/(s|η'|), which converges at large |η'|.

**W_s part.** E W_s(f,f) = ∫∫ f f' W_s + ρ⁻¹∫f²W_s(x,x). The last term is O(1/ρs²). Take s = ρ^{−1/8}. Then W_s(f,f) → BD(f,f) in mean. (Its variance over webs tends to 0 in the same way.)

**W_N part.** W_N(f,f) = (1/2aρ²)(a²Σf² + |Uf|²). First, EΣf² = O(ρ). Next, claim: ε_f = E|Uf|²/ρ³ → 0 for every f. So the mean of W_N(f,f) is at most a constant times a/ρ + ρε_f/a, and it tends to 0 if a/ρ → 0 more slowly than ε_f.

For the claim, expand |Uf|² = Σ_yΣ_{x,x'}U(y,x)U(y,x')f(x)f(x').

- *x = x'.* At most 2Σ f(x)²[κ²ρ·(past links of x) + Σ_yΔ_s(y,x)²], with mean O(ρ·ρ·ρ^{1/2} + ρ·ρ/s), since a point has O(ρ^{1/2}) past links. That's O(ρ^{5/2}).
- *x ≠ x'.* The mean is ρ³∫dy∫∫ff' E[UU'], with E[UU'] = κ²ρ P(both linked) − (cross terms with Δ_s and the mean Δ̄ = κ√ρ e^{−ρV}) + Δ_sΔ_s'. Replace P(both linked) = e^{−ρ|V∪V'|} by e^{−ρ(V+V')}. The error is at most κ²ρ e^{−ρ(V+V')/2}·(1 − e^{−ρ|V∩V'|}). The kernels √ρ e^{−ρV/2} have bounded integrals over x on the support of f, falling with |η'| fast enough for the integral over y, and the bracket tends to 0 for almost every triple, because two long thin intervals from y in different directions share less and less volume. So the error is o(1) by dominated convergence. What's left is ρ³‖(Δ̄_ret − Δ_{s,ret})f‖²_{L²(patch)}.
- *That norm tends to 0.* As a function of Z, κ√ρ e^{−ρV(Z)} tends to δ(Z−1)/4π: near Z = 1, V = (π/6)(Z−1)², and κ√ρ∫e^{−ρπq²/6}dq = κ√(3/2) = 1/4π. That is the ordinary retarded response of this field. So Δ̄_ret f and Δ_{s,ret}f both tend to it at almost every y. They are bounded by C|η'|^{−1}·(ηη'/r) on a shell of bounded conformal width, with e^{−ρV} ≤ Z^{−cρ} beyond it, so the squares have a common integrable bound.

**One a for every f.** Take a countable set of test functions, dense in the C¹ sense on each compact set. A diagonal argument gives one a(ρ) with a/ρ → 0 more slowly than every ε_f in the set. √ε_f is a seminorm in f, bounded by a constant times the C¹ norm for functions on a fixed compact set. So the result holds for all f. By Cauchy–Schwarz W_N(f,g) → 0 too.

**Pure.** Let G = W_ρ + W_ρᵀ and W' = G^{1/2}J₊G^{1/2} the mended state of [referee-3](../referee-3/REPORT.md), so W' is pure, covariant, and W'(f,f) ≤ W_ρ(f,f). Any limit μ' of W'(f,g) along a subsequence is then a state for the ordinary commutator with μ'(f,f) ≤ BD(f,f) for all f. Bunch–Davies is pure, so its variances can't all be lowered: a state μ' ≤ μ has to equal a pure μ. So W' tends to Bunch–Davies too. ∎

**Read this with care.** W_s is Bunch–Davies, smeared, put in by hand. Theorem 3 says the web *allows* a good state. It doesn't say the web *picks* it.

**A better rate.** Replace a by aΓ⁻¹ with Γ = 1 + a smoothing kernel of size σ₀. The random part then costs about (T_H)/(σ₀²σ²) of the vacuum for every blob with σ ≥ σ₀, in units of ℓ, with T_H the Hubble time. Without Γ it's T_H/σ². (ESTIMATE, same count as above.)

## A recipe with nothing put in (CONJECTURE)

Take W = a + (i/2)Δ + LLᵀ/4a, L being links to the past, and mend it. Count powers of ρ, radius 1. On smooth functions G = 2a + LLᵀ/2a is about ρ²/a, and iΔ about ρ. On grainy ones G is about a, for a at least ρ^{3/4}, and the links that join smooth to grainy scatter by about ρ^{3/4}. So J is a/ρ on smooth functions, and the scatter adds about ρ^{−1/4}. The smooth part wins if

    ρ^{3/4} ≪ a ≪ ρ.

The right-hand limit is referee 3's condition b = ρ/2a ≫ 1, which makes the smooth part the Bunch–Davies vacuum. The left-hand limit is new here. Referee 3's runs had a at the bottom edge, a = √m/2 ~ ρ^{3/4}, where scatter and signal are the same size. That would explain why its pair averages came out several times too big and got better when a was four times larger. At density 60 the window is only a factor ρ^{1/4} = 2.8 wide.
