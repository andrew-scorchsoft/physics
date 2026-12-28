# Referee 4: is the fixed-V₄ theorem in referee-3.md right?

**28 December 2026.** One hostile referee (an AI agent) that hadn't worked on the claim. It read [referee-3.md](referee-3.md) and [blind-v4.md](blind-v4.md) first, so this isn't a blind check. Every step was rederived by hand, then tested with new code. No specialist has read it. **I rewrote parts of the proof (marked "new"), and nobody has refereed those parts.**

## Verdict

**The theorem is right: PROVED AFTER FIXING.** The answer −4GK stands for every l ≥ 2, both parities, all data and any Λ_c. I found no wrong equation. What needed changing:

1. **"Stationary edge" must mean stationary at first order in the wave.** At the next order no stationary edge need exist, with or without matter.
2. **Half of step 3 was asserted, not shown.** The claim that the edge is also stationary along the other null direction is true. It needed a proof, and there's one below (new).
3. **The step 4 relation had been checked only for odd waves in flat space.** It's now derived for both parities and any Λ_c (new).
4. **For Λ_c < 0, "vacuum" can't mean the usual global anti-de Sitter vacuum.** E = −4GK is still true there as an identity between quadratic forms. But K is the modular Hamiltonian of a different state (section 4).
5. **1908.01800 doesn't contain K.** It reduces gravitons in a sphere to scalar modes, which we need. It never writes down the modular Hamiltonian. That takes a separate argument, given below. *[Added later, 28 December 2026: for flat space, Iizumi already has K. See [PRIOR-WORK-V4](../PRIOR-WORK-V4.md#second-pass-finishing-the-search).]*
6. **Step 5 now has a two-line hand proof for all functions** (new). The computer algebra isn't needed any more.

| Question | Ruling |
| --- | --- |
| 1. Exact equations on the cone, averaging, the tip | PROVED |
| 2. The slide and equation (1) | PROVED AFTER FIXING (an argument was missing, no formula changes) |
| 3. Edge shift for electric waves | PROVED AFTER FIXING (second null direction was missing) |
| 4. Shear and field, normalisation, conformal vector, conservation | PROVED AFTER FIXING |
| 4. K is the vacuum's modular Hamiltonian | PROVED for flat space, and for de Sitter with the Bunch-Davies vacuum. FALSE for the global anti-de Sitter vacuum |
| 5. The brackets agree | PROVED, by hand, for general functions |
| 6. The base point | PROVED |
| 7. It fails for tensor waves in D > 4 | PROVED, by hand |
| 8. Matter and gravitons together | The order G⁰ statement survives. ARGUMENT, with the condition in section 6 |

**Checks that could have failed** (no code shared with earlier files, and no use of the slide or of Raychaudhuri):

| Exact vacuum solution | What it contains | E₂ / (−4GK) |
| --- | --- | --- |
| Flat plane waves, four profiles, wave numbers up to 3.5/R ([script](referee-4-planewave.py)) | Every l ≥ 2, both parities, finite ball | 1 to within 2 × 10⁻⁹ |
| de Sitter, R = 0.245, 0.462 and 0.762 of the horizon ([script](referee-4-desitter.py)) | A pure l = 2 electric wave | 1.0000002, 0.9999999, 1.0000000 |

In both, the area and V₄ come from exact null cones. E₂ is the sum of two separate numbers, one for the round diamond and one for moving the edge, and neither alone equals −4GK. The first-order edge correction does use the edge Hessian in Lemma 2. The three exact equations were also tested on a random metric in exact arithmetic ([script](referee-4-equations.py)), and the hand identities symbolically ([script](referee-4-identities.py)).

---

# The theorem, ready for a paper

## Conventions

- D = 4, signature (−+++), R_ab = Λ g_ab, any sign of Λ. The background g₀ is Minkowski, de Sitter or anti-de Sitter space.
- A round diamond has tips p (past) and q (future). Its edge has areal radius R, with f = 1 − ΛR²/3 > 0. T is the unit tangent at p of the geodesic from p to q.
- l is the future tangent of the generators of p's light cone C, affine, with l·T = −1 at p. u is the affine distance. In the background u is the areal radius r. k is the other future null normal of a cut of C, with l·k = −1. In the background k moves r at the rate −f/2.
- For a closed surface S near the edge, A is its area and V₄ is the 4-volume of its domain of dependence.
- ⟨ ⟩ is the average over directions at p. λ = l(l+1) and μ = λ − 2 = (l−1)(l+2).
- D_A, and the lengths |·| of s and ω̂, use the unit sphere.

**The functional.** E_R[S] = A[S] − c V₄[S], with c = 3/R² − Λ. For g₀, the round edge is stationary under every small change of S.

**The perturbation.** g(ε) = g₀ + εh + ε²h₂ + … is a smooth family of vacuum metrics with the same Λ, near the closed diamond. h contains l ≥ 2 only. (Any l = 0 or 1 part of h is a coordinate change here, by Birkhoff's theorem and its l = 1 version, since h is regular at the centre.)

**First-order stationary edge.** S(ε) such that the first variation of E_R at S(ε), in every direction and at every point, is O(ε²).

**E₂** is the ε² coefficient of E_R[S(ε)] in g(ε).

**K.** Write φ for the reduced radial curvature of h, defined for each l by

    electric part:  D^A D^B s_AB → φ_ρ = −2 r³ C_rtrt[h],

and with the dual Weyl tensor for the magnetic part. Divide by √(λμ/2) so that ⟨φ²⟩ adds up over modes. Then

    K = (π/4G) ∫₀ᴿ (u − u²/R) ⟨(∂_u φ)²⟩ du   on C,                                  (K)

or, on the flat slice t = 0, K = (π/4G) ∫₀ᴿ (R² − r²)/(2R) · ½⟨φ̇² + φ′² + λφ²/r²⟩ dr.

> **Theorem.** A first-order stationary edge exists. E₂ doesn't depend on which one is chosen, or on h₂. And
>
>     E₂ = −4G K.
>
> K is the modular Hamiltonian, up to a constant, of free gravitons in the ball, for the conformal vacuum: the Minkowski vacuum in flat space, Bunch-Davies in de Sitter space.

## Proof

### Step 0. E₂ is well defined

The background edge is stationary, so an O(ε²) change of S changes E at O(ε⁴) through the Hessian, and at O(ε³) through h. Two first-order stationary edges differ at order ε by a vector d. The change in E₂ is (first variation)·d + ½Hess(d, d) at order ε², and both edges being stationary forces it to vanish. Crossing generators near a tip fill a 4-volume O(ε⁴), so they can be ignored.

### Step 1. Exact equations on the cone

Let a dΩ be the area element of a cut, σ the shear of l, θ_k the expansion along k, and ω_A = k·∇_A l. In vacuum, on any cuts u = const with u affine:

- ∂_u²√a = −½|σ|²√a,
- ∂_u(a ω_A) = a D^Bσ_AB − ½a ∂_Aθ_l,
- ∂_u(aθ_k) = −½aℛ − a div ω + a|ω|² + Λa.

These hold for any affine u, so u may be rescaled by a different factor on each generator. **Averaging over directions at fixed u is exact**, because directions are constant along generators and so commute with ∂_u. Gauss-Bonnet is ∫aℛ dΩ = 8π, so ⟨aℛ⟩ = 2. The divergence term integrates to zero exactly.

To first order a is unchanged. Write the first-order metric of the cut as u²(q + s)_AB, with s traceless. Then σ_AB = ½u²s′_AB, and √a = u(1 − B) with

    (uB)″ = ⅛ u |s′|².                                                                  (a)

Smoothness at p gives s = O(u²), and the l part of s is O(uˡ).

**Using the edge as a cut (new).** Let S be a first-order stationary edge that lies on C (Step 3), at u = R G(n) with G = 1 + O(ε). Use the affine parameter ũ = u/G(n), so that S is the cut ũ = R. Two facts make this safe at the tip.

- *No extra ω.* On an exactly flat cone the point is X = ũ l̃(n), with l̃ = G(n)(1, n). So ∂_A l̃ = ∂_A X/ũ is tangent to the cut, and k·∂_A l̃ = 0 for any G. The metric near p is flat up to O(u²), so the ω equation starts from zero. To first order ω is the same as for G = 1.
- *Area.* ⟨a⟩ = ũ²(1 + κ − 2⟨B⟩), with κ = ⟨G²⟩ − 1 a number of order ε².

With ω̂ = ω_A/u, the twist equation gives

    ∂_u(u³ω̂_A) = ½ u² D^B s′_AB.                                                        (b)

Let W = ∫₀ᴿ u²⟨|ω̂|²⟩du. Then, since aθ_k → 0 at p,

    ⟨aθ_k⟩ = −R + W + Λ ∫₀ᴿ ⟨a⟩ du.

### Step 2. The slide

Let F(R) = (R²/f) E_R = (R²/f) A − 3V₄. Move the background diamond so that q is fixed and p moves along the central geodesic at unit rate. Then dR = −f/2 and d(R²/f) = −R/f.

**Only one displacement of S matters (new).** Let S*(R) be the stationary edges along the slide. The first variation of E_R at S* is O(ε²). The true change of S* and a push of S* along k by one unit differ at O(ε) for l ≥ 1 and at O(ε²) for l = 0. So using the push instead costs O(ε³). It doesn't matter that the pushed surface isn't quite the next stationary edge, that S isn't quite on q's cone, or that the push is measured with ũ and not u.

**Volume.** A push along k by e(n) moves the lower null sheet. Let η be the displacement of its generators. Then η·l is constant along each one, because ∂_u(η·l) = ½∇_η(l·l) = 0. So dV₄ = −∫∫ e a du dΩ exactly. There are no second-order corrections.

Hence, as R²Λ + 3f = 3,

    (1/4π) dF = (1/f)[ R²⟨aθ_k⟩ + 3f∫⟨a⟩du − R⟨a⟩(R) ]
              = (1/f)[ −R³ + R²W + 2R³⟨B(R)⟩ − 6∫₀ᴿu²⟨B⟩du ].

κ drops out. The −R³ is the background. So at second order

    (1/4π) dF₂ = (1/f)[ R²W + 2R³⟨B(R)⟩ − 6∫₀ᴿ u²⟨B⟩ du ].                              (1)

This is the same as (1) in referee-3.md. The edge shift never has to be put in by hand.

### Step 3. A stationary edge exists, on C

**Lemma 1 (push along k).** On the cut u = R + U(n) of C, with ρ = D^A D^B s_AB, the first variation of E per unit push along k, per solid angle, is

    r_k = −μU − (1/R)∫₀ᴿ uρ du,   and   ∫₀ᴿ uρ du = ½(R²ρ − Rφ_ρ).

*Proof.* The background gives −(1 − ΛR²)U + D²U + cR²U = −μU. The term D²U is the tilt of the cut. (An l = 1 tilt is a boost, and there the formula is easy to check.) For the wave, a is unchanged, (aℛ)₁ = ρ and u div ω̂ = δ, where δ = ½ρ − u⁻²∫uρ by (b). So (aθ_k)₁ = −∫(½ρ + δ)du = −R(½ρ − δ), which is −R⁻¹∫uρ. The second formula is Step 4's (uφ_ρ)′ = u²ρ′, integrated. ∎

**Lemma 2 (the Hessian).** In the background, move the edge by an amount X(n) in r and by any amount in time. Then r_k = −μX. Time shifts cost nothing.

*Proof.* Lemma 1 covers a shift U along l, which has X = U. For a shift V along k, which has X = −fV/2, take the lower sheet from the displaced edge. It has a = r² and θ_l = (2/r)f(r)/f(R) + D²V/R², and ∫a du = ⅔a/θ_l. The result is r_k = ½fμV = −μX. Every shift is a sum of these two. ∎

**Lemma 3 (new).** The edge that solves r_k = 0 also has r_l = 0.

*Proof.* Let S_p be the cut u = R of p's cone, and S_q the matching cut of q's cone. By Lemmas 1 and 2, r_k = 0 means that S lies at X_p outside S_p, where μX_p = −½(Rρ_p − φ_ρ). By time reversal r_l = 0 means that S lies at X_q outside S_q, where μX_q = −½(Rρ_q − φ_ρ). **The same φ_ρ appears**, because r³C_rtrt is a local quantity that doesn't change under coordinate changes at first order, or under radial boosts and time reversal. The two cuts differ by some shift X in r and some shift in time. Their first-order curvatures ρ/R² then differ by the change for a deformed round sphere, so ρ_q − ρ_p = (2μ/R)X. Hence X_p − X_q = X, and the two conditions are the same. ∎

For l ≥ 2, μ ≠ 0, so U is fixed and S lies on C. For odd waves U = 0. The exact solutions confirm Lemma 3: the time push is below 10⁻⁹, against a space push of 0.005 or more.

### Step 4. The field φ and the operator K

**Shear to field, for both parities and any Λ.** The background is conformally flat, so the first-order Weyl tensor obeys the massless spin-2 equations on it. In components scaled to the unit sphere they give, along C,

    (u²s′_AB)′ = −2u² C_lAlB,     u³C_rtrt = ∫₀ᵘ dx x⁻² ∫₀ˣ dy y³ D^A D^B C_lAlB.

These come from the shear equation and the Bianchi identity. The constant in the second is independent of l, and a uniform tidal field fixes it. Eliminating C_lAlB,

    (uφ)″ = u(us)″,  so, using regularity at p,   (uφ)′ = u² s′.                          (c)

The magnetic part is the same with the dual Weyl tensor. Here s(u) multiplies a unit-normalised tensor harmonic S_AB. For both parities ⟨|D^B S_AB|²⟩ = μ/2, and the electric one has D^A D^B S_AB = √(λμ/2) Y with ⟨Y²⟩ = 1.

**Normalisation.** The gravitational symplectic form on C is (1/32πG)∫u²(s₁·s₂′ − s₂·s₁′)du dΩ. Put χ′ = us, so that φ = χ′ − 2χ/u. Integrating by parts,

    φ₁φ₂′ − φ₂φ₁′ = u²(s₁s₂′ − s₂s₁′) − d/du[ 2(χ₁χ₂′ − χ₂χ₁′)/u ].

For data supported inside the ball the last term integrates to zero. So φ/√(32πG) is a canonical field, for every l and both parities. This is a local statement. The edge term isn't zero for general data, so the two forms aren't equal on a cut cone, and a paper should say so.

**The two-dimensional picture.** g₀ = r²(γ + dΩ²), where γ is AdS₂ of unit radius, for every Λ. (For Λ ≠ 0, put y = 1/r in −(f/r²)dt² + dr²/(r²f).) Each mode of φ is a free scalar on γ with mass² λ. This also follows from the conformal weight of spin-2 fields, or from 1908.01800 in flat space. Its stress tensor T̂ is conserved. In γ the diamond is a wedge from a boundary interval, with horizon at the edge, and it has a Killing field ξ. So the flux of T̂·ξ is conserved, which gives (K). On C an affine parameter of γ is −1/u, and ξ must vanish at the edge with unit surface gravity. Hence ξ = (u − u²/R)∂_u, for every Λ.

**Why 2πT̂·ξ is the modular Hamiltonian.** In flat space, 1908.01800 shows that the ball's gauge-invariant graviton algebra is that of these modes, l ≥ 2, twice, with the Minkowski vacuum acting as the vacuum of each. That state is invariant under all the symmetries of γ. It's thermal at temperature 1/2π along ξ in the wedge, the usual Unruh argument, or Casini-Huerta-Myers mode by mode. So it's −log of the reduced state, up to a constant. The paper itself never writes a modular Hamiltonian.

**Which vacuum when Λ ≠ 0?** The state just described, carried over by the conformal map.

- *de Sitter:* that is the Bunch-Davies vacuum. Its transverse waves are (1 + ikη)e^{−ikη}. Their curvature, after the conformal rescaling, is a plain e^{−ikη}.
- *Anti-de Sitter:* the global vacuum needs a reflecting wall at infinity. In γ that wall is a line inside the space. The two-point function of φ picks up an image term, even for points inside the ball. So the state of the ball differs, and K isn't its modular Hamiltonian. The conformal vacuum is still a good local state of the ball. A maximum-entropy claim built on K picks that state, not the global vacuum.

**The slide of K.** Let ξ change by dξ as p moves. The flux through the short piece of q's cone between the two edges is second order in the step, as ξ is first order there, and there's no flux at r = 0. So dK is the flux of dξ through C. dξ is minus the Killing field η that fixes q and moves p at unit rate. Along C it is η = k + ½(1 − u/R)²∂_u, for these reasons:

- η·l is constant on C.
- The ∂_u part must be a multiple of (1/u − 1/R)²u²∂_u, from [ξ, η] = η up to sign.
- At p, η = T = k + ½l.

With T̂_lk = ½λφ²/u² and T̂_ll = φ′², and using d(R²/f) = −R/f and dK in the same way as in Step 2,

    −(4G/4π) d[(R²/f)K] = (1/8f)[ ∫₀ᴿ (R² − u²)⟨φ′²⟩du + R² ∫₀ᴿ ⟨λφ²⟩/u² du ].           (2)

### Step 5. The two brackets are equal

Take one mode. Different modes don't mix after averaging.

**Twist.** By (b) and (c), u³ω̂ is half of uφ times D^B S_AB. So

    |ω̂|² = (μ/2)φ²/4u⁴,    R²W = (R²μ/8)∫φ²/u² du.                                      (d)

**Area.** Solve (a): uB = ⅛∫₀ᵘ(u − x) x s′(x)² dx. Swap the order of integration. The kernel is 2R²(R − x)x − 6x∫ₓᴿ y(y − x)dy = x²(R² − x²), so

    2R³B(R) − 6∫₀ᴿu²B du = ⅛∫₀ᴿ x²(R² − x²)s′² dx = ⅛∫₀ᴿ (R² − x²)(φ′ + φ/x)² dx,

where the last form uses (c). For any function φ,

    (R² − x²)(φ′ + φ/x)² = (R² − x²)φ′² + 2R²φ²/x² + d/dx[(R² − x²)φ²/x].

The total derivative gives nothing: it vanishes at x = R, and at x = 0 because φ = O(xˡ⁺¹). Adding (d), with μ + 2 = λ,

    bracket of (1) = ⅛[ ∫₀ᴿ(R² − u²)φ′²du + λR²∫₀ᴿφ²/u²du ] = f × right side of (2).

So (R²/f)(E₂ + 4GK) doesn't change along the slide.

### Step 6. The base point

Slide until R → 0 at q. The rate dR = −f/2 is never zero, since f only grows towards 1 for Λ > 0 and stays at least 1 for Λ ≤ 0. The smaller diamonds all lie inside the first one, where h and h₂ are smooth. So E₂ = O(R²) at worst, because A and V₄ are at most O(R²) and U = O(R). K = O(R⁶), since φ = O(r³). With the factor R²/f → 0, the constant is zero. Hence E₂ = −4GK. ∎

**The horizon case.** At 3/R² = Λ, f = 0. The factor R²/f blows up but E₂ and K are continuous, so the result still holds. There c = 0, and it's the usual first-law statement for the de Sitter horizon.

**A closed form.** E₂ = −π∫₀ᴿ(u − u²/R)⟨φ′²⟩du, with no Λ in it.

---

## 5. More than four dimensions

**PROVED: the rule fails for tensor waves.** This is for flat space with D = n + 2, n ≥ 3, and s a transverse traceless harmonic on the n-sphere. Let k² = l(l + n − 1).

There is no twist and no push on the edge. What changes is the curvature term, because Gauss-Bonnet no longer fixes it: ⟨aℛ⟩ = uⁿ⁻²[n(n−1)(1 − (n−2)B) − ¼k²s²]. The multiplier is n(n+1)/2R², and (uB)″ = (1/4n)u s′². The kernel again collapses, to (n/2)xⁿ⁻¹(R² − x²). With φ = u^{n/2}s and mass² k² + n(n−2)/4,

    d[R²(E₂ + 4GK)] = −Ω_n · n(n+2)/32 · ∫₀ᴿ ⟨φ²⟩du,

which agrees with referee-3.md. Adding up along the slide,

    K − (−E₂/4G) = Ω_n n(n+2)/(128 G R²) ∫∫_D ⟨φ²⟩ dt dr > 0.

The formula has the same form as the φ² term of an ordinary minimally coupled scalar. That makes sense, since these waves *are* minimally coupled scalars. I didn't look at vector or scalar-type gravitons in D > 4. They aren't needed to show the rule fails.

## 6. Moving the edge in time, with matter

**The worry is real but harmless at order G⁰.** Put h = √G ĥ for gravitons and give matter a stress tensor of order one, so its metric is G H. Move the edge by X in space and τ in time. By Lemmas 2 and 3, neither τ² nor τĥ appears in E. What's left is

    E/4G = (order G⁰: no τ) + O(Pτ) + O(ĥ²τ) + O(ĥτ²/√G) + O(τ⁴/G),

where P is the first-order push from matter.

- If τ = O(√G), every τ term is O(√G). So **any rule that pins the edge in time to within O(√G) gives the same entropy at order G⁰.**
- In fact τ = o(G^{1/4}) is enough, as long as X is stationary for that τ. The last two terms set that limit.
- The matter part, −δA/4G = K_matter for traceless matter, is read off the round edge. It doesn't notice τ either.
- Demanding exact stationarity in time is what fails. At leading order it says P = 0, and no choice of τ can arrange that. **The same happens in pure gravity one order further on**, where the waves' own stress does the pushing. So this isn't special to matter.

**The precise condition.** *The edge is stationary, at first order in the waves, under displacements in space with l ≥ 2 and l = 0. Its position in time, and its l = 1 position in space, are fixed by some rule to within O(√G).* The l = 1 part needs a rule because μ = 0 there.

**A natural rule.** Take the midpoint o of the geodesic from p to q, and the slice Σ made of all geodesics from o at right angles to it. Demand that the edge lies in Σ, is centred on o (no l = 1 part), and makes A − cV₄ stationary among such surfaces. In normal coordinates at o, Σ is within O(√G) of the flat slice. The remaining Hessian is 2μ/f for each l ≠ 1, which is never zero, so the edge exists and is unique, matter or not. For gravitons alone it agrees with the theorem. "The edge lies on p's light cone" works just as well, but treats past and future differently.

**Status: ARGUMENT.** It counts powers of G and treats ĥ and its products as finite. For one electric pattern the edge shift has a variance that diverges like a logarithm, so a regulator is still missing, as referee-3.md says. It also assumes that S_out changes by O(√G) when the edge moves by O(√G), after the usual renormalisation of G.

## What I'd change in the other files

1. Use the proof above in place of section 2 of referee-3.md. Say "stationary at first order".
2. Say which vacuum. For Λ < 0, don't say "the anti-de Sitter vacuum".
3. Cite 1908.01800 for the reduction to modes only.
4. In a paper, put the time rule from section 6 in the definition of the ball, not in a footnote.

**What would change my mind:** an error in Lemma 3 or in the edge Hessian, because the numerical checks use that Hessian too. It was derived two ways, from l shifts and from k shifts, and the plane waves test it for many l at once.

**Limits.** All of this is second order in the wave, for a round ball in a maximally symmetric background. I didn't search the literature for the theorem.

**Scripts:** [exact equations](referee-4-equations.py), [identities](referee-4-identities.py), [flat plane waves](referee-4-planewave.py), [de Sitter](referee-4-desitter.py). A few seconds each, needing numpy, scipy and sympy. 1908.01800 was opened from its arXiv source on 28 December 2026.
