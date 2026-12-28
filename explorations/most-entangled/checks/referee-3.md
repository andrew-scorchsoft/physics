# Referee 3: does fixing the diamond's 4-volume make empty space the maximum?

**28 December 2026.** One hostile referee (an AI agent). It read [gaps.md](gaps.md) and its scripts first, so this isn't a blind check. No specialist has read it. **Section 2 contains a new proof, and nobody has refereed that.** Rulings: PROVED, PROVED AFTER FIXING, ARGUMENT, GAP, FALSE.

## Verdict

**The claim survives in D = 4, and there is a reason for it. Three things said about it are too strong, and it doesn't extend to more dimensions.**

What's wrong or needs changing:

1. **"The only one" is wrong as written.** Any state that looks like empty space *inside the ball* ties with it, whatever it does outside. Say "the only state of the ball".
2. **The edge has to be placed by a rule that depends on the wave, as an operator.** If the edge is placed using averages only, the answer for electric waves is different and depends on the coordinates. For electric waves the edge's own quantum jitter is also infinite in each pattern, so only the total makes sense, not its parts. This is an unstated assumption.
3. **It's a maximum over states, not over shapes.** Wobbling the edge in space at fixed V₄ *raises* the area. Fixed V₃ has the same feature.
4. **It fails for D > 4.** For tensor waves, fixing the D-volume misses K by a definite amount. So this is a fact about four dimensions.
5. **It doesn't cure matter with a trace, and there it costs more than V₃.** It needs an extra position-dependent reference curvature even where V₃ needs none.
6. **"2306.01837 allows V₄" is a fair reading, not something the paper says.** Its text names the spatial volume.

| Question | Ruling |
| --- | --- |
| 1a. First-order identity 8RδV₃ − 12δV₄ = −∫F R₁ | PROVED |
| 1b. Hand proof, odd parity; script, even parity | PROVED AFTER FIXING (the caustic step needed an argument; it's below) |
| 2. A reason, for all l at once | PROVED here for D = 4, flat or (A)dS. Unrefereed |
| 2. The same rule in D > 4 | FALSE, for tensor waves |
| 2. V₄ is the unique choice | PROVED in a small class only. No general theorem |
| 3. Q = K gives a maximum | ARGUMENT. Right at leading order, with the wording fixed |
| 4. A local cosmological constant absorbs the trace | ARGUMENT for tiny balls at first order. FALSE as a cure for finite balls or the scalar's φ² term |
| 5. Einstein's equation still follows | PROVED at the same level as Jacobson's own derivation, with an undetermined Λ |
| 6. Natural? | ARGUMENT. Better than "picked to fit", with one published objection to answer |

**Test V3 of the README:** the claim passes. Q = K does give a maximum at this order, and V₄ has a reason.

## 1. The proofs in gaps.md

**First-order identity. PROVED.** I redid it by hand. With f = −F, ∂_a∂_b f − η_ab □f = −6η_ab + 4Rδ(t)q_ab is right, and so is the factor 8R to 12. The boundary terms go because f = 0 on the cones, and its gradient there is along the generators, which leaves only h_ll. That vanishes when the cones stay put. One gap in the write-up: for an edge that isn't round, the coordinate change that keeps the cones put isn't smooth at the tips. It's harmless. There h grows like 1/ε, f ~ ε² and the area of a small tube is ~ ε³, so the tip gives nothing as ε → 0.

**The boundary of the domain of dependence.** Three worries, and what happens to each:

- *Caustics.* A wobble of size ε makes the generators cross in a region of size ε near each tip. Its 4-volume is of order ε⁴, so dropping it is right at second order. The *area* swept there is of order ε³. I tested this without perturbation theory, using true nearest-point distances so that crossed generators drop out properly. The coefficient of the second-order term, divided by the claimed λ − 2, is 0.9994, 0.9987 and 0.9973 for l = 2, 3, 4 at ε = 0.02, and the shortfall shrinks like ε² ([script](referee-3-caustic.py)). NUMERICAL.
- *Generators leaving the boundary elsewhere.* Not possible for small smooth waves, because the generators only focus at the tips.
- *⟨U²⟩ terms.* They're there and right: the edge triangle in V₄ gives +U², the angular tilt of the cone gives ½|∂U|², and the density term multiplies the trace of h, which is zero.

**Odd parity by hand, and [gaps-even-proof.py](gaps-even-proof.py).** The logic is sound. The script does certify explicit currents with l as a symbol, and I reran it. What it doesn't certify is the reduction from V₄ to those integrals. That step is by hand, and rests on [gaps-diamond.py](gaps-diamond.py) agreeing for l = 2 to 8. Section 2 now replaces this: it reaches the same answer without using V₃, blind.md, referee-1.md, or any second-order metric.

## 2. A reason: V₄ plays the part of a cosmological constant

**In one paragraph.** In de Sitter space with Λ = 3/R², the horizon has radius R, and the first law for its true Killing symmetry gives −δA/4G = K with no volume term at all. A flat ball has no such symmetry. But the light rays leaving its edge obey an equation in which a cosmological constant Λ_c appears only as Λ_c × (area swept), and changing V₄ is also exactly (area swept). So subtracting Λ′V₄ from the area does what a real cosmological constant would do, and only the sum Λ′ + Λ_c matters. **The right multiplier is the one that makes the total 3/R², as if the ball's edge were a de Sitter horizon.** Gravitons in four dimensions are conformal, so they can't tell the two spacetimes apart. And only in four dimensions is the other term, the total curvature of the edge, a fixed number (Gauss-Bonnet).

**Theorem.** Take D = 4 vacuum with any cosmological constant Λ_c, a round diamond whose edge has areal radius R, and f = 1 − Λ_c R²/3 > 0. Then with E = A − (3/R² − Λ_c)V₄ at its stationary edge, δ²E = −4G K at second order, for all l ≥ 2, both parities, and every kind of initial data at once. Flat space is Λ_c = 0.

**Proof.** Work on one light cone C, from the lower tip p to the edge, with u the affine distance. Write s_AB(u, angles) for the first-order metric wave on the unit sphere, ρ = D^A D^B s_AB, λ = l(l+1), μ = λ − 2, a for the area density and k for the other null normal, with l·k = −1. ⟨ ⟩ is the average over angles. All sizes below are over 4π.

*Step 1: exact equations on C.* Let the area be u²(1 − B)², with B of second order.

- Raychaudhuri: (uB)″ = ⅛ u |∂_u s|².
- Twist ω of the normals: ∂_u(u³ω̂) = ½u² D·∂_u s.
- Cross-focusing: ∂_u(aθ_k) = −½aℛ − a div ω + a|ω|² + Λ_c a.

By Gauss-Bonnet ⟨aℛ⟩ = 2 exactly. So with W = ∫₀ᴿ u²⟨|ω̂|²⟩ du, ⟨aθ_k⟩ = −R + W + Λ_c ∫⟨a⟩du on a slice of constant u.

*Step 2: slide the ball.* Push the edge a step along k, so p moves towards the fixed upper tip q. The area changes by ⟨aθ_k⟩, and V₄ by −∫⟨a⟩du, because V₄ is swept out by such cones. Since dR = −f/2 per step, V₄ itself drops out of (R²/f)E, and

    d_k[(R²/f) E]₂ = (1/f) [ R²W + 2R³B(R) − 6∫₀ᴿ u²⟨B⟩ du ].                         (1)

The Λ_c terms combine as R²Λ_c + 3f = 3, so the bracket is the same for every Λ_c.

*Step 3: the edge that isn't round.* Let it sit at u = R + U₁(angles). To first order, stationarity under k gives μU₁ = −R(½ρ − δ) at the edge, with δ = ½ρ − u⁻²∫uρ. Stationarity along the other null direction gives the same condition, so E depends only on the shift in space. Putting U₁ into (1) adds −μRU₁² − R²U₁(½ρ − δ), which is zero. So (1) holds for both parities. The second-order shift drops out too.

*Step 4: the modular Hamiltonian.* The wave's curvature on C gives its radial field φ, through u ∂_u²(us) = ∂_u²(uφ). This follows from the conformal weight of the curvature, and I checked it on an explicit odd metric with l left general. The conformal vector on C is (u − u²/R)∂_u, and its change under the slide is −k − ½(1 − u/R)²∂_u, in flat space and in (A)dS alike. The flux of the conserved current then gives

    −4G d_k[(R²/f) K] = (4π/8f) [ R² ∫₀ᴿ ⟨φ′² + λφ²/u²⟩ du − ∫₀ᴿ u²⟨φ′²⟩ du ].       (2)

*Step 5.* The brackets in (1) and (2), with their factors, are equal for every pair of powers s = uⁿ, uᵐ, with l as a symbol ([script](referee-3-cone.py), parts B to E). So (R²/f)(E + 4GK) doesn't change along the slide. It's zero when the ball shrinks to nothing at q. ∎

Checks: when 3/R² = Λ_c the multiplier vanishes, and this is the known de Sitter horizon result. The same steps for an ordinary minimally coupled scalar give −(2π/R²)∫_D φ², which is the answer in gaps.md.

**More dimensions. FALSE.** For tensor waves in D = n + 2, the same steps leave d_k[R²(E + 4GK)] = −Ω·n(n+2)/32 ∫⟨φ²⟩ du, with Ω the area of the unit n-sphere (part F). It's never zero, whatever l is. So fixing the D-volume gives Q < K, and empty space isn't the maximum. This answers an open question in gaps.md. It takes K to be the vacuum's modular Hamiltonian pattern by pattern.

**Is V₄ unique?** Partly.

- The multiplier isn't adjustable. It's fixed by making the size stationary. So V₄ is a rule with no free number that passes for every l, parity and profile. That answers "picked to fit".
- Among integrals over the diamond of a local scalar, V₄ is the only one with no derivatives. In vacuum the next ones are ∫(Weyl)². Adding any multiple of that breaks Q = K, because V₄ alone already works and that integral isn't zero. Any share of V₃ breaks it too. PROVED for mixes of A, T, V₃, V₄ and ∫(Weyl)².
- Anything that vanishes in vacuum can be added freely, such as ∫F × (scalar curvature). So there's no general uniqueness theorem.

## 3. Does Q = K give a maximum?

**ARGUMENT, and right at leading order.** The careful statement:

> Take free gravitons and traceless free matter in flat D = 4. Put the edge where A − (3/R²)V₄ is stationary, as an operator condition, and compare states at equal ⟨V₄⟩. For any state ρ of the ball's algebra with finite relative entropy to the vacuum ω, ΔS_total = −S_rel(ρ‖ω) + O(√G). So ΔS_total ≤ 0 at order G⁰, with equality only if ρ = ω on that algebra.

The steps: Q̂ and K̂ are the same quadratic form, so they differ by a constant that cancels in Δ. Then ΔA/4G = −Δ⟨K̂⟩ and ΔS_out = Δ⟨K̂⟩ − S_rel.

| Worry | Outcome |
| --- | --- |
| Edge shift is a quantum operator | **A real condition.** With an edge set by averages, a state with ⟨h⟩ = 0 has no shift, and the answer changes by μ⟨U₁²⟩. The shift must be tied to the wave. Its variance diverges like a logarithm for each electric pattern, since it's a 1+1 field at a point. The parts are infinite and only the sum is K̂. A written regulator is missing: GAP, small |
| Fixing ⟨V₄⟩ or V₄ as an operator | Same at this order. The two differ by terms in ⟨δV₄²⟩, which change A/4G only at order G |
| Area fluctuations | They enter ΔS_total through ⟨A⟩ only, as the usual formula assumes. A formula that adds an entropy for the spread of A would need redoing |
| Curvature-squared terms | Harmless for pure gravity. In D = 4 they vanish on shell or are topological (Gauss-Bonnet), so they shift G or a constant. With matter they're suppressed by G/R² |
| Edge modes, choice of centre | Not tested. The algebra is assumed to be the gauge-invariant one of the ball. A state-dependent edge entropy would need adding |
| Mixed states, entangled with outside | Covered. The relative entropy only sees the ball. This is why the maximum isn't unique globally |
| Trace anomaly | Zero in flat space at this order for free fields. **Interacting fields whose couplings run, such as QED, have a trace**, so "light" means free photons |
| Conformally coupled scalar | Works only if the entropy includes its Wald term, −(π/3)∮φ² for unit-normalised φ. The README should say so |
| Gravitons and matter together | At order G⁰ they add, with no cross terms. Those start at order √G. S_rel for the joint state includes the entanglement between them |
| Large classical waves | Fine while the wave is weak. The next correction is smaller by the wave's amplitude |
| Very close to the vacuum | S_rel is quadratic in the change, so √G corrections can move the maximum slightly. It's "the vacuum, up to corrections that vanish with G" |

**Shapes.** At fixed V₄, a wobble s in space changes E by +4πμ⟨s²⟩, so the round edge has the *least* area. A wobble in time changes nothing. The rule places the edge at a stationary point, not a maximum.

## 4. Matter with a trace

For a uniform source, −δA/4G at fixed V₄ is (8π²R⁴/15)(T₀₀ − T/6) ([script](referee-3-trace.py)). At fixed V₃ it's (8π²R⁴/15)T₀₀.

- **Tiny balls, first order: yes, it can be absorbed.** T/6 is a Lorentz scalar, like Jacobson's δX. 1505.04753 regards "the curvature scale of the MSS as a local state parameter that is effectively constant in a small diamond but may depend on the diamond". Choosing λ = Λ₀ − (4πG/5)T − (24πG/5)δX does the job.
- **Gravitons at fixed V₃: no.** Their leftover isn't a Lorentz scalar. So one rule, fixed V₄ with a local λ, covers both, and fixed V₃ doesn't. That's a real point in V₄'s favour.
- **But it costs something.** With V₃ no shift is needed if δX = 0. With V₄ even plain dust needs λ to follow T.
- **Finite balls: no.** ∫_D F T isn't a local number, and one constant per ball removes it only by definition.
- **Minimally coupled scalar.** Q₃ − K = −(π/R)∫_S φ², and Q₄ − K = −(2π/R²)∫_D φ². For a constant φ both are −4π²R²φ²/3, so **V₄ is no better**. Both let some states beat the vacuum. Absorbing it needs a λ that depends on the state and grows like φ²/R². 1601.00528 says of this repair that it "has the uncomfortable feature that λ̃ grows arbitrarily large as R→0".
- **Massive fields.** K isn't local, so Q = K isn't even a well-posed test. V₄ adds a term of order m²R⁴φ², smaller than the φ² problem above. Neither rule wins.

## 5. Does Einstein's equation still follow?

**Yes, by the same standard as Jacobson's derivation. PROVED given his assumptions.** I redid it. At fixed V₄,

    δA = −4πR⁴ (G₀₀/15 + R_s/90) = −4πR⁴ (R₀₀/15 + 2R_s/45).

Stationary entropy for every ball and direction, against a reference space of curvature λ, gives

    G_ab − (1/6)R_s g_ab + (5/3)λ g_ab = 8πG (T_ab − δX g_ab).

1. The trace-free part is R_ab − ¼R_s g_ab = 8πG(T_ab − ¼T g_ab), whatever λ and δX are.
2. Conservation of T_ab and the Bianchi identity then give R_s + 8πG T = 4Λ₀, a constant.
3. Together these are G_ab + Λ₀g_ab = 8πG T_ab. The trace equation just fixes λ, as in section 4.

For conformal matter λ = Λ₀. So the result is Einstein's equation with an undetermined constant, which is also what unimodular gravity gives. **Fixing V₄ isn't the cause:** 1505.04753 ends at "Einstein's equation with an undetermined cosmological constant Λ" too. What's lost is only the clean first-order statement for matter with a trace. As before, conservation of T_ab is an input. gaps.md covers conformal matter only, so this extends it.

## 6. What a sceptic would say

**Why volume was fixed in the first place.**

- 1505.04753: "the restriction to fixed volume arises from the fact that the diamond has a conformal Killing vector rather than a true Killing vector". That's a reason for *some* extra term, and section 2 shows V₄ supplies it.
- 1812.01596: "At fixed volume V and cosmological constant Λ this implies that the generalized entropy is stationary". It also restates the postulate "without the requirement to fix the volume", using a free energy. So its authors don't treat V₃ as sacred. In its first law the volume term is the gravitational Hamiltonian, tied to York time. V₄ has no such reading yet.
- 2212.10607 fixes V₃ to count states, and rejects a 4-volume: "this is not a physically valid way to implement the constraint that the ball has a particular 'size'", since the constraint should apply to a system "whose states are enumerated at one time".

**The strongest objections, and the best answers.**

1. *"A size should be measured at one time."* The quote is about Euclidean volume in a path integral. Here V₄ is Lorentzian, and the state on one slice fixes it. But it's a non-local quantity on that slice, and nobody has shown a state count with V₄ held fixed. **This objection stands.**
2. *"You chose V₄ because it works."* Partly true historically. But it has no free number, and it's what a cosmological constant couples to.
3. *"At first order it's the same as V₃."* True for vacuum and traceless matter. So no existing derivation is contradicted, and only second order can tell them apart.
4. *"It fails for ordinary matter and in D > 4."* True. This is the main limit on calling it a principle.

**2306.01837, section 3.3.** The passage, in full where it matters: the surface "could be fixed by demanding that it extremize the functional κA/8πG_N + 𝒱[ξ], where 𝒱[ξ] is a geometric functional whose first order variation agrees with (H_ξ^Σ)^(−1)". V₄ fits those words for gravitons that obey the linear constraints. But:

- Just before, the paper takes "A − kV, where V is the spatial volume", as its model. It never mentions V₄.
- It calls this "a proposal", and says "we do not treat this problem in detail".
- Away from solutions, V₃ and V₄ differ at first order, so V₄ fits only on shell.
- Section 3.2 says the quadratic part "must generate" h → £_ξh. K̂ generates the *conformal* flow of the wave, which isn't quite that. Nor does the V₃ operator, once the edge is tied to the wave. Nobody has worked out how the edge rule changes that line.

So "their proposal leaves room for V₄" is fair. "They allow V₄" is too strong. ARGUMENT.

## What I'd change

1. In the README and gaps.md, "the only one" becomes "the only state of the ball", and add "in four dimensions".
2. State the operator edge condition as an assumption.
3. Add the cosmological-constant reason, once someone else has refereed section 2.
4. Say "free light" or "free photons", not "light".
5. Soften the 2306.01837 line.
6. Give V₃ its due: it's still the better rule for ordinary matter.

**What would change my mind:** an error in the cross-focusing equation or in the use of Gauss-Bonnet in step 1, or in the relation between s and φ in step 4. Those three carry the proof.

## What this leaves open

- Is there a count of states, or a path integral, with the Lorentzian V₄ held fixed? That would answer the objection in 2212.10607.
- In D > 4, does any natural quantity work, given that gravitons there aren't conformal?
- Is there a regulated definition of the edge shift for electric waves?

I ran only five quick arXiv searches on V₄, unimodular gravity and diamonds, on 28 December 2026. They showed no earlier example, but that isn't a full search. 2008.04805 (unimodular gravity from the thermodynamics of spacetime) needs reading. I haven't opened it.

**Scripts:** [the cone proof](referee-3-cone.py), [caustics](referee-3-caustic.py), [trace and field equation](referee-3-trace.py). A few seconds each. Quotes are from the arXiv sources, opened 28 December 2026.
