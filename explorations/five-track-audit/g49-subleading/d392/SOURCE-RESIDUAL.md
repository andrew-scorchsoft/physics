# Moving one D(-1): does a closed-source residual survive on shell?

> **Added by the coordinating session, 1 January 2027.** I reran the script (20 checks pass) and compared this page with files its author hadn't opened.
> - **The "gap worth checking" in section 4 isn't an open gap for our thesis ledger.** The 2022 paper's (C.14) does list only two terms. But [BLIND-XMAP](BLIND-XMAP.md) and [D407 BOSON](../d407/BOSON.md) work out the position map directly with the polarisation *e* for the thesis vertex. They use its trace, 8 = 10 − 2. So c₂ is already counted in the 1/8 total.
> - **Too strong below: "It cannot change the part linear in N."** That holds for leftovers that touch one external particle. [CHALLENGE-D409](CHALLENGE-D409.md) points out that a leftover touching **two** could change it, by 10φ in the units of 128πa₁. [D411](../d411/README.md) has since argued that φ is zero, within its stated rules.
> - **The split 1/256 + 31/256 depends on the chart.** I haven't matched it row by row with the ledger.
> - **It agrees with [D409](../d409/ORBIT-ATLAS.md) and [D410](../d410/LSZ.md)** on the pole count and on the one-leg terms cancelling once closed fields are integrated. All three assume the same unproved step: that one background-independent chain exists for this theory. So they don't confirm one another on that step.

**Answer.** At first relative order, with N >= 4 generic on-shell particles, no closed-field residual survives (CONDITIONAL on step 1). It is proportional to p² on the leg it moves, and no diagram supplies the missing 1/p². It cannot change the part linear in N. But this argument does **not** calculate that part: a term r δτ(x) in the integrand passes every test here for any r.

No specialist has checked this. It is **independent but not blind**.

## What I had seen

The system showed me three user messages. The relevant one said "D409 (#231)" gives "first-order Gaussian partition seam corrections", that a connection "εµ=Cµ−s bµ has quantum-exact curvature", that the "dangerous diagonal LSZ pole appears excluded by Euler-power counting for N≥4, but the local one-leg source-density terms still need a physical cancellation check", and warned that D409 is not a proof. I treated all this as unverified. I read none of that work; a closing directory listing showed me file names here, which I did not open. I redid the pole count by listing diagrams, but knew the claimed answer. Sources: MSV 1907.10632v2 and Agmon et al. 2205.00609v1 only.

Criteria are in the script header, written before its first run but after the hand derivation.

## 1. The transformation

**Conventions.** Weight e^S. MSV (4.6) bracket, (5.2) master equation. Ψc = g_s ψc, Ψo = g_s^½ ψo. A surface with n closed and m open canonical legs scales as g_s^(2g−2+b+n+m/2). Translation mode: Ψo = δx^μ φ_μ, with φ_μ normalised to unit displacement, so the canonical mode is δx/g_s^½.

Let {…}_B be amplitudes over the chain interpolating between "move the boundary condition" and "insert φ_μ on MSV's sections", and B_μ = Σ {(Ψc)^N; φ_μ (Ψo)^M}_B /(N!M!). Then

    ∂_μ S_x = (S_x, F_μ) + ΔF_μ,   F_μ = +φ*_μ + B_μ
    δψ^r = ε^μ ∂_L F_μ/∂ψ*_r,      δ log(measure) = ε^μ ΔF_μ
    δΨc = σ g_s² ε^μ Σ G[(Ψc)^N; φ_μ (Ψo)^M]^c_B /(N!M!)
    δΨo = ε^μ φ_μ − σ g_s ε^μ Σ G[(Ψc)^N; φ_μ (Ψo)^M]^o_B /(N!M!)

The relative sign follows MSV (1.14); σ = ±1 is the chain's orientation.

- KNOWN gap: MSV (comment 9) say background independence is not proved for this theory. So B_μ is assumed to exist. **Everything physical below is CONDITIONAL on it.**
- PROVED (bracket algebra; exact check): this variation preserves the quantum master equation. Flipping ΔF breaks it.
- Trap: MSV (5.3) is for even S; applied to odd F it gets fermion signs wrong. Use Δ = Σ(−1)^ψ ∂_L∂_L.

Per unit displacement:

| Piece | Power |
|---|---|
| closed shift b_μ(q), no external | g_s⁰ |
| closed shift linear in a closed field | g_s |
| change of φ normalisation, no external (annulus) | g_s |
| change of φ, one external (disc) | g_s |
| open superdivergence, one external | g_s |
| closed divergence, one external | g_s² |

## 2. On shell

With S = −½ψKψ + Jψ and K = q², ∂_μJ = J'_μ − K b_μ, so b_μ = (J'_μ − ∂_μJ)/q². This is smooth, because the two discs agree on shell. For stubs e^(−βq²), e^(−β'q²) its on-shell value is −i(β'−β)q_μ j.

The leftover on leg p is p² b_μ(p): **g_s⁰ off shell, zero after amputation**.

**All first-order topologies (PROVED, by counting legs).** One-leg discs cost nothing, so order g_s allows exactly one of:

- a disc with two closed legs: two externals; one external and a line to another disc; no externals;
- an annulus with one closed leg;
- one three-leg sphere: two externals and a line to a disc; one external and lines to two discs; none;
- three holes, or a hole and a handle, with no legs;
- a torus with one leg. Its zero-momentum tadpole contains no external, and vanishes by supersymmetry (KNOWN).

Every remaining external sits on its own disc.

**Poles.** Amputation fails only if a propagator is forced to carry ±p₁. Its cut must then leave the other N−1 externals on a piece not touching the D(-1). That piece is a sphere with N legs, costing g_s^(N−2).

- The cheapest case uses two discs: b(p₁) on one, and a line to the sphere on the other. Relative order N−2.
- With b linear in the closed field on one disc, it is N−1.
- So N=3 is dangerous at first order, N=4 only at second. The script's enumeration agrees.

**Integrated momenta.** ∫d¹⁰q b(p,q)J(q)/q² is finite at p²=0, so p² times it vanishes.

## 3. Terms linear in one source

Write D = ∂_φ − ∂_x. λ is the sphere vertex, V the two-leg disc, 𝓑 the linear closed shift.

| Piece | D of it |
|---|---|
| annulus vertex | V·b + 𝓑ᵀJ − (open superdivergence) |
| disc(external, line)–disc | λbJ/K − V·b − 𝓑ᵀJ |
| sphere(external, line, line)–two discs | −λbJ/K |
| **closed sum** | **0** |

The model's b multiplies +φ, so it is minus section 2's b. Field changes that only rescale or move φ are omitted here; the script keeps them.

The closed terms are separately non-zero. In a stub model with constant λ, the sphere integral is i p_μ λj² × (−7.96×10⁻⁹) for β=1, β'=1.4 (NUMERICAL, two methods). They cancel exactly (PROVED in the model). What remains is the open-measure term, which cancels against ΔF. So action, closed shift and measure sum to zero.

**Could a remainder exist?** Suppose the unknown string calculation left ω g_s ∂_μδτ. Its name: *the SFT annulus with one on-shell δτ and one φ_μ, minus ip_μ times the annulus one-point function, plus the disc open superdivergence on the chain with one δτ and φ_μ, including the ghost zero modes*. Zero is ω=0. Any ω≠0 makes the total non-zero, yet since (S, φ*_μ) = A ∂_μδτ + …, where A is the disc one-point function, it is removed by F_μ → F_μ + (g_s ω/A)φ*_μ. That only rescales φ and gives an N-independent factor 1+10g_sω/A. So even then the linear-in-N part is untouched (CONDITIONAL).

## 4. The linear-in-N part

Agmon et al. (1.12) require A₁ = 1/8 in C₁ = N(N−1)A₀/2 + N A₁ + A₂ (KNOWN, from supersymmetry, not computed in string field theory). The residual adds zero. What supplies A₁:

- the two-dilaton disc, through Σ ℓ_i·p_j = −N: **1/256**;
- therefore **31/256** from the one-leg annulus, the spectator ghost term Y, the θ-integration term and the Jacobian trace. Any other total would clash with supersymmetry. One unit of C₁ is a relative correction 16/(πτ₂).

Only their sum is physical.

**A gap worth checking (CONJECTURE).** The Jacobian comes from *two-leg* discs, not one-leg terms. Agmon (C.14) allows only δ^μ_ν δτ and ∂^μ∂_νδτ. Lorentz symmetry also allows the dilaton polarisation e^μ_ν = (δ^μ_ν − ℓ^μp_ν − p^μℓ_ν)/√8, whose trace is 8/√8. With coefficient c₂, the Jacobian trace gains c₂e^μ_μ. I have not calculated c₂; it may vanish.

**Small N.** N=4 and 5 are not special for poles. The target has C₁(4)=C₁(5), which is exactly A₁ = −4A₀, so an extra rN would split them by r. At N=4 the margin is one order only.

## What the model checks, and lacks

`check_source_residual.py` passes 20 checks: graded algebra, diagram listing, integrals, and a model where translation, closed and anticommuting modes all vary. At N=4,5 the amplitude is frame-independent to 3×10⁻¹⁵. Wrong boson measure, wrong fermion measure and a frozen closed field shift it by 17%, 7% and 20%.

It lacks string vertices, picture-changing, the Ramond doubling, θ saturation, gauge ghosts and the spectator sector. Its frames are related by construction, so it tests the algebra, **not** the existence of B_μ.

## Verdict

- Closed residual at first order, N >= 4: **ZERO, CONDITIONAL**.
- A₁ itself: **UNDECIDED** here.
- "One-leg cancellation fixes A₁": **FALSE**.

**Left open.** Does B_μ exist for the D(-1), including Ramond fields and the ghost zero modes? What is c₂? At second order and N=4, does θ integration kill the b(p₁)–disc–sphere pole?
