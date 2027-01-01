# D390: do R², D²RF² and D⁴F⁴ sample one density? (hypothesis H2)

> **Refereed 1 January 2027: SOUND given S1–S4.** [REFEREE-DENSITY](REFEREE-DENSITY.md) wrote its own list of diagrams first and found nothing extra. It doesn't decide c_half, and no specialist has checked it. Four corrections:
> - **FALSE: "one number would matter: D′" (§4).** D′ changes when w is rescaled, so it means nothing alone. The full combination is c_half/m₂ = (t_χ/2 − D′ + ε₂)/3, where ε₂ is the error in a pair of dressed photons. This is I/3 of [REVIEW-CONTROLS](REVIEW-CONTROLS.md), using ε₂=2ε₁ from Bose symmetry.
> - **Step 1 skips a case.** The θ shift can depend on the light modes and legs. The Jacobian this gives is common to all three amplitudes through half order, so the conclusion stands.
> - **S2 can be replaced by a weaker axiom:** the quantum master equation with constant supersymmetry ghosts, and no surface terms. That axiom is argued, not proved.
> - **χμ̄μF has no singlet** and should not be in the list. This changes nothing.

1 January 2027. Claude Opus 5.6, task "density". No specialist and no second agent has checked this. Script: `check_common_density.py` (2 s).
Opened: SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) (2.10)–(2.28), (3.1)–(3.16); [CONTROLS-ROUTE](CONTROLS-ROUTE.md), [LEDGER](LEDGER.md), [D315](../d315/README.md) and its NEGATIVE, [D367 SOURCE](../d367/SOURCE.md) and BOUNDARY, [D313 RF2](../d313/RF2.md) and UNIFORM, [ONSHELL](../d367-onshell/ONSHELL.md) and its referee.

**Deciding rule, fixed before the diagram list was run.** H2 holds if every half-order diagram with external legs is the same vertex in all three amplitudes, at zero momentum, with no massless pole. It fails if any diagram sits in D⁴F⁴ alone, or has a pole or a momentum-dependent finite part at the target degree. That diagram's value is then m₂e₂.

## Verdict

**H2 is PROVED through relative order y^(-1/2), given S1–S4 below.** No diagram gives the four-photon amplitude its own e₂. H2 is no longer separate from H1: H1 plus the broken supersymmetry of the instanton gives it.

This does not by itself give c_half=0. H1 and four of the five controls are still needed.

## 1. What is assumed

- **S1.** The charge-one amplitude is the integral over the retained modes of e^(−S_eff) times connected vertices with external legs. All come from one set of string vertices, auxiliary field and gauge volume included.
- **S2.** The reduced integral is covariant under rotations SO(4)×SO(6), D3 translations P, and the eight D3 supercharges Q⁺ that shift θ. Covariance is needed only *after* the other light modes are integrated.
- **S3.** External legs are on shell, and Q⁺ acts on them linearly: q=Σλ_i η_i, plus the bulk term.
- **S4 (this is H1).** With the light strips kept, each vertex is finite and polynomial in the light modes. The expansion may be integrated term by term.

S2 is the substantial one. §4 says how much depends on it.

## 2. Proof

**Step 1: only θ=0 and bottom legs matter.** Let I(x,θ;η) be the integrand after all other modes are integrated. S2 and S3 give

    I(x,θ;η) = e^(iP·x+θ·q) I(0,0;η),   so   A = δ⁴(P) δ⁸(q) I(0,0;η).                 (1)

The ++−− photon amplitude has η-degree 8, and δ⁸(q) uses all of it. So only I(0,0;0) enters, with all four photons dotted. Likewise:

| Amplitude | Legs at θ=0 | Degree |
|---|---|---|
| R² | two bottom scalars | 4 |
| D²RF² | one bottom scalar, two dotted photons | 6 |
| D⁴F⁴ | four dotted photons | 8 |

The bottom scalar is the mix of dilaton and axion that couples to e^{2πiτ}. At (0,0) one evaluates S_eff and the legs on the slice x=θ=0. Any θ-dependence of S_eff in another chart, even D315's dangerous θ⁸w̄w at relative y^(+1/2), drops out. What is left is a Jacobian of the slice with no external legs, common to all three.

**Step 2: powers step by ½.** A surface scales as P=X−j/2−d/4, with d=n_w+n_χ+(3/2)(n_μ+n_λ)+2n_ξ. At θ=0 and zero transverse momentum, invariance requires

- n_w+n_μ, n_w+n_λ and n_μ+n_λ=2m even;
- n_μ−n_λ+2n_χ a multiple of 4 (centre of SU(4)), so m+n_λ+n_χ is even.

Then d=n_w+n_χ+3m is even. **There are no quarter orders**, in S_eff or with legs. So half order means exactly one corrected vertex. (With 2 or 6 θ, d can be odd. That is why other charts look messier.)

**Step 3: cost of joining.** Put a closed legs and b photons on one connected surface, in place of separate discs. The cost is

    a+(b−1)/2 if b>0,   a−1 if b=0.                                                    (2)

Only a pair of photons costs ½. Scalar–scalar, scalar–photon and three-photon surfaces cost at least 1. Sewing by a D3 or bulk line keeps P, so this includes every pair of discs joined by massless exchange.

**Step 4: the complete list at half order.**

| Vertex | R² | D²RF² | D⁴F⁴ |
|---|---|---|---|
| S_eff: sextic discs, one-pair or χ² annuli, measure | common | common | common |
| bottom scalar on W², χ² or ξ¹ | 2 legs | 1 leg | – |
| one photon on W⁴, W²χ², Wμλ, χμ̄μ, W²ξ¹ | – | 2 legs | 4 legs |
| photon pair on W² | – | 1 pair | 6 pairs |
| annulus with one photon and no light legs | – | 0 | 0 |

The last row is a lone triplet and has nothing to contract with. Gauge volume with a leg attached costs 1. The script finds the same list by going through all partitions and leg contents.

**Step 5: no momentum dependence at the target degree.**

- *One dotted photon.* Rotations of undotted spinors move any λ to any other, so the vertex cannot depend on λ. Little-group weight then fixes it to be exactly linear in F. This is exact in α′.
- *Photon pair.* It depends on s_ij only. Its closed form is ψ((1+s)/2)−ψ(½) plus a stub constant (RF2 §3, LEDGER §5). There is no massless pole, because a three-photon abelian vertex vanishes. The triplet part cancels by Bose symmetry. The s-dependence belongs to D⁶F⁴.
- *Bottom scalar.* On W² it is w̄w·QH(Q)/(8π), with c=0. On χ² at zero momentum it vanishes by translation.

**Conclusion.** Through half order all three amplitudes are Taylor coefficients of one function,

    𝓩(σ,F) = ∫dm ρ(m) exp[−S_eff + σ(1+c g_B w̄w+…) + F·V₁(m) + ½FF·V₂(m)],           (3)

in units where the bare scalar disc is 1. R² is σ², D²RF² is σF², and D⁴F⁴ is F⁴. So e₀=2c, e₁=c, e₂=0. ∎

**Check.** I summed the D⁴F⁴ diagrams at generic conserved null momenta for six insertion types (r, r³, 1/r, two single-photon types, the pair). Each is the symmetric tensor times the coefficient y₂ from (3). The same holds for n=0 and 1. This checks the combinatorics, not the string vertices.

## 3. The four questions

**a) Photon leg factor.** There is no separate one. V₁ and V₂ are the same functions in D²RF² and D⁴F⁴. Two photons use V₁ twice and V₂ once; four use them four and six times. The stub constant in V₂ is not zero in general, but it is shared.

**b) θ-saturation.** It uses only (1). Nothing in S_eff can correct it at any order, given S2.

**c) Massless subtraction.** There is nothing to subtract at leading or half order. Every diagram with a massless line between external blocks costs at least one full power of g_B. Massless lines inside S_eff or a single vertex carry a free loop momentum and are common. At relative order g_B this stops being true: D⁴F⁴ then gets a D3–D(−1) annulus with two photons, and discs joined by a photon.

**d) Generic momenta.** The displacement scale x²~α′√g_B is the Planck length squared, so exp(ik·x) is order one at fixed Einstein momentum. It always raises the degree. From SWY's density,

    ⟨e^{ik·x}⟩ = 1 − (√π/4)[m_n/(n+1)] α′k_⊥²√g_B + …,   m_n=Γ(n+2)/Γ(n+3/2).          (4)

For R² the coefficient is ½. This belongs to D²R², not R². The first logarithm is k_⊥^(6+4n) log k_⊥, far above the target. String-scale separations enter at relative y^(−3/2), y^(−5/2), y^(−7/2) for n=0,1,2 (power count).

## 4. How much rests on S2

**Why I expect it at disc level (ARGUED).** SWY pull the θ contour off the D(−1) edge and onto the photon. With more mixed legs the contour also ends on w or μ. The supercurrent carries an undotted index, and the lightest mixed state with one has weight ½. So the current meets w or μ as z^(−1/2), which is integrable and leaves nothing. Translation of D3 states is then the only effect. SWY warn below (2.12) that the θ boundary condition is not well defined when off-shell legs are present. At this order those arise only through ξ¹ and picture-changing walls, in W⁴F, W²χ²F, Wμλ F and χμ̄μF. The photon pair on W² has neither.

Surface terms of Q⁺ fall as R^(−4−4n) at large χ, by power count.

**If it fails anyway.** Suppose dressing a top photon adds C′r+D′/r per leg, and the top scalar gets t_r r+t_χ χ². The integrated supersymmetry Ward identity still equates the two readings of D²RF². Then

    c_half/m₂ = (t_χ/2 − D′)/3,  with c=0 and the controls in place.                    (5)

C′ cancels. So does any constant leg factor. The pure D(−1) disc has all 16 shifts exact, so t_χ=0. **One number would matter: D′**, the 1/r moment of a wrong θ⁴ dressing of W²χ²F, WμλF and χμ̄μF. I found no reason for it to be non-zero.

## 5. Attempts to break it

1. *Quarter-order cross terms*, such as F μ̄μθθ with a leg of odd d. They exist at θ≠0. Step 1 removes them.
2. *A pole lowering the degree of a smaller diagram.* This changes the degree, never P.
3. *Bulk line from a two-photon D3 disc to a bare D(−1) disc.* Its transverse integral is cut off at the string scale, so momentum degree alone does not remove it. Power counting does: it costs one power of g_B. This repairs the gap in SOURCE §3, which argued by degree only.
4. *D3-only discs beside the instanton.* They conserve momentum separately, or leave θ unsaturated.
5. *Flat functions of √g_B w̄w.* Not touched here. That is H1.

## What this rules out

- e₂≠0 as an independent escape, given S1–S4.
- A half-order finite leftover from massless subtraction.
- A half-order clash between exp(ik·x) and the local terms.

**Strongest objection.** S2 for the integrated string field theory at half order is assumed. Nobody has done the contour argument with ξ¹ and a picture-changing wall together. S4 is also assumed, and it is the larger gap for c_half.

**Best next calculation.** D′ in (5): dress the W²χ²F disc with four θ and compare with SWY's leading ratio (3.8)/(3.7). It is the simplest of these discs and tests S2 where a failure could reach c_half.

**Leaves open.** Does broken supersymmetry act by pure leg rotation on the one-photon discs once the auxiliary D(−1) field is exchanged? At relative order g_B, where joined discs appear, is there still a useful common density?
