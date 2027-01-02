# Two microscopic tests of "no √g_B term" at charge one

2 January 2027. Claude. No specialist or second agent has checked this. Script: `python -B check_micro_holomorphy.py` (3 s).

> **Corrected the same day. The proof of Test 1 below is FALSE as written; its conclusion survives as CONDITIONAL.** The [referee](REFEREE-MICRO.md) found that the sector table is incomplete. Since {Q⁺,Q⁻}=P⊥, one flux can put two θ on the bulk leg at no cost in y. A missing sector, where both hard photons become scalars and the bulk leg takes four θ, has exactly the y^{-3/2} that c_half needs. Its coefficient is the α′k₁·k₂ term of the disc ⟨φφw̄w⟩. That disc is an exact constant:
>
>     ∫₀¹dr (1 − x(1+r)/(2√r))·(1−r)^{-2} z^x = −¼∫₀¹d(z^{x−1}+z^{x+1}) = −½  for every x=2α′k₁·k₂,  z=(1−√r)/(1+√r).
>
> So the term is zero and c_half=0 again. The lead author rederived this integral separately. The statement "no cancellation or unknown vertex coefficient enters" is withdrawn: one computed disc does enter. The (4,4,0) zero also needs the referee's pole argument. The order-g_B list below is incomplete too. The original text is kept unchanged.

**Starting note.** Builds on [UNIQUENESS](UNIQUENESS.md) (one supervertex each for V⁺ and V⁻), [MICRO-CURVATURE](MICRO-CURVATURE.md) (the |f| number) and [D367 BOUNDARY](../d367/BOUNDARY.md). Opened: SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) §§2–3; Green–Gutperle [hep-th/0002011](https://arxiv.org/abs/hep-th/0002011) §§3, 5, 7. No prior-art search; no priority claimed.

## Verdicts

- **Test 1, D⁴F⁴: a √g_B term is EXCLUDED, CONDITIONAL on P1–P4 below.** The amplitude it needs has a component whose largest possible size is one half-power too small. No cancellation or unknown vertex coefficient enters. It uses neither S-duality nor UNIQUENESS's H3.
- **Test 1, R²: NOT excluded this way.**
- **Test 2: no |f| term, CONDITIONAL.** The continuum surface term vanishes, given a supersymmetric dissolved state.
- **Order g_B is open.** Two contributions survive, not yet summed.

## Test 1

### The relation

Let h=e^{2πiτ}(1+c_half y^{-1/2}+c₁/y+…) be the D⁴F⁴ coefficient, with y=1/g_B. The τ̄φ⁴ amplitude at degree 8 is C·V⁺ with C=∂h/∂τ̄, so

    C = −(i/4) c_half y^{-3/2} e^{2πiτ} + O(y^{-2}).                    (1)

Counting zero modes in τ̄φ⁴ itself decides nothing, because a soft τ̄ just differentiates the measure. But V⁺ belongs to one supervertex, δ⁸(Q̄). Another of its components is much cleaner:

    A(τ; F₊F₊F₊F₊) = C · (k∥²)² · S,
    S = ⟨12⟩²⟨34⟩²+⟨13⟩²⟨24⟩²+⟨14⟩²⟨23⟩².                            (2)

Here τ is the field that couples to the D(−1) with *no* fermion modes, and F₊ is the photon that wants four θ.

### Choosing the kinematics

Take photons 3 and 4 to zero momentum with the same spinor η. They become a constant **null** undotted flux F^{αβ}=η^αη^β. Then S=2⟨1η⟩²⟨2η⟩² is not zero, but ⟨ηη⟩=0.

The fluxed D3 preserves Q'=Q⁺+FQ⁻ (undotted). The D(−1) is annihilated by Q⁻. So e^{θQ⁺} can be moved onto the external legs:

- Q⁺ lowers the two hard photons by n₁ and n₂ steps (F₊→ψ→φ→Λ̃→F₋). It kills τ.
- FQ⁻ raises the bulk leg m times, and m≤2 at order F².
- The eight θ require n₁+n₂+m=8. When FQ⁻ acts on a hard leg it gives η^βη_β=0.

### Every sector

Powers of y are relative to the bare light integral (y^{-2}) times the bare τ disc. SWY (2.26) gives w~y^{1/4}, χ~y^{-1/4}, λ~y^{-3/8}, μ~y^{1/8}. A disc with one w̄w pair and an F₋ gives y^{1/2}. A bulk leg on a mixed disc costs y^{-1/2}, or y^{-3/4} if it must also carry an SU(4) index.

| (n₁,n₂,m) | Content | Largest size |
|---|---|---|
| (4,4,0) | F₋F₋, two W | would be y^{+1}, but fixed by spinor weights to ⟨12⟩⁴[12]²⟨ηη⟩² = **0** |
| (4,3,1) | F₋Λ̃, bulk dilatino | three free η and one momentum: **0** |
| (3,3,2) | Λ̃Λ̃, bulk three-form | y⁰ |
| (4,2,2) | F₋φ, bulk three-form | y⁰: F₋·W gives ½, and its partner W costs −½ on the bulk disc |

Extra boundaries, handles, pairs, λ or χ only lower the size.

So A≤O(y^{-2}), while (1) needs y^{-3/2}. Hence

> **Theorem (conditional).** Under P1–P4, ∂h/∂τ̄=O(y^{-2})e^{2πiτ}. So **c_half=0**. It also forbids a leading log y in h; SWY find none.

- **P1** The integrated charge-one amplitude obeys the 16 linear supersymmetries, and a soft scalar is a τ or τ̄ derivative.
- **P2** Q' and the θ dressing act without boundary terms on this amplitude.
- **P3** In the scaled light variables, the vertices and the joint w–w̄ region leave finite integrals. The powers above are then upper bounds.
- **P4** The D3 in constant null flux is an ordinary background: F enters in non-negative powers, with no compensating power of y.

**Status.** The θ algebra is checked. The table is a hand enumeration. The script recomputes its powers, but doesn't prove the list complete.

**What this improves.** Earlier routes needed coefficients to cancel; this needs only a size bound. MICRO-CURVATURE's loophole, a density factor 1+√g φ(√a r), changes finite numbers but not the powers, so it doesn't evade the bound. D390's leg errors multiply the (4,4,0) sector, which is zero here.

**First unsupported step: P2 with P3.** A logarithm in the joint region would not break the bound. A divergence of order √y would, and so would a supersymmetry boundary term of relative order y^{1/2}.

### R²

The matching component of the curvature supervertex has τ and two τ̄ legs. With four θ on each τ̄, they become two soft gravitons, and each can sit on its own w̄w disc. That allows y^{-1}, which is *larger* than the y^{-3/2} needed. With all eight θ on one τ̄ it is ∂_τ²∂_τ̄ of the bare measure, which is circular. **R² therefore still needs Test 2, or the [D425 transfer](../d425/TRANSFER.md).**

### Order g_B: an open tension

UNIQUENESS says C=0 exactly. At y^{-2} the sectors (3,3,2) and (4,2,2) both survive, and both have the allowed form (k²)²⟨1η⟩²⟨2η⟩². In (3,3,2) the two Λ̃ shift λ on the bare D(−1) disc. Its θ integral is not zero (−12 in the script's units). In (4,2,2) the bulk two-form enters through F−B, multiplied by ⟨W²⟩. Exact holomorphy requires them to cancel. Both are fixed by the leading light integral. I have not fixed their relative normalisation. If they fail to cancel, c₁≠0 and UNIQUENESS's H3 is wrong.

## Test 2

**Field-theory limit (large flux).** In the noncommutative U(1) instanton the adjoint operators are Δ₋=−D² on dotted spinors and Δ₊ on undotted ones. In N=4 the determinants combine as Δ₊^{−1+1} times (−D²)^{−3+1+2}, which is 1, apart from zero modes. Only unequal continuum densities of Δ₊ and Δ₋ could spoil this.

**The tail.** With Fock level N, the instanton is Y_a=c_a√u_N, u_N=1−2/[N(N+1)]. The script checks that it solves the equations, has charge 1, and has F−F_const→4/N²~r⁻⁴. So the potential falls as r⁻³.

**The continuum (ARGUED).**
- At non-zero energy a preserved supercharge maps each boson wave to a fermion wave. The relative phase is fixed by the supercharge at infinity. With a tail r⁻³ that is the fluxed D3's own supercharge. So the density difference is zero, as for the D3 alone.
- The script shows this for a radial pair: a superpotential that vanishes at infinity leaves the phase difference at π/2. One that doesn't, as for a monopole, changes it.
- What can remain sits at threshold. It is the gap between ∫ch₂ and the number of zero modes. It is a pure number, so it **can't be proportional to |f|**. With charge 1 and eight θ it is zero.

**Small flux.** The instanton has size² ~α′|f|, smaller than the string, so the noncommutative field theory doesn't apply. The light system replaces it. The fields χ, w and λ, μ form one massive vector multiplet with m²∝|f|: bosons give m^{−10+2}, fermions m^{+8}, total 1. Corrections to m² drop out while eight supercharges keep the masses equal. Massive string levels pair likewise. The continuum argument uses only the tail and the supercharge, so it carries over.

**Result.** The annulus adds no |f|. With the even tree norm (1+f²)⁴ of MICRO-CURVATURE, k₁=0.

**First unsupported step.** That the string-size dissolved state is an exact supersymmetric open-string background whose fluctuation operator has this pairing and tail. I did not compute the mixed annulus with w, w̄ and its tree partners. Summing over all string levels is also assumed harmless. So A2 is better argued, not proved.

## What the two tests say together

Test 1 never expands about the dissolved state, and Test 2 never uses V⁺. Test 1 alone gives c_half=0. Test 2 gives k₁=0, which needs L=k₃=0 as well. Both share the assumption that supersymmetry acts on the string measure without boundary terms. Nothing here is observable.

**What this rules out.** If supersymmetry holds, no finite vertex coefficient, whatever its value, gives a √g_B term in D⁴F⁴.

## Leaves open

- **Smallest useful calculation:** the sum of (3,3,2) and (4,2,2) at order g_B. It needs only SWY's leading integral and the F−B coupling, and it could refute exact holomorphy.
- Does any component of the curvature supervertex have an equally strong size bound?
