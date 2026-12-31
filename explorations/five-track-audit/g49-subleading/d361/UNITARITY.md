# D361: Fourier-resolved unitarity at the first instanton action

**Decision.** Full positive absorption does not make the first-instanton Fourier coefficient positive and does not force its relative half-order to vanish. It is an interference with the ordinary amplitude. There is a sharp conditional Gram inequality and a stronger projected inequality when the charge-neutral instanton/anti-instanton contribution is independently controlled. Protected *low-energy* channels do eliminate certain cuts at precisely the target derivative order, but not the finite local matching constant. Nothing below computes that constant or supplies a full nonlinear string completion. All checks are AI, not specialist review.

## 1. Exact optical theorem and charge/action separation

Use `S=1+iT` and a regulated diagonal forward matrix element in a fixed normalized initial two-photon state (or positive mixture of states). Include every physical final state in the cut Hilbert space, with its positive phase-space weight. With antilinear first slot, write the vector of transition amplitudes `a(θ)` in that space and set `ρ(θ)=2 Im T_ii(θ)=||a(θ)||²`. Here `θ=2π Re τ`, `y=Im τ=1/g_B`, `r=exp(-2πy)`. Assume common normalization and a Hilbert-space expansion at fixed energy and coupling with enough integrability to expand the cut. The labels in the Fourier series are instanton charges, **not** mutually exclusive final-state superselection sectors. Exact Fourier coefficients obey

`a(θ)=Σ_k a_k e^{ikθ}`, `ρ_n=Σ_k <a_k,a_{k+n}>`, `ρ_{-n}=ρ_n*`.

In particular `ρ_0=Σ||a_k||²`; the Toeplitz matrix `(ρ_{i-j})` is PSD by integration of `ρ(θ)|Σ c_j e^{ijθ}|²`. Thus `|ρ_n|≤ρ_0`, not `ρ_n≥0`. This statement concerns the full zero Fourier mode, not its expansion coefficient at a particular action.

Under a dilute transseries of minimal actions `|k|`, expand

```
a_0 = P + r² N + O(r⁴)
a_+1 = r B_+ + O(r³)
a_-1 = r B_- + O(r³)
a_±2 = r² C_± + O(r⁴).
```

Each coefficient can depend algebraically/logarithmically on `g_B`, including overall known powers of `g_B`; `N` is the connected and disconnected, correctly normalized neutral I–antiI correction as a transition amplitude (not a positive norm). Other sectors of the same action must be included if present; nothing requires the stated transseries to converge. At first and second action,

```
ρ_1 = r H + O(r³),   H=<P,B_+>+<B_-,P>
ρ_0 = p+r² D+O(r⁴), p=||P||²,
D = ||B_+||²+||B_-||²+2 Re<P,N>
ρ_2 = r²(<P,C_+>+<B_-,B_+>+<C_-,P>)+O(r⁴).
```

All phases and factors of two follow by equating Fourier powers, including the conjugation on the negative charge leg. One does not apply single-instanton probability positivity to the coefficient `H`. This agrees with the world-sheet cutting rule in [Sen, arXiv:2012.00041, §2, §4.5](https://arxiv.org/pdf/2012.00041): at one action the complete set of attachments to the single D-instanton must be placed wholly on one side of a cut; cutting its own open strings would treat non-asymptotic modes as states and produce the wrong exponential weight. The paper proves cutting within the real effective-action setting for the closed-string theory, not the complete D(-1)/D3 open-string calculation here. Its §§5.6 and 8.2 also explain why a physical choice of contour is material to the reality of the I–antiI sector. Ordinary D3 open strings, unlike D(-1) strings, are asymptotic states and belong in the physical cut Hilbert space. Extension to the D3 requires proper gauge fixing/unitarity of the real brane/bulk effective theory, not just invoking Sen's theorem.

For a CP-invariant initial state (or CP-averaged density matrix), CP relates the two single-charge vectors by its unitary map on final states and leaves the ordinary vector invariant. One may incorporate this map into the cut basis; `ρ(−θ)=ρ(θ)` and `H=2 Re<P,B_+>` (equivalently work with doubled real Hilbert space below). It need not be positive. For a helicity amplitude which is *not* a diagonal forward element one instead has off-diagonal matrix Gram data; a scalar positivity claim would be invalid.

## 2. Sharp bounds, and what would actually fix half order

By Cauchy and the triangle inequality,

`|H|² ≤ p (||B_+||+||B_-||)² ≤ 2p U`, `U=||B_+||²+||B_-||²`.

Both bounds are attained for CP-invariant real vectors proportional to `P` with equal norms. If `p=0`, `P=0` and `H=0` exactly at that energy/phase-space support, not just half order. If a channel starts only with a one-instanton amplitude, its positive probability starts at second action. If an independent norm bound `||N||≤n` is available, then `U=D−2Re<P,N>≤D+2√p n`, so

`|H|² ≤ 2p(D+2√p n)`.

The unknown neutral interference is essential: `D` alone cannot bound `U`. Set `N` parallel to `P` to adjust any `D` while preserving arbitrary `U` for nonzero `p`. Formally this is sharp for the specified norm budget. Existence of such vectors is not existence of a D3 amplitude. For any nonnegative spectral weight `w(s)` with finite moments, the same inequalities hold for `∫wρ` by moving to the direct-integral Hilbert space; sign-changing weights or signed subtracted spectral pieces do not support this argument. The CP constraint and known full perturbative norm give at most a norm bound, not the phase or an equality.

For a sharper half-order test, let `h=√g_B`. Strip matched algebraic prefactors and suppose the remaining ordinary vector has no half term, `P=P₀+O(h²)`, with a common coupling-independent cut metric (absorb its square root into the vectors). Different perturbative half terms in canonical normalization would add an extra known or unknown interference; they cannot be dropped. In the CP-even real Hilbert space write `v=(P₀,P₀)`, `B=(B_{+,0},B_{-,0})`, `C=(B_{+,1/2},B_{-,1/2})`. Set

```
H₀=v·B, H½=v·C, D₀=B·B>0,
d=2B·C (the first h coefficient of U), E=C·C,
||v||²=2p₀.
```

Decompose `v` and `C` parallel and perpendicular to `B`. Exact sharp inequality:

`|H½ − H₀ d/(2D₀)|² ≤ (2p₀−H₀²/D₀)(E−d²/(4D₀))`.

Equality occurs for aligned perpendicular parts (or zero perpendicular part). For `D₀=0`, use the original bound on `C`: `|H½|²≤2p₀ E`. Hence if the leading first-charge cut **saturates** `H₀²=2p₀ D₀` and independently `d=0`, then `H½=0`. Otherwise even fixing `U` through linear order in h only controls `B·C`, leaving `C` in unmeasured perpendicular directions; e.g. `P₀=(1,0)`, `B_{+,0}=(0,1)`, `B_{+,1/2}=(κ,0)`, negative sector equal, gives `d=0`, `H½=2κ`. Neither D3 saturation nor the neutral control nor `E` has been proved. Known SWY leading local elastic amplitude is **not** the required full vector of on-shell transitions. Conditions involve the absorptive density, not yet the finite contact coefficient.

## 3. Exact counterexample with a genuinely unitary S matrix

A scalar partial wave, no claim of a full crossing-symmetric physical string theory: take real `K`, `S=(1+iK)/(1−iK)`, `T=2K/(1−iK)`. Then `S†S=1` and `ρ=|T|²=2 Im T=4K²/(1+K²)` exactly. Choose

`K=1/2 + r A cosθ − r² A²/10`, `A=1+κ h`.

With `f(K)=4K²/(1+K²)`, `f(1/2)=4/5`, `f'(1/2)=64/25`, `f''(1/2)=128/125`. Hence `ρ_1=(32/25) r(1+κ h)+O(r³)` and `ρ_0=4/5+O(r⁴)`. The ordinary amplitude and full leading one-instanton transition amplitude are independent of κ; the relative half term in the first-action absorptive density has either sign and arbitrary finite coefficient. Even the order r² neutral absorption stays fixed through *all* h powers. More strongly, for any `0<R(θ)<4` define `K=√(R/(4−R))` so that `ρ=R` **exactly**. Taking `R=4/5+(64/25) r(1+κh)cosθ` fixes the entire neutral absorption mode to all orders and retains arbitrary κ as `r→0`. This does not fix the complex neutral transition amplitude itself. It disproves the inference from unitarity plus fixed neutral absorption, not a stronger assumed knowledge of all amplitudes at all energies and charges.

## 4. Even a crossing-symmetric positive spectral model has free local half order

At the level of analytic pole data, choose two positive residues with masses-squared `(m₁²,m₂²)=(1,2)`, weights `w=(3,3)+2r(1+κh)(1,−2)cosθ`, and construct a crossing-symmetric reduced generating amplitude

`M(s,t,u)=K_photon Σ_i w_i[(m_i²−s−i0)⁻¹+(m_i²−t−i0)⁻¹+(m_i²−u−i0)⁻¹]`, `s+t+u=0`.

Here `K_photon` denotes a four-field-strength polarization polynomial, choose a diagonal forward polarization with positive real normalization `K_photon(s,0,−s)∝s²`. This is a crossing-symmetric reduced pole model, not an exact all-energy S matrix or full polarization/dual-supermultiplet construction; delta spectral lines have nonnegative signs, and can be viewed as leading weak-coupling exchanges of real vertices. For all θ the weights are positive when `|r(1+κh)|<3/4`. Its `F⁴` (constant reduced) term `3Σw_i/m_i²=27/2` is independent of θ, r and h, and its `D²F⁴` term vanishes by `s+t+u=0`. The `D⁴F⁴` coefficient `Σw_i/m_i⁶` has first Fourier mode `3r(1+κh)/4`, full ordinary residue coefficient `27/8` and no neutral correction. Thus no low-order spectral positivity/moment/rule for the protected coefficients alone fixes this half correction. Arbitrary sign is consistent with exact crossing at the level of this analytic scalar reduced amplitude.

This example also shows what remains of an arc-free dispersion relation: knowing the complete signed high-energy first-instanton absorption could fix an analytic moment; merely knowing the positive total density, a few moments and its leading instanton asymptotics cannot. In particular, for an even diagonal forward amplitude whose small-energy analytic term is `a₄ s⁴`, under a mass gap or common IR subtraction, sufficient falloff of the upper arc of `M(z)/z⁵` and convergence, one obtains `a₄=(2/π)∫ ds Im M(s+i0)/s⁵`, plus any explicitly extracted poles. Without falloff there is an arc/subtraction term. The identical relation for each Fourier component requires uniform convergence allowing charge projection under the integral. A local shift is invisible to the discontinuity and may enter the arc. No such full uniform, physical first-charge dispersion estimate has been proved by the G49 work. Positive full spectral measures are compatible with either sign in the Fourier moment even if the arc can be excluded.

## 5. Application to D3 threshold power counting and massless bulk cuts

The target is a finite local eight-derivative coupling on the isolated D3, normalized relative to SWY [2602.21281v1, (3.16)](https://arxiv.org/html/2602.21281v1), not a raw forward total cross section. Their intro and §5 explicitly separate protected `F⁴` from unprotected `D⁴F⁴`. [Green–Gutperle, hep-th/0002011, §2.2](https://arxiv.org/pdf/hep-th/0002011), after (2.22), identify the logarithmic one-loop worldvolume threshold from two `F⁴` vertices. [Lin, Shao, Wang, Yin, 1503.02077, (2.48), (2.49), §2.4–2.5 and §3.1](https://arxiv.org/pdf/1503.02077) give the leading two-brane/one-bulk supervertex with normalization related to the brane displacement soft theorem; they describe integration over unconstrained transverse momentum and the local/nonanalytic Wilsonian split.

Let a common momentum scale be `p`, all Mandelstam invariants `O(p²)`. The cut of two physical massless brane particles in four dimensions has dimensionless phase space. Two leading brane four-point amplitudes of order `p⁴` give the `p⁸` cut; if `F⁴` is protected, neither side has a one-instanton correction at that order. One `p⁸ D⁴F⁴` insertion interferes with the ordinary `p⁴ F⁴` amplitude only at order `p¹²`, not `p⁸` (the full supermultiplet is included by the protected `F⁴` supervertex). Thus the local target may first be constrained by a higher-derivative charge-one cut, not by its target-order ordinary two-particle threshold.

A *single* massless bulk graviton/supergraviton emitted by two brane photons is a physical on-shell cut: parallel momentum fixed, transverse momentum integrated. For a free bulk propagator set `Q²>0` spacelike parallel Euclidean virtuality. With a transverse rotational cutoff Λ,

`I(Q²)=∫_{|q|<Λ} d⁶q/(2π)^6 /(q²+Q²)`
`=[Λ⁴/2 − Q² Λ² + Q⁴ log((Λ²+Q²)/Q²)]/(128π³)`.

The transverse mass-shell measure without the conventional extra `2π` is `∫d⁶q/(2π)^6 δ(q²−s)=s²/(128π³)` for `0<s<Λ²`. Hence `Im I(−s−i0)=s²/(128π²)`. Each minimal two-photon/bulk vertex is `O(p²)` (gravitational stress tensor / canonical IIB kinetic couplings), so this massless bulk cut is `O(p⁸)`. The protected leading brane/bulk vertex fixes both factors, assuming the canonical soft theorem, the BPS tension and full supersymmetry normalization hold in the physical mixed background. Higher derivative `RF²` supervertices cannot lower the momentum order. With no instanton correction to the leading mixed vertex, the charge-one part of this cut vanishes at `p⁸`. The radial integral shows the finite analytic `Q⁴` subtraction coefficient remains free regardless; multiply by the two `p²` sources to get precisely a `p⁸` local ambiguity.

Unlike a compactification with a four-dimensional massless graviton zero mode, bulk gravity on a noncompact D3 does not yield an isolated `1/t` propagator between brane sources; even the tree bulk exchange includes the six-dimensional continuous integral with nonanalytic `t² log(−t)`. Thus standard four-dimensional positivity caveats about spin-two poles must not be applied here without regard to this geometry. In compactified gravity or a regulator that creates a graviton pole, [Alberte et al., 2007.12667](https://arxiv.org/pdf/2007.12667) and [Tokuda–Aoki–Hirano, 2007.15009](https://arxiv.org/pdf/2007.15009) show explicitly why the forward limit and UV arc cannot just be discarded. In the isolated case, a massless cut still reaches zero and there are forward/IR regularity and subtraction questions. General cut phase dimension for `n` free on-shell bulk and `m` brane massless particles modulo the parallel momentum delta is `8n+2m−4`. This helps power counting but says nothing by itself about amplitudes with soft poles or singular coincident regions. No all-multiplicity, uniform nonperturbative IR proof is claimed here. The two calculated leading cut classes are actual useful *restricted* tests, not the entire D3 cut inventory.

## 6. Comparison with existing repository work (read after blind derivation)

- **R755/D295**, `../SYMMETRY.md`: the modular completion `H_r` preserves every leading fixed-charge coefficient and all perturbative terms; it explicitly shifts the half coefficient for exponent `r=1/2`. Our optical theorem does not rule it out. The smooth modular-real ambiguity can even be embedded into a **toy** positive spectral pole model: `H_{1/2}` is bounded on the modular fundamental domain (compact away from the cusp, decays at the cusp by the prior Fourier estimate). Add residues `ε H_{1/2}(1,−2)` to a baseline with a strictly positive modulus-uniform margin. That preserves the same lower moment and every leading mode, while maintaining positive weights for small ε. This does not prove that the D3 amplitude has such a margin, spectral decomposition, or nonlinear completion; even the fixed toy masses may not be duality covariant in the real physical spectrum. It demonstrates why positivity alone is not an additional protection theorem. It does not prove H_r is realized in string theory.
- **G50**, `papers/gravity/gravity-50/`: the angular moment theorem explicitly retains the outer semicircle and obtains sharp statements from *a positive* absorptive measure and diagonal partial-wave inequalities. Its positivity step does not survive replacing that measure by one signed instanton Fourier mode, and its assumed regularity/growth do not follow for a finite subtracted D3 local coupling. The spectral Gram bound instead applies to the full density or a common positive part, not to a signed charge-only subtraction.
- **R718**, `explorations/collective-gravity/EXCHANGE.md`: factorized positive kernels give sharp Gram/operator-norm feasibility bounds. The same elementary Hilbert-space geometry gives the inequalities in §2 here, with a crucial ordinary-versus-instanton interference and the neutral second-action unknown. R718 neither computes instanton amplitudes nor supplies the needed norm budgets. This is transfer of a method, not application of an existing physical universality result.

## 7. Minimum further data and reproducibility

An additional route would need one of: (i) actual complete first-charge absorptive amplitudes at all energies and the common finite forward subtraction plus a uniform UV contour bound, (ii) a restriction that fixes the real local D-term independently of cuts, or (iii) independent quantitative single-/neutral-instanton transition bounds so the projected inequality becomes informative, together with the dispersive conditions. Merely verifying more low-energy cut residues or invoking positivity of single-charge Fourier data cannot settle the physical half order. The leading M5 result and its half-order cancellation remain separate conditional evidence, not a consequence of this analysis.

`python check_unitarity.py` verifies the exact rational Cayley unitarity, neutral compensation, unconstrained first-charge half coefficient, two positive resonance moments and bulk radial normalized integral; 1000 exact integer-vector projected Gram checks and an equality example. The code is not a full S matrix or string simulation. The analytic proofs establish the inequalities independently of the tests.
