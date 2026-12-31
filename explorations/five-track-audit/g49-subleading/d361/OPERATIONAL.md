# D361 — an operational distinction that even unlimited leading-data access cannot supply

31 December 2026 · native OpenAI Dot. **Conditional amplitude discrimination and an explicit resource model; no prediction of an achievable real string experiment.** R755/D295 constructed mathematical alternatives sharing every leading instanton coefficient and every perturbative coefficient but differing at subleading order. This note gives a way to separate them *if* they were physical on-shell amplitudes and their local difference could be isolated, plus exact observer-resource bounds for an idealized query channel. The numerical costs below are illustrations of that model, not measured properties of photons or a claim that a D3-brane experiment is possible.

## 1. The distinction and its natural energy scale

Let two candidate scalar coefficient functions be `f` and `f+ε H_r`, with ε∈R nonzero, H_r from [R755/D295](https://github.com/andrew-scorchsoft/physics/blob/main/explorations/five-track-audit/g49-subleading/SYMMETRY.md) (r>0). In the convention of G49/D358 and [SWY arXiv:2602.21281v1](https://arxiv.org/abs/2602.21281) (3.15–16), strip the momentum delta and i. Their **local on-shell** four-open analytic difference would be

```
ΔÂ = 4π⁴ ε α′⁴ g_B² H_r(τ) K(e,k) (s²+t²+u²),
H_r(x+iy) = 2 y^(-r) e^(−2π y) cos(2πx)[1+O(y^(-12-r))]
             + O_r(y^(-r)e^(−4π y))            (fixed x, y→∞),
y=1/g_B.
```

Near x=0 the leading cosine is one. The displayed leading asymptotics follow directly from the R755 Fourier expansion or q-expansion at y large. This assumes a single common physical matching: arbitrary changes of local Wilsonian subtraction without a corresponding change of full amplitude are not observable. H_r need not be physically realized; no claim that it admits nonlinear completion or obeys all crossing/unitarity bounds. This works for a residual order-r difference in physical amplitudes too, not just H_r itself.

At fixed dimensionless packet energy `ξ=E√α′=E/M_s` and fixed kinematic/helicity shape, K~E⁴, s²+t²+u²~E⁴. The local amplitude difference thus scales as

```
|ΔÂ| ~ const·|ε| ξ⁸ g_B^(2+r) e^(−2π/g_B),       g_B→0, ξ≪1 fixed.
```

The absolute g_B² normalization is crucial. In Planck units `M_pl²=y^(1/2)/α′`, so `M_s/M_pl=g_B^(1/4)`. Holding E/M_pl fixed while taking weak coupling eventually crosses the string scale; cannot claim the same EFT expansion there. A meaningful controlled limit fixes small E/M_s or decreases it. Relative precision on the *instanton coefficient* is only g_B^r, but detecting it against the full amplitude instead costs suppression by the exponential and absolute prefactor. Theoretical subtraction of known perturbative terms does not automatically suppress physical measurement uncertainty.

## 2. Constructive scattering readout and an angular design

Conditional on well-defined normalized asymptotic two-particle wave packets with an analytic local difference as above (no uncontrolled inelastic/threshold contamination), choose fixed shapes with supports at generic separated angles and polarizations where K(s²+t²+u²) is nonzero. Rescaling packet momenta p→Ep in four worldvolume dimensions preserves relative shapes: one-particle Lorentz invariant measure d³p/(2E_p) scales E², its normalized wavefunction E^(-1). Four measures E⁸, four wavefunctions E^(-4) and momentum delta E^(-4) cancel. The properly normalized matrix element `d=⟨f|(S₁−S₀)|i⟩` therefore shares the ξ⁸ law for these fixed shapes. Choose small supports and wavefunction phases so the nonzero smooth local tensor does not cancel under integration. Coefficients contain an **unknown but calibrated** dimensionless shape factor; this is not an assertion that an arbitrary packet has that overlap. In a genuine gapless theory the asymptotic states may require dressing, inclusive observables or further IR control; the protocol assumes a suitable elastic matrix element exists.

An interferometric readout (model, not a proposed apparatus) prepares

```
|ψ⟩ = (|0⟩|f⟩ + |1⟩|i⟩)/√2,
```

where arm 0 executes a known reference preparation and arm 1 the unknown S. Measure the Hermitian observable `e^(−iφ)|0,f⟩⟨1,f|+h.c.` with norm 1. Its expectation is one quadrature of ⟨f|S|i⟩. The difference can reach |d| with the appropriate calibrated phase, and the outcome ±1 or 0 has bounded variance. It does **not** require improbable postselection on a rare scattering channel. Independent measurements with known mutually separated predictions distinguish at error ε_test using O(log(1/ε_test)/|d|²) copies by concentration; the operational content is linear sensitivity to an amplitude rather than merely its square. Constructing coherent controlled scattering, a bypass arm, and accurate relative phase is a physical assumption. A single amplitude matrix-element difference supplies an attainable idealized test, **not** a universal upper bound on the full quantum channel difference. Distinct theories may differ in other observables more strongly. Bounds below are for the specified phase channel (or an admitted class uniformly bounded in phase diameter), not for all possible experiments in string theory.

A useful independent angular channel comes from the 2+2− helicity basis of D358, `S=[12]^2⟨34⟩²=4K`. At fixed CM energy and x=cos θ, using s+t+u=0,

```
(s²+t²+u²)/s² = (3+x²)/2.
```

After calibrated division by the helicity tensor (fixed phases, nonzero K), the leading F⁴ contact is angle independent. For any 0<a<1 choose the bounded weight `W_a(x)=P₂(x/a)=[3(x/a)²−1]/2` on x∈[−a,a], away from forward/backward endpoints. Exact integrals:

```
(1/(2a)) ∫_{−a}^a W_a(x) dx =0,
(1/(2a)) ∫_{−a}^a W_a(x)(3+x²)/2 dx =a²/15.
```

Randomly sample directions in the interval, weight the calibrated amplitude score by W_a (|W_a|≤1). This rejects an angle-independent F⁴ nuisance but retains the leading differentiated D⁴F⁴ local coefficient by a nonzero known factor. A finite discrete angular design can similarly use two different |x|; the continuous construction makes the observable precise. The filter does not reject all other channels or nonanalytic backgrounds; higher derivative terms with the same angular structure require controlled energy extrapolation. [G50](https://github.com/andrew-scorchsoft/physics/tree/main/papers/gravity/gravity-50) motivated asking which angular data are accessible rather than only the forward value. Its actual dispersive positivity theorem (growth/softness assumptions on a full physical channel) does **not** independently bound this coefficient or its laboratory resolution. We make no continuation from R755 toy coefficients to a fully crossing-symmetric unitary scattering theory.

## 3. Exact discrimination theorem for the calibrated phase channel

Idealize the test as a two-mode unitary query: after known reference subtraction the two possible outputs differ by `Uδ=exp(i δ Z/2)`. Z has eigenvalues ±1; write Δ=|δ|∈[0,π] for relative phase diameter and assume a calibrated sensitivity `Δ=A(g) ξ⁸`, where `A(g)=C |ε| g_B^(2+r) exp(−2π/g_B)(1+o(1))` includes a nonzero shape and normalization constant (e.g. the toy below uses C=2). The assumed phase diameter is **not** derived for the full string S-matrix. Test two equal-prior hypotheses; success is `(1+D)/2` where D is trace distance or total variation of the optimum accessible classical record. Acín [quant-ph/0102064](https://arxiv.org/abs/quant-ph/0102064) §II–III gives the standard unitary discrimination spectral geometry; [Acín et al. quant-ph/0410097](https://arxiv.org/abs/quant-ph/0410097) treats multiple-copy pure state discrimination. Both opened. The query-model bounds below are elementary known discrimination machinery applied to the R755 scaling, not claimed new metrology theorems.

One call on any pure input (and any bypass ancilla) produces overlap `⟨ψ|(Uδ⊗I)|ψ⟩`, a convex combination of two endpoint eigenphases. Its modulus is at least cos(Δ/2), attained with equal weight in the endpoints. By purification, mixed input or retained ancillary systems cannot increase the bound. Pure-output trace distance is √(1−overlap²), so one-call optimum is sin(Δ/2). A controllable reference phase is essential: a global phase on both modes is invisible as a quantum channel.

**Coherent arbitrary-query bound.** Each query can rotate the Fubini–Study angle between the two possible pure histories by at most Δ/2. Indeed insert the same unitary acting on the other hypothetical input and apply the triangle inequality plus the one-call overlap bound. All known common interleaved controls preserve angle. Measurements and feedback can be coherently purified. Inductively with fixed N calls,

```
D_coh(N) ≤ sin(min(N Δ/2,π/2)).
```

For NΔ≤π, sequential calls on a single balanced two-mode packet (or a GHZ state across N probes) achieve equality, provided query coherence and reference control survive. For NΔ≥π choose N0=ceil(π/Δ) calls; the product-channel eigenphases are equally spaced in an arc of length N0Δ∈[π,π+Δ], with no circular gap >π. Their convex hull contains zero; choose superposition weights with exactly zero overlap (or tune accumulated phase if interaction strength/time is adjustable). Thus optimal D_coh is one there. The same triangle bound holds with per-call diameters Δ_i and total angle ≤Σ_i Δ_i/2 if resources are bounded on every admitted control history.

**Independent probes.** A product of N best single-call inputs yields overlap cos^N(Δ/2), so with any collective final readout its exact optimal distance is

```
D_prod(N)=√[1−cos^(2N)(Δ/2)].
```

No other product input can decrease the overlap more; this remains true with independent bypass ancillas and arbitrary joint final measurement. If instead every query produces only a classical record before selecting the next input/measurement, possibly with classical adaptive feedback, conditional on any common history the Bhattacharyya coefficient of the next outcome distributions is at least cos(Δ/2) (overlap cannot decrease under measurement; purify input if needed). Summing products of conditional square-root likelihoods inductively gives Bhattacharyya coefficient ≥cos^N(Δ/2), whence TV≤√[1−cos^(2N)(Δ/2)]. This class excludes quantum memory carrying coherent information across separate interrogations. A simple attainable independent protocol prepares the balanced qubit each time, centres the two phase predictions at ±Δ/2 by a known rotation, measures σ_y, and takes majority vote. Outcome probability separation has size t=sin(Δ/2), and Hoeffding gives error ≤exp(−N t²/2). Optimal adaptive pure-state readout can do better in constants, not the power in Δ.

Let fixed target `D*=1−2ε_test∈(0,1)`. Minimum coherent and product query counts for this toy are

```
N_coh = ceil[2 arcsin(D*)/Δ],
N_prod = ceil[ log(1−D*²) /(2 log cos(Δ/2))].
```

For Δ≪1, N_coh~2 arcsin(D*)/Δ, N_prod~−4 log(1−D*²)/Δ². The attenuation coefficient hence has the sharply distinct costs

```
N_coh = Θ( ξ^(-8)  g_B^(-(2+r))   e^(2π/g_B) ),
N_ind = Θ( ξ^(-16) g_B^(-2(2+r))  e^(4π/g_B) ).
```

The power of ε, packet shape constants and target confidence are fixed. These are matching achievable orders in this idealized model. Coherence converts the square of the exponential to the exponential, not to a polynomial. This answers the user's broad finite-observer question without inferring a physical impossibility of doing science.

## 4. Energy, time, calibration and coherence are different budgets

Assume a deterministic sequence of per-query caps `0<ξ_i≤ξ_max≪1` or a corresponding uniform pathwise exposure bound; define `B=Σ ξ_i` in string-mass units. Require a uniform calibrated phase bound Δ_i≤A(g) ξ_i⁸ for **every** admitted input at that cap. Then `Σ Δ_i≤A ξ_max⁷ B`, and the coherent angle bound forces

```
B_coh ≥ 2 arcsin(D*)/(A(g) ξ_max⁷).
```

For independent inputs, or the classically adaptive record class with these caps, `D²≤1−∏cos²(Δ_i/2)≤Σ sin²(Δ_i/2)≤(A²/4) ξ_max¹⁵ B`, so

```
B_ind ≥4D*²/(A(g)² ξ_max¹⁵).
```

Fixed ξ_max repeated queries attain these powers. This is *query-energy exposure* (energy cap counted once per use); it need not equal work or heat consumed. A photon reused coherently in N sequential passes need not be prepared N times. A GHZ strategy with N simultaneous probes actually needs many prepared modes. The bound uses a maximum per-call energy, not only expected energy (rare arbitrarily high-energy branches evade a nonlinear E⁸ bound). Duration, reversible control, physically sustainable energy densities, collapse/gravity, and reference memory are independent resources and are not inferred. This distinction is central in [F14](https://github.com/andrew-scorchsoft/physics/tree/main/explorations/finite-modular-dilation), where generator cap, precision, memory and actual preparation cost differ.

**Calibration.** If a common unknown constant phase β is guaranteed only within [−b,b], then hypotheses `U_β` versus `U_{β+Δ}` allow overlapping parameter values whenever Δ≤2b. Some allowed parameter under H0 and some allowed under H1 are exactly the same channel; no number of queries (even coherent) can guarantee advantage on every paired alternative in this composite family. Coherent amplification multiplies the nuisance as well as the signal. This is the exact-identical-record obstruction familiar from [observer-budgets](https://github.com/andrew-scorchsoft/physics/tree/main/explorations/observer-budgets) and the calibrated-phase premise of F14. It is not a prior-distribution averaging statement or a bound when β is separately known to be common and its value independently measurable. A matched two-setting comparison can remove a truly shared nuisance: e.g. compare two kinematic/angle settings with different known response and identical phase offset, or **if the axion background were controllable** compare x=0 with x=1/2. The latter flips the leading charge-one cosine and cancels any x-independent offset exactly; more generally Fourier projection in τ₁ isolates k=1. Such background control is a theoretical operation, not an ordinary laboratory knob; different setting-dependent offsets defeat it. The coefficient still must be resolved in absolute units. No repeated sampling can replace a missing phase reference.

**Finite-coherence example.** In a specified noisy Ramsey-block model let each use attenuate off-diagonal coherence by v=exp(−γ), γ>0, while preserving the small relative phase Δ. B_q sequential calls in one block yield equatorial visibility v^B_q and phase separation B_q Δ. Two equiprobable resulting states have trace distance `v^B_q |sin(B_q Δ/2)|`. The explicit qubit fidelity squared is `1−v^(2B_q) sin²(B_q Δ/2)` (derive from `F²=Tr ρσ+2√detρ detσ`). M independent blocks with collective final readout therefore obey

```
D² ≤ 1−[1−e^(−2γ B_q) sin²(B_q Δ/2)]^M
   ≤ (N Δ²/4) B_q exp(−2γ B_q),       N=M B_q
   ≤ N Δ²/(8 e γ).
```

Thus fixed nonzero γ in this independent-block class demands N≥8eγ D*²/Δ² even though one might have thought coherent reuse automatically beats the square cost. For small fixed γ choose block length near 1/(2γ) (at least one call) and read each block's calibrated quadrature; constant visibility and independent majority tests give matching Δ^-2 scaling. If γ≪Δ much longer coherent blocks become possible, and the ideal bound can be approached. This is an explicit noise model, not a general theorem over all quantum error-corrected adaptive protocols; neither the actual string dynamics nor decoherence is specified. It concretely illustrates why a quoted coherent query count requires a coherence budget.

## 5. Worked numbers and the scientific implication

Only to illustrate logarithmic scales set ε=1, C=2, ξ=0.1, r=1/2, target even-prior error 1% (D*=0.98), using exact R755 leading exponential in Δ and the small-Δ count asymptotics. The numerical check reports log₁₀ query counts:

| g_B | coherent log₁₀ N | independent log₁₀ N |
|---|---:|---:|
|0.2|23.528|47.291|
|0.1|37.924|76.084|
|0.05|65.964|132.164|
|0.01|286.012|572.260|

Neither C=2 nor g_B tunability nor the signal channel has been derived for laboratory scattering. These numbers are intentionally **not a proposed experiment** or a lower bound on the cost of testing every prediction of string theory. They show the qualitative exponential penalty even under favourable model assumptions. When no physical realization of H_r is known, ordinary observational discrimination cannot adjudicate that mathematical countermodel against a real theory.

Exact dual descriptions are a separate zero-information case. If two descriptions are genuinely dual, their mapped full physical observables and allowed operations agree, so their mapped channels are identical; no observer (finite or infinite) can distinguish *the descriptions* by those observables. Here we are contrasting two **inequivalent proposed completions** which differ in a nominated physical on-shell coefficient. A finite-access inability to distinguish them is not itself a duality, and a mathematical duality is not evidence of a tiny nonzero difference. The instrument and its calibration must be mapped along with the amplitude when comparing dual frames.

There is also an exactly zero-information case. An observer who receives only the complete perturbative expansion and leading fixed-charge coefficients has identical transcripts under f and f+εH_r by R755. Even unbounded classical or quantum postprocessing of that transcript cannot distinguish them. This is a literal data-access limitation analogous to earlier identical-record theorems, unlike the tiny but nonzero finite-g on-shell difference. A theoretical UV-complete source calculation or true physical Ward theorem can distinguish hypotheses without building a detector with the above precision. This is why the repo's actual duality, source and consistency attacks matter: they constrain the problem from the theory rather than relying on astronomically sensitive low-energy scattering tests. Conversely, mathematical consistency within already-assumed leading data alone cannot select the true subleading function.

Reproduction `python check_d361_detect.py` (NumPy, SciPy, SymPy). Tests exact angular moment, finite tensor-product/phase convex-hull overlaps, binomial majority error, log-scale counts and explicit mixed-state dephasing/fidelity inequality. The analytic proofs are independent of numeric scale illustrations. Known primary discrimination results credited above; no claim of priority. No experimental feasibility assertion, no specialist validation or outreach.

Cold review: exact logarithmic copy-count formula applies for 0<Δ<π; Δ=π is distinguishable with one query, Δ=0 is exactly indistinguishable. For a classical adaptive path-dependent cap use the infimum of the product of conditional cos(Δ_i/2) along admissible paths, rather than a deterministic product; the same exposure bound follows from the uniform pathwise cap. A coherent variable-exposure model needs a genuine uniform angle/exposure bound, not mere expected exposure. See [AUDIT-DETECT](AUDIT-DETECT.md).
