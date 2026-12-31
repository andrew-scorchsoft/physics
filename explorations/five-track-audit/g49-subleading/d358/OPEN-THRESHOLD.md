# D358: independently normalising the formal four-tensor bubble

31 December 2026. Native OpenAI Dot calculation and primary-source comparison. This is a *separate* check of the proposed formal compactified KK bubble, not an identification with the complete string amplitude. The closed-continuum check below is reducible through a bulk propagator and must not be counted as part of a four-open one-particle-irreducible string coupling. No specialist review.

## 1. Open-channel absolute factor from forward unitarity

[Scheinpflug, Wang and Yin (SWY) 2602.21281v1 §5](https://arxiv.org/html/2602.21281v1#S5) gives the stripped four-photon tree coefficient
```
A_tree = 16 π³ Mpl^(-4) K + (2π⁵/3) Mpl^(-8) y K (s²+t²+u²) + ...
K = t8(e1 k1 e2 k2 e3 k3 e4 k4)
Mpl² = y^(1/2)/α'
```
where s,t,u in this equation are dimensional Mandelstam invariants and y=τ₂. Choose forward physical ++→++ photon scattering (all-out --++). For the explicit momenta k1=(-1,0,0,-1), k2=(-1,0,0,1), k3=-k1, k4=-k2 and transverse polarizations e1=(0,1,-i,0)/√2, e2=(0,1,i,0)/√2, e3=conj e1, e4=conj e2, the exact trace contraction of t8 on four antisymmetric f_i=k_i∧e_i gives 64. Since K=t8(f1,f2,f3,f4)/16 and s=4, K=4=s²/4. This fixes the convention independently of other papers' t8 normalisations. Writing H=<12>²[34]² with physical forward value s², the tree is λ H with λ=4π³ Mpl^(-4). This is also the canonically normalised Abelian Born–Infeld tree coefficient λ=1/(2T3) for physical T3=Mpl⁴/(2π)^3.

For the forward s-channel, the two incoming equal-helicity photons allow only two photons as intermediate states on the right: the two negative outgoing legs in the tree superamplitude exhaust its eight Grassmann powers, so the remaining two legs are positive. At tree order the modulus of this vertex is λ s² independently of scattering angle. The identical two-photon state is counted once, with 1/2! times the ordered 4D massless two-body phase space ∫dΦ₂=1/(8π). Therefore the optical theorem forces
```
2 Im A_forward^(1,open) = λ² s⁴/(16π).
```
The ordinary scalar bubble in dimensional regularisation (stripped of i) has B(s)=(1/(16π²))[-log((-s-i0)/μ²)+constant+pole] and Im B=1/(16π). Hence the correct coefficient for the symmetric bubble sum in this convention is λ²/2 multiplying H Σ s² B(s). In K conventions the cut-constructible open piece is
```
A_open^(1) = 2π⁴ Mpl^(-8) K Σ_channel s² [−log((-s-i0)/μ²)+local constant].
```
No assumption about a modular coefficient or ultraviolet completion enters this optical-theorem calculation.

This log/bubble shape is known: [Shmakova, hep-th/9906239v2](https://arxiv.org/pdf/hep-th/9906239v2) §4 equations (70)–(75) calculates the massless D3 bubble and logarithm with the accompanying derivative counterterm. Its convention-dependent prefactors and the stripped coupling differ, so the absolute coefficient above is fixed by the concrete SWY tree and the explicit identical-particle phase-space convention, not inferred from the Shmakova paper. [Wen and Zhang, arXiv:2004.02735v2](https://arxiv.org/pdf/2004.02735v2) §4.1 (65)–(74) again derives the bubble integral in dimensional-regularisation conventions, expressly restricting its comparison to massless D3 propagators; that calculation is not a discrete finite-torus KK sum. [Heydeman, Schwarz and Wen, arXiv:1710.02170](https://arxiv.org/abs/1710.02170) supplies the leading tensor multiplet worldvolume superamplitudes, not the all-energy quantum completion.

## 2. Regulated zero-KK and nonzero-KK parts

Assume the formal quadratic KK bubble with *the same numerator coefficient on every KK state*, and with compact external momentum zero. The 4D loop momentum integral of two equal-mass propagators gives
```
B_KK(Q²)= (16π²)^(-1) I(Q²),
I(Q²)=∫₀¹ dz∫₀^∞ dT/T S(T) exp[−T z(1−z)Q²/2],
Q²>0 Euclidean in the M5 metric,
S(T)=Σ_(m,n) exp[-2π² T |m−τ n|²/(v y)].
```
The factor 1/(16π²) is unaffected by using T rather than ordinary Schwinger time T/2. Regulate with T^ε. The original massless momentum sector (m,n)=(0,0), at nonzero Q² before a Taylor expansion, gives
```
I_massless(Q²) = Γ(ε)(Q²/2)^(-ε) ∫₀¹ [z(1-z)]^(-ε) dz
               = Γ(ε)(Q²/2)^(-ε) Γ(1−ε)^2/Γ(2−2ε)
               = +1/ε −γ_E + log 2 −log Q² + 2 + O(ε).
```
The constant 2 comes from the Feynman parameter integral of −log(z(1−z)). The nonzero KK analytic coefficient at Q²=0, under the zero-dual-winding UV local subtraction of M5-BENCHMARK, has the meromorphic form
```
I_massive(0) = −1/ε + γ_E − log 2 − log(vy) + πy/3 + 2D0
```
where D0 is the exact divisor series. This analytic continuation is obtained by summing nonzero original momentum modes in Re(ε)>1 and keeping the UV local subtraction separate. Equivalently, use the single-resummed sector decomposition of M5-BENCHMARK. The low-Q sum through the leading hard coefficient is thus
```
I(Q²) = 2E0(τ) − log(v Q²) + 2 + C_UV + O(Q²/m_KK,min²).
```
The UV finite constant C_UV is a separate subtraction/matching convention for this model. Here the displayed higher-momentum remainder is only shorthand at fixed finite UV regulator and positive torus parameters. The coefficient of Q² needs a further UV local subtraction when the entire two-dimensional KK sum is taken; uniformity or bounded constants in the torus-degeneration limit have not been proved.

In a common momentum metric and with y-independent renormalisation scale μ, write −log(v Q²)=−log(Q²/μ²)−log(v μ²). The second term and 2 are tau-independent in that prescription; they can be reallocated to the local coefficient. A y-dependent matching scale or rescaling of momentum variables shifts the displayed log by the corresponding log of that factor. One must specify the same physical Einstein-frame (or the equivalently transformed SWY) momenta and subtraction scheme before interpreting it as a D3-brane perturbative coefficient. It would be circular to choose a y-dependent scale just to make the Green–Gutperle conjecture hold.

Using the physically calibrated massless bubble prefactor above, the **formal** massive modular result in this subtraction is
```
A_KK,local^(1) = 4π⁴ Mpl^(-8) K(s²+t²+u²) E0(τ).
```
Its tree-like coefficient is (2π⁵/3) y, exactly the coefficient independently given by the SWY tree expansion. Its charge-one leading coefficient is 4π⁴ and all its fixed positive-charge ratios are the known divisor sum. Because the absolutely calibrated one-loop calculation used the lower-order F⁴ tree, the protected Gaussian lattice algebra and identical-state unitarity rather than inserting h as an ansatz, the two positive checks are noncircular *for the formal model*. They are not physical proof that the model exhausts the string correction.

[Green and Gutperle hep-th/0002011](https://arxiv.org/pdf/hep-th/0002011) equation (2.22) inserts the modular completion h=log(y|η|⁴)=−2E0 into the four-open derivative action, motivated by tree normalisation plus the qualitative existence of logarithmic loop effects; their text following (2.22) does not give an independent complete numerical log coefficient. The formal model's h dependence is the precise proposed shape after normalising to the physical SWY tree rather than comparing raw action prefactors across their field conventions. An apparent transcription inconsistency in SWY §5 matters if read literally: the line immediately before their conjectured k-instanton formula has a prefactor 4π³ h while their displayed tree and following charge-k coefficient require −2π⁴ h in the same units. The independent actual tree and single-instanton formula, not the intermediate printed conjectured prefactor, are the comparisons used here. This is an internal algebraic consistency observation, not a claim that the authors' physical computation has this sign or factor wrong.

## 3. A separate massless bulk continuum check

There is a significant caveat if "the universal one-loop logarithm" is meant to include the complete four-open S-matrix rather than only the worldvolume-loop part. A physical pair of brane photons can emit one physical bulk massless state at the same coupling order as pair-to-pair Born–Infeld rescattering. Because only parallel momentum is conserved, the transverse bulk momentum is continuous. In the same-helicity initial pair, the Maxwell mixed stress tensor is zero, whereas dilaton and axion couplings remain. The corresponding DBI and WZ cubic interactions in canonical variables are
```
L_int = (√2 κ10/4)[φ_c F_c² + a_c F_c F̃_c]   (overall axion sign immaterial to this cut),
T3 = √π/κ10.
```
The dilaton normalisation and T3 relation agree directly with [Klebanov hep-th/9702076v2](https://arxiv.org/pdf/hep-th/9702076v2) §3 equations (12)–(14), derived from D3/ten-dimensional kinetic terms. [Gubser, Klebanov and Tseytlin hep-th/9703040](https://arxiv.org/pdf/hep-th/9703040), §3 equations (3.5)–(3.6),(3.15), explicitly derive both scalar sources and the canonical two-photon vertices. Expanding the DBI gauge coefficient −y F²/(8π) and WZ coefficient x F F̃/(8π), with F_c=√(y/(2π))F, φ_c=δφ/(√2κ10), a_c=δx/(y√2κ10), gives these same couplings. Each matrix element for the incoming pair has modulus squared κ10² s²/2, because |F1·F2|=|F1·F̃2|=s and the quadratic cross term contributes a factor 2. The two independent bulk states add, rather than interfere.

One-bulk-particle phase space with fixed four parallel components is
```
∫ d^9q/[(2π)^9 2|q|] (2π)^4 δ⁴(P_parallel−q_parallel)
     = Ω5 s²/[2(2π)^5] = s²/(64π²),    Ω5=π³.
```
The positive absorptive forward cut from these two bulk states alone is
```
2 Im A_forward^(closed reducible) = κ10² s⁴/(64π²) = s⁴/(64π T3²).
```
This equals the separate worldvolume open cut λ²s⁴/(16π)=s⁴/(64π T3²) at this forward point. An independent check within the tree-exchange prescription is the transverse Euclidean propagator with a radial cutoff Λ:
```
∫_(|q|≤Λ) d^6q/(2π)^6 ·1/(q²+Q²)
 = 1/(64π³)[Λ⁴/4−Λ² Q²/2+(Q⁴/2)log((Λ²+Q²)/Q²)].
```
The nonanalytic term is −Q⁴ log(Q²)/(128π³); Q²→−s−i0 gives imaginary part s²/(128π²). Multiplying the squared vertex from both scalar states, κ10² s², gives 2Im= κ10²s⁴/(64π²), matching the direct phase-space measure. The polynomial terms depend on the cut and source prescription.

This calculation is an independently reproduced forward absorptive check under ordinary canonical DBI/WZ sources and bulk phase-space assumptions, not an independent specialist/referee review or a full crossed, polarization-resolved annulus calculation. It concerns a *closed one-particle reducible* exchange. If the specified D3 coefficient is Wilsonian/1PI with the bulk kept explicitly, the corresponding propagation must be subtracted/matched, not included twice. Without that clarification one cannot say the formal KK bubble accounts for the full physical massless logarithm. The algebraic equality of two forward discontinuities does not identify either local finite term or any instanton correction. Crossed channels and more general source insertions require separate work.

## 4. Prior-art scope, stopping condition and checks

The known components are the M5 leading tensor amplitudes, the massless DBI bubble/logarithm, Green–Gutperle's proposed modular form, the protected wrapped-M5 R² lattice computation, and the standard bulk dilaton/axion emission vertices. I used the actual SWY §5, Green–Gutperle §§2,6, Shmakova §4, the 2020 four-bubble derivation, the 2017 M5 tree source, the December wrapped-M5 source, Klebanov absorption and the classical DBI/WZ relations. Searches used combinations of "M5 D3 four photon torus instanton loop", "D3 M5 bubble Kaluza-Klein four point lattice", "D4F4 Kaluza Klein bubble" and "four tensor amplitude M5 compactification". These public web searches found the cited adjacent calculations, but did not establish priority of the explicit compact-torus formal comparison. Lack of a search hit is not a novelty determination. In particular the 2020 M5-to-D3 calculation uses dimensionally continued loop momentum, not a discrete compactification lattice; the December paper explicitly treats protected external bulk couplings, and its companion leaves the four-open modular completion open. The 2000 proposal uses the logarithmic divergence as motivation. I found no primary source establishing that this formal massive extension of the lower-order bubble is the full physical higher-order string response.

The next useful test, beyond this encouraging formal comparison, is the contribution of independent higher-proper-time-momentum vertices and non-point-particle states in a physical T² limit, with identical source/threshold subtractions. In the neutral polynomial one-loop class of M5-BENCHMARK the Fourier modes have integer-spaced expansion powers; the compactification support issue and unknown matching prohibit extension to a theorem about the full D⁴F⁴ amplitude. Neither the exact half-order term nor the full modular completion is determined by the formal KK bubble matching the leading coefficients.

Reproduce arithmetic, zero-sector regulator, polarisation tensor and closed-cut checks with `python check_d358_open_threshold.py`. No new physical amplitude computation or general selection theorem is claimed.
