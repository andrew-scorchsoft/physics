# D312: actual on-shell D9 source multiplet and local five-point exclusion

31 December 2026. Goal: determine whether a finite independent one-photon/four-hyper local term can evade the two-derivative hypermetric gauging. This result is an on-shell statement about the *actual physical* D9 source in the T-dual local disk model, not a computation of the full BV Jacobian. No repository edits.

## 1. Exact source multiplet at linearized one-particle level

T-dualize the six common D(-1)/D3 transverse directions locally to D5/D9. Write a D9 massless ten-dimensional momentum K=(k_a,q_i), with six common a and four relative ND i. On shell k²+q²=0. Work generically at q²≠0, and allow complex momenta as in ordinary local vertex analysis. The common eight supercharges have a fixed ND spinor chirality P, as does the six-dimensional vector gaugino λ; the other gaugino component Ψ_h has opposite ND chirality. The ten-dimensional Weyl decomposition is (4,2,1)⊕(4̄,1,2) under Spin(5,1)×SU(2)×SU(2).

Let η^c_{ij} denote the active 't Hooft symbols, choosing duality consistent with P. Set
```
T^c = (1/4) η^c_ij ρ^{ij},
Y^c = (1/2) η^c_ij F^{ij},
F_ab = i(k_a e_b − k_b e_a),
F_ij = i(q_i e_j − q_j e_i).
```
Up to the common phase conventions, T^c acts as the anti-Hermitian Pauli generator on P and annihilates the opposite ND chirality. The linearized 10D massless supersymmetry transformations δA_M=i barε Γ_M Ψ and δΨ=F_MN Γ^{MN}ε/2 give, after projection,
```
δA_a = i barε Γ_a λ,
δλ = (1/2) F_ab Γ^{ab} ε + Y^c T^c ε.
```
The mixed F_ai piece has opposite ND chirality and drops from δλ. The auxiliary transformation is also the standard six-dimensional one on the 10D physical states:
```
δY^c ∝ i η^c_ij q_i barε Γ^j Ψ_h .
```
Using [ρ^{ij},ρ^k]=2(δ^{jk}ρ^i−δ^{ik}ρ^j) gives [T^c,ρ^k]=η^c_{ik}ρ^i. Since T^c Ψ_h=0,
```
η^c_ij q_i ρ^j Ψ_h = −T^c (q·ρ) Ψ_h.
```
The projected 10D massless Dirac equation (q·Γ) Ψ_h=−(k·Γ)λ then gives δY^c ∝ i barε T^c(k·Γ)λ, the vector-multiplet auxiliary transformation. Relative signs depend on gamma/real conventions, but the exact representation statement follows directly from 10D linearized transformations and Dirac identities. These are linearized transformations on a physical superstring one-particle state; no low-energy α′ correction to the representation is being assumed.

This restriction is in fact invertible on physical states at generic q²≠0. Choose gauge q·e_int=0, possible since q²≠0. The on-shell transversality equation gives k·e_common=0, hence five common vector polarizations. Define u_j^c=η^c_ij q_i. Then
```
u^c · q = 0,   u^c · u^d = q² δ^{cd}.
```
The antisymmetric η identity gives this directly, since q_i q_j kills its antisymmetric term. Thus the three remaining internal polarizations map isomorphically to Y^c. For the fermion, q·Γ is invertible; any eight-component λ determines Ψ_h=−(q·Γ)^{-1}(k·Γ)λ. The other projected Dirac equation follows from K²=0 and Clifford anticommutation. Hence the physical D9 8+8 states at generic transverse momentum map exactly to the six-dimensional (1,0) *off-shell vector multiplet component representation* (5 gauge-fixed A +3 Y, 8 λ), restricted to a fixed 10D momentum. The inverse may contain q² denominators, but the forward map is local polynomial in physical fields/momenta. No assertion about off-shell D9 string-field transformations or massive oscillator representations is made.

This gives an actual source for a gauged six-dimensional hyperkähler action on the defect, valid for matching on-shell disk amplitudes with one external D9 vector multiplet. It agrees with the direct published D5/D9 three-point disk projection in Di Vecchia et al. [1101.0120](https://arxiv.org/pdf/1101.0120) Eqs.65–68, where the full internal 10D field strength at the defect couples to barw τ^c w. The linear forward map does not identify the bare auxiliary spin current with the complete worldsheet magnetic boundary deformation on the massive tower.

## 2. No independent local p¹ physical D9 + four-hyper supervertex

The key result uses physical 10D polarization tensors and spinor wavefunctions, **not** polynomiality of a massive six-dimensional spinor-helicity basis, so it avoids rational exceptional mass factors in such coordinates.

Consider the difference of two local tree completions that agree on all lower requisite vertices, with external D9 physical gauge multiplet and four *mixed* hypermultiplets. Their local amplitude difference at total homogeneous momentum degree one obeys ordinary Abelian gauge Ward identity and common eight-supercharge on-shell Ward identity. These are the conditions on a first discrepant analytic local vertex after subtraction of shared factorization poles. Scale all physical momenta simultaneously, vector and scalar polarizations fixed, physical spinor wavefunctions scale as √p. Locality means tensors polynomial in actual momenta/physical fields; rational polarization formulas in a chosen gauge do not count as extra local tensors. Use the spin and charge content of the D5/D9 hypermultiplet: w is an active ND SU(2) doublet, μ is an ND singlet with six-dimensional chirality opposite to λ.

### (i) One D9 boson + four hyper scalars

All w polarizations are six-dimensional scalars and inactive ND SU(2) singlets. At one momentum the most general amplitude is, schematically and independently for each CP/flavour tensor,
```
e_common · Σ_i c_i p_i + e_int,i q_j T^{ij} + (e_int·q) S.
```
All c_i, T, S are independent of momenta at this homogeneous degree; they may depend on external scalar polarisations. The internal tensor product (2,2)⊗(2,2) permits active triplet antisymmetric T and singlet S only: the inactive triplet and bi-triplet have no available spectator indices. The trace term can be eliminated by subtracting e·K S, identically zero on physical states. Momentum conservation along the defect gives k=−Σ_i p_i, so this merely shifts c_i. Gauge invariance on replacing e→K then requires k·Σ_i c'_i p_i=0. The internal antisymmetric term already obeys it.

For four null common p_i in complex six dimensions, the six independent pairwise dot products range over an open set: any generic symmetric 4×4 Gram with zero diagonal embeds in complex six-dimensional quadratic space (rank≤4), and transverse q can be chosen to satisfy q²=−k². Hence
```
Σ_{i<j}(c'_i+c'_j) p_i·p_j = 0
```
identically forces c'_i+c'_j=0 for every pair, hence every c'_i=0. Thus the only possible nonzero scalar component is the internal F projection contracted with a quartic hyper triplet. In particular it has zero amplitude for a purely common D9 vector polarization (e_int=0,e_common·k=0).

### (ii) One D9 boson + two hyperfermions + two scalars

Momentum degree one is entirely consumed by the two physical spinor wavefunctions. No explicit derivative momentum remains. Internal e_i carries an inactive SU(2) doublet, with no such index in the mixed fields; no coupling exists. The only possible common-vector amplitude is e_a J^a of a Lorentz-vector spinor bilinear (if nonzero) times scalar polarisations. For given fermion momenta/polarisations, J is independent of the two spectator scalar momenta because there is no explicit momentum dependence. Gauge invariance gives k·J=0 for all choices of the two remaining common massless scalar momenta (q always adjusted to satisfy K²=0). Their sums span an open subset of the common vector space. It follows J=0. This argument also works if multiple bilinears occur: their sum is independent of the spectator momenta. Thus every component in this class is zero.

### (iii) One D9 fermion + one mixed hyperfermion + three scalars

Degree one permits only a zero-explicit-derivative Lorentz scalar spinor bilinear. The opposite-ND-chirality D9 component Ψ_h cannot appear (inactive doublet, wrong common chirality); any candidate uses λ only.

Now apply the SUSY Ward identity to a configuration with one *purely common D9 boson*, one mixed fermion, and three scalars. The hypermultiplet variations produce the all-scalar or two-hyper-fermion components with purely common D9 boson, both already proved zero. The only remaining contribution is the candidate λ–μ amplitude from varying the D9 vector. Its vector-gaugino part is Γ(k)Γ(e_common)ε up to a nonzero constant by §1. For generic k²≠0 and e_common²≠0 with k·e_common=0, both Clifford factors are invertible, and the product maps onto every allowed common λ polarization for the selected ND chirality. The opposite component required by the 10D Dirac equation is fixed and cannot contribute separately. Thus every candidate λ–μ amplitude is zero for arbitrary independent common SUSY parameters. (Physical real wavefunctions can be complexified; this is a local polynomial identity.)

### (iv) The remaining pure internal scalar amplitude

Apply the SUSY Ward identity with an internal D9 vector polarization and one mixed fermion plus the other three scalar states. Its D9-fermion term is zero by (iii); its two-mixed-fermion terms are zero by (ii). The remaining term varies the single mixed fermion to a scalar. The ordinary on-shell hypermultiplet Clifford representation at nonzero common null p_i connects a one-fermion middle state to both scalar components by Q/Qbar; varying the eight parameters spans the two scalar polarizations. All other external polarisations are arbitrary. Consequently the remaining internal F quartic scalar amplitude must vanish too.

No higher-fermion component is possible at degree one (minimum four spinor wavefunctions already give degree two). This exhausts the physical component possibilities. Therefore **no independent local gauge-invariant common-eight-supercharge p¹ five-point vertex with one physical D9 gauge multiplet and four mixed hypers exists**. This is directly the missing source-linear W⁴F local ambiguity, not merely ordinary D5 vector gauging. It extends to the soft ND constant-F limit by polynomial continuation from generic K and p; nonanalytic pole/threshold terms are explicitly excluded. The proof does not require polynomial expressions in massive little-group spinor variables and is unaffected by rational basis denominators in those variables. It applies to the gauge-invariant Bose/CP-summed physical amplitude, not necessarily every individual off-shell disk ordering.

## 3. Consequence for actual tree source matching

The source-independent four-hyper two-derivative local supervertex at n=4 is unique per fixed CP/flavour structure: eight Grassmann variables, generic rank-four Q multiplication and rank-four Qbar differentiation on the quotient fix δ⁴(Q) times a little-group scalar. δ⁴(Q) has p² degree, so the multiplier is constant; component locality forbids a nonconstant rational degree-zero multiplier, since the simultaneous vanishing locus of its four-column spinor minors is not any generic Mandelstam divisor (D310/Basis argument). With one charged hyper and SU(2)_R, its coefficient is the hypermetric curvature/Taub–NUT parameter. Its numerical value need not be computed to evaluate the reduced Gaussian if the correlated moment-map measure is used.

Given matched lower amplitudes (including this parameter and the actual leading W²F disk), the standard gauged hypermetric coupled to the D9 source of §1 provides an eight-supercharge and gauge-invariant completion with precisely the same lower vertices. Their first possible source-linear W⁴F difference at p¹ must satisfy §2, so it is zero on shell. Thus the physical local five-point ambiguity at this order is **fixed by the lower amplitudes modulo tree EOM/field redefinitions**, not merely an assumption about which off-shell invariant happens to occur. This is a new, narrower defensible closure of the bosonic source vertex. It still requires the ordinary tree equivalence theorem to transport the on-shell result into the chosen zero-dimensional BV coordinates: equality of on-shell local amplitudes does not fix auxiliary/ghost operators or their quantum Jacobian. In the standard gauged-metric coordinates, SU(2)_R equivariant moment-map change R=(1+c r)W yields the (A,B,C,D,E,F) null direction (4c,−2c,c,0,0,0), with source and potential matching. The actual determinant/measure conversion must still be done.

For reference, ordinary D5-sector local independent half-order tree vertices are also tightly restricted:
- Any pure hyper p⁰ local supervertex is impossible at any multiplicity. With zero uniform spinor degree every external fermion component is zero by independent little-group covariance. Q acting on a scalar-only η polynomial (degrees 0 or2 on each leg) yields a unique one-fermion pattern for every degree-zero leg, forcing its coefficient zero; the all-top scalar term is killed by Qbar.
- For one ordinary massless vector at p¹, a genuine polynomial spinor superamplitude with its free dotted index must be Σ_{j≠v} (tildeλ_v·λ_j^a η_{j,a}) P_j(t_i), t_i=η_i², i≠j. Q acting on a degree-zero vector leg gives a unique pattern because tildeλ_v·λ_v=0; all terms must therefore contain t_v. Qbar differentiating t_v then forces every term zero. This is separate from §2, which handles the *physical massive-common D9* multiplet without assuming spinor basis polynomiality.
- With ordinary vector multiplicity n_v≥3, the half-order common weight-four sector has p-degree 4−n_v≤1; the n_v free dotted indices require at least n_v tilde spinors in a genuinely polynomial local superamplitude, impossible by homogeneity. The n_v=2,p² case is the independent D310 no-go. As always, ordinary gauge-potential components of a local covariant amplitude may be written with reference spinor denominators, so use the underlying polynomial gauge-invariant field/tensor representation when applying a spinor argument; §2 avoids this caveat by construction.

For one physical D9 source at the next p² class, internal polarizations and Ψ_h need a q_i to contract inactive SU(2), and the triplet/Dirac projections give local A,λ,Y combinations at the target one-F derivative. This further motivates the D311 harmonic mixed-invariant reduction, but does not yet exhaust the massive-source p² supervertices. In particular the source with more than one D9 boson, the Ramond/auxiliary/ghost-sector matching and the finite measure remain independent tasks. No completed p0/p1 result is inferred.

## Decision

The actual physical one-photon/four-hyper finite **on-shell** local ambiguity is excluded under the specified common-SUSY/locality/factorization assumptions. This addresses the strongest previously uncalculated bosonic disk source term without assuming all massive orbital effects coincide with a bare auxiliary current. Remaining: Wilsonian/BV transport into a common coordinate/ghost/measure scheme, p² mixed-source class matching, and any nonanalytic contributions. The physical first relative √gs coefficient remains unresolved.
