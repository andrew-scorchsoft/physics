# D311 second-wave source map: exact quadratic and canonical three-light checks; obstruction on the massive tower

31 December 2026. This is a concrete source comparison independent of the harmonic-superfield conditional reduction. It does not establish the full physical first correction.

## 1. Physical active flux and the six-dimensional auxiliary triplet

After formal T-duality in the six common transverse directions, D(-1)/D3 becomes D5/D9. The relative four-dimensional directions are the ND directions indexed i=1,..,4. In the low-energy D9 ten-dimensional SYM description, use Γ^a=γ^a⊗1 in common six dimensions and Γ^i=γ_*⊗ρ^i in the four relative directions. The 10D Majorana-Weyl decomposition is (4,2,1)⊕(4̄,1,2) under Spin(5,1)×SU(2)×SU(2). The common eight supercharges select one ND spinor chirality P. For constant relative flux and no other field strengths,
```
δλ_D9 = (1/2) F_ij ρ^{ij} P ε
```
up to the common supersymmetry convention, while the opposite-chirality hyperino variation vanishes. Since ρ^{ij}P has only one Hodge duality, the active triplet is exactly the projection η^c_ij F_ij (use η or barη according to the common chirality). This is the same triplet which appears as the auxiliary-field contribution Y^c σ^c ε to the six-dimensional (1,0) vector gaugino. Therefore the linear SYM source can be represented as the auxiliary-only spurion of the first-wave conditional theorem; the other Hodge triplet is inactive in this linear variation. This comparison is only at the gauge multiplet level, not an off-shell map of full string interactions.

With b_ij=2πα′F_ij dimensionless and η^3_12=1, η^3_34=±1, the physical active canonical mass source at first order is J^c=(η^c_ij b_ij)/(4π) (Einstein sum over both ij; choose overall sign so the potential is −J·W). In the Cartan plane basis J^3=(b_1±b_2)/(2π). This normalization is fixed by the exact mixed mass gap:
```
ν_i−1/2 = arctan(b_i)/π,
J^3 = (arctan b_1 ± arctan b_2)/(2π).
```
[Seiberg–Witten hep-th/9908142v3](https://arxiv.org/pdf/hep-th/9908142), §5 (5.6), (5.11–13). Analytic higher corrections to the map start at cubic order; indeed Sym²[(3,1)⊕(1,3)] has neither (3,1) nor (1,3). For real Cartan active flux this is explicit in the odd arctangent. It rules out a quadratic correction to the triplet auxiliary *map* in a rotationally covariant analytic normalization.

The noncompact central-charge defect in D310, Δ=(2π/g_s)(1−cos(2πJ)), is J²/(4a)+O(J⁴/g_s), a=g_s/(16π³). Thus the formal auxiliary completion a|W−J/(2a)|²−J²/(4a) matches the exact noncompact classical minimum through the relative half-order (no J³/g_s scalar). A source-only analytic massive-sector scalar also cannot be linear in a single triplet by SO(4). This does not exclude nonanalytic effects from massless modes, nor source-dependent corrections involving dynamical w and the measure.

## 2. Canonical mixed light mass and three-light disk structure

Use a free complex ND plane with bosonic twist σ_ν, h_b=ν(1−ν)/2, and bosonized fermion H. In the orientation with twist ν, the R ground state charge is ν−1/2, and the two low NS charge branches are ν−1/2+s/2, s=±1. The opposite-oriented R ground has conjugate charge −(ν−1/2). These are the standard twisted boundary vertices; cf. [hep-th/0412206v2](https://arxiv.org/pdf/hep-th/0412206) §2 for the general angles and opposite GSO branches, and [SW hep-th/9908142v3](https://arxiv.org/pdf/hep-th/9908142) §5 for precisely the four-ND mass shifts. The internal weights in one plane are exactly
```
h_R = ν(1−ν)/2 + (ν−1/2)²/2 = 1/8,
h_NS = ν(1−ν)/2 + (ν−1/2+s/2)²/2
     = [1+s(2ν−1)]/4.
```
Sum the two ND planes and apply the GSO condition (select the appropriate correlated spin signs). The R internal weight is independent of flux, and the NS light pair has opposite shifts ±(δ_1±δ_2)/2 with δ_i=ν_i−1/2. A separation/Wilson-line momentum in a common orthogonal direction adds the same independent χ² term; it does not multiply the twist shift. Consequently the normalized conformal mass kernel has no F² or Fχ² term, and the mixed R kinetic mass no F dependence. This is a statement about the canonical conformal basis, not by itself an off-shell SWY coordinate result.

There is an analogous useful exact **local primary structure constant** check for the λwμ three-light disk. λ belongs to the unchanged D5 boundary, so its ND boson factor is the identity. For each complex ND plane take w NS charge ν−1/2+s/2, μ opposite R charge −(ν−1/2), and λ charge −s/2. Their sum is zero. The bosonic ND factor contains only the two complementary twists σ_ν and σ_{1−ν}; no third nontrivial twist occurs. In unit-normalized twist two-point and spin-exponential OPE conventions, choose positions w(0), μ(1), λ(∞). The bosonic two-point coefficient is one. The fermion H-exponential three-point coefficient is also one by charge conservation; the same holds for the other ND plane and the unaffected common-direction, ghost and superghost structures. Thus the absolute local three-light primary coefficient has no angle derivative (unlike the three-distinct-twist Yukawa at a brane triangle).

This supplies a canonical angle-derivative diagnostic for the WML correction: the only local coordinate factors in the zero-common-momentum CFT primary cubic vertex come from the changing conformal weights. In fixed local-coordinate germs f_i, the w weight h_w=±J gives a factor |f'_w|^{h_w}=1+h_w log|f'_w|+..., exactly a linear light-state basis/coordinate rescaling for the given cubic chart. Such a rescaling must also change other vertices/source couplings and measure, as in D309–310. Caveats: full oriented RNS operators include cocycle/Chan–Paton phases; they must be compared in a common BPZ-real normalization (one can choose analytic local rephasings but cannot simply assume both relative orientations agree). Disk normalization at nonzero angle and full OSFT cell/propagator subtractions must also be matched. The normalized primary-structure-constant statement is not a calculation of the finite WML Wilsonian coefficient in SWY's fixed off-shell convention. No PCO appears in this three-point (-1,-1/2,-1/2) check.

In particular, these quadratic and cubic light-spectrum checks isolate the remaining primitive source-sensitive mixed quartic term (one physical photon with four w's) and measure/annulus/Goldstino contributions. The four-twist correlator, unlike the two-twist norm, contains nontrivial angle-dependent moduli functions. Its complete off-shell derivative with respect to active flux has not been calculated here.

## 3. Actual obstruction to literal all-state source equivalence

The physical constant gauge field boundary deformation follows by choosing gauge A_i=−F_ij X^j/2 in the supersymmetric boundary coupling. It contains both an orbital term proportional F_ij X^i ∂_t X^j and the fermion spin-current term proportional F_ij ψ^i ψ^j. The formal instanton auxiliary vertex of Billò et al. [hep-th/0211250](https://arxiv.org/pdf/hep-th/0211250), Eqs.3.18,3.21,3.24, consists only of the latter type of spin current; they explicitly note its non-BRST character. It reproduces the leading wDw̄ coupling and gaugino variation but does not constitute the physical constant-flux boundary condition.

This distinction has a concrete linear-order observable effect on the massive intermediate states: physical constant flux changes the bosonic ND boundary condition and hence the bosonic oscillator frequencies (Seiberg–Witten Eq.5.6). A charged single bosonic oscillator of frequency ν or 1−ν on a mixed string has a gap derivative ±1/π in b at b=0. A purely fermionic spin-current deformation cannot change that relative bosonic excitation gap, since the latter operator acts only on the fermion factor of the free worldsheet Hilbert space. Hence the physical flux and the bare auxiliary current are **not literally equivalent boundary operators on the whole massive tower**, even at first order. This is not a proof of a nonzero reduced coefficient: cancellations between oscillator/contact sectors may still implement the auxiliary-only normal form after the complete BV pushforward. But the transfer cannot be inferred merely from the matching light quadratic mass or the gaugino transformation.

At the six-dimensional superfield level this means the higher D9 transverse-derivative spurions are not automatically exhausted by the auxiliary-only F9^{++}. Frozen constant triplet components can often be integrated by parts in harmonic variables (first-wave result), but the worldsheet orbital piece shows why the massive primitive matching of that specific background is necessary. A complete local invariant classification or explicit matching calculation at the required order is still absent.

## Decision

The active source projection, its leading numerical normalization and classical contact are checked, with exact canonical light mass and three-light structure-constant tests. The bare auxiliary/current equality nevertheless fails on massive bosonic oscillators. A physical all-term source transfer theorem or direct massive matching remains needed. No full p0/p1 claimed.
