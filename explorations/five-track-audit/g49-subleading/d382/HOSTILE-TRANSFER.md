# D382 — the first multi-loop obstruction to propagating a D3 result by covers

31 December 2026 / 1 January 2027 · independent Dot hostile analysis. **Exact lattice identity and an integrated nonzero defect in a specified regulated reconstructed M5 sector; no determination of the full physical IIB amplitude or of its half-order.** No specialist review. Andrew's proposal to seek greater downstream value motivates the test. The aim is to identify a genuinely stronger physical statement which could multiply the value of a verified charge-one result, rather than attach unsupported conclusions to one number.

## 1. The attractive bridge and its precise premise

A charge-one result at relative √g_B would test a proposed exact D3 modular completion of D⁴F⁴. Strip the same canonical tensor/prefactor as D358. Its candidate scalar is

    E0(τ) = π y/6 − ½ log y + Σ_(k>0) σ_−1(k) (q^k+qbar^k),
    q=e^(2πiτ), y=Im τ=1/g_B.

[SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1) §5 explicitly says an independent mixed axion-dilaton D-term prevents the ordinary protected differential-equation argument. Their leading charge-one result and the corrected all-charge G49 leading data are consistent with E0 but do not determine it. D358 independently reproduces that formal function by a wrapped M5 one-loop lattice bubble; it also establishes that, in the physical shrinking-torus limit, its fixed-charge saddle lies below any fixed eleven-dimensional EFT proper-time cutoff. The actual protected bulk-brane R² counterpart of [Compagnin et al. 2612.27028v1](https://arxiv.org/html/2612.27028v1), (3.22)–(3.25), has this E0, with a neutral anomaly/threshold constant split in (3.26)–(3.28). Its conclusion explicitly proposes higher-loop worldvolume work; it does not derive the unprotected D4F4 exact function.

A possible multiplier of discovery value would be a physically derived cover relation of Hecke type. There is an actual string precedent: [Kiritsis–Obers hep-th/9709058v2](https://arxiv.org/pdf/hep-th/9709058v2), §4 (4.14–15) and §6, organizes **protected** D1-instanton threshold sectors by torus covers and the elliptic genus of a symmetric orbifold. This is a different brane and protected observable, not a derivation for the marked unprotected D(−1)/D3 source. Repo searches `tools/related.py Hecke`, D3 instanton Fourier modular half-order, and Hecke multiplicative charge divisor sum found no matching result; wider D358, D360, D361, D371 and the live D380 dual-ordinary comparison supplied the direct bridges. No mathematical novelty claim.

For a prime p define the normalized Hecke average

    P_p f(τ) = [f(pτ) + Σ_(b=0)^(p−1) f((τ+b)/p)]/(p+1).

The candidate E0 satisfies the affine identity

    P_p E0 = E0 + (p−1) log(p)/(2(p+1)).

The nonzero Fourier k=1 of this equality gives p/(p+1) times E0_p(y/p) = E0_1(y). More generally for index-m covers, the sum over upper-triangular integer matrices of determinant m produces the exact k=1 scaling, and its leading divisor coefficients fix the required eigenvalue. If such a law were established for the actual marked amplitude, a relative half-order B1/A1 propagates as Bm/Am=m^-1/2 B1/A1. In fact the complementary parity agent proves the stronger rigidity: a single exact prime affine law and a suitable L² difference from E0 forces the whole function up to a constant. This follows from the maximal Markov averaging eigenvalue: Jensen equality implies invariance under τ→pτ and dense p-adic translations. Therefore nonzero measured half-order excludes the exact candidate cover law; a zero alone does not prove it. The condition is on the full modular function in one subtraction, not just its asymptotic Fourier series.

The concrete new question here is whether such a cover law can be inferred just from having torus KK lattice momenta in every wrapped M5 graph. The answer is **no**, even for an actual positive scalar kernel in the known two-loop reconstructed sector.

## 2. Exact rank-two obstruction in the simultaneous cover of two loop momenta

Let Λ be the oriented unit-area lattice representing τ, e.g. Λ= y^-1/2 (Z+τ Z) ⊂ R². Its p+1 index-p sublattices L correspond to lines in Λ/pΛ≅F_p², and L/√p has unit area. Their moduli, up to rotation and basis change, are pτ and (τ+b)/p, b=0,…,p−1. This follows from Hermite-normal-form bases of determinant p; this uses the same area on both sides (not a change in the physical torus area v).

For a one-loop momentum vector the number of sublattices containing it is p+1 when it vanishes mod p, and one otherwise. Thus for heat trace

    S_Λ(t)=Σ_(v∈Λ) exp(−π t |v|²),

    Σ_L S_(L/√p)(t) = S_Λ(t/p) + p S_Λ(pt).

This is a direct one-vector proof of the relevant exact cover identity. Mellin integrating yields the usual Eisenstein eigenvalue, its residue/finite-part limit yields the E0 affine law with the neutral log. It is independent of assuming the conjectured D3 amplitude.

Now take the actual two-loop theta momentum lattice factor

    Θ_Λ(U)=Σ_(r,q∈Λ) exp[−(4π²/v)
                      (U11 |r|²+2 U12 r·q+U22 |q|²)],

U real positive definite. In the source D360 LATTICE this is the Gaussian after noncompact four-dimensional loop integration, with r=m1−τ n1, q=m2−τ n2 normalized by √y; the sign convention on n is immaterial. It includes all momentum pairs, not two independent choices of a torus cover. Let R₂(U) restrict the same sum to pairs whose reductions mod p span F_p², equivalently determinant of the two integer coordinate vectors nonzero mod p.

The number of index-p sublattices containing **both** vectors is

    rank modulo p       0      1      2
    multiplicity       p+1    1      0.

Consequently the exact simultaneous cover sum is

    Σ_L Θ_(L/√p)(U) =
       Θ_Λ(U/p) + p Θ_Λ(pU) − R₂(U/p).                 (1)

Proof: before rescaling the sublattice, the rank-zero pairs are in pΛ×pΛ, so their restricted sum at U/p equals Θ_Λ(pU). Rank-one pairs counted once and rank-two pairs omitted; combining these terms yields (1). This is true with a coupled off-diagonal U, not only independent momentum products. For every U>0 and every τ the defect is strictly positive: there is at least one ordered basis pair of Λ, with determinant 1 mod every prime, contributing a positive summand.

This rules out applying the one-vector index-p counting formula independently of interaction structure. On separate independent covers of each loop the rank-two pairs can occur, but those are not the same torus cover of an interacting vertex; the summed momenta at a vertex must live on one lattice. The actual coupled graph could have additional contact/numerator partners canceling a defect. No theorem says they do. The test is noncircular because it derives from integral lattice multiplicities without any conjectured Fourier weights or target half-order.

## 3. Integrated test on the actual reconstructed M5 p10 derivative

D360 LATTICE and D362 NEXT-DERIVATIVE reconstruct, conditionally on their forward-opening and quadratic/contact prescription, the two-loop leading tensor amplitude with a common c,d≥ε regulator. Their p8 constant cancels between O(0) and J² by an exact unimodular change of the two loop momenta. For the **next** p10 coefficient within that already reconstructed sector define a positive F_ε=-O′(0), with its known sign and common λ³δ⁸Q suppressed:

    F_ε(v,τ) = ∫_(c,d≥ε) dc dd ∫₀∞ u du
               (4π)^−4 (det U)^−2 Θ_Λ(U)/(u+g),

    g=cd/(c+d),
    U=[[u+d,d],[d,c+d]], det U=(c+d)(u+g).

These are precisely the D362 derivative obtained after integrating the two outer derivatives by parts, retaining the collapsed contact in the stated graph representation. The integral is finite at fixed positive ε,v and τ by the actual D362 bound. No generic toy box weight is substituted here. The double-bubble chain starts p12 and does not enter this p10 derivative.

Define D_ε(v,τ;p) by the identical positive integral with Θ(U) replaced by R₂(U/p). It is finite by R₂≤Θ(U/p) and D362's Gaussian bound at changed lengths, and strictly positive by (1). Scaling u,c,d together by p or 1/p, the weight plus parameter measure is homogeneous degree −1 (four parameter powers including u, four negative determinant powers, one denominator). Thus integrating (1) gives the **strict defect**

    (p+1) P_p F_ε(v,τ)
       = p^−1 F_(ε/p)(v,τ) + p² F_(p ε)(v,τ)
          − D_ε(v,τ;p),                                  (2)
    D_ε>0.

This comparison keeps common torus area and transports the cutoff consistently; replacing F_(ε/p), F_(pε) by F_ε would introduce another error. Because it compares an actual regulated reconstructed p10 derivative, (2) is stronger than a lattice counterexample with an arbitrary weight. It does NOT claim F_ε is the complete full physical M5 amplitude.

One can also see that this is not just a τ-independent local constant at fixed cutoff. For y≥1, U≥ε [[1,1],[1,2]], with minimal eigenvalue c0 ε, c0=(3−√5)/2. A rank-two pair must have n=(n1,n2)≠0 when represented by m,n∈Z². Extract half the n Gaussian to give

    R₂(U/p) ≤ exp[−2π² c0 ε y/(p v)] Θ_Λ(U/(2p)).

The remaining theta sum is uniformly bounded by C(ε,v,p)(1+y) for y≥1 using shifted one-dimensional Gaussian sums in m (each O(1+√y)) and a uniformly bounded n sum, and U≥c0 ε I. The remaining pure Schwinger weight is integrable by the same estimate as D362 with theta=1:

    ∫₀∞ u du/(u+g)^3 = 1/(2g),
    ∫_(c,d≥ε) dc dd /[cd(c+d)] <∞.

Hence D_ε tends to zero exponentially as y→∞ at fixed ε/v, but is strictly positive for finite shape. It is not a constant on the modular quotient. At fixed ε/v and τ, rescaling the Schwinger variables by v shows D_ε=v^−1 times a strictly positive dimensionless function, like F_ε itself. Neither this nonconstancy nor this scaling supplies a limit after removing the cutoff or matching the omitted UV physics. The limits ε/v→0 and y→∞ cannot be exchanged on this evidence.

At p8 in the D360 representative, the exact O(0)−J² identity cancels *all* rank classes because the unimodular loop-momentum change preserves rank modulo p. Thus there is no Hecke violation demonstrable in that already-cancelled degree-eight sector. At p10 the derivative does not cancel inside this regulated representative. Additional physical source/contact terms or a more elaborate UV completion could change the defect. The result does not determine either the physical D⁴F⁴ half-order or physical D⁶F⁴ ordinary coefficient.

## 4. What is worth pursuing, ranked by how much it could actually change a specialist's calculation

1. **Highest leverage: exact charge-cover law or its physical failure for the marked D(−1)/D3 response.** A physical coefficient C_half≠0 would immediately refute E0 and any exact prime affine cover law in the same subtraction. A physical zero is only the first test, and does not rule out later integer, fractional, logarithmic or higher-charge corrections. To justify multiplying the result to all charges, derive an exact marked isogeny identity or establish degree-specific cancellation of every rank-two defect, including source and exceptional-corner terms. The rank-two arithmetic above gives an explicit diagnostic unavailable from the leading divisor sum. If a complete D3 result proves an exact law, specialists can replace infinitely many unprotected charge calculations by one rigid function. Otherwise the mechanism explains why one-loop/protected arithmetic should not be used as an unprotected theorem. This is an ambitious next calculation, not a claim that a cover symmetry is physically present.

2. **Independent D6F4 and higher derivative test, not an automatic consequence.** D371 predicts the E_(3/2) completion's ordinary coefficient 16π⁵/3 and charge-dependent Bessel terms in its units. D380's actual topology Taylor calculation is conditional on endpoint matching, and its DUAL-ORDINARY proves an incomplete Eisenstein ambiguity changing that neutral power while preserving every conventional weak-coupling instanton asymptotic. Exact Hecke eigenfunction structure would be substantially stronger: for the E_(3/2) prime law the normalized eigenvalue is μ_p=(p^(3/2)+p^(-1/2))/(p+1)>1. The ambiguity H is L²; P_p is a contraction (unit-area Hecke correspondence), so it cannot satisfy P_p H=μ_p H unless H=0. But the two-loop defect (2) is direct evidence that the one-vector proof cannot be exported without the actual interaction completion. A verified correction to the physical ordinary endpoint or a genuinely derived exact law is needed, not stronger faith in modularity.

3. **Useful transfer to wrapped-brane calculations, not unification.** A result can benchmark D0/D4 or M5 normalized sources after full T-duality/torus matching, and the sublattice test is portable to higher-loop momentum sums (multiplicity depends on the rank of *all* reduced loop vectors). The protected R² coefficient is an already known calibration, not a new prediction. D358's cutoff and D362's rank-two derivative show why a small-torus EFT calculation is not a proof of the string coefficient. The same arithmetic cannot imply that string theory is empirically validated, establish a new correspondence for quantum gravity, or produce a feasible laboratory experiment. D361's detectability work already gives only idealized hypothetical resource estimates. The physical benefit would be a sharper benchmark or exact obstruction for specialists computing unprotected brane amplitudes.

No physical amplitude is shown here to violate an exact Hecke law. The strongest output is an exact positive obstruction to one attractive proof of one: the actual reconstructed finite-area regulated higher-derivative sector does not obey the one-vector cover counting absent additional matching. It provides a concrete target for any attempted physical explanation of the charge-one result. No outreach, specialist validation, or breakthrough claim.
