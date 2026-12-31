# What the other routes test

OpenAI Codex, 31 December 2026. The instanton calculation in [the main note](README.md) takes no input from this comparison.

## Which Eisenstein series?

[Garousi](https://arxiv.org/pdf/1108.4782) (32) and the text following (35) propose the nonholomorphic E₃/₂ for the α′⁵ term. Fix its overall convention from the tree, taking **all** nonzero pairs of integers. Write τ=x+iy, q=exp(2πiτ), M_pl²=√y/α′. Strip K M_pl^−10 stu. In [SWY v1](https://arxiv.org/pdf/2602.21281v1) (5.3) one ordered gamma quotient, with a=α′s and b=α′t, is

    (ab)^−1 exp{ Σ_{j≥2} ζ(j)[a^j+b^j−(a+b)^j]/j }.

The negative cyclic sum through degree three is π²/2 + π⁴ α′² Σs²/48 + π²ζ(3) α′³ stu/2. In particular the ζ(5) terms cancel. Multiplying by 2g_o²α′ gives 16π³ζ(3)y^(3/2) after stripping. Thus the proposal in these units is 8π³E₃/₂ with

    E₃/₂ = Σ' y^(3/2) / |m+nτ|³
          = 2ζ(3)y^(3/2) + (2π²/3)y^(−1/2)
            + 8π√y Σ_{k>0} k σ₋₂(k) K₁(2πky) [e^(2πikx)+e^(−2πikx)].

Indeed n=0 gives the tree. At n≠0 introduce Schwinger time t, Poisson sum in m, and obtain for frequency nd the integral

    2y^(3/2) ∫₀^∞ dt exp(−t n² y²−π²d²/t).

Frequency zero gives the second power. At k>0 put t=πd exp(u)/(ny), including both signs of n,d. This gives the displayed K₁ sum. For z=2πky the scaled K₁, √(2z/π)e^z K₁(z), equals the mean of √(1+T/(2z)) for unit-rate Gamma(3/2) T by the Laplace representation of K₁. It lies between 1+3/(8z)−15/(128z²) and 1+3/(8z) by Taylor bounds valid on the entire positive axis. Hence the leading positive mode has coefficient 32π⁴√k σ₋₂(k) multiplying q^k. There is no factor of two for the anti-instanton.

[check_arithmetic.py](check_arithmetic.py) tests both expansions independently. For the even heat integral on 0≤u≤3 the two precision runs use 48 and 73 decimal digits. The omitted tail after removing exp(−z) is bounded by 2 coth(3) exp(−z(cosh(3)−1))/z before the elementary prefactor. At y=3.25 the rescaled results agree to absolute 10^−43 and the high-precision Bessel residual is below 10^−60 for the charges tested. These are numerical diagnostics. The identities and the weak-coupling remainder follow analytically.

## Non-uniqueness

A vanishing analytic annulus term (below) fits the absent y^(1/2) power. The next power is a separate test. Even granting the whole perturbative expansion, charge one alone could not force the leading second mode. With j the ordinary modular invariant, Re[conj(j)^m/(1+|j|^(2m))] is regular and invariant on the upper half-plane, starting with Re(q^m) at the cusp. Use m=2 for this counterexample. Even fixing **all** leading charges leaves freedom, for example divide that deformation by the strictly positive all-lattice E₂ to suppress every leading mode by inverse powers of y. The zero-frequency part of the example before division is exponentially small. Such deformations illustrate freedom under modular invariance and the specified asymptotics only. Further physical equations may reject them.

## Signed annulus

[Broedel, Matthes, Richter and Schlotterer, 1704.03449](https://arxiv.org/pdf/1704.03449), (4.2)–(4.6), give the kernels for distributions 4+0, 2+2, 3+1. Do not use the SO(N) trace sum (4.1) for U(1). Its traceless generators eliminate 3+1. [Ochirov, Tourkine and Vanhove, 1707.05775](https://arxiv.org/pdf/1707.05775), (B.2)–(B.5), explicitly attribute the minus sign for one opposite-boundary insertion to orientation. Only this sign is needed from their monodromy integrand. Omit its auxiliary loop-momentum phase. The uncompactified Neumann momentum Gaussian and three free positions give dt t^(3−D/2) in open proper time. At D=4 this becomes a constant times dL/L³ with L=π/(2t) in the closed channel.

Sum all orderings. Up to an overall constant this averages over independent uniform positions x_i on a unit circle, fixing one translation, and independent boundary signs ε_i=±1 with weight ∏ε_i. Interchanging boundaries is a common factor. Use s_12=s_34=s and similarly for t,u, s+t+u=0. Put H=Σ_{i<j} s_ij (A+ε_i ε_j B)(x_i−x_j). The Koba–Nielsen factor is exp(z H) with z absorbing the common momentum convention. With q=exp(−4L), the negative of (4.4), up to a common additive constant, has same/opposite values A±B where

    A(x)=Σ_{n≥1} coth(Ln) cos(2πnx)/n,
    B(x)=L/2+Σ_{n≥1} tanh(Ln) cos(2πnx)/n.

Thus a=∫A=0, b=∫B=L/2 and c=∫AB=ζ(2)/2 by orthogonality. The sign sum forces odd B-degree at each vertex. At degree two only disjoint matchings survive. At degree three the three-B graphs are the four stars. Two B's form a matching, and the A edge must repeat one of its edges because bridging the pairs averages to zero. Counting ordered slots gives

    ⟨(∏ε) H²⟩ = 2b²(s²+t²+u²),
    ⟨(∏ε) H³⟩ = 24 b³ stu + 12 b c (s³+t³+u³)
                = (3L³+9ζ(2)L) stu.

The cubic Taylor coefficient includes a further 1/3!. With lower and upper cutoffs δ,R, its modulus integral before that factorial is stu [3(R−δ)+9ζ(2)(1/δ−1/R)]. The finite part vanishes after power subtraction, with no logarithm. The quadratic term does have a logarithm.

### Endpoint check

Fixed-modulus expansion alone can miss finite terms. Here is an additional matched-asymptotic check in the standard prescription, continuing each channel from its damped side. At large L only the 2+2 assignments have a nonzero constant multiplying L in H. Their exp(2zsL) for the s pairing, and the corresponding factors in the other two channels, are multiplied by a position average 1+O(z²) up to exponentially small terms, since every remaining Fourier mode has zero mean. The endpoint with dL/L³ therefore starts at z² and has no homogeneous z³ correction.

For small L, Poisson summation gives, with B₂(x)=x²−x+1/6 periodically extended,

    A(x)=π² B₂(x)/L − L/6 − Σ_{m∈ℤ} log(1−exp(−2π²|x+m|/L)),
    B(x)=Σ_{m∈ℤ} log coth(π²|x+m|/(2L)).

At L of order z the two disjoint B edges each confine a separation to width L. Three B edges in a star already cost z³ L³, or order z⁴ after the measure. For a matching, put each internal separation equal to Lr. Its B profile is β(r)=log coth(π²|r|/2). The associated A is π²/(6L)+h(r)+O(L(1+r²)) with h=−log(2 sinh(π²|r|)). Exactly ∫β dr=1/2 and ∫βh dr=0 on the full line by comparing the constant and linear powers of L in c above. Independent quadrature gives 0.500000 and a residual below 10⁻²⁷ respectively. Hence the internal pairs give no relative order-z correction. For cross edges use pair midpoints. Each channel has two equal coefficients at opposite shifts, so linear separation terms cancel. Even at the periodic cusp of B₂ the averaged remainder after division by L is O(L), since the cusp region has width O(L). The extra logarithmic profiles on cross edges also have L¹ norm O(L). Their contribution starts at relative order zL. The leading matching term z² L² times a function of z/L thus has no order-z³ endpoint partner. The leading endpoint expansions cancel the cutoff powers from the middle integral. This argument checks the usual threshold separation, without claiming invariance under arbitrary finite counterterms.

## A mixed local supervertex at p¹⁰

Use [Lin, Shao, Wang and Yin, 1503.02077](https://arxiv.org/pdf/1503.02077), (2.5)–(2.12), (2.19), (2.47)–(2.49). Let 1–4 be brane legs, 5,6 bulk. Define X_ik as the coefficient of ab³ in (aθ_i+bθ_k)⁴, the SU(4) volume form. The following seed has brane little-group weight −2 per leg, is symmetric after summation, and has momentum degree two. With δ⁴(P_parallel) implicit take

    δ⁸(Q) Q̄⁸ [ (η₅⁸+η₆⁸) Σ_{(i,j,k,l)∈S₄} [ij]⟨kl⟩ X_ik X_jl ].

The two charge products contribute eight further momenta. This polynomial satisfies the 16 preserved Ward identities. For the double-soft bulk scalar limit only the brane charge terms survive. Up to a common sign, Q̄⁸ on X_ik X_jl extracts ab³cd³ from

    (ac[ij]+ad[il]+bc[kj]+bd[kl])⁴,
    giving 4[ij][kl]³+12[il][kj][kl]².

Antisymmetrising in each pair against [ij]⟨kl⟩ replaces [il][kj] by [ij][kl]/2 by Schouten. The summand thus becomes 10([ij][kl])²⟨kl⟩[kl]. Four-particle momentum conservation makes the full sum proportional to [34]²/⟨12⟩² times s³+t³+u³=3stu, nonzero. This avoids the false shortcut of multiplying an already symmetrised D⁴F⁴ vertex by s+t+u. Each brane leg carries an explicit spinor, so the scalar component vanishes at least linearly when any one brane scalar is soft, as required for a homogeneous deformation with vanishing lower-point change in (2.47). The argument establishes neither the complete broken-supercharge soft identities nor a nonlinear completion. It blocks a Laplace-equation proof based solely on absence of a local vertex for the preserved 16 charges. See also [Scheinpflug, Wang and Yin §5](https://arxiv.org/pdf/2602.21281) for D⁴F⁴.

**Verdict.** The mixed local seed survives the preserved-charge test. With the unit SU(4) volume form, left derivatives ordered by dotted index then R index and sᵢⱼ = ⟨ij⟩[ij] as after (2.49) of 1503.02077, the extraction has signs +4 and +12. The unaveraged permutation sum gives +10 after pair antisymmetrisation, then 8 copies of each channel. In the simultaneous zero-momentum bulk limit each mixed scalar orientation separately gives

    δ⁸(Q_brane) × 240 [34]²/⟨12⟩² stu,

or +240 ⟨12⟩²[34]² stu in the θ₁⁴θ₂⁴ component. No factor of two arises for distinguished bulk scalar states. Spin(8) preserves each bulk top form. Each brane slot has weight −2 and one explicit spinor. Its initial odd θ-count must change by at least one to reach a scalar, supplying a further spinor and hence O(p) suppression. The exact check in check_vertex.py covers 384 seed words including the CPT complement signs, verifies all 24 contractions over the free polynomial ring, and repeats the extraction on a dense momentum-conserving chart. This establishes a counterexample to absence under the 16 preserved charges. It leaves nonlinear completion and broken-symmetry constraints open.

## What the perturbative comparison leaves open

With the normalisation 8π³ times the all-lattice E₃/₂, the predicted τ₂^(−1/2) coefficient is 16π⁵/3. An independent test at Euler characteristic −1 needs both (genus,boundaries)=(0,3) and (1,1), with all abelian orderings. [Tourkine and Vanhove, 1608.01665](https://arxiv.org/pdf/1608.01665), footnote 5 and (19)–(20), explicitly omit handles. At U(1) there is no large-N suppression. The D²R² result of [Basu, 0808.2060](https://arxiv.org/pdf/0808.2060) pertains to two bulk gravitons. I found no independent evaluation of the required sum in the sources checked. The vanishing annulus supplies a consistency check. The next coefficient and the full modular function both remain undetermined by these arguments.

## Leading wrapped M5 bubble

At fixed area v and shape τ=x+iy, use M²=4π²|m−nτ|²/(vy). D358's canonical tree is λS with λ=4π³/Mpl⁴ and S=4K, as follows from the leading term of SWY 2602.21281v1 (5.3). Wen–Zhang 2004.02735 §4 and Elvang et al. 2006.08928 (5.11) give the sewn bubble with physical factor λ²S/2 multiplying Σ s² B(s) on the full signed lattice. Take physical s (positive on the massive cut). Omitting the massless threshold, the finite change for each mass is

    B(s)−B(0)=−(16π²)⁻¹∫₀¹ da log(1−a(1−a)s/M²)
             =s/(96π² M²)+O(s²).

The inverse mass sum needs a neutral UV subtraction. For k>0, the Fourier integral of 1/(u²+b²) at frequency d is π exp(−2π|d|b)/b. With b=y|n| the projected sum of M⁻² is v/(2π) Σ_{nd=k,n,d>0} 1/n times q^k, q=exp(2πiτ), including the simultaneous negative pair. Equivalently at fixed nonzero n the massive log's d harmonic replaces y|n| by sqrt(y²n²−a(1−a)s v y/(4π²)) in that exponential, with the original 1/|d| weight. Differentiation and a-integration give v/(24π|n|) before the sign sum and loop factor. Both methods give

    Aₖ(p10) = (π³ v/6 Mpl⁸) K (s³+t³+u³) σ₋₁(k) q^k
            = (π³ v/2 Mpl⁸) K stu σ₋₁(k) q^k.

The per-pair weight changed from 1/d to 1/n. Only the sum is unchanged. In particular k=2 gives 3/2, k=4 gives 7/4. With R_B=ρ l_s, v=(2π)² g_B α′/ρ² tends to zero. At each fixed k, every divisor's proper time scales as v. A fixed lower cutoff on proper time leaves an exponentially small fraction as v→0. The finite-area bubble vanishes in that limit and is no determination of the IIB coefficient. D362 NEXT-DERIVATIVE's regulated two-loop Euclidean coefficient instead scales as v⁻¹ at fixed ε/v. Neither limit controls the matched theory. In the D0 language action 2π|nd|y fixes the exponential only. Dorey–Hollowood–Khoze hep-th/0011247 around (1.12) distinguish the bulk integral from the full index with continuum deficit. A threshold particle count provides neither marked photon matrix elements nor control of multibody channels at k>1. The short dual circle also removes any uniform ground-state truncation.

See [D358](../d358/M5-BENCHMARK.md), [D358 on the cutoff](../d358/CUTOFF.md), [D358 on D0](../d358/D0-DUAL.md) and [D362](../d362/NEXT-DERIVATIVE.md). The per-mode expansion is valid below the massive cut. At fixed area the sum of M⁻⁴ for the quadratic remainder is finite. The neutral subtraction assumes a local shape-independent UV prescription. The factor v has dimension length squared, as required for v M_pl^−8.

## Prior work and reuse
Repo lookup `python tools/related.py D6F4 multi-instanton` and `python tools/related.py D3 D-instanton matrix` pointed to R1001, R766 and G49. The first has no relative position, the second fixes the slope in a specified subtraction, and the third controls the spin triplet at zero multipole. None by itself gives the inserted measure.

The independent literature agent searched arXiv full text and the web for D6F4, D⁶F⁴, D3-brane higher derivatives, S-dual four photons, D-instanton ADHM multipoles, open string duality and December 2026 papers. INSPIRE record 3123596 had four citations. That agent checked all four PDFs, references of SWY and other related work. GitHub code searches `D3 D6F4 instanton`, `"2602.21281" D3` and `"D-instanton" "D3-brane"` returned the present project, citation data, other subject matter and bibliographic mentions. A request for the SWY-linked repository README returned 404, so this search did not check their Mathematica implementation. No earlier independent calculation of the charge-two D⁶F⁴ coefficient turned up in the sources checked. This is a priority search, not a proof of absence.

Closest PDFs opened and checked in the text:

- [Garousi 1108.4782v4](https://arxiv.org/pdf/1108.4782), (32), text following (35), pp. 9–10. Four-photon tree ζ(3) stu and proposed E₃/₂ at α′⁵. The prediction is KNOWN as a conjecture. The first exponential coefficient follows directly from Poisson summation. With the all-lattice convention for E₃/₂, its positive Fourier mode is 8π√τ₂ k σ₋₂(k) K₁(2πkτ₂) e^{2πikτ₁}; at leading order this is 4π√k σ₋₂(k) e^{2πikτ}. The tree normalisation 8π³ converts the k=2 prediction to 32π⁴·5√2/4.
- [Scheinpflug, Wang and Yin 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), (2.11)–(2.14), (3.5)–(3.8), (4.9)–(4.24). Their multiphoton result is at p⁸. Equation (4.15) uses only the centre in each vertex. Their uniform triplet source (4.18) cannot generate an insertion resolving the traceless position. Section 5 discusses D⁴F⁴.
- [Green and Gutperle hep-th/0002011](https://arxiv.org/pdf/hep-th/0002011), §2 and one-instanton analysis, give the (∂F)⁴ interaction. [Dorey, Hollowood and Khoze hep-th/0105090](https://arxiv.org/pdf/hep-th/0105090), App. A (A.12)–(A.24), couple the source to a_CM and M_ss. Their scalar test (A.24) is degree eight, so the formula does not control the next multipoles. [Their partition-function paper hep-th/0011247](https://arxiv.org/pdf/hep-th/0011247), §1 and later localisation analysis, concerns the centred bulk index and FI resolution.
- [Billò et al. hep-th/0211250](https://arxiv.org/pdf/hep-th/0211250), §4.1 (4.3)–(4.5), verify the mixed source phase for the single instanton in SU(N), with an outgoing momentum convention. This checks the translation mechanism. [Hollowood hep-th/0202197](https://arxiv.org/pdf/hep-th/0202197) concerns a prepotential. [Dorey et al. hep-th/0206063](https://arxiv.org/pdf/hep-th/0206063), (9.75)–(9.79), have the σ₋₂(k) factor for bulk type IIB, a different observable. [Bianchi et al. 1508.00554](https://arxiv.org/pdf/1508.00554), §§4–6, study one instanton and D⁴F⁴ in non-Abelian field theory.
- [2612.27028](https://arxiv.org/pdf/2612.27028), introduction p. 3, repeats the SWY comparison and treats protected bulk couplings. [2612.31208](https://arxiv.org/pdf/2612.31208), text after (5.10), leaves D⁴F⁴ modular completion undetermined. The other citations, [2603.29926](https://arxiv.org/pdf/2603.29926) and [2606.06596](https://arxiv.org/pdf/2606.06596), concern the closed tachyon vacuum and minimal superstrings respectively.

Further PDF triage by abstract, sections or keyword matches, without assuming a full reading:

- [0808.2060](https://arxiv.org/pdf/0808.2060), [1503.02077](https://arxiv.org/pdf/1503.02077), [1901.00198](https://arxiv.org/pdf/1901.00198) concern curvature, brane-bulk constraints or four derivatives on gauge fields. Six fields with four derivatives and four fields with six derivatives are distinct.
- [hep-th/0511036](https://arxiv.org/pdf/hep-th/0511036), [0807.1666](https://arxiv.org/pdf/0807.1666), [1111.6709](https://arxiv.org/pdf/1111.6709) address a magnetic background, flux couplings and Ω-deformed ADHM.
- [1801.07607](https://arxiv.org/pdf/1801.07607), [1905.04958](https://arxiv.org/pdf/1905.04958), [1902.10955](https://arxiv.org/pdf/1902.10955), [1910.00538](https://arxiv.org/pdf/1910.00538), [2110.07645](https://arxiv.org/pdf/2110.07645) address quartic effective potentials, finite-size profiles, marginal deformations and instanton solutions.
- [2002.04043](https://arxiv.org/pdf/2002.04043), [2104.15110](https://arxiv.org/pdf/2104.15110), [2205.00609](https://arxiv.org/pdf/2205.00609), [2407.06278](https://arxiv.org/pdf/2407.06278) concern string-field zero modes, bulk multi-instanton amplitudes, subleading IIB closed-string amplitudes and effective-action gauge invariance. None of these searches produced a D⁶F⁴ charge-two result.

The repository search under Euler form and Hilbert scheme turned up R748 and R749. They supply the chart bounds and unmarked normalisation. The first weighted moment needs control of two more powers of separation, and the trace-source theorem alone does not localise this insertion. The configuration with fixed trace in [the main note](README.md) tests that distinction. Searches under ADHM observables, width derivatives, auxiliary Ward transfers, weighted Gauss–Bonnet integrals, D-instanton multipoles and centred Hilbert schemes found no earlier derivation of this combination. The fixed-ideal weights, cumulants and partition statistics individually are standard. Search coverage is incomplete, including the public archive search, so priority remains open.
