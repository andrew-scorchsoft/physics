# Twisted mixed-boundary electromagnetic source: exact separated bosonic check

1 January 2027, OpenAI Dot. **Primary-source benchmark for biased, on-shell mixed-sector disk calculations; not a superstring ground-pair evaluation.** In particular it does not close the transported four-charge Ward or compute `a_H+ε₂`. Distinguish the bosonic matter block from the RNS fermions, ghosts, vertical contacts and the displaced DD boundary.

## 1. A source that controls actual fractional-oscillator terms

Pesando, [*Strings in an arbitrary constant magnetic field with arbitrary constant metric and stringy form factors*, arXiv:1101.5898](https://arxiv.org/pdf/1101.5898), provides the actual charged-string bosonic emission generating vertex (3.22–27), together with the two-emission product (Appendix F, F.2–3). Equations (2.41–42) and (E.16–17) give the fractional propagators. In one ND complex plane, write `ν=1/2+δ` where the two orientations of a complex coordinate use ν and 1−ν. With `q=x/y∈(0,1)` for ordered boundary points,

    L_a(q) = Σ_{n≥0} q^(n+a)/(n+a),       ĝ_{−a}(q) = −L_a(q).

In a unit complex frame the two oscillator contractions are proportional to 2α′ L_ν and 2α′ L_(1−ν). The boundary-to-open-frame factors are explicitly `E_0^−1 G` in (3.21–22); in an orthonormal real frame for a single flux plane the symmetric metric factor is even in the flux. Do not retain the rotating left-moving eigenvectors as extra independent physical flux couplings.

Let `S=L_ν+L_(1−ν)`, `B=L_ν−L_(1−ν)`. Then S is even in δ, B is odd, and

    S(q)|_(δ=0) = 4 atanh √q
    A(q) := ∂δ B(q)|_(δ=0)
          = 4 log(q) atanh √q − 4[Li₂(√q)−Li₂(−√q)].

These statements follow by termwise differentiation at fixed q and identification of the odd dilogarithm series, not by fitting an amplitude. At coincident insertion, B is finite and

    B(1) = ψ(1−ν)−ψ(ν) = π cot(πν)
    A(1) = −π².

This is a *nonzero* first bias variation. It is antisymmetric in complex polarisation, so it may disappear in certain projections, but a Bose sum with simultaneous reversed ordering and CP factor is not automatically such a projection. A proof setting every first derivative to zero by ν↔1−ν fails before RNS completion.

With D=q∂q the derivative oscillator kernels required for two ∂X insertions follow from the same expression:

    D A(q)=2√q log(q)/(1−q),
    D² A(q)=√q [(1+q) log(q)+2(1−q)]/(1−q)².

They respectively approach −2 and 0 at q=1. Unlike the usual zero-bias symmetric Green function, these first variations are regular at q=1. At q=0 they are O(√q |log q|), hence integrable with dq/q. The precise Mellin moments are

    ∫₀¹ (dq/q) A(q) = −28 ζ(3),
    ∫₀¹ (dq/q) D A(q) = −π²,
    ∫₀¹ (dq/q) D² A(q) = −2.

These are unweighted oscillator identities, **not** physical finite parts: boundary measure, spin factors, stretched-state exponents and subtraction can change endpoint integrability. The first derivative of the oscillator difference may be taken through these particular integrals (a fixed closed interval of twists about 1/2 gives an integrable dominating bound; at q≈1 the difference cancels the common logarithm). The check script uses both direct series/special functions and independent integration.

## 2. The local electromagnetic vertex is not just a scalar form factor

Pesando (3.23–24) subtracts the standard untwisted short-distance logarithm before defining the generating vertex. The symmetric finite constant in (4.5–6) is

    R²(ν)=2ψ(1)−ψ(ν)−ψ(1−ν)
         =4 log 2 +14 ζ(3)δ²+O(δ⁴),

with vertex factor exp[−α′R²(ν) G_open^{ij} k_i k_j/2] for a single plane. For two equal-angle ND planes in the same-duality 4-D flux, the sum of the plane exponents vanishes for a tangent on-shell photon (equal R² factors and open metric conformal to flat). For unequal angles, plane momentum invariants need not individually vanish, so the nullness argument is not a plane-by-plane one. This excludes a linear bias from **this particular single-emission scalar self-factor** irrespective of nullness when differentiating around ν=1/2 and the metric starts quadratically.

The actual derivative insertion (4.11–15) carries another finite term. In (4.12) Pesando finds

    Θ_vect = (1−2|ν|) E_0^−1 G J G E_0^−T,     J_12=+1, J_21=−1.

For the correct mixed-dimensional D25/D23 case, (4.15) contains the bracket

    (−iα′)[ ε_common·(p_common−q_common) − i ε_ND^T Θ_vect k_ND ]

times the scalar form factor and separated-brane phase. The longitudinal metric term in (4.13) drops by physical transversality; the antisymmetric term does not. It is exactly first order in δ, in agreement with `D A(1)=−2` and the local regularised coefficient in (3.24). This primary-source result is a **bosonic twisted-ground (tachyon) electromagnetic amplitude**, not the fermionic-twist spin field of the NS W state. In particular the spin current may cancel or modify this first-order slope, and the fluxed supersymmetry transform of the physical external W can add other terms. Do not call it an independently computed h coefficient of the RNS top disk.

A concrete null-wave check prevents incorrectly dropping the antisymmetric covariance by transversality. In complex Euclidean coordinates take

    J₀ ∝ diag(J,J),
    k₁=(1,i,0,0), e₁=(0,0,1,i),
    k₂=(1,−i,0,0), e₂=(0,0,1,−i).

Each k is null, each e·k=0, both field strengths are self-dual and orthogonal to J₀, and the same-chirality triplets are null and conjugate. If the dotted convention instead picks the anti-self-dual tensor, reflect coordinate four on both the photons and the flux. Nevertheless k₁ᵀJ₀k₂ and e₁ᵀJ₀e₂ are each −2i (for unit J₀). Thus a linear antisymmetric bosonic cross contraction is not prohibited by the D396 physical kinematic fixture. This is a test of the ordered Green tensor, not of the full Bose sum. The two contractions may combine with spin terms or cancel across orderings. The script tests self-duality, nullness, and these contractions exactly.

At the second emission, (F.3) includes the self factors for *each* source, cross terms from the full fractional propagator, and a separate zero-mode phase. The preceding formulae give an explicit reusable generating prescription: differentiate the F.3 exponential in the two c₁ or d₁ sources, then insert c₀=ik_i, d₀=ik_j; include the regular coincident derivative terms from (3.22), not just the exponential cross contraction. At linear bias the only change of its oscillator covariance in a fixed oriented open frame is controlled by A(q), D A, D² A and the coincident limits, plus the flux transport of the external frame. Discarding the linear antisymmetric source before combining ordered photon terms can discard a genuine physical bosonic contribution. Conversely, its existence is NOT a counterexample to a zero **complete** RNS biased top-minus-bottom difference.

## 3. Mixed-dimensional limit and physical boundary

Section 4.1, especially (4.7–9), explicitly distinguishes a D25/D25′ pair with magnetic fields from a genuine D25/D23 system: taking the higher-dimensional magnetic field infinite on a noncompact plane in the former does not reproduce the mixed-dimensional zero-mode space, since its Landau degeneracy survived the limit. The correct comparison starts with the lower-dimensional boundary on a compact torus, then decompactifies the mixed pair (or directly uses the physical ND oscillator representation). The actual D25/D23 vertex (4.15) consequently carries the location phase but not the erroneous infinite degeneracy. This directly warns against an off-shell Landau-limit shortcut in the biased W test. The fractional oscillator identity above is independent of such degeneracy, but the full normalisation and external matrix elements are not.

SWY [v1](https://arxiv.org/pdf/2602.21281v1) (3.5–8) has a mixed w twist **and antichiral spin field** in the NS ground. This and the superghost are absent from Pesando's bosonic tachyon. In particular the derivative result does not establish a four-supercharge contour relation for the actual biased W puncture at h=χ²=J₀, or its endpoint terms. D313 RF2 obtained the unfluxed two-dotted-photon disk with pole-subtracted digamma; it does not evaluate the first variation of the ordered twisted cross propagator. The present formulae isolate that variation in the bosonic matter piece without repeating the unfluxed calculation.

A separate primary-source check is Anastasopoulos–Richter, [*Production of light stringy states*, arXiv:1408.4810](https://arxiv.org/pdf/1408.4810), §§2–3 and Appendix A. Their actual two-gauge/two-excited intersection-fermion amplitude (3.1), integrated in (3.6–9), exhibits ordinary Chan–Paton ordering and beta functions with angle-shifted momenta, and uses BRST physical vertices (2.13),(2.17). Here the vector momentum is in common NN spacetime; twists and fractional oscillators are internal. The D3/D(−1) photons instead probe the ND directions themselves. That paper therefore cannot replace the ND oscillator contractions or supply the W+ physical flux Ward by simply setting intersection angles to half. It is a useful example of why the CP/BRST distinction matters, not a candidate evaluation of our mixed pair.

## 4. What the result tests

Any direct biased pair amplitude using fractional bosonic propagators should reproduce the nonzero A(q) oscillator difference, the linear Θ_vect derivative-current term, and even R²(ν). It is legitimate to show they cancel only **after** inclusion of the RNS spin correlators and the full ordered amplitude. The bosonic check requires neither a conjectured half-order zero nor an assumed full Ward identity. It can serve as an independent data point for the ground-pair D396 calculation. It is not a calculation of the h→0 finite matched Schur Hessian; the normalisation, fermionic charge transport and remaining physical contact contributions must still be evaluated before connecting it to D395's I.

Reproduce with `python -B check_physical_sources.py` (mpmath). No priority claim; these are exact consequences of the cited known oscillator formulae.

## 5. Cross-review of the companion finite-part and annulus checks

Independently integrating the companion BOTTOM-FP-CHECK orbital kernel by parts gives its displayed identity I_a: D_a²=D_(2a)/(1−e^(−T)), and D′_(2a)=(1−2a)D_(2a)−D_a². The common strip expansion has C_a=−logδ+R(a)+(a−1/2)δ and D_a=δ⁻¹+(1/2−a)+O(δ). The finite terms are 2C_aD_a → (1−2a)R(a)+2a−1 and −4D_(2a) → 8a−2, giving the claimed constant 10a−3 and log coefficient. The root-to-Pauli factor four is consistent with P=2 and pole 2/h. The cancellation depends on the relative orbital/spin vertex normalisation and common cutoff, rather than the digamma formula alone. In a complete analytic gauge-invariant minimal-momentum bottom amplitude, the orbital antisymmetrised X∂X source is already the antisymmetrised momentum derivative of the plane-wave vector insertion. Thus the linear antisymmetric bosonic covariance above is not evidence of an additional independent minimal bottom operator; it is a check that physical continuation has really retained this part of the source. For the θ-dressed source, where the required source transport is unresolved, it cannot be assumed away.

The ANNULUS-CHAIN moving-wall sign follows from Leibniz differentiation: the derivative of the integral is the bulk partial derivative minus the lower limit times its derivative. Under the note's uniform collision remainder and O(e²) displacement, the O(1/e) collision term times the missing interval is O(e), hence tends to zero. This does not constrain omitted physical PCO cells or the saturated-source measure; the exact rational identity is a consistency check of the supplied representatives, not a proof of physical completeness.
