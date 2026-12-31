# D309: can the physical first half-order be closed?

31 December 2026. A second native Dot pass with separate calculations of the bosonic background, Ramond disks, source/IR matching, Ward identities, and prior art, followed by a fresh referee of the Gaussian and BPS reduction. Starting point: [D295, merged #158](https://github.com/andrew-scorchsoft/physics/pull/158).

**Decision: narrowed, not closed.** The physical coefficient is still unknown. The main gain is an exact quotient of the reduced polynomial matching problem, a conditional BPS constraint eliminating the entire cubic bosonic potential up to matched field coordinates, and explicit disk/subtraction diagnostics. None implies the two remaining invariant combinations vanish. Do not report a new physical amplitude or an all-orders protection theorem.

## 1. A coordinate-invariant audit of the reduced polynomial class

Rescale W by sqrt(a), J inversely by sqrt(a), with a=g_s/(16 pi^3). Write r=|W|, z=J·W, s=J², and strip the common leading normalization. Take the reduced three-dimensional measure exp(-r²+z)d³W from D295. Consider a formal order-epsilon correction of the indicated scalar class, epsilon=sqrt(g_s),

    f = A r + B r³ + C r z + D z/r + E r s + F/r.

These are six *combined* coefficient definitions in dimensionless variables, not matched worldsheet coefficients. B contains the sextic action with its exponent sign, C the nonlinear source, E merged source; A,D,F include appropriate measure and contracted vacuum/fermion terms. A direct matching may produce additional tensor/nonlocal structures, and must first establish membership in this class. In particular, it is not enough to keep only the scalar boson terms.

Let M_n be the coefficient of (J²)^n in the unnormalised generating integral. At leading order M_n=pi^(3/2)/(4^n n!). Let m_n=Γ(n+2)/Γ(n+3/2)>0, the radial mean r with weight r^(2n+2) exp(-r²). Direct angular integration gives

    δM_n/(epsilon M_n m_n) = A + (n+2)B + 2n C
      + [2n D + 2n(2n+1)E + F]/(n+1)
      = (p0 + p1 n + p2 n²)/(n+1),
    p0 = A + 2B + F,
    p1 = A + 3B + 2C + 2D + 2E,
    p2 = B + 2C + 4E.

In particular m_2=16/(5 sqrt(pi)), and the physical candidate four-source response *from this class only* is epsilon m_2 (p0+2p1+4p2)/3. This expression uses the unnormalised integral, not an expectation divided by its corrected vacuum. Normalising would discard a physical measure coefficient without justification.

Proof: angular average of z^(2n) is |J|^(2n) r^(2n)/(2n+1). Expansion of e^z supplies 1/(2n)!; replacement by r z has factor 2n, replacement by z/r has additionally I_(2n+1)/I_(2n+3)=1/(n+1), and r J² has factor 2n(2n+1)/(n+1). F/r has the same radial ratio. Gamma recursion supplies the other terms. At n=0 the source factors give zero as required.

Three exact integration-by-parts directions from V=rW, V=rJ, V=W/r are respectively

    (4,-2,1,0,0,0), (0,0,-2,1,1,0), (-2,0,0,1,0,2).

Each gives div V + V·grad(-r²+z); hence its integral vanishes for every J. Inner sphere flux for the last, bounded direction is O(r²), outer flux vanishes by Gaussian decay. The last is a valid infinitesimal IBP, not necessarily an invertible global finite transformation. These independent vectors span the entire common nullspace of the moments: the polynomial has degree two, the rank is three (already n=0,1,2), and the vectors are independent. Thus it suffices to match three invariant combinations, not six scheme-dependent numbers. If one only wants the four-source coefficient, the single displayed linear combination is the target.

Reproducible check: `python explorations/five-track-audit/g49-subleading/d309/check.py` uses symbolic identities and direct angular/radial integration for n=0,...,4. A fresh agent independently derived the same quotient and checked the singular-origin boundary. These are exact diagnostics for the specified reduced class.

## 2. A BPS constraint on the bosonic cubic action

[Maccaferri–Vošmera, arXiv:2103.04921](https://arxiv.org/pdf/2103.04921), section 4 (4.18–21), gives the exact compact D(-1)/D3 BPS mass formula. For k=N=1, stripping the common mass factor, the mass defect is

    1 + sqrt[(1+b²)(1+b'²)] − sqrt[(2−bb')²+(b+b')²].

At (b,b')=(xb0,xb0'), it is analytic, even, and equals x²(b0+b0')²/4+O(x⁴). Their actual string-field potential computation goes only through quartic order, and they explicitly take compact D3 volume 1. Conditional on matching this BPS energy to the same analytic local polynomial action at fixed source (no omitted massless-field vevs or nonanalytic source-only terms), the absence of cubic |J|³ fixes a nontrivial invariant. In dimensionless units evaluate the cubic potential B r³+C r z+E r J², as an exponent correction, at the leading saddle W=J/2. The value is |J|³(B+2C+4E)/8. Thus p2=0. Conversely a pair of coordinate changes W→W+alpha rW+beta rJ removes any such cubic correction satisfying p2=0. This is a statement about the bosonic action, not its quantum weight. The Jacobian changes the other coefficients.

The same conclusion in unscaled variables follows from V=a r²−J·W+d a t r³−j t r(J·W)+κJ²r, t=g_s: the cubic minimum shift is |J|³(dt−2jt+4aκ)/(8a²). If zero, the action is a coordinate deformation W'=W+α t r W+β r J with d=2α, j=α−2aβ/t, κ=−β. This is realizable infinitesimally on w through w'=[1+(α/2)t r+(β/2)J·σ]w. The compact-to-infinite-volume and source-background-to-physical-photon bridge needs proof. At fixed conformal-weight-orthonormal light-state basis, the exact constant-F NS mass trace has no F² shift: the two analytic shifts are opposite arctangents ([Seiberg–Witten hep-th/9908142](https://arxiv.org/pdf/hep-th/9908142) §5). Sym²[(3,1)⊕(1,3)] has no triplet; thus the Hermitian quadratic F² Hessian vanishes, not merely its trace. This only fixes E for that local canonical Hessian, not the complete measure/contact matching. If E=0 and p2=0 in a common scheme, B=−2C, and the four-source response reduces to A−4C+(4D+F)/3. A nonzero A alone is a simple mathematical counterexample to the claim the BPS/Hessian constraints alone imply cancellation. It is not asserted to be a physically allowed independent deformation.

## 3. Source-dependent Ward identity: a precise sufficient theorem

[Green–Gutperle hep-th/0002011](https://arxiv.org/pdf/hep-th/0002011) §§3.16–17, 4.26–28 shows the preserved and broken transformations differ. The preserved dotted supersymmetry changes w into μ; the broken Goldstino charge shifts M'. The four-source bosonic operator is not generically closed under the preserved localization charge. Supersymmetric deformation of the action alone is insufficient.

A stronger sufficient condition not requiring the metric ansatz is an exact, regulator-compatible odd divergence-free Q_J and odd Λ_c with Q_J S_J=0 and Q_J Λ_c=W_c−J_c/2 (dimensionless). If the insertions are purely linear and boundary integrals vanish, ∂_Jc Z=(J_c/2)Z, so Z(J)=Z(0) exp(J²/4). The leading GG source-modified gaugino transformation motivates this relation; the higher physical transformation, measure, auxiliary normalization, source-dependent contacts and Z(0) are not shown. A deformed identity with an extra order-epsilon operator gives an inhomogeneous source response. This is the exact matching target, not an inference from the word supersymmetric.

Counterexample: a finite-dimensional Q-exact convergent toy model, Qx=ψ, Qψ=0, Qχ=D, QD=0, V_a=χ(aD/2+i x), S_a=QV_a. Integrate x,d real, D=d−ix/a0 on a fixed cycle 0<a<2a0. Re S_a=a d²/2+(1/a0−a/(2a0²))x²; Q-integration of total derivatives is valid. Vary a: ∂a S=Q(χD/2), Z constant, but M4/Z=3a² and Z(J)/Z=exp(aJ²/2). A full FI-type translation instead leaves the partition independent of the shift. Therefore no general Q-exactness shortcut fixes the physical fourth moment; it requires the more specific source Ward theorem. This example is a logical test, not a model of the physical strings.

## 4. Explicit Ramond and source-channel matching progress

See [RAMOND.md](RAMOND.md) for the separate calculation of the four-Ramond and WML photon minimal-momentum components. A direct pole integral yields a pure logarithm in cross-ratio subtraction, **not a vanishing off-shell SWY Wilsonian vertex**. SWY Appendix B uses nontrivial plumbing coordinates; the retained zero-mode subtraction leaves a stub-scale logarithm. One has to change all vertices and measure together. The contracted fermion vacuum classes reduce to the F/r term of the displayed class in the stated leading Gaussian conventions, not to zero by saturation.

## 5. Threshold and scheme control

[Lin–Shao–Wang–Yin arXiv:1503.02077](https://arxiv.org/pdf/1503.02077) §3.2, (3.4), proves the two-derivative one-bulk/two-brane gauge coupling (B_(1,2)) is fixed by the bulk cubic coupling; the subsequent RF² coupling vanishes. Hence the simple two-photon + two-photon massless bulk exchange cannot give a one-instanton Fourier component of the p⁸ log through its leading p² sources: the six transverse propagator integral has p⁴ log, but neither p² source has an instanton correction. This is a restriction on that one cut, not all mixed or multi-propagator thresholds. Also the source-only full FI shift would be order one after rescaling; an ordinary D3-only disk is removed from the connected instanton functional and a stretched-mode-free mixed annulus with two photons starts at ordinary g_s. No naive source-only full FI completion may be inserted into the physical leading or half-order amplitude. Complete regulator/BV source matching and massless factorisation must still be checked.

## 6. Final matching decision

The strongest conditional route is now: (i) transfer BPS mass constraint in precisely the physical fixed-source infinite-volume scheme, (ii) evaluate the remaining invariant p0 and p1 (or directly p0+2p1 when p2=0), including Ramond logarithms, annulus, measure, Goldstino source redefinition, and contact/ghost corrections, (iii) establish no other terms or threshold ambiguity contribute at this order. Alternatively prove the exact source Ward identity with normalization. Reduced M0 and M1 are not automatically physical on-shell amplitudes. Prior fourth-order and cubic marginality results ([1910.00538](https://arxiv.org/abs/1910.00538), [2103.04921](https://arxiv.org/abs/2103.04921)) do not supply all these matches. No complete physical half-order calculation or nonrenormalization theorem was found. The separate leading G49 result remains unchanged; no new researcher contact.

### Why lower on-shell amplitudes do not supply the missing two equations

The reduced lifted-moduli Z(0) is not a physical vacuum amplitude: without insertions the eight exact broken Goldstinos are unsaturated. A proof identifying a regulated reduced index and its absolute normalization is needed to fix p0. Two negative-helicity photons can formally supply 4+4 Goldstino actions, but on-shell two-point momentum conservation p₂=−p₁ and p_i²=0 kills the local momentum invariants; off-shell two-point operators can be field-redefinition dependent. Thus no protected physical lower two-point datum was found fixing p1. The protected F⁴ four-point term is a distinct derivative order. This closes a tempting but invalid inference from lower amplitudes.

A prospective route to p0 is to show the corrected finite-dimensional off-shell Q can be put into equivariant doublet coordinates and that every neutral positive-degree action/measure correction is Q-exact (no independent cohomology or boundary term). [Hollowood–Khoze et al., hep-th/0011247](https://arxiv.org/abs/hep-th/0011247) §4 establishes an equivariant charge and Q-exact *matrix theory*, not full OSFT. Their distinction between the bulk and full index on noncompact moduli space is essential. A doublet argument here additionally needs SO(2)-neutrality of any equivariant-scalar term, measure matching, no vacuum constant and no boundary contribution. Even if p0 were fixed this way, p1 remains a nonclosed source insertion. This is an explicit conditional route, not a proof.

Independent checks supplied: `check_referee.py`, `check_fermion.py`, `check_source_ward.py`. The latter verifies the source-coordinate identities through J^24. The Ramond code checks the finite Gaussian contractions, not worldsheet/BV matching.

The Ramond track also verified two exact nilpotent field-coordinate identities (`check_shift.py`), linking the pure mixed Ramond/source pole sectors and the χ-dependent mixing sector. They supply concrete candidate common-scheme cancellation directions, but do not establish that all physical residues match them.
