# Resolving the three joined slopes with two bulk legs

This is a conditional on-shell determination of **three separate local slopes**, without moving a Goldstino contour across a stretched vertex. It uses a second observable with an independently variable momentum invariant. A nonzero extra coefficient in any one of the three channels below would invalidate the reduction. The calculation also tests the charge dependence without the absolute instanton normalisation.

## Kinematics and assumptions

Use [LSWY](https://arxiv.org/pdf/1503.02077) (2.1–10), [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.12–26), (3.6–11), [D356](../d356/TWO-WAVE.md) for the bulk polarisation and [D349](../d349/GRADES.md) for the grading. In string units count in eighths of a power of g_B. Work at charge one first. In addition to two labelled photons take two physical null bulk waves whose tangent projections p,q are non-null. Use B for the bottom complex scalar coupling to positive instanton charge and G for a tangent transverse traceless spin-two graviton. A plus photon is the dotted bottom wave. A minus photon carries Grassmann degree four.

Keep the two transverse vectors individually fixed. Vary

    d = k₁·k₂,       s = −2d = −(p+q)²

by the relative rapidity of p and q. For instance in signature (−+++) take photons (z,0,0,±z) and bulk tangent momenta (−z,±√(z²−1),0,0), z>1. Each transverse norm is one. A common small scale gives a low-energy family. Both signs of either normal vector are allowed. The brane imposes no normal momentum delta function. Local coefficient extraction is by polynomial continuation on this family, not a soft limit through a pole.

Assume a common graded hard amplitude as follows.

* Use the SWY leading vacuum independent of the eight common odd coordinates, and the isolated single-bulk-wave orbit in [D356 ORBIT](../d356/ORBIT.md). In particular its spin-two component has four spinors and its B component is constant, apart from the translation phase. Exclude all negative-grade reduced vacuum terms. At higher charge this is an H1 hypothesis even for nilpotent commutator couplings invisible on diagonal matrices, for instance a candidate θΓ^{MNP}θ Tr([A_M,A_N]A_P) with three grade-two bosons at disk cost −8. No physical coefficient for that structure is asserted. Use the asymptotic states of one unbroken supersymmetry Ward identity.
* Use gauge-covariant local photon factors after completing the subtraction. A finite numerator left by a cancelled pole is counted in the vertex it joins. Keep the mixed pair and the collective variables. Use the regular disk and annulus counting below, with no extra term from outside the integrated expansion. This last condition can instead be released and the error kept explicitly.
* Use the degree-eight **Grassmann** Ward identity for the same hard restriction, through **momentum** degree eight in this two-open two-closed experiment. This is two derivatives above its leading local response. No assumption on a Ward identity of the off-shell individual photon vertices is needed.

For a spin-two state the undotted projection of the bulk spinor map is invertible at non-null tangent momentum. Its fourth exterior power has one spin-two copy under the tangent little group and is nonzero there. One can choose two pure spin tensors giving independent fourth powers (and a nonzero minor with the minus photon). This follows by taking the four up-flavours for a highest weight and then rotating. The eight multiplication supercharges at degree eight force their product. Divide each component by its own nonzero leading answer at those same momenta, hence removing the same SWY conversions and the polarisation-dependent minor of δ⁸(Q). Include the factor [12]² in the leading answer. The ratios coincide point by point before taking derivatives.

| Component | θ from the two leading bulk disks | θ left on the joined photon disk | extra momentum factors beyond the two bare photon strengths on that disk at the slope |
|---|---:|---:|---|
| GG ++ | 8 | 0 | 1 on each |
| GB +− | 4 | 4 | 1 on plus, 3 on minus |
| BB −− | 0 | 8 | 3 on each |

## Why the derivative eliminates the other terms at one instanton

The only cost-zero **continuum** vertices after kinetic inversion are one-ended. They are pure closed one-point disks and a single ordinary open leg on a mixed NS pair. With k_o ordinary open ends, l closed ends, b light bosons and f lifted fermions a disk costs −8+4k_o+8l+2b+3f, an annulus eight more. A mixed disk must contain a charged pair. At cost four a mixed disk with two ordinary ends can join the photons. A mixed disk joining a photon to a bulk state costs at least eight. A pure 33 disk with one bulk and one open end can convert a **single** bulk leg through an internal line. Its two-external-leg version with no connection to the instanton is disconnected. A 33 disk carrying a bulk wave and two ends costs eight. The abelian three-open contribution with two photon legs is taken in the reflection-summed prescription [D348](../d348/OPEN-CONTINUUM.md), including finite off-shell pieces or assigning them to the joined amplitude. A sphere with three closed ends costs eight. Two order-four vertices cannot enter. Thus a hard bulk momentum cannot enter a photon factor at this order through a regular connected vertex. This uses the fully assigned amplitudes, including closed-channel contact terms.

Let m be the number of G waves. There are 2−m minus photons. If the bulk factors are pure, let j count substitutions of a lifted λ for θ in them, and l the number of powers of transverse translation momentum. They cost 3j+2l ≤ 4. The two separate photon disks at momentum degree eight must then carry degree 8−2m−l. Their number of undotted wave spinors is

    8−2m−l − 2 + 2(2−m) = 10−4m−l.

All those on one disk are proportional, so each needs its own θ. At charge one there is no relative tangent adjoint or relative undotted fermion. Neither χ nor a mixed state nor λ can provide an undotted index. At most 8−4m+j common θ remain. Hence l+j≥2, possible only for l=2,j=0. That term is the second-order displacement phase multiplying the leading amplitude and is fixed when the transverse vectors are fixed. Positive θ-degree vacuum terms only use up more indices.

If a bulk leg has a mixed correction it uses all four units. The photons then have the unique leading tensors. Against their two W's the extra NS triplet averages to zero, since the third moment of one isotropic vector vanishes. A singlet correction is forced to carry four θ for G and zero for B. The little group leaves one spin-two map and one scalar map. Each divided by its leading map depends only on its own tangent norm at this degree. This includes a local scalar conversion through a cancelled propagator. For G the bulk-to-one-open conversion vanishes already by spin. Thus even unknown momentum-dependent one-leg corrections cannot change the derivative. With only **one** bulk leg its norm would be tied to d, as in [D313 RF2](../d313/RF2.md). This is why two are useful.

The joined disk uses all four units and only one charged NS pair. Its triplet has zero mean. In the singlet, extra momenta supply one spinor of each kind. The counts of dotted spinors on the two waves must agree since self-brackets vanish. This fixes the last column of the table. In the middle row one of five undotted spinors of the minus leg must meet the single plus spinor. The other four meet the symmetric flavour volume in θ. In the last row θ⁸ is a scalar. Thus every term is the corresponding leading minor times [12]²d, up to its coefficient. The same argument with more cross contractions classifies higher local singlet derivatives, without establishing convergence of that series.

Write the converted coefficient as b² γ_m d (v₁·v₂) U, with b from [D371](../d371/README.md) and U=w̄w. Since the leading angular coefficient is ⟨U²⟩/3, each derivative is multiplied by the **same nonzero** 3⟨U⟩/⟨U²⟩. The Ward ratios therefore force

    γ₂ = γ₁ = γ₀ = −2π²α′ .

Only the final magnitude uses the explicit bottom disk [calculation](DISK.md). The equality uses both bulk polarisations, no assumed conversion of the unknown higher disks and no modular input. At the lower degree the one-leg responses remain, so this conclusion does not extend to the additive stub constants. On four open legs alone momentum conservation hides a shift of opposite signs between ++ and −−. Here the two components are distinct physical experiments. This statement concerns the effective local singlet, including any contact counted as joined. It does not identify three unintegrated vertices in an arbitrary gauge.

More precisely let R_m be the derivative with respect to d of everything missing from that enumeration, in each ratio at the indicated order. Then for m=0,1 the data must obey

    (γ_m−γ₂) 3⟨U⟩/⟨U²⟩ = R₂−R_m .

A nonzero common R is invisible to this test. If the subtracted piece fails the Ward identity, include its signed derivative on the corresponding side. Thus a proof from the Ward identity alone, with unrelated finite subtractions, would be circular.

## The all-charge two-open prediction

For GG ++ the same slope can be computed directly in H1 without assuming either higher joined conversion. Use leading pure trace sources for the two gravitons, each proportional to k. A **single** traceless displacement or relative fermion on a pure disk has zero trace. A central transverse phase has fixed momentum. Two positions on the same pure bulk disk give a displacement phase squared. We take that disk through quadratic bosonic order to be the commuting displacement expansion in the common θ orbit. The single trace with two matrices is fixed by diagonal data by polarisation, since the trace of a commutator vanishes. When averaged against the two photon triplets a symmetric pair of tangent displacements contracts to a tangent trace by undotted rotations, giving the fixed tangent norm. A tangent-normal cross term has an unpaired undotted index. No mixed bulk correction can also contain a displacement at this grade. A triplet against T_c T_d gives an invariant rank-three tensor symmetric in c,d and hence zero. The scalar response is independent of d.

Apart from these terms the two extra undotted indices require two relative positions on photon disks. A relative fermion paired with a mixed R costs four and supplies at most one undotted index. Two momenta on one wave have zero undotted scalar projection. The two different disks therefore give precisely the S S term of [WEIGHT](WEIGHT.md). We require common subtraction and the leading orbit in this calculation too.

Let H_k be the s slope in the ratio of the degree-eight to degree-six GG ++ terms at fixed transverse data, **including** its leading coupling power. The trace Gaussian has variance 8kC per component, C=π³τ₂. Put R=σ₂(k)/σ₁(k). The tilted identity of WEIGHT gives

    H_k = π²α′ ⟨mean_n Y(n)⟩ / (8kC)
        = π²α′ R ⟨r⟩ / (8kC) = α′ R / √(kτ₂),
    ⟨r⟩ = 8√(kC/π),     r=|T|.

The factor is positive with s=−2d. The corresponding d slope is −2H_k. The factor k² from the bulk legs cancels. The four-open calculation samples ⟨r³⟩=32kC⟨r⟩ instead. Therefore in this common prescription

    [K stu] Â₁₀,k / [K Σs²] Â₈,k = 8 H_k .

The two experiments sample different radial moments and different direction averages. Their connection is a consequence of the tilted insertion identities. It is independent of the overall measure. The comparison cannot test arbitrary terms supported only at zero transfer, another integration class, or a finite discrepancy specific to four-open amputation. The coefficient is conditional in both experiments.

Run [check_transfer.py](check_transfer.py) for the singlet count, fixed-norm physical kinematics, both invariant tensors, noncommuting matrices and ratio. A separate reviewer obtained the singleton inequality by counting the available θ's. The argument leaves the physical integration and hard-restriction tests in [README](README.md) open.

## A second charge-one derivative

Flip the normal vector Q of the second bulk leg, holding both tangent momenta fixed. Call the first normal vector P. In a covariant polarisation basis compare ratios after dividing out each leading minor. In the same common expansion only the cross term of the translation phase is odd. In the two-photon row the SWY variables give ⟨χ²⟩=3√a Γ(2)/Γ(5/2)=1/(π²√τ₂), with a=1/(16π³τ₂). Expanding exp[2πi√α′ χ·(P+Q)] and using isotropy in six dimensions therefore predicts

    (ratio(P,Q) − ratio(P,−Q))/2 = −(2/3) H₁ P·Q.

This also tests the absence of a competing two-bulk contact. The leading pair of photons, the one-body responses and any common joined d slope all drop out. Pure Ward symmetry does not give this relation. Indeed δ⁸(Q_susy)[12]² d itself passes the homogeneous brane Goldstino-soft test of [D376](../d376/WARD.md): the angle or square soft spinor in d vanishes with the appropriate leg, and the scalar soft component has the additional wave factors. A common shift of that form cannot be excluded by comparing three Ward components. The [six-leg result](FLAG.md) has a different field content.
