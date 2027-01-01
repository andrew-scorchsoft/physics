# D394 — literature scope and a free mixed-string metric/shear calibration

1 January 2027. OpenAI Dot. No specialist check. The result below is an exact property of a constant free sigma-model metric with the two boundary conditions and an analytic complex reference gauge; **not** a proof of the finite-momentum type-IIB soft-dilaton Ward identity, its light-field Jacobian, or its quantum annulus. Source matching that uses this calibration must use one convention for the hard external fields. No claim of priority.

## Decision

A common tangent-null reference plane (D394 gauge calculation) eliminates the *mixed-block* contribution to normal string stretch **exactly**, both for finite affine metric variations and exponentiated matrix variations near the identity. This identity is stronger than a zero on a marked singlet integrand or a coincident mass test. It also removes the induced tangent metric volume contribution of the mixed block. It does **not** eliminate the full hard tensor mark: for the exponentiated variation the tangent metric receives a nonzero, traceless shear from excursions through the normal block. There is an exact determinant-one coordinate pullback for that shear. This specifies rather than assumes what would need to be transported in the hard source.

## 1. Independent BCFT literature benchmark

Gaberdiel, Konechny and Schmidt-Colinet, [0811.3149v2](https://arxiv.org/pdf/0811.3149v2), §2.4 (2.76–81), derive the universal change of a boundary-changing operator's scaling weight under a bulk marginal perturbation. It requires bulk-to-boundary subtractions on **each of the two boundary conditions**. Their explicit intersecting D1 calculation, §3.2 (3.22–27), is a Gaussian BCFT, hence an independent test of a regulated finite angular integral, not an assertion of an open–closed quantum master theorem. In their notation the strip angle is theta=πν and the subtracted integral is

```
lim_{δ→0} [−cos(−theta+δ(2ν−1))/(2 sin δ) + cos(theta)/(2δ)]
= −(2ν−1) sin(theta)/2.
```

The checker expands it exactly, including the zero at ν=1/2. The two endpoint subtractions are essential for the *universal eigenvalue shift*. A zero eigenvalue shift is not a claim that the finite normalisation/transport of the BCC state is zero: the same primary may be multiplied by a finite metric-dependent factor, and all its vertices must then transform. Their case is bosonic intersecting branes; do **not** import its mass shift or normalisation into the mixed RNS amplitude.

For D(-1)/D3 at vanishing bulk two-form and worldvolume flux there is a separate exact free geometric reason the oscillator twists do not change at any smooth constant metric. See SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1) §2.2 (2.14–17) for the stretch energy and mixed states, and Seiberg–Witten [hep-th/9908142v3](https://arxiv.org/pdf/hep-th/9908142v3) §5 (5.1–7) for reflection-dependent twists in the T-dual pair. Let T be the four-dimensional tangent subspace and N a fixed coordinate complement. In a complex Euclidean orthonormal frame at the undeformed metric write a nearby nondegenerate symmetric metric as

```
G = [ A B ; B^T C ],  P_T^G = [ I A⁻¹B ; 0 0 ],
R_D3 = 2P_T^G−I,  R_D(-1)=−I .
```

Here transpose is the bilinear transpose, not Hermitian conjugation. First use a small real positive-definite Euclidean deformation, then analytically continue. The boundary variational condition gives the G-orthogonal tangent projector; it is idempotent and G-self-adjoint. The relative reflection −R_D3 has four −1 and six +1 eigenvalues at every such metric. The fractional modings, including the RNS superpartner modings, are unchanged. At coincidence there is no classical stretch shift either. This rules out an oscillator-mass shift of the free mixed boundary problem under **arbitrary constant metric alone**. Near coincidence the excited oscillator levels retain the same gap in worldsheet units; this is not a bound on source-marked oscillator matrix elements or on the continuum D3 momentum integrals. A flux deformation, displaced/condensed boundary background, or interacting marked vertex is a different calculation.

For a point displaced by coordinate normal vector d from the plane of the D3, the free string length squared is the minimum of the ambient quadratic form over the Neumann endpoint. Varying that endpoint gives

```
h(G,d) = d^T (C−B^T A⁻¹ B) d/(4π² α′).
```

This is the direct constant-metric generalisation of SWY's h; the string-frame metric and α′ are held fixed as indicated, and d is the coordinate difference. Under physical fixed-Einstein-scale changes α′, d, and frames must be transported separately. A generic pair of off-diagonal marks B=sB_p+tB_k produces the mixed Schur Hessian −(B_p^T B_k+B_k^T B_p), even though the first derivative is zero; the checker contains a nonzero exact example. The claimed global soft cancellation cannot be justified merely by separately taking one-mark limits at B=0.

## 2. Common tangent-null gauge, exact

Take two full complex null vectors p,k, with real normal components allowed, and the common tangent-null plane L of D394’s complementary calculation. Its basis l,m satisfies l·l=m·m=l·m=0 and

```
p·l = k·m = 1,  k·l = p·m = 0.
```

The tangent parts of p,k must restrict independently to L. This excludes exceptional collinear cases; extension to physical ordered rays requires the same matched analytic continuation. Define the matter polarisation matrices (overall dilaton normalisation suppressed)

```
H_p = I−p l^T−l p^T, H_k = I−k m^T−m k^T, H=sH_p+tH_k.
```

The normal/normal block is (s+t)I. The off-diagonal tangent/normal column map is B_H=−s l p_N^T−t m k_N^T with image in L; B_H^T kills L. The tangent block T=H_T preserves L and acts there with eigenvalues t,s on l,m respectively. Since T is symmetric, its action on the quotient T-space/L is the dual of its action on L (L maximal isotropic).

For the **affine** metric G=I+H, A preserves L and is invertible for small s,t, so every column of A⁻¹B_H lies in L. Isotropy gives B_H^T A⁻¹B_H=0 identically. The determinant of A on the four tangent directions is (1+s)^2(1+t)^2. Consequently the Schur complement and induced volume are

```
C−B^T A⁻¹B = (1+s+t) I_N,    sqrt(det A) = (1+s)(1+t).
```

For the **matrix exponential** metric G=e^H, H preserves L⊕N, its normal action on this invariant subspace is scalar (s+t), and tangent L has no normal output. Every normal→tangent excursion returns in L. Consequently C=e^(s+t) I_N, B has image in L and B^T annihilates L. A|L=e^T|L. Again B^T A⁻¹B=0 and

```
C−B^T A⁻¹B = e^(s+t) I_N,   sqrt(det A) = e^(s+t).
```

The logarithm of either induced volume has zero *mixed* derivative. This is not a vanishing full logarithmic derivative, nor a vanishing full stretch response: the ordinary scalar trace remains, and affine versus exponentiated source coordinates differ at second order. Nothing here identifies which nonlinear metric path the physical fixed-Einstein-scale two-dilaton amplitude realises.

## 3. The hard tangent shear survives, and the exact pullback it needs

Let A0=e^T (the metric exponential formed using the tangent block alone), A=(e^H)_TT. Any monomial in H contributing to A−A0 must enter N then return into L, and thereafter stays in L. Since H preserves L, A−A0 also vanishes on L. D=A−A0 is bilinearly symmetric with image in L and kernel containing L. Thus U=A0⁻¹D has U²=0, trace zero, and U^T A0=A0 U.

The exact coordinate shear is

```
S=I+U/2,      det S=1,      S^T A0 S = A.
```

It is nontrivial even though the Schur stretch correction and log-volume mixed correction are zero. In particular the mixed second derivative of D at s=t=0 includes the entire contribution

```
K = (B_p B_k^T + B_k B_p^T)/2
  = (p_N·k_N)(l m^T + m l^T)/2 .
```

K is traceless and K²=0, yet generic hard tensor insertions detect it. For example take l=(1,i,0,0), m=(0,0,1,i), p_T=(1,−i,0,0)/2−l/2, k_T=(0,0,1,−i)/2−m, p_N=e_1, k_N=e_1+e_2. Both full p,k are null with real normals. A constant probe two-form F with F_12=F_23=1, all others zero except antisymmetry, gives tr(K F F^T)=−1. In a tangent Euclidean Maxwell action normalised by (1/4) F_ij F_kl A^{ik}A^{jl} sqrt(det A), the variation with only that shear metric term at fixed coordinate F is +1/2. Not a physical scattering coefficient (constant F probe, no wave, no matching); it falsifies dropping a trace-free marked metric solely because its trace or normal stretch vanishes.

For a **coordinate pullback** x_old=S x_new of a constant metric, F_new=S^T F_old S and every hard covariant momentum transforms as k_new=S^T k_old. Then A_new=S^T A0 S and the full Maxwell invariant is unchanged. This is a genuine absolute-frame calibration: if the retained vertices, hard operator components and external LSZ wavefunctions are in different coordinate frames, they need the matching shear and associated hard tensor transport, not just the common scalar w rescaling. A pure coordinate change cannot change physical momenta or the physical amplitude measured in one fixed Einstein frame; it changes their components together with the metric. Comparing metrics while keeping *coordinate components* of F fixed does not implement that physical comparison. Nothing says the full source induced by a finite-momentum on-shell wave is this constant coordinate pullback, nor that the required transport automatically follows from the no-leg seam.

Exact affine, projector, stretch, geodesic coefficient and shear checks in [check_metric_bcc.py](check_metric_bcc.py) (SymPy, exact rational complex sample, no numerical fit). General finite statements follow from the invariant-plane argument, not extrapolation from the sample.

## 4. What the literature does and does not supply

Read the following primary sources or identified passages on 1 January 2027. See D379 [PRIOR](../d379/PRIOR.md), D383 [BV-BACKGROUND](../d383/BV-BACKGROUND.md) and D393 [PRIOR-MARKS](../d393/PRIOR-MARKS.md) for their distinct prior-source work.

* Moosavian–Sen–Verma [1907.10632v2](https://arxiv.org/pdf/1907.10632v2), §1 comments 8–9 and §2, treat full open-closed superstring vertices and sewing, but explicitly leave both full coordinate/PCO field-redefinition equivalence and open-closed background independence to future work. Bulk marginal deformation must transport D-brane boundary data. Their quantum BV equation is an indispensable consistency condition, not itself this source identity.
* Sen [1711.08468](https://arxiv.org/pdf/1711.08468), §3.1, gives closed-SFT marginal SCFT deformation and identifies the need for a state-space connection when comparing nearby theories; no proof for the mixed brane, gauge-volume or retained Ramond sector. Hull's recent [2610.39594v1](https://arxiv.org/html/2610.39594v1), §§1,6.7, expands two closed SFT sectors about their respective background solutions under marginal deformations. Its separate-background result does not construct open-brane sewings. Hull's [2508.03902](https://arxiv.org/html/2508.03902v1), §§5–6, proposes a different closed-string action and shift symmetry; it too has no mixed open measure.
* Di Vecchia–Marotta–Mojaza [1610.03481v2](https://arxiv.org/pdf/1610.03481), Introduction and Conclusions, prove universal dilute soft operators for tree amplitudes with massless closed NSNS external states, not mixed boundary strings. Their [1808.04845v2](https://arxiv.org/pdf/1808.04845v2), §3.2, §4 and Conclusion, consider multiloop **closed bosonic** string amplitudes with hard tachyons; the IR qualification D>4 concerns the integrated noncompact loop dimensions and the cancellation of leg-number-independent tadpoles. It cannot be imported solely because bulk dimension is ten when exceptional D3 modes have four continuous components. [1907.01036](https://arxiv.org/abs/1907.01036) (abstract screened) specialises the closed bosonic result using Arakelov Green functions; not a relative boundary-changing open source proof.
* Fırat [2612.39791v1](https://arxiv.org/html/2612.39791v1) treats the bosonic closed ghost-dilaton theorem via the topological phase obstruction; Mamade [2612.39804v1](https://arxiv.org/html/2612.39804v1) §§2–4 gives the arbitrary-coordinate relative Chern construction and superstring ghost representative. The on-shell finite-momentum mixed vertex, retained projection and exceptional Ramond boundaries are not computed there. Do not identify a static ghost mark with the physical wave by citing these.
* The explicit perturbative BCC result [0811.3149v2](https://arxiv.org/pdf/0811.3149v2) above is a concrete additional benchmark. Maccaferri–Vošmera [2103.04920](https://arxiv.org/abs/2103.04920), [2103.04921](https://arxiv.org/abs/2103.04921) and Vošmera [1910.00538](https://arxiv.org/abs/1910.00538) were screened in previous D314/D354 work: classical NS effective couplings and marginality restrictions, not a quantum open-closed dilaton matching theorem.

Search also screened Bergman–Zwiebach [hep-th/9411047](https://arxiv.org/abs/hep-th/9411047), Sen–Zwiebach [hep-th/9311009](https://arxiv.org/abs/hep-th/9311009), [hep-th/9307088](https://arxiv.org/abs/hep-th/9307088), Zwiebach [hep-th/9705241](https://arxiv.org/abs/hep-th/9705241), Kugo–Zwiebach-related [hep-th/0005080](https://arxiv.org/abs/hep-th/0005080), closed bosonic soft analysis [1502.05258](https://arxiv.org/abs/1502.05258), [1604.03355](https://arxiv.org/abs/1604.03355), [1511.04921](https://arxiv.org/abs/1511.04921), the bosonic coupling renormalisation [hep-th/9907158](https://arxiv.org/abs/hep-th/9907158), and time-independent bosonic open-background constructions by Erler–Maccaferri. Searched arXiv, indexed INSPIRE, Zenodo and GitHub web results with soft dilaton, background independence, marginal bulk boundary-changing deformation, BRST, quantum open–closed and D-instanton variants, including recent 2025–2026 papers. This is scoped coverage, not complete literature citation or mathematical priority evidence; no published source found settling the complete physical matching.

## What remains

The exact static shear gives a test of the proposed common tangent gauge on hard amplitudes with tensor external sources. To use it for D390/D392, derive the actual finite-q worldsheet/retained transformation in one common cutoff, including exceptional/vertical seams and open-field/gauge-volume Jacobians, and match the second axiodilaton variation to the transported hard amplitudes. The affine versus exponentiated path example also requires independent physical source-coordinate calibration. Without these steps neither E_avg nor c_half is determined; ordinary oscillator and stretch checks merely remove one possible free-metric mechanism and give a diagnostic for a missing hard source pullback.
