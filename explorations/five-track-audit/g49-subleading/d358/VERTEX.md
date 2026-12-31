# D358 — a wrapped M5 photon vertex and a calculable KK bubble

31 December 2026. Independent native Dot calculation. This is a finite-volume **truncation of the single-brane worldvolume effective theory**, not a physical IIB nonrenormalisation statement. No specialist or independent external model has validated it. The parent orchestrator supplies the separate proper-time cutoff test. No publication or priority claim.

## Decision in advance and exact scope

A viable dual route must compute the same neutral four-photon D⁴F⁴ operator and recover both the tree and leading single-instanton coefficient, in canonically normalised external fields and with the real Euclidean KK measure. The decoupled free abelian tensor multiplet has no photon-dependent self-interaction to sew, and the bulk vertex operators of Compagnin et al. [2612.27028v1](https://arxiv.org/abs/2612.27028) alone do **not** produce the four-open amplitude. They explicitly use the *bulk* superparticle in the M5 background (§2.4), and their companion [2612.31208v1](https://arxiv.org/abs/2612.31208) leaves the four-open modular completion open in §5.2. The required extension already has an explicit worldvolume starting point in Heydeman–Schwarz–Wen (HSW), [1710.02170v3](https://arxiv.org/abs/1710.02170), especially §§2.1,3.1,5.2, and Wen–Zhang (WZ), [2004.02735v2](https://arxiv.org/abs/2004.02735), §§2.3 and 4.1–4.2. I opened the actual editions. Berman [hep-th/9804115v1](https://arxiv.org/abs/hep-th/9804115), §§2–3, gives the nonlinear leading DBI dualisation of the worldvolume two-form on the torus. The scope is the interacting single M5; multiple-brane degrees of freedom are not invoked.

Closest local work: D345 DUAL-DISK (exact four-photon operator in companion eq.(3.21)); D295 SYMMETRY (independent modular and Ward-compatible local deformation); D306 and G49 all-k (leading divisor coefficients and physical normalisation); D356 (finite hard projection is still needed). No new amplitude follows merely from the lower protected R² benchmark. Kill the route as a proof if the compactification/UV limit needs uncomputed same-order contributions. This happens below. A matched truncated amplitude is still a useful independent calculation and diagnostic for specialists, with no breakthrough claim.

## 1. Linear chiral lift, including the full pointwise D345 polynomial

Use a flat Euclidean orthonormal basis on the wrapped two-torus, locally at arbitrary constant shape, and ignore KK external momentum: the physical external D3 gauge field is the zero mode of the M5 tensor. Its linearised relation to the 6D three-form is

```text
H = F∧dy4 + i *4F∧dy5 = F+∧e+ + F−∧e−,
e± = dy4 ± i dy5, e±·e±=0, e+·e−=2.
*6H = −iH, d6H=0  iff d4F=d4*4F=0.
```

This represents the complex Euclidean continuation of the real Lorentzian self-duality equation, not doubling the photon. Reversal of orientation swaps chirality. The third tensor polarisation reduces to a scalar, absent in this photon response. In a coordinate frame on a general torus the orthonormal coframe and the canonical photon normalization include the volume and shape; the product with two of each e± is neutral. This correspondence concerns field strengths / asymptotic states at linear order, not the full interacting PST two-form, external antifield map or full D3 gauge potential.

Set \(T_{AB}(H)=H_{ACD}H_B{}^{CD}\), \(Q_6=T_{AB}T^{AB}\). On unrestricted real 4D two-forms with the above lift let P=F+, M=F−; these skew matrices commute, \(\operatorname{tr} PM=0\), and \(\operatorname{tr}P_iP_jM_kM_l=\tfrac14\operatorname{tr}(P_iP_j)\operatorname{tr}(M_kM_l)\). For \(T\) the 4D block is −8 PM; the torus block is \((P\cdot P)e_+e_++(M\cdot M)e_-e_-\); mixed blocks vanish. Consequently

\[
Q_6=24(P\cdot P)(M\cdot M).
\]

A local Lorentz invariant eight-derivative tensor representative is

\[
U_{AB}=\partial_C H_{ADE}\partial^C H_B{}^{DE},\qquad O_6=U_{AB}U^{AB}.
\]

Write \(\partial_\mu F^\pm=L^\pm_{\mu i}\eta_i^\pm\), \(A_\pm=L_\pm L_\pm^T\), \(S_\pm=\operatorname{tr} A_\pm\). The base block of \(U\) is \(-8\sum_c (\partial_c F^+)(\partial_c F^-)\); both traces give

\[
 O_6=128 S_+S_-+256\operatorname{tr}(A_+A_-).
\]

This is exactly 8 times D345.1 (and therefore \(\Delta_4^{(4,0)}\) restricted to Maxwell first jets equals \(64 O_6\) in the paper's dimensionless field convention). We did not use D345's closure constraints to derive the lifted expression: they are only necessary when identifying it with the given *4D disk representative*. Off-shell field variables must still be matched.

`check_m5_tensor.py` verifies the complete unrestricted 24-variable quartic coefficient identity by permuting exact bounded Gaussian integer tensor-product arrays. This is stronger than testing random waves. The arithmetic is exact: only real and imaginary integers enter, with all intermediate magnitudes many orders below 2⁵³ (complex128 no rounding in these operations). It also verifies 81 chiral four-matrix contractions independently. The disk action normalization/ratio from its eq.(3.22) is tested below.

### Genuine six-dimensional linear on-shell supervertex test

Define \(T_{AB}(H_i,H_j)=\frac12(H_{i,ACD}H_{j,B}{}^{CD}+H_{j,ACD}H_{i,B}{}^{CD})\). On the 10-complex-dimensional chiral 3-form space, the invariant \(T(H_i,H_j):T(H_k,H_l)\) is **fully symmetric under all four arguments**, not only on the 4D zero-mode states. Exact exhaustive verification: each independent basis form is an integer-coordinate 3-form with any triple chosen from coordinates 1,…,5, projected by adding i times its Hodge dual. All 10⁴ entries of the quartic pairing agree under all 24 permutations. This also follows abstractly from the complexified Spin(6)=SL(4) description by symmetric spinors \(h^{AB}\): a scalar polynomial of four such tensors is formed by two epsilon symbols, each receiving one index from every symmetric spinor (otherwise the contraction vanishes); the resulting fully polarized determinant is the only invariant of this purely tensor type. It is nonzero, as shown by Q₆'s reduction above.

HSW §3.1 (30) gives the unique leading four-tensor superamplitude \(\delta^8(Q)\) up to normalisation. Their (33),(34) expresses its four-B component as the square of \(\epsilon_{ABCD}\lambda_{1a}^A\lambda_{2b}^B\lambda_{3c}^C\lambda_{4d}^D\) with symmetrised little-group indices. On shell \(h_i^{AB}=\lambda_{ia}^A\lambda_{ib}^B B_i^{ab}\); therefore \(Q_6\) gives precisely the bosonic polarized determinant in (33). In the dimensional reduction the 6D little-group B++ and B−− become the ± photon, and only two of each yield nonzero amplitude, as their text following (35) records.

For four incoming null momenta, in the expansion of \(O_6\), each pair contraction in the polarized Q₆ is dressed by \((k_i\cdot k_j)(k_k\cdot k_l)\). There are 8 equal pairings for each of the three partitions. Momentum conservation makes these weights s²/4, t²/4, u²/4. Hence the exact general 6D on-shell relation is

\[
\mathcal A_4[O_6]=\frac{s^2+t^2+u^2}{12}\mathcal A_4[Q_6].
\]

The derivative deformation is thus the tensor component of the local linear supervertex \(\delta^8(Q)(s^2+t^2+u^2)\). Supersymmetry annihilates the polynomial multiple just as it does HSW (30), since Mandelstam variables are fixed external kinematics. This does not construct higher-point nonlinear completion, broken-supercharge constraints, curved/bulk couplings or a full quantum contact. It shows directly that neither chirality nor linear 6D Lorentz/supercharge symmetry alone forbids the target operator. There is an independent freedom in its coefficient. Its neutral 4D tensor agrees exactly with the D345 benchmark, not a proxy protected amplitude.

## 2. Supersymmetric sewing of the *massive* KK worldvolume states

WZ §2.3 (31)–(39) reduces the M5 tree amplitudes with external four-dimensional particles, allowing two remaining states with nonzero extra momenta interpreted as massive BPS little-group states. Their four-point leading one-loop result is (65)–(68): tree tensor times s² multiplying a scalar bubble and permutations. §4.2 gives its independent supersymmetric unitarity check in (77)–(80), in explicitly quadratic propagators. Formula (69) recognises the D⁴F⁴ counterterm. Their calculation is for the flat worldvolume DBI theory with d-dimensional integration and coupling stripped, not a physical torus lattice or full string amplitude. Key step: the supercharge gluing on the two cut massless **6D** momenta \(\tilde\ell,\tilde\ell+P\) produces s² independent of the two extra components. At fixed compact KK charge it is the same state sum of the complete tensor multiplet with massive 4D BPS states. Thus it is permissible to replace the continuous two components of loop momentum in this leading-worldvolume bubble by discrete KK momenta and keep the same four-dimensional numerator. This is a different observable than Compagnin's one-loop bulk field insertions. An ordinary free tensor theory alone would give no such interaction: two interacting leading F⁴ / H⁴ vertices are required.

For any nonzero KK charge q and external P sufficiently small, infer the local coefficient at degree eight from

\[
 B_q(P)=\int\frac{d^{4-2\epsilon}\ell}{(2\pi)^{4-2\epsilon}}
 \frac{\mu^{2\epsilon}}{(\ell^2+M_q^2)((\ell+P)^2+M_q^2)}
 =\frac{1}{16\pi^2}\left[\frac1{\bar\epsilon}-\int_0^1 dz\log\frac{M_q^2+z(1-z)P^2}{\mu^2}\right]+O(\epsilon).
\]

There are two identical denominators at zero transfer but nonzero mass. The finite local coefficient is \(-\log(M_q^2/\mu^2)/(16\pi^2)\). Nonzero KK modes may be integrated out at finite torus volume; the q=0 bubble must be retained as the ordinary massless 4D nonanalytic threshold, not Taylor-expanded at P=0. Neither torus UV modes nor nonanalytic matching are removed by hand when applying the physical caveat in §4.

The standard cut integral represents an *ordered* two-state phase space. Summing all q∈ℤ², both signs, and all states on the two arms of an unordered two-particle cut counts each intermediate state twice, including q=0. The unitarity completeness sum for canonically normalized real 6D bosons/fermions on the full KK tower has a common 1/2 factor when it sums both permutations (graded statistics are handled in the state trace). Disc of the scalar bubble itself is the ordered phase-space integral. Thus the canonically normalized unoriented bubble uses 1/2, or equivalently a single representative from each ±q pair for q≠0. WZ's stripped (65),(77) contain no explicit 1/2: use physical unitarity state counting rather than adopt the paper's stripped overall factor. This factor has also been independently requested for hostile audit by the orchestrator. It would have to be changed if inserting a loop expression already counting only unordered intermediate pairs; do not double the state sum.

The inference of the D⁴F⁴ coefficient within the leading worldvolume action is more robust than just computing a cut residue. At one loop the local H6 leading sextic tadpole has at most 6 total derivatives (four external, two internal); it cannot give an eighth-degree external polynomial. Two leading quartic vertices have a degree-eight numerator; removing an inverse propagator costs at least two derivative powers, leaving a polynomial of degree six at most. At fixed KK mass, integrated one-propagator diagrams, once shifted to eliminate P in their denominator, cannot yield eighth-degree external dependence from such a local polynomial numerator. This argument assumes a local covariant representative with polynomial numerators before integration; nonlocal or higher-order interactions outside the leading action evade it. Ask the hostile agent to reject the assumption if appropriate; it is not a proof regarding the full M5/string amplitudes. A supersymmetric compactified counterterm not determined by these cuts could in full theory still add the local D⁴F⁴ coefficient.

## 3. Absolute coefficient and charge Fourier spectrum of the bubble sector

Independently calibrate the physical tensor of the leading D3 Born–Infeld action. With unit canonically normalised field strength \(F\), \(T_3=M_{pl}^4/(2\pi)^3\) in the SWY units \(M_{pl}^2=\tau_2^{1/2}/\alpha'\), the Minkowski quartic Lagrangian is \(((F\cdot F)^2+(F\cdot\widetilde F)^2)/(32T_3)\). For two of each helicity let G=(F₁·F₂)(F₃·F₄). Its four-wave amplitude is \(G/(2T_3)\). Using the standard t₈ trace formula

\[
 t_8 F_1F_2F_3F_4=8\sum_{\text{three cyclic orderings}}\operatorname{tr}F_iF_jF_kF_l-2\sum_{\text{three pairings}}\operatorname{tr}F_iF_j\operatorname{tr}F_kF_l,
\]

and \(F_i=k_i\wedge e_i\), the repeated chiral trace identities give t₈F₁F₂F₃F₄=4G. Therefore the SWY tensor K=t₈e₁k₁…e₄k₄=G/4. The canonical spinor polarisation convention yields G=⟨12⟩²[34]² or its helicity-swapped version; `check_m5_tensor.py` includes an independent normalised spinor contraction check. The physical 4-wave coupling multiplying G is \(c_0=1/(2T_3)=4\pi^3 M_{pl}^{-4}\), so \(c_0 G=16\pi^3 M_{pl}^{-4}K\), in direct agreement with SWY (5.3)'s leading tree term. SWY Appendix A.2 has \(g_{YM}^2=2\pi g_B\) by combining its definitions, consistent with this canonical photon normalisation. This calibrates the convention without relying on an undetermined normalisation of HSW's supervertex or the older schematic t₈ scalar formula. The disconnected centre-of-mass phases in string instanton conventions are *not* being used to fix the M5 calculation.

Take \(M_{m,n}^2=A[(m-n\tau_1)^2+n^2\tau_2^2]\), \(A=4\pi^2/(v_0\tau_2)\) in the local flat wrapped-M5 metric. In the log integral for nonzero Fourier charge k, Poisson sum in m, obtaining

\[
\sqrt{\tfrac\pi A}\!\sum_{n r=k}\int_0^\infty dt\,t^{-3/2}e^{-Atn^2\tau_2^2-\pi^2r^2/(At)}
 = 2\sum_{d|k}\frac{1}{d} e^{-2\pi k \tau_2},\quad k>0.
\]

The signed divisors (n,r) both positive and both negative are independently summed; each integral evaluates to \(e^{-2\pi|nr|\tau_2}/|r|\). No dependence on A survives at fixed τ. The omitted q=0 and any τ-independent additive scheme constant affect zero charge only in this **formal** complete tower. An independent eta-product route uses the identity for the m determinant \(\prod_{m\in\mathbb Z}[(m-a)^2+b^2]\propto 2(\cosh(2\pi b)-\cos(2\pi a))\). The nonconstant shape dependence of the zeta determinant is \(h=\log(\tau_2|\eta(\tau)|^4)\) up to area-dependent constants from the zero mode. Its negative has nonzero Fourier coefficients +2σ₋₁(k) e^(−2πk τ₂). This is the same log-lattice calculation that supplies the R² benchmark but the tensor and worldvolume interaction here are independently sewn.

Combining the two-particle symmetry factor, physical c₀ and bubble integration measure gives the **truncated full tower bubble**

\[
\mathcal A^{\mathrm{KK~bubble}}_{D^4F^4}
=\frac{1}{2}c_0^2\frac4{16\pi^2}K(s^2+t^2+u^2)(-h)
 =2\pi^4 M_{pl}^{-8}K(s^2+t^2+u^2)(-h),
\]

with a zero-charge local constant/threshold prescription still understood. For charge k this becomes

\[
\boxed{\mathcal A^{\mathrm{KK~bubble}}_{k}=4\pi^4 M_{pl}^{-8}\,K(s^2+t^2+u^2)e^{2\pi i k\tau}\,\sigma_{-1}(k).}
\]

Thus unit charge agrees absolutely with SWY (3.16) since \(M_{pl}^{-8}=(\alpha')^4\tau_2^{-2}\); in this model every charge's leading ratio is σ₋₁(k), including 3/2 for k=2, not the printed p(k)/k. Every nonzero Fourier coefficient of this bubble sector lacks any relative √g_B power (indeed lacks all subleading powers). This is not a proof of the physical conclusion. `check_m5_bubble.py` verifies the nonzero coefficients k=1,2,3,4,6 via direct numerical proper-time integration and via sampling the eta product, for two τ₂ and three unrelated scale A values. The exact 1/(16π²), factor 4 and 1/2 calibration agree symbolically; the physical two-state normalization needs the independent audit. There is a second absolutely normalized zero-charge check: the πτ₂/3 part of −h produces \((2\pi^5/3)\tau_2 M_{pl}^{-8}K(s^2+t^2+u^2)\). This equals the disk correction from SWY (5.3) and companion (3.22), namely the DBI tree amplitude times \(\pi^2(\alpha')^2(s^2+t^2+u^2)/24\). The −logτ₂ part is a **candidate** massless-threshold matching term: to identify it beyond this truncation requires treating the q=0 physical amplitude and regulator at a common scale. No third prediction about the full massless one-loop string amplitude is asserted. SWY's printed (5.4) normalisation as written does not algebraically reproduce its (5.1),(5.3),(5.5); use the independently verified tree (5.3) and physical instanton (3.16), not (5.4) as a fitting input.

## 4. Why the exact model agreement does not determine the physical half-order

There are three independent limits and potential confounders.

- The single M5 interacting worldvolume leading effective action is known, but not UV complete. In four-dimensional KK normalization \(T_3^{(M)}=v_0 T_5\) with \(T_5\propto \ell_P^{-6}\); a typical nonzero KK mode has mass squared of order 1/v₀ in the M metric at fixed shape. The loop formula is reliable at finite volume only in a controlled derivative expansion below the M cutoff. The parent's proper-time analysis identifies the nonzero Fourier saddle t~v₀, exactly below the M-theory UV length squared when the torus shrinks. For any fixed UV cutoff, the nonzero Fourier part is not the formal all-mass answer in the IIB limit. Hence unitarity-cut and determinant manipulations on the leading worldvolume amplitude do not justify extending the derivative EFT to the whole tower. For the protected bulk calculation there are additional nonrenormalisation inputs; the companion explicitly excludes this D⁴F⁴ coupling. The observed leading match is a useful stringent test but does not prove uniformity of the UV completion.

- Higher loops cannot be dismissed simply by counting uncompactified external derivatives. In the leading M5 action n-field vertices have n derivatives and coupling \(T_5^{1-n/2}\) for canonical fields. At four external legs, with I internal propagators, V vertices and L=I−V+1 loops, their product is \(T_5^{-(L+1)}\). Canonical KK fields convert this to \(T_3^{-(L+1)}\). Integrating only four noncompact momenta per loop, the net momentum degree (external and massive internal) is \(4L+4\). An eight-derivative coefficient may take powers \(M_{KK}^{4L-4}\) from masses, a relative dimensionless ratio per extra loop \(M_{KK}^4/T_3^{(M)}\sim (\ell_P^2/v_0)^3\), invariant under common Weyl rescaling. This diverges, not vanishes, in the IIB limit. It is a power-counting **allowance**, not evidence of a nonzero term. For example a two-loop chain of two bubbles built from three four-point supervertices has numerator \(s^4\) and is higher derivative; the triangle-type triple four-point graph with two shared edges on the one-photon corners produces successive gluing numerators \(s^2 s_{ab}^2\). On the maximal cut \(s_{ab}=2k\cdot K\) for a null external k and null 6D internal K, so even this graph has further external powers. But collapsed-propagator pieces, massive vacuum integrals from contact vertices, heavy M interactions and higher-loop matching have not been proved to vanish at degree eight. The massless uncompactified argument that extra loops necessarily add external derivatives is insufficient. The presence of compact masses breaks this dimensional inference unless an all-diagram Ward identity is established.

- Independent local higher-derivative interactions are allowed by linearised 6D supersymmetry and gauge symmetry (the precise D⁴H⁴ supervertex in §1). Their full nonlinear and bulk-completed coefficients are not fixed by the leading M5 DBI multiplet. Local UV counterterms in 6D must be carefully distinguished from shape-dependent finite KK contributions from additional massive sectors; a strictly local Lorentz-invariant 6D term on a flat torus cannot arbitrarily depend on the global shape. It would be wrong simply to add an arbitrary shape-dependent function as though it were a six-dimensional local microscopic counterterm. The actual completion *can*, however, produce global shape dependence via loops and wrapping physics. Neither the calculated bubble nor linear SUSY fixes those finite terms. D295's 4D modular deformations remain consistent with the existing restricted data. The target is unprotected and no actual physical additional √g_B contribution is exhibited here.

## What a worthwhile follow-up would settle

The source mapping is now explicit, and the leading Fourier spectrum and tree coefficient are independently calculable without fitting them as a modular ansatz. The sharp remaining question of the dual route is whether a **full physical compactified M5 four-tensor amplitude**, in the specified IIB limit and canonical external-state normalization, has no same-order correction to this KK bubble in the IIB half-order sector. The UV saddle is the decisive obstruction to claiming it from this EFT. Seek a first-principles protection or UV-completion theorem for this particular D-term, or compute the missing compact contributions with a controlled regulator and the correct D3 normalisation. A two-loop compactified local source calculation with the first higher derivative worldvolume vertices might test an explicit nonzero correction if their actual coefficients are available, but no endless diagram-by-diagram extrapolation should be represented as a physical proof. The earlier five-fermion marked-source and hard amplitude matching gaps in D356 are not closed by the present truncation.

This reproduces known leading 4D Born–Infeld worldvolume loop methods (Wen–Zhang) and known torus logarithm (Bachas–Bain–Green et al.); the particular crossed use of the physical four-tensor bubble, compact Fourier continuation and exact normalization is not claimed as novel pending a separate literature audit. The explicit 6D local derivative tensor and its pointwise D345 projection furnish a reproducible technical benchmark. No email or external research publication warranted yet.
