# D511 — the common dotted current, its actual γ² homotopy and a remaining marked-source boundary

2 January 2027 · OpenAI Dot with independent hostile current/ghost OPE checks. Exact free second-order canonical and doubled-picture identities, actual retained contact, and finite local worldsheet components with their explicit rank-one ghost-cone restriction. **Not** the nonlinear extended quantum master equation, physical gauge volume or half-order result. No specialist review or priority claim.

The finite scalar/Weil cohomology route (D369, D478, D485, D502) needs the actual extended master equation through two rigid supersymmetry ghosts, not just the one-current on-shell theorem. Here the free inhomogeneous γ² gauge contact is calculated in the actual SWY NS/R states, including ghost and exceptional companions. It recovers the earlier ordinary canonical mixed-R rank defect by an explicit small-Hilbert BRST homotopy. The remaining interacting marked source is isolated and has a nonzero local vertical component, at the relative W² order of interest. The word “free” is essential.

Primary sources: SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.11–12), (2.14–26), A.5–13, A.22–29, A.36–44; [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2) §§1,2,4 on doubled pairing and main identities; [Sen 1408.0571v4](https://arxiv.org/pdf/1408.0571v4) on decorated vertices/vertical integration; [Billò et al. hep-th/0511036v2](https://arxiv.org/pdf/hep-th/0511036v2) angled boundary-changing fields. D369 OPEN-CHARGE already established the ordinary R matter rank defect and the angle-induced fractional current. D451/D457/D459 establish related free-source and first-current tests; D474 and D497 address different relative Ramond tower contractions; D485/D486/D508 address actual gauge-source companions. We do not claim priority for the standard supersymmetry algebra or BRST homotopy principle.

## 1. Common charges and the exact free picture homotopy

At zero tangent flux the common D(-1)/D3 charges are the eight dotted Q^- of SWY (2.21). Use the holomorphic boundary currents j=e^(-φ/2) S of (2.12), with contour dz/(2πi). The boundary doubling of the preserved left/right combination yields this common holomorphic current on either boundary segment; an overall current normalization is fixed once for all charges. In free bosonized spin weights the two first plane charges of a dotted field are opposite. For two ten-dimensional spins of the same GSO chirality the number m of unequal plane charges is even; including the two ghost exponentials the leading power is 1−m/2. The simple pole has m=4, hence both tangent charges are opposite and precisely one normal plane charge is equal. The bracket has only a normal ψ term, with tensor proportional to ε_dotted Σ^a_AB (symmetric in the two full supersymmetry labels). No tangent component. The current with mixed NS and R has integer endpoint powers (opposite spin gives the actual simple pole, same spin regular); these are the actual zero-flux mixed GSO residues in D369 OPEN-CHARGE.

For a commuting dotted ghost γ (ghost degree one), define the normalization tensor v_a by the **actual** residue

```
q(γ)=Σ γ_i ∮j_i,
q(γ)^2 = (1/2) Σ γ_i γ_j {q_i,q_j} = v_a P^a_{−1},
P^a_{−1}=∮ e^(-φ) ψ^a .
```

The notation v absorbs the common chosen spin-current normalization and the 1/2 anticommutator convention; no independent rescaling is used elsewhere. For example two bosonized spin weights differing in four planes give the nonzero normal complex fermion residue; the individual cocycle phase is part of v. By SWY A.8, the antisymmetric SU4 two-form Ω=γ_dotted1∧γ_dotted2 is decomposable, so v_a v_a=0. Rank-one γ gives v=0; generic rank two gives a nonzero complex null normal vector. This is the algebraic null direction used in scalar localization, not a real nonzero null vector in Euclidean R6.

The following calculation uses **literal** SWY odd e^±φ cocycle ordering. Q=Q_B, X0={Q,ξ0}. Since the physical integrated j has Qj=∂(cj) and no ηξ singularity, the charge q anticommutes with Q and ξ0. Thus q commutes with X0 and also with local X(z). On the canonical open NS/R state spaces (pictures −1,−1/2) put S:NS→R=X0 q, and R→NS=q. The dual tilde spaces (−1,−3/2) use St:NS→R=q, R→NS=X0 q. Then both squares are exactly v_a X0 P^a_{−1}, and both charges anticommute with Q.

There is a **small Hilbert space** odd ghost-degree minus one operator, picture zero,

```
K^a = ∮ [ ξ0−ξ(z) ] V^a(z),   V^a=e^(-φ)ψ^a .
```

Here the local coordinate contour defines ξ0; the difference is killed by η0. The integrated V has QV=∂(cV). Thus integration by parts, including the derivative of ξ, yields

```
{Q,K^a}
= X0 P^a_{−1} − ∮ [ X(z)V^a(z)+∂ξ(z)c(z)V^a(z) ]
= X0 P^a_{−1} − P^a_0 ,
P^a_0 = + i/√(2α′) ∮∂X^a .
```

Indeed the c∂ξ term in X cancels ∂ξ c in the second term. The only matter constant of −(1/2)e^φ G times e^-φ ψ is **positive** (G crosses odd e^-φ), using SWY A.22, A.26–28. All +2 ghost terms have positive φ powers in this local product. A direct omission of the ∂ξ derivative would retain a wrong ghost term. This is an exact contour identity on the free complex, not merely on physical cohomology.

With χ_ij=(x_i−x_j)/(2π√α′), a normal DD stretched chiral exponential of momentum k_x=(x_i−x_j)/(πα′) has weight α′k_x²/4 and P_0 eigen √α′k_x/(2√2)=χ_ij/√2. The orientation follows from doubling X=X_L(z)−X_L(bar z)+x_right: the e^(ik_x X_L) singularity is −iα′k_x log z/2; crossing the negative real axis gives x_left−x_right=πα′k_x. The CP word Eij goes from left i to right j. On ordinary nonwinding closed states the common left/right square is the difference of chiral momenta, not a normal translation of the physical brane; it vanishes at equal chiral momenta. The pure closed gauge-parameter bracket and mixed induced endpoint phase are different statements.

## 2. Retained exceptional contact and leading gauge normalization

Use the literal canonical pure NS ground packet D508 (with p now any free ten-dimensional Neumann momentum, or T-dual DD separation):

```
Y=c∂ξe^-2φ, U_m=ce^-φψ_m, B=c∂c∂ξe^-2φ,
C=cη, U*_m=c∂c e^-φψ_m, D=c∂cη.
k_m=√(α′/2) p_m, h=2 k² for exp(2ip X_L).
QY=k·U−h B; QU_m=−h U*_m−k_m C; QB=−k·U*−C/2;
QC=−h D; QU*_m=k_m D; QD=0.
```

These are literal orders, not a relabelling c0 U=+U* (in fact c0U=−U*). The exact local K maps are

```
K^a U_m=−δ_am Y,      K^a U*_m=+δ_am B,
K^a C=+U_a,           K^a D=−U*_a,
K^a Y=K^a B=0.
```

Proof: V^a(z) U_m(0) has double pole −δ_am c e^-2φ/z² after odd reorder, and the analogous double pole for U* carries c∂c. Multiply ξ0−ξ(z)=−z∂ξ+...; crossing one c gives −Y, crossing two gives +B. For C,D it is instead the ξ(z)η(0) pole; crossing one or two c gives opposite signs. For Y,B the leading double φ pole contains a repeated ∂ξ and the residue is zero. These are actual exceptional and antifield states, not extra physical W zero modes. With A^a={Q,K^a}, the matrix test gives

```
A^a Y,C,D = −k_a (Y,C,D);
A^a U_m=−δ_am k·U−k_m U_a;
A^a B=−k_a B−U_a/2;
A^a U*_m=−δ_am k·U*−k_m U*_a−δ_am C/2.
```

In particular at k=0 the exceptional B and U* images −U_a/2 and −δ_am C/2 are **nonzero**, even though the translation current has zero eigenvalue. That is why dropping the retained auxiliary or ghost sector does not establish second-order closure.

Writing S_γ²=v·X0P, add −v·K at order γ² to the extended free differential. Its square to this order is v·P0. The same actual map gives −v_a K^a U_m=+v_m Y, hence the rigid open ghost generated by a normal scalar coefficient is +v·tilde x=+2√2 v·χ, using SWY (2.11),(2.25). It cancels the background stretched eigenvalue +v·χ/√2 via the actual leading raw CP gauge generator r=−1/4 calibrated by the identity cube and SWY (2.8–10): their leading raw angle interval −8πi corresponds to true CP angle 2π, i.e. dϑ=−4i dϑ0; dW=i dϑ0 W on E03 gives dW/dϑ=−W/4. This fixes the relative normalization without appealing to a desired cancellation:

```
v·χ/√2 + r (2√2 v·χ)=0 .
```

This compares the derivative of the separated **background** current eigenvalue with the scalar coefficient in the coincident field chart, not the same x simultaneously counted as a background and a fluctuation. It is an actual leading gauge-ghost normalization consistency, independent of choosing the desired half-order answer. An overall supersymmetry or raw BRST sign convention changes these two pieces together. It is not the higher-order rigid period or source map.

## 3. Direct ordinary mixed R defect equals the homotopy

On the canonical mixed NS ground W, P^-1 has only a simple pole (normal ψ has no ND spin contraction), so K W=0. QW only has the mass c∂c term, also with simple P pole, so KQW=0. X0P^-1 W=P0 W.

For the ordinary mixed R ground µ=c e^-φ/2 ΔΘ exp(ik_xX_L), P^-1 has the actual simple pole c Γ^a V_-3/2/√2 from SWY A.41–42. Kµ=0. But Qµ contains the relative η kinetic branch +√α′k_x,b/4 cη e^φ/2 ΔΘ′ (the j_B term −ηe^φG/2 crosses c three times, then uses the normal ∂X plane-wave pole and A.41). In KQµ the ξ part contracts this η, while the P^-1 acting on e^φ times the bottom spin is regular with **minus** Γ^a/√2 (ψ crosses odd e^φ). Hence

```
K^a Qµ=−√α′ k_x,b/(4√2) Γ^aΓ^b µ.
```

This sign and factor independently follow by evaluating X0 of the preceding simple-pole P^-1 µ with SWY A.44: it is +√α′k_x,b/(4√2) Γ^bΓ^a µ. There is no extra constant +2 ghost branch on the ordinary unintegrated c state. The Clifford relation A.5 gives exactly

```
X0 P^-1_a µ = P0_a µ − (1/2) P0_b Γ^aΓ^b µ .
```

For null v and φ=v·P0, the ordinary R square is φ I−(1/2)(vΓ)(P0Γ), whose square equals φ times itself and whose trace is 2φ on the four-dimensional chiral block (when φ≠0 its rank is two). This is exactly the D369 EOM/rank obstruction, now accounted for by the actual BRST homotopy rather than a guessed extra physical zero mode. On the ordinary NS ground it is φ I. At φ=0 do not divide by φ. A polynomial auxiliary completion is possible as in D369, but is not an identification of auxiliary variables with the actual mixed spectrum.

In the dual R tower the homotopy need not be zero either. For example β0(cV_-3/2) has a literal c∂ξ e^-5φ/2 ΔΘ descendant. In P^-1 times it the leading spin/φ pole is order three, and the first −z∂ξ term of ξ0−ξ(z) repeats ∂ξ. The second −z²∂²ξ/2 term gives a nonzero c∂²ξ∂ξ e^-7φ/2 spin-rotated component (magnitude Σ/(2√2) in the corresponding β convention), at the same level. This is an operator on the full dual packet, not a claim that every such state survives G or contributes to a physical trace.

## 4. Actual free seam compatibility, and what it does not give

H=v·K (odd, picture zero) anticommutes with b0 and ξ0 and commutes with L0. V has no bc ghosts, ξ has weight zero, and the zero-mode contour of a weight-one field commutes with L0. Since X0={Q,ξ0}, ξ0²=0 gives [X0,ξ0]=0. Graded Jacobi and A={Q,H}=v·(X0P−P0) then give [H,X0]=[A,ξ0]=0. Similarly the canonical S and its tilde version intertwine G=1_NS⊕X0_R: S G=G St. H intertwines G as well. Neither argument inverts X0. The same operators preserve the **whole level** projector at fixed boundary position; a projection onto only reduced ordinary matter fields need not preserve them.

P^-1 and the normal product ξV are weight-one contour zero modes with BPZ sign minus; ξ0 has BPZ sign plus, and P^-1 is even and commutes ξ0. Hence H has the appropriate BPZ-odd contour convention in the true doubled pairing. The free γ² homotopy can be represented as a cyclic quadratic free BV generator (with all dual states); its ghost-degree minus one matrix and the NS↔R S are off diagonal, so on a finite complete ghost-graded paired regulator their linear free divergence is zero. No claim of convergence of an arbitrary interacting BV trace, or that the physically reduced gauge-fixed measure is this regulator.

Let `P` be the retained whole-level projector and `K0=1−P`. In actual short free sewing (MSV/D451) put

```
H_< = b0 G K0 (1−exp(−T L0))/L0 ,
{Q,H_<}=G K0 (1−exp(−T L0)).
```

Between the appropriate canonical/tilde complexes the grade identity for A={Q,H} reads

```
A H_< = [Q, H H_<]+ H G K0(1−exp(−T L0)).
```

This follows by expanding Q H H_< and using Q H_<+H_< Q. The long complement has exp(−T L0), with the same sign in H times that end contribution. Their sum leaves H G K0, not zero. The full source identity must also supply the retained H G P, whose explicit scalar→Y and exceptional entries above need not vanish. This demonstrates the actual free γ² seam homotopy, but not the cancellation of every **nonlinear** source/vertical seam contribution. Discarding H G P or using a physical-only projector cannot justify the extended identity.

## 4a. The corrected rank-one commuting-ghost premise

The D502 revised scalar cone uses decomposable commuting γ=s⊗t, not an arbitrary rank-two γ. Indeed Sym²(2⊗4)=(3,10)⊕(1,6) (conjugate labels in the opposite SU4 index convention). On the rank-one cone the normal-vector (1,6) tensor vanishes identically: Ω=0, v=0. Therefore the particular contracted P0 and K in §§1–4 are zero there, including the leading γ² rigid ghost shift and the ordinary mixed R defect. The preceding nonzero K entries are the **unrestricted normal-vector components**, not an obstruction on that cone. The rank-one sector instead retains (3,10). For example two identical bosonized spin weights give j(z)j(w) starting at order z−w, because spin 5/4 minus ghost 1/4 equals +1. Its fused operator is e^-φ times five complex fermions, tangent two-form triplet times normal three-form 10. It is a nonzero regular finite-separation tensor invisible to the contour anticommutator. Thus neither free nilpotence on the cone nor vanishing of the simple pole implies absence of every two-current marked physical term.

At generic real finite tangent flux, the D3 spin reflection changes. For two orthogonal tangent-plane angles θ_i=atan f_i, the dotted spin relative phases are exp[±i(θ1−θ2)] (or their common conjugates in the reversed doubling). The common dotted projector persists when θ1=θ2 on the small connected branch, not on a generic active opposite-angle flux; the BCC powers shift by ±(θ1−θ2)/(2π). This is the direct D369 first-angle logarithm: a source mark is not in the undeflected common-current complex. At fixed bosonic tangent F its spin reflection, and the small-flux regular Cayley compensator M=(1−R_dot)/(1+R_dot), act on dotted indices only. For γ_−=s⊗t, the compensating γ_+=(Ms)⊗t has the same normal flavour t and both left/right recombinations remain rank one (even mixed bilinears with this same t have zero normal antisymmetric tensor). This proves preservation of the decomposable cone for the stated fixed tangent spin gluing. It does not prove the physical interaction-dependent source Ward: near inverse poles outside this small-flux branch the formula needs a different chart; varying field-dependent M(F) under the supersymmetry itself brings additional source/Goldstino terms; generic geometric/normal backgrounds need not preserve this simple tensor product. The H4/H7/H8-type nonlinear premises are not consequences of this test.

## 5. The actual two-rigid-ghost marked family and its vertical form

The free identities do **not** construct the complete closed/open SFT source with two rigid ghosts. For one current the local q commutes X, but moving an NS-to-R output into the canonical picture uses an extra X0, which must be taken from the actual inherited PCO family. A contour Ward with all external states on shell does not prove that the resulting lower cell is an actual canonical vertex, nor that its finite collars match. With two currents there can be two such moves and genuine boundary terms. The free contact H is one precise term in that comparison.

A concrete remaining coefficient for the regular raw scalar gauge map of D485/D502 is the c* γ² χ source and its relative W² term. At the free punctures take the actual NSR/RNS gauge parameters
Λ_L=(c j)⊗Ybar, Λ_R=Y⊗(cbar jbar), G=1 and total picture −3/2, with the common phase Λ_L−iΛ_R (D350/D457 and SWY (2.21)). Test the pure Dinst ghost dual D=c∂cη and the normal scalar U_a=c e^-φψ_a. The disk has two open/two closed punctures, dimension 3, total ghosts 6 and pics −5, hence 3 PCOs. Bare φ charge is −6: a horizontal term can have +2,+2,0 or +2,+1,+1; a **one vertical** component has two +2 ghost PCOs; two vertical components vanish. This is the actual ghost antifield, not a scalar antifield or the γc mixed Ward of D485.

The one-vertical component is not identically zero on a local LL sector. Example: D at0,U at1, left current marks z1=2i,z2=2+i and inverse-picture halves w1=−2i,w2=2−i on the double. Two translations of the second closed puncture remove c_z2 and c_w2 (the real/imaginary wedge has nonzero −2i Jacobian). Positive split PCO sites −1,3, and vertical ξ endpoints −2,4, distinct from all punctures. The LL ψ_a S S factor is a nonzero normal spin tensor; choose opposite dotted spins and the normal bilinear allowed by §1. With φ, the j-j and U-j powers become respectively −1 and −1, all other powers integral. The split ghost term of X+2 is −(2∂η_site+∂φ_site+∂b_site)/4 acting on separated η, e^(2φ), b. The five-c/two-b Vandermonde ratio (differentiate c'_D), and three-by-three ηξ determinant (differentiate both inverse-picture ∂ξ and use the ξ endpoint difference), multiplied by the combined rational matter/φ powers, give a nonzero exact modular Gaussian-rational value 664502138 mod 1000000009 under i↦569522298, including the magnitude 1/16 from the two PCOs and stripping a common nonzero spin, base-descent and regroup orientation factor. Replacing endpoint −2 by −3 gives 534980187. This proves nonvanishing of the local numerator, not a physically summed amplitude, and uses no angular or modulus extrapolation.

**At precisely the relative W² grade, two vertical components no longer vanish.** Add the actual W,Wbar mixed pair to this disk: four open/two closed, dimension 5, total ghosts 8, pics −7, five PCOs. Bare φ−8 requires +6; two vertical replacements leave the three +2 ghost terms, allowed. The (unscaled) two rigid closed sources and pure gauge-dual inverse norm preserve the base gauge-source order; the extra raw W² has relative weight two in D485's bookkeeping. This is the actual needed local two-γ ghost-map deformation, not an assertion that it is the only contributing topology.

An explicit allowed LL two-vertical numerator: D0,U1,W2,Wbar4, DD boundary outside the BCC pair; same z1,z2,w1,w2 as above. Choose tangent spin s,−s at the two currents and W,Wbar respectively, with opposite charges in the two tangent planes. Three +2 PCOs at −1,3,5; ξ endpoint differences −2→6 and −3→7. Three base descents remove c_Wbar,c_z2,c_w2. The remaining six-c/three-b Vandermonde ratio, four-by-four ηξ determinant with two endpoint differences, and split derivatives give the nonzero exact residue 561282939 in the same field (magnitude 1/64 from PCOs; common orientation and normal spin tensor stripped). In particular the j-W spin/φ powers are zero or −1 (equal/opposite tangent charges), and the W-Wbar two-twist/spin/φ total power is −2. This explicitly checks the actual mixed twist structure, not a pointlike four-field model. The full two-vertical form is antisymmetric in the endpoint directions; the determinant uses distinct endpoint intervals. At any actual reflected sum its orientations and complementary cells must be included. A raw LL component being nonzero says neither that the reflected sum is nonzero nor that a physical anomaly exists. The finite local chart is not claimed gluing compatible globally.

**Cone restriction of these actual marked tensors.** In both examples the normal matter factor is a single ψ_a and two normal spin fields, proportional to antisymmetric Σ^a_AB. On γ=s⊗t, t_A t_B Σ^a_AB is identically zero, so these explicit vertical components vanish *locally* on the cone. More generally the complete c* γ² χ and c* γ² χ W² rows at zero normal momentum have only one normal SO6 vector χ; W pair and tangent source F carry no normal SU4 representation. Their rotational scalar contraction can pair only the (1,6) portion of γ² with that normal vector, not the (3,10) surviving rank-one branch. Thus these particular tensor rows vanish on the cone in a Spin6-covariant chart even when including horizontal/vertical and reflected family, independently of an integration cancellation. This is a positive selection restriction, not the proof of full second-order Ward: additional normal-spin source/antifield insertions or normal three-form tensors can access the surviving 10; finite interaction-dependent terms in the actual common source family have not been exhausted. In particular a local uncontracted codim2 numerator is not a counterexample to the corrected D502 cone premise.

The exact MSV second-order QME requirement, in a chosen common full BV chart with commuting γ, is the coefficient at γ²:
`(S0,S2)+1/2(S1,S1)+ℏ ΔS2=0`, with the appropriate gauge and source ghosts in S2. The actual term above is one part of S2; free H, EOM and retained partners, cross left/right and closed channels, short/long propagator contact, and the transformed source must match. Even a quantum-consistent heavy pushforward includes the γ² connected cumulant:
`S_eff,2=⟨S2⟩−(1/(2ℏ))⟨S1²⟩_c`
in the e^(−S/ℏ) convention, plus the transported measure/boundary as appropriate. That is not determined by the free affine charge or an ordinary on-shell Ward. We have supplied a concrete free canonical/doubled premise and an actual nonzero local component of the remaining marked family; we have **not** proven the full extended identity required by the scalar theorem, or decided c_half.

## Reproduction

Run `node check_currents.js`: exact finite-field checks of the literal NS Q/K matrix, all SWY Clifford identities, null decomposable commuting γ bilinear, rank-one cone with fixed tangent Spin4 action, and mixed R projector trace/rank polynomial; exact modular split-derivative local vertical residues at actual conjugate complex points. Nonzero modular values certify the corresponding rational functions are nonzero where the chosen denominators are invertible. They are not normalized physical coefficients. The operator/OPE derivations and free sign calibrations were independently hostile checked; the full marked disk/corner and quantum source problem remains open.
