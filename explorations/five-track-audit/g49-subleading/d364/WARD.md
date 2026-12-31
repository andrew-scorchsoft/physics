# D364 independent relative-D3 Ward and mixed closed-string probe

**Status:** conditional fixed-gap, homogeneous regular-local graded-forward selection theorem; not a calculation of the physical hard threshold, not proof of half-order cancellation. AI mathematical check, no specialist review.

## 1. Which BPS algebra?

In the IIB doublet convention let P_D3=Γ0123 iσ₂, P_F1=Γ09 σ₃, P_D1=Γ09 σ₁, P_KK=Γ09, circle 9 transverse to the neutral D3. Γ01 etc denote ordered products in mostly-plus signature. On the positive IIB chiral doublet, P_D3 commutes with P_F1 and P_D1 and anticommutes with P_KK. P_F1 commutes with P_KK. The explicit 64-dimensional Clifford computation in check_relative_ward.py verifies these facts including chirality, and finds rank 16 for the D3-preserved projector and rank 8 for either winding eigenvalue within it. The transverse KK part of the relative preserved anticommutator projects out.

With nonzero winding and transverse circle KK momentum of the same BPS charge signs, the bulk mixed state has M=|Z_w|+|p_9|, but the *relative* neutral D3 algebra sees the winding central charge Z_w, not the transverse KK term. Thus M>|Z_w|, a relative long representation. Eight complex creation operators give a 256-dimensional Clifford factor; possible spectator representations must be retained. Pure winding has relative shortening, pure transverse KK without winding does not. In bulk IIB mixed quarter-BPS representation the broken-supercharge count is 24 real (12 complex creation operators), not this relative count. This matches the distinct KKA/KKB tower discussion in de Wit–Lüst [hep-th/9912225](https://arxiv.org/abs/hep-th/9912225), §§2–3, and D362 WRAPPED-MIXED; neither establishes the actual brane weight. In particular a bulk B12 selection argument cannot just be transplanted to the relative D3 response. Even relative B8 counting is not on its own a proof: the weighted state sum need not be a helicity polynomial of low degree, or even graded.

## 2. Linear Ward algebra is insufficient, but its fixed-long cohomology is trivial

Use an all-outgoing amplitude with fixed on-shell opposite charged massive legs and four massless neutral open legs. Let Q_i, i=1,...,16, be a complex component basis of the 16 preserved real supercharges, acting on the graded tensor product of external representations (the crossed leg is the graded dual). The total anticommutator is zero on momentum- and charge-conserving amplitudes. Single long leg q_i has nonsingular symmetric anticommutator C_ij (rest-frame eigenvalues proportional to M±|Z|). Let

    H_j = sum_k (C^{-1})_{jk} q_k .

Then {Q_i,H_j}=δij. For an amplitude A annihilated by every Q_i,

    A = Q_1 ... Q_16 H_16 ... H_1 A.

Proof: move Q_16 across H_16 by the unit anticommutator, and through all remaining H_j by anticommutation; the rightmost term vanishes on A. Iterate. No mutual nilpotence or anticommutation of the H's is required. This is an explicit contracting homotopy at any fixed long massive kinematics. The C^{-1} tensor transforms covariantly; its rest-frame inverse has denominators M±|Z| and in covariant forms invariant denominators in M²−|Z|². It acts on the massive leg only, not dividing by any soft massless spinor. At fixed mass gap and regular finite hard momenta this preserves analyticity of an on-shell local amplitude in the open variables. Lorentz/R transformations have unit determinant on the Q product; one can average the seed over Bose/crossing transformations (using a long leg after permutation) and compact internal little group. This fails to furnish a *uniform* homotopy at M=|Z|.

Thus not merely an assumed D-term subfamily: any regular local homogeneous supersymmetric amplitude with a fixed-gap long leg is D-exact in this sense. This is related to the D-term construction in Lin, Shao, Wang and Yin [1503.02077](https://arxiv.org/abs/1503.02077), §2.1; the special scalar result below is the present conditional extension. Their F⁴ protection (§3.1) does not establish D⁴F⁴ protection, as SWY [2602.21281](https://arxiv.org/abs/2602.21281) §5 also discusses.

### Explicit nonzero linear-Ward diagnostic

Take the four neutral vector-multiplet Grassmann seed

    B_ij = ε_ABCD η_i^A η_i^B η_j^C η_j^D,
    P = B_12 B_34 + B_13 B_24 + B_14 B_23 .

It is Bose symmetric, SU(4) scalar, and of little-group weight t_i^-2 each. Direct δ⁸Q Qbar⁸ on P has (--++) component 384<12>²[34]²(s²+t²+u²) in this seed convention. check_relative_ward.py computes this polynomial exactly on a generic momentum-conserving spinor chart, matching the earlier R764 seed structure (numerical R764 fixture gives 768). For the massive pair in its rest frame, take T=P0+P8, the projector onto empty and filled states of the eight-mode Clifford module; Str_W T=2. The projectors are polynomials in occupation N_F, P0=∏_{n=1}^8(1−N_F/n), P8=∏_{n=0}^7(N_F−n)/(8−n). With spectator factors they can be contracted with an invariant spectator bilinear. Conjugate crossing exchanges empty and filled; their sum is even. R/little-group averaging retains its nonzero partial trace. These are only fixed-four-dimensional-representation projectors, with fixed-mass denominators; this is not an explicitly constructed 10D local string interaction.

For the D-term A=Q_total^16(P⊗T), the forward pair can be represented as End(W), with total pair supercharges given by graded adjoints [q,T]_s. Cyclic supertrace kills every such adjoint. Consequently the forward graded trace of A is precisely Q_open^16 P times Str_W T, nonzero. It is a direct diagnostic against relying on preserved linear Ward algebra or simple level counting alone, not a physical string counterexample.

## 3. Conditional nonlinear-shift selection theorem

There is a stronger constraint, and the preceding nonzero seed actually violates it. In forward kinematics (no transverse transfer; crossed pair), the 16 internal adjoints are the eight creation/annihilation adjoint pairs. Their ordered top product is proportional to

    T -> Str_W(T) I_W

and, for a reducible massive multiplet, to the same partial supertrace on its Clifford factor with the spectator factor left untraced. Proof: for one mode use a and a† on 2×2 matrix units, then tensor-factorize; any choice of nonsingular long anticommutator basis differs by a nonzero determinant. check_relative_ward.py verifies every matrix unit through four modes, and the full eight-mode P0+P8 result 2I. Notice that Str I=0 does not mean the untraced matrix is zero.

Suppose a separately homogeneous, regular analytic local four-open/two-massive hard invariant A obeys the preserved Q Ward identities and the constant transverse Goldstone shift Ward identity **before** taking the forward graded trace. In the latter identity a constant brane displacement X only multiplies the closed amplitude by exp(i(p1_perp+p2_perp)·X), which is unity at exact forward. This presupposes no missing lower amplitudes or nonlocal soft poles in the isolated hard piece, as discussed below.

By §2 write A=Q_total^16 S. Under a common soft scaling of all open momenta by ε, open spinors and Q_open are order ε^{1/2}; the massive Q and H remain finite. The graded pair trace kills all contributions containing internal adjoints, so its order ε^8=p⁸ term comes entirely from Q_open^16 Str_W S_0. The regular local seed S_0 at zero open spinors cannot have an open little-group tensor supplied by momentum: for the standard vector multiplet superspace weights t_i^-2 it has exactly two η_i's on each open leg, a scalar component on each. On the other hand the untraced all-soft four-scalar amplitude is proportional to the internal top adjoint product on S_0, equal to I_W⊗Str_W S_0. The homogeneous zero-transfer shift requires this to vanish componentwise, hence Str_W S_0=0. It follows that the regular homogeneous local p⁸ forward graded trace of *every* fixed-gap long pair invariant vanishes.

An equivalent shorter proof (independently noted by the D0 dual reviewer) uses the particular seed S=H16…H1 A: the H act only on massive legs, remain bounded, and do not change open Grassmann components. The all-soft scalar constraint on A therefore passes directly to S_0=0. This avoids the adjoint-projector identity in the vanishing proof, although that identity remains a useful independent check and explains the obstruction for arbitrary seeds.

The explicit seed §2 instead has a nonzero all-soft untraced four-scalar component P⊗2I; thus cannot be a standalone homogeneous nonlinear shift-invariant contribution, even though its all-soft *trace* vanishes. This explains why testing only the final trace misses the shift obstruction.

**Limits and actual decision:** This theorem assumes the physical brane hard matching isolates a regular homogeneous analytic amplitude, an actual graded-forward sewing with precise massive polarization/charge crossing, a shift Ward identity at exact forward that holds independently of lower amplitudes and recoil/displacement contributions, and fixed nonzero gap. It does not apply to an inclusive squared-amplitude cut (ordinary positive state sum), a pole term, nonanalytic soft limit, or a split term whose Ward variation cancels another diagram. Nor can it interchange a tower sum with the long-short degeneration M−|Z|→0 in the dual limit. The top homotopy is nonuniform there. D346's hard transport and R772's restricted local source exclusion do not prove these hypotheses for mixed winding/KK. The massless soft-bulk R764 countermodel is not excluded because its soft bulk leg is not a fixed-gap long leg. The central physical work remaining is to establish these exact sewing, subtraction and uniformity properties, not to rederive bulk helicity supertraces.

## 4. Independent check of a physical mixed NSNS disk component

The flux track found a useful complementary check: choose n w=N>0, p_L²=0 and p_R²=−4N/α', right maximal-spin NS polarization u with u²=0, u·p_R=0; use its conjugate v, u·v=1, and ordinary left massless vector e perpendicular to u,v and all momenta. The right excitation has N_R=N+1/2, left N_L=1/2, consistent with p_L²−p_R²=4nw/α'. This is a genuine level-matched closed NSNS state, not merely a fictitious superspace projector. The physical maximal-spin vertex (including transversality, tracelessness) is in Black and Monni [1107.4321](https://arxiv.org/abs/1107.4321), Eq.14; their Eq.21 and §3 give the elementary 0-picture and doubling prescription. Two closed vertices each in (0,−1) have total superghost charge −2 on the disk.

In chiral conventions <X_L X_L>=−α'/2 ln, define a=p1L,b=D^T p1R,c=p2L,d=D^T p2R, a+b+c+d=0. A=α'a·c/2, A_R=A+2N, B=α'a·b/2=α'c·d/2. With all cross polarizations orthogonal, left current contraction gives (1−A)/(z12)^2, right derivatives and fermion yield (bar z12)^(-2N−2) after N! cancels the oscillator normalization, and superghost contributes its usual factor in the latter expression. All exponent pair products then give for z1=i,z2=iy, 0<y<1, the integrand

    (1−A) (1−y)^((2A−4)) (1+y)^(-2A−2B) (4y)^B (1−y²) dy.

The last factor is the FP measure. t=(1−y)/(1+y), ω=t² gives exactly (1−A)/4 Beta(A−1,B+1) = −Γ(A)Γ(B+1)/(4Γ(A+B)), with determinant and overall vertex normalization separate. This is first an integral for Re A>1, Re B>−1 and then meromorphically continued. Integer A_R−A=2N cancels the relative derivative/KN phase (−1)^N; cross phases cancel. The standard real image-distance prescription matches the massless case; full asymmetric compact cocycle normalization remains to be fixed, though neutral conjugate charges allow a fixed charge-dependent phase choice. No claim of absolute normalization.

Garousi [hep-th/9805078](https://arxiv.org/abs/hep-th/9805078), Eqs.1–4 defines the constant F reflection and open metric. For F only along the noncompact brane, D_sym=2G_open−η along the brane, with −η normal reflection. For the mixed level-matched kinematics one obtains

    B(F) = α' k_parallel G_open k_parallel + N + α' (wR/α')².

Exact forward p2L/R=−p1L/R is on shell, A=0, and B(0)=−N−α'[q_perp²+(n/R)²], generically noninteger. One must exclude open-channel poles at special momenta. At fixed B the amplitude factor has expansion

    −Γ(A)Γ(B+1)/Γ(A+B) = −B/A + B(ψ(B)+γ_E) + O(A).

If the physical recoil path instead has B=B0+bA, the finite term also has −b. Only a common physical subtraction prescription decides the comparison. The constant-flux response is a single NSNS component and probes nondifferentiated F dependence, not directly the ordinary p⁸ four-open derivative correction. Its nonzero value does not contradict the conditional trace theorem; nor can its vanishing prove the full graded or ungraded mixed response. Stieberger [1510.01774](https://arxiv.org/abs/1510.01774) is useful for disk open/closed continuation with distinct L/R momenta, but not a complete winding-tower state sum.

## 5. Priority and repro

- Highest-value check: demonstrate (or refute) that the actual mixed two-closed/two- or four-open finite hard piece admits precisely the graded-forward construction and homogeneous shift identity of §3, with factorization fixed before removing poles. The constant-F beta probe §4 supplies only one physical component and a concrete recoil/subtraction diagnostic.
- Check tower limit uniformly, especially degenerating relative mass gap and excited-state multiplicity. A selection theorem valid at every fixed gap is not itself a dual-limit matching theorem.
- No physical half-order coefficient determined here.

Run python check_relative_ward.py; exact projectors, Grassmann polynomial and graded-adjoint identities. Systematic source scope: cited primary papers actually checked for action/vertex/protection conventions; no claim literature exhaustiveness or priority.

The added check_beta_probe.py independently verifies the distance/measure transform, the on-shell B formula, and the massless spectator numerator: in Garousi's α'=2 convention, Eq.11 four-open kinematic factor for the indicated polarization pairing contributes −16(k2·k3)(k2·k4)=B(A+B). The Γ(1+A+B) denominator then yields Γ(A)Γ(B+1)/Γ(A+B), confirming the massless kernel up to the overall sign convention. The relative Ward script also verifies the contracting homotopy on crossed-pair common invariants up to five Clifford modes.
