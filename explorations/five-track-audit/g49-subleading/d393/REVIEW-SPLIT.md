# Independent review: split heat versus the physical interior defect

**Decision:** the finite Gaussian split identity, normalized ratio drift, and complementary two-mark cancellation survive. They are exact for a single source-labelled finite density with fixed total covariance and a common complement. Neither identity evaluates the finite physical annulus constant. A split test must retain the enhanced first-mark cross term and distinguish the cutoff collar from a primitive interior insertion. No new physical zero.

## 1. Exact mixed marks (independent check)

Let (T_C=exp(C^{ij}partial_ipartial_j/2)), (H=T_{C_H(b)}W(b+x;J)), (I_a=partial_{x_a}), (S_a=partial_{b_a}-I_a), in affine coordinates. The constant-coefficient heat generators commute, regardless of whether the covariance matrices commute as matrices. Thus
[
 S_aH=P_aH,quad S_aS_bH=(P_{ab}+P_aP_b)H,quad
 P_a=	frac12(partial_a C_H)^{ij}partial_ipartial_j.
]
Here (P_{ab}) uses (partial_apartial_b C_H). Complementary (C_L=C_T-C_H) cancels these terms *when (C_T) is fixed*; for variable (C_T) the full identity gives the corresponding (P^T_a) and (P^T_{ab}+P^T_aP^T_b), not zero. Physical kinetic variations must be included in the common density, source marks or total generator; you cannot merely vary the high covariance and assume a fixed total. At finite positive covariances these are exact normalized Gaussian identities; the polynomial reproduction check uses two variables, nontrivial off-diagonal covariance and mixed background derivatives.

For (R=H_1/H_0) with (H_0
e0),
[
 S_a R=	frac12(partial_aC_H)^{ij}
 [partial_ipartial_jR+2(partial_ilog H_0)partial_jR].
]
The complement evolves (H_0R) divided by evolved (H_0), not (R) alone. A second ratio mark must also differentiate the reference drift. The state spaces, normalization and charge projection must match at both steps. A Gaussian charged-sector and a separately defined neutral-sector effective measure are not by themselves a single source-relative integration.

## 2. Do not test only the squared difference

In an affine background chart,
[
 partial_apartial_b-I_aI_b=S_aS_b+I_aS_b+I_bS_a.
]
Consequently the physical-minus-background second-minus-first log mark in (y), at fixed affine tangent and (Y=ye^s), is
[
 E_{
m phys-bg}=-y^2(S_y^2+2I_y S_y)H.
]
This is not merely (-y^2S_y^2H). The cross term is enhanced by (I_y Q=-2pi Q) for (Q=e^{-2pi y}). A test of the squared split operator alone can miss the term of order (Qsqrt y) altogether, even when the single-mark defect is only (Q/sqrt y).

For the exact scalar fixture (Y=y+x), (C_{
m bad}=C+eta y^{-1/2}-eta Y^{-1/2}), and (A=Q(Y)[1+lambda C_{
m bad}/(1+alpha C_{
m bad})]), direct affine differentiation gives at (x=0)
[
 y^2(I_y^2-partial_y^2)A=Q(y)left[
 -rac{2pietalambdasqrt y}{(1+alpha C)^2}
 -rac{3etalambda}{4sqrt y(1+alpha C)^2}
 -rac{alphaeta^2lambda}{2y(1+alpha C)^3}

ight].
]
A correct complementary mark cancels all terms, not just the last two. This independently gives the same enhanced term as the hard-window counterexample. For the hard normalized integrand the relevant background-minus-insertion two-mark operator is (P_{yy}+P_y^2+2I_yP_y); complement transport must cancel all three. The distinction is consistent with the D391 reference-jet product identity. It does not assume that the actual D3 charge-source mark obeys it.

## 3. A constructive exact *sufficient* finite boundary-source premise

On a finite graph with fixed Dirichlet boundary value (b), let (K) be the positive interior free Laplacian and (v=Kmathbf1) the vector of links to the boundary. The quadratic action is (S_K=phi^TKphi/2-bv^Tphi+b^2w/2). Put all other sector weights (W_k(phi;J_{
m hard})) in a common microscopic integration independently of explicit (b). For (Z_k=int e^{-S_K+Jphi}W_k,dphi),
[
 partial_b Z_k=(L-bw)Z_k,qquad L=vcdotpartial_J .
]
On (R=Z_1/Z_0), the common boundary vacuum term cancels **before** taking derivatives: (partial_b R=LR), (partial_b^2R=L^2R). This is an exact finite-source identity for the free-amputated integrated interior scalar insertion (mathbf1^TKpartial_J). It follows constructively from a concrete microscopic boundary realization, rather than merely imposing equality of marks. Multiple affine directions work with constant (K).

If (W_k) has explicit boundary dependence, the exact additional defect is
[
 B=Z_0^{-1}int e^{-S_K+Jphi}(partial_b W_1-Rpartial_b W_0)dphi,quad
 (partial_b-L)R=B,quad
 (partial_b^2-L^2)R=(partial_b+L)B.
]
The independent two-site Gaussian test verifies both identities and a boundary-dependent counterfixture. This supplies a concrete target for a finite regulator construction: prove that all bulk, boundary, measure, charge, zero-mode and hard-source dependence is inside (W_k) as a function of the dynamical field, with no separate explicit (b). Or compute (B). Interactions crossing boundary edges, variable kinetic terms and boundary charge weights can obstruct that premise. The free-amputated integrated insertion is not automatically the physical renormalized on-shell soft scalar LSZ limit; show the translation to LSZ, exception subtraction, Page charge and ordered limits separately. No physical claim is made by the finite graph.

## 4. D390 collar versus interior: direct independent check

D390 live RHO-PARTNERS uses (x_w=(
ho/C)Rw, R=w^dagger w, C=pi^3/g_B), with four real (w) components. Its divergence is indeed (6
ho R/C), while (delta R=2
ho R^2/C). After the fermions are saturated, the row labelled (n) has radial density proportional to (R^{4+2n}e^{-hR-aR^2},d^4w,d^6chi), (h) proportional to the squared transverse radial coordinate. Full variation of density gives the insertion
[
 rac{
ho}{C}{(14+4n)R-2hR^2-4aR^3}.
]
Integration of the (h) weight (h^2dh) implies (langle hR^2
angle_n=3langle R
angle_n). The remaining density (R^{2n+2}e^{-aR^2}dR) gives (alangle R^3
angle_n=(n+2)langle R
angle_n). Thus the total coefficient vanishes independently for every (n). This confirms D390's radial partner cancellation under complete change-of-variable transport and decaying boundary behavior. It is coordinate invariance, **not** a proof that an interior annulus contribution is a transported collar term.

For an independent compact-interior mark (delta(-S_D)=k g_B R), D390's units give normalized response ((4pi^{3/2})k m_n/sqrt y), (m_n=Gamma(n+2)/Gamma(n+3/2)). For (n=2), the prefactor is (64pi k/(5sqrt y)). Its contribution to the enhanced second-minus-first defect is (-256pi^2 k/5) in the normalization of D390, **provided** the same one-mark/local family has no independent double or mixed mark at enhanced order. This is precisely a possible nonzero (B)-type term in the boundary lemma; it is not bounded by the vanishing collar sum.

Protected lower rows can solve (k) only if the *marked*, not merely unmarked, protected physical amplitudes are known in the same subtraction/reference, and their completeness identifies one common interior (k) and one common closed-leg coefficient (c). Write the most general additive deviations from that restricted ansatz as (k+2c+e_0=0), (k+c+e_1=0). The physical top row is then (k+e_2=e_0-2e_1+e_2). Zero for both lower rows alone does not force the observed target zero: the second difference of residual terms must be shown to vanish. An explicit purely marked term (Q(Y)kappa s/sqrt y) changes the single-mark derivative and its enhanced two-mark defect while vanishing at (s=0) for every (y); no unmarked reference or protected-row coefficient can detect it. A ratio normalization cancels a common *field-independent* multiplicative factor, not in general a common field-dependent radial insertion: its derivative is a covariance with the ratio, and the mixed stretched (R) field need not even exist in the neutral sector.

**Actionable direct checks:** (i) independently compute the one-dilaton lower protected rows (and their reference derivatives) in exactly the same two stub sections and include contacts, holding the finite section and charge normalization fixed; derive the equality of interior annulus (k) across rows from the actual vertex, rather than extrapolate from unmarked lower amplitudes. (ii) Change the collar radius or parameter (
ho) in both sections. The complete transported row insertion above must cancel for each (n), while a genuine primitive interior (k) must be invariant under a purely collar change *after all overlapping-region terms have been assigned to a common subtraction*. A drift signals a missing term; invariance is necessary but cannot prove zero. (iii) where actual microscopic fields admit the finite boundary construction in §3, compute the sector-relative explicit-boundary insertion (B) in both sections and compare its measured enhanced defect ((partial_b+L)B); this bypasses identifying (k) as a cut-flow generator without evidence. In the absence of those computations the direct evaluation of the compact free annulus marked constant (including the vertical/zero-mode completion) remains necessary.

## Scope and execution

The independent script rederives matrix mixed derivatives, reference ratio drift, the finite-box source and counterexample, and radial moment cancellations. They are finite mathematical checks only. The physical reference, compact-interior annulus vertex, absolute source normalization and order of worldsheet/soft/weak-limit removal are unverified here. No specialist review or physical coefficient determination.
