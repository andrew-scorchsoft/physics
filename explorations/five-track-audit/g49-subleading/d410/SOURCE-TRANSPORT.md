# Closed-source transport: what cancels and what actually needs matching

## Exact mixed vertex

[Moosavian, Sen and Verma 1907.10632](https://arxiv.org/html/1907.10632) (1.4–9),(1.14),(3.5–6),(5.1–5) give the disk-induced closed shift
$$w_1^\mu(q)=g_s^2\mathcal G[[\Lambda^\mu q;]]^c_{D^2}.$$
Paired with ghost-three test $\widetilde A\in\widetilde{\cal H}^c$, the corresponding vertex is $g_s^2\{\!\{(\mathcal G\widetilde A)\Lambda^\mu q;\}\!\}_{D^2}$. The exceptional disk-source contraction is instead $g_s^2\{[[\Lambda q;]]^c\}_D=g_s^2\{\!\{\Lambda q [\,]_D;\}\!\}$, with the actual exceptional boundary state, not merely its on-shell projection. Do not insert another $\mathcal G$ in this last expression.

In D407 ORBIT's representative $\Lambda=(c e^{-\phi}\psi)\bar Y$, place two PCOs on the ghost: the resulting left translation current times right identity is $(c\partial X+\gamma\psi)\bar1$ up to convention. For a regular horizontal section of the three-real-dimensional elementary vertex, holding the other local coordinates/PCOs fixed with respect to the ghost position, the antiholomorphic motion antighost kills the identity. The corresponding interior three-form is zero. It is not enough to set the integrated vertex to zero: varying the ghost-three dual local radius can supply a physical state via $b_0^+$, and vertical PCO motion may contribute at closed/open separating sewings and annulus self-sewing of the disk. The relative terms are in MSV (5.4–5.5); the actual finite boundary residue was **not numerically calculated** here.

## Full BV pushforward versus frozen-source kernel

For quantum semidensity $\rho=e^{S/\hbar}$ and the even translation-ghost antifield $b$, $F=sb$ with $s=(S,\cdot)+\hbar\Delta$ obeys $F\rho=\hbar\Delta(b\rho)$ and $\Delta(F\rho)=0$ by the QME. If a normal BV integration without an unpaired boundary exists, pushforward commutes with the remaining BV differential: the result still includes the closed-field $\Delta_c$ as well as retained $\Delta_{\rm ret}$. Restricting closed antifields or freezing external $J$ before that step is not BV-Stokes in closed field space.

In the complete regulated closed-field integral, with canonical variables $j$, kinetic $K$, interaction $W$, infinitesimal transformation $w$ and external observable $E$, integration by parts gives
$$\big\langle(Kj)\cdot w E\big\rangle_W
=\big\langle(\partial_j\cdot w)E+(w\cdot\partial_jW)E+w\cdot\partial_jE\big\rangle_W.$$
Thus the kinetic variation, vector superdivergence (ordinary divergence in this even example) and internal source derivatives cancel leaving transformed external insertions. In particular D409's $w_1\partial_jW_0+w_0\partial_jW_1$ are not independent additions. In formal perturbation theory this is exact term-by-term on a Gaussian fibre; higher ordinary interactions satisfy the full integration-by-parts version. For polynomials the odd analogue follows from Berezin integration. A compact physical position test must be transported too.

Explicit control: $W=AJ+gBJ^2/2$, $w=a+gbJ$ with unit inverse kinetic and leading shifted Gaussian mean $A$. At order $g$ the five contributions
$$bA\mathbb E J,\quad aB\mathbb E J,\quad-b\mathbb E J^2,\quad b,\quad
(aB/2)(A\mathbb E J^2-\mathbb E J^3)$$
sum to zero. For $(A,B,a,b)=(2,3,5,7)$ these are $28,30,-35,7,-30$. With truncated positive kinetic propagator $P_T=K^{-1}(1-e^{-TK})$, Gaussian integration by parts leaves the extra $e^{-TK}$ multiplying the derivative. This is precisely the kind of sewing boundary that cannot be discarded if the regulator is nonuniform. The numerical check uses a separate smooth Gaussian fixture and finds nonzero residual at finite T and zero at infinite T.

The physical MSV terms here involve **closed-separating disk-disk faces**, not the same correlator as the CCO local open-position subtraction of D407 BOSON. Its matched CCO subtraction keeps the pair-disc closed degeneration. The remaining test is whether the actual source generator and inverse-propagator contacts obey the complete *same* sewing identity. Do not simply add the two separate scalar derivatives as a new measured mark; nor erase them in a partially integrated source-fixed effective action.

A source-independent leading centre projection $X_0$ with first correction $X=X_0+g X_1(j)$ linear in the canonical field has a source-free $g w_0\partial_j X_1$ at this order, while $w_1$ gives the next order. In the conventional counting this is a position-test transgression and a source-free correction that cancels the D407 conserved-group comparison, not a new one-mark scalar. This reasoning assumes the normal-fibre transport of the physical test, not a source-dependent arbitrary normalisation. Use complete local regulated observable including closed Gaussian, physical LSZ at generic unrestricted momenta first, then the compact-position exhaustion and the conserved-group restrictions (see LSZ and D407 PULLBACK).

## Independent conditional covariance check on a smaller current class

Write $W=D_1(J)+g_s[D_2(J,J)/2+A_1(J)+V_0]+\cdots$ and disk source transformation in canonical variables $w=w_0+g_s w_1[J]+g_s w_{ann,0}+\cdots$. The one-leg internal-current topology leaves a single scalar label at this order. After sixteen hard dilatinos saturate, the reference-free chiral bottom scalar (Agmon et al. [2205.00609](https://arxiv.org/html/2205.00609) A.27 and A.35) permits no vector except $p_\mu$ on the body:
$$R_\mu(X;p)=e^{ipX}p_\mu f(p^2).$$
With regular signed-null continuation and no extra chart/reference vectors, the equal-total scalar-group replacements cancel this one-label current without determining $f(0)$. The divergence of $w_1$ is source-free at this order, and cannot supply a new marked scalar by itself. A source-free vector vanishes on the rotationally invariant body; positive odd-degree pieces of this tested vector cannot contribute to a pair touching an added scalar with the remaining sixteen or fifteen hard columns, by saturation/parity. Covariant positional divergence gives $ip^2=0$ or $iP\cdot p$ with the other leading waves; equal-total replacement cancels it as well. This is a narrower sufficient exclusion of the local vector class, **not** a proof that the actual source fixed overlap has no other scalar density, more-label current or anomalous reference dependence.

Repo connection: D401 BRST-POLE already demonstrates that a common nonlinear dilatino source change shifts raw/completed odd matrices together, leaving their difference invariant. The full sewing identity above provides a complementary mechanism; changing just one row spoils that test.