# Collective odd measure: what normalized superspace transport fixes

**D406, 1 January 2027 — conditional field-space result, not a calculation of the complete string measure.** The common finite scalar in D404's fermionic row is consistent with its canonical spacetime charge and dilaton scaling. That consistency check was already present in D391/D392; neither it nor the new two-source curvature test below supplies an independent microscopically normalized one-source insertion. No use of the target $a_1=1/8$ is needed below.

## 1. The actual single-source gap

D404 [LEDGER](../d404/LEDGER.md) fixes the representative-dependent fermion matrix in its normalization to $2I+\not\ell_p\not p$ versus $2I$, and the canonical RR matrix to $2I$. The $S$-row is $(\pi/4)\operatorname{tr}_{16}$ of these matrices. D401 [BRST-POLE](../d401/BRST-POLE.md) constrains the relative contact, and verifies that a common closed-source redefinition cancels between the raw and supersymmetry-completed one-open couplings. D400 [MEASURE-WARD](../d400/MEASURE-WARD.md) finds the large pure-tree section change $\Delta W=-16\Delta l=-173/3+8\log2$. That is a strong zero-mark transport check, not an absolute normalization of either source-marked diagram.

Let $P=\not\ell_p\not p/2$, with $p^2=\ell_p^2=0$ and $p\cdot\ell_p=1$. Clifford algebra gives $P^2=P$, and the explicit 16-component chiral projection in the check program gives rank eight. The trace difference is therefore four times $\pi$, independent of the common matrix $aI$. If $a\to a+1$, the two NS rows both increase by $4\pi$ and the difference does not change. The individual physical coefficient would move by $1/32$ if this shift were *not* compensated elsewhere. A matched open-coordinate redefinition does compensate: if $\theta'=M\theta$, $d^{16}\theta=\det M\,d^{16}\theta'$, while the saturated source product changes by $(\det M)^{-1}$. This exact cancellation is not permission to remove the common term from only one row.

The Fock construction also gives a sharp full-spinor diagnostic: in the null pair's complementary rank-eight kernels of $\not p$ and $\not\ell_p$, the proposed transverse matrix has eigenvalues 2 and 4; a spurious common shift gives 3 and 5. Testing both independent sets of physical polarizations, after the orbital and finite pole pieces have been identified in one frame, separates the common scalar from the pole projector. Literal collinear momenta can be singular; these eigenvalue numbers are algebraic diagnostics, not asserted on-shell disk values at singular kinematics. One can instead reconstruct the matrix using two generic noncollinear null probe momenta, as in D399's spanning argument.

## 2. Independent spacetime transport normalization — prior art and new two-source test

The ordinary IIB coset convention $\tau=x+iy=C_0+i e^{-\Phi}$, $Q=-dx/(2y)$, $\mathcal D=d-iqQ$, has a chiral supersymmetry parameter of charge $+1/2$, and scalar and dilatino charges $+2,+3/2$. See the primary-supergravity convention in [Couzens et al., §2](https://kclpure.kcl.ac.uk/ws/files/64132976/Supersymmetric_COUZENS_Firstonline10January2017_GOLD_VoR_CC_BY_.pdf) and [Green–Wen 1904.13394](https://arxiv.org/abs/1904.13394) for modular-covariant axiodilaton soft amplitude relations. In this chiral convention the scalar multiplet term $\theta\lambda$ fixes $q_\theta=+1/2$. The other chirality reverses all the phases below. This is a bosonic-background statement; it does not identify the off-shell SFT coordinates with geometric superspace.

On the pure saddle, the known leading normalization [Sen 2104.11109v3, (4.38)–(4.50)](https://arxiv.org/pdf/2104.11109v3) scales as $g_s^{7/2}$. D392 [REVIEW-CLOSURE](../d392/REVIEW-CLOSURE.md) already obtains the real-dilaton odd determinant factor $g_s^6$ in its physical frame: the sixteen bare-mode Grassmann factors give $g_s^8$, with the Einstein/string superspace scaling giving $g_s^{-2}$. Its other factors account for the remaining $g_s^{-5/2}$. Thus the single-source normalized response of the odd measure is $6d\Phi$. Independently, the charge of $d^{16}\theta$ is $-8$ by the inverse Grassmann determinant. In the canonical coset frame the actual transport of that line must therefore have the form

$$
\frac{d\mathcal B}{\mathcal B}\bigg|_{\rm parallel}=T_{\mathcal{B}},\qquad T_{\mathcal{B}}=6d\Phi-8iQ=6d\Phi+4i\frac{dx}{y}.
$$

Here the left-hand side denotes infinitesimal **parallel transport along a path**, not the derivative of a globally defined scalar function; indeed the one-form has nonzero curvature. This is the spacetime prediction provided the SFT normalization really is the same frame. In the D404 complex-mark normalization the NS projection is represented as $d\Phi=2\pi i g_c$, and the positive RR projection as $dx/y=2\pi g_c$, with $S$ defined by $ig_c S$. Matching these physical source identifications yields $12\pi$ real-dilaton and $8\pi$ RR, which is precisely D392's prior scaling test. The second NS representative reallocates a $4\pi$ pole contact; the geometric one-form alone must not be applied to that raw row. The choice of RR chirality and continuation must agree with the D404 physical disk, otherwise the signed comparison does not apply. In particular, the source normalization is imported from the D404 physical disk/metric convention, not derived anew by the coset.

**New necessary check.** A genuine transport of the same odd line is not flat:

$$
dQ=-\frac{dx\wedge dy}{2y^2},\qquad dT_{\mathcal B}=4i\frac{dx\wedge dy}{y^2}.
$$

Let $V_\Phi=-y\partial_y, V_x=y\partial_x$, and use $\nabla=d-T_{\mathcal B}$ for a coordinate in the measure line. Then $[V_\Phi,V_x]=-V_x$, and

$$
[\nabla_{V_\Phi},\nabla_{V_x}]-\nabla_{[V_\Phi,V_x]}=-4i.
$$

The mixed two-source check is independent of the one-source $a_1$ target, and its sign would reverse for the complex-conjugated instanton. An explicit finite rectangular loop with $x=0\to0.2, y=2\to2.5$, positively oriented $dx\wedge dy$, gives $\oint Q=-0.01$ and inverse-Berezin measure holonomy $e^{+0.08i}=0.9968017063+0.0799146940i$. The script independently integrates the path and multiplies the sixteen one-mode phases; it also verifies the curvature and vector-field commutator algebra.

This supplies the following falsifiable **necessary** test of a proposed microscopic source transport, rather than another fit to the one-mark number. Form the antisymmetric difference of two normalized real soft marks (dilaton then axion versus axion then dilaton), subtract the Lie bracket of the two normalized tangent vectors, and isolate the odd-frame response. The frame-line answer is $-4i$ in the convention above. A string implementation requires the mixed disk with two scalar insertions and a physical dilatino/open R probe, including the same external closed pole subtraction, open collective projector and nonlinear BRST companions that D401/D404 require; it is not the commutator of just two on-shell cohomology representatives. The full amplitude has additional bosonic, external-state and source terms; it should not be compared directly to this odd-line identity. A discrepancy after isolating the odd line would falsify the common-frame assumption. Agreement would not establish its full finite matching.

## 3. Why the new curvature test cannot seal the common gap

There is an explicit finite frame counterexample, even subject to axion periodicity and asymptotically unshifted leading normalization. Define

$$
\theta'=e^{if(x,y)}\theta,\quad f(x,y)=\frac{c\sin(2\pi x)}{2\pi y},\quad c\in\mathbb R.
$$

It is nonsingular locally on the upper half plane, invariant under $x\to x+1$, tends to the identity rotation at the weak-coupling cusp, and equals the identity on $x=0$. It preserves the normalized real supersymmetry anticommutator if conjugate spinors rotate oppositely. The associated odd measure transport shifts by $-16i\,df$. Its curvature and every closed-loop phase are unchanged. At $x=0$, the normalized axion mark is shifted by $-16ic$, and the dilaton mark is unchanged. With the source normalization in §2, $\Delta S=-32\pi c$; e.g. $c=-1/8$ moves the RR row by $+4\pi$, exactly the scale of a disputed scalar trace, without moving the mixed curvature or the leading reference-point normalization. The same chart change applied to both local string representatives, including conjugate dilatino wavefunctions, preserves all saturated amplitudes. If retaining the shifted odd Jacobian but dropping its compensating source change, it manufactures a false finite term.

This is a **coordinate counterexample**, not a physical extra instanton correction. It neither changes D-instanton Page charge nor purports to define a modular invariant physical deformation. The local rephasing can be compensated by transforming the external section frame and automorphy convention. Thus neither asymptotic behavior, fixed-background superalgebra, representative equality, nor curvature alone forces the absolute number in a particular string-coordinate convention. The differentiated D400 section identity also cancels this common shift: adding the same scalar transport to both sections leaves their difference unchanged. The remaining step is a single **physical** calibration tying the actual closed RR/NS source and the open mode normalization to the same frame, or a proof from the *full* common string integration chain that the unmatched common shift is absent. A geometric soft theorem assumes this connection when applied to the normalized odd chart, so invoking it without the matching is not a microscopic derivation.

## Decision

The D404 common trace is consistent with the known absolute pure dilaton scaling and the IIB charge assignment, and the new two-source curvature identity gives an independent transport diagnostic. The concrete eight-plus-eight spinor test isolates the undecided scalar even when the longitudinal pole and representative difference pass. These results **do not close** the common finite term: the full SFT source map and measure are not evaluated here, and a frame change can imitate the term if the external source is not transported with it. They do not decide the D3/D-instanton half-order, either. The next valuable work is a genuinely matched microscopic disk/source calibration, not another application of the already-used target-space measure scaling. No specialist has verified the present work.

Run `python -B check_odd_measure.py`. It checks the curvature, the finite loop, periodic frame counterexample, chiral projection, ledger shift and finite compensated determinant; it does not perform worldsheet integrals.
