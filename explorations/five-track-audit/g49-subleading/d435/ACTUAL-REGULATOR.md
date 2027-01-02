# The actual C.15 real-contour regulator is not the JK limit

**Scope.** Fixed rank \(k=2\) and fixed \(C=C_D^2>0\). Assume G49 Theorem B's corrected H1 action, real Euclidean Hermitian contour, constant Berezin ordering, trace-orthonormal colour coordinates, normalised auxiliary Gaussian, and B1 quantitative chart/Pfaffian bounds. Assume cohomological coordinates satisfy SWY C.6–C.14, correcting \(E\) as required for H1 but retaining C.11 gauge fermion and stated torus weights. Compare C.15 on that same contour and auxiliary normalisation, not a moving contour, to the C.24 JK prescription. This is not a claim for literal printed couplings: SWY C.8–9 gives \(+\frac12(IJ-J^\dagger I^\dagger)\) in \(E_6\), while the pinned authors' notebook commit 9b956410 lines 12010–12029 explicitly subtracts this combination. G49 PHASE.md also identifies the disputed imaginary mixed fermion coefficient. Neither discrepancy is resolved by this argument. The variation is independent of \(E\).

**Conditional result.** Let \(\delta=\max(|\epsilon_1|,|\epsilon_2|,|m|)\), \(\epsilon=\epsilon_1+\epsilon_2\). Write \(I_{15}(\delta;J)\) for C.15 on the same corrected H1 ordered real cycle, with no source or a fixed polynomial in the \(w\)'s, or Fourier insertion \(\exp(-iJ\cdot\operatorname{Tr}W/\sqrt2)\) of the previously fixed-source H1 result. As \(\delta\to0\) along any ratios, \(I_{15}(\delta;J)\to I_{\rm H1}(J)\), compact-uniformly in \(J\). In the unit \(Z_*\) conventions of D425 CHARGE/D308 the H1 result is \(I_{\rm H1}(J)/Z_*=(3/2)e^{-4CJ^2}\) at \(k=2\). The C.24 JK result is \(X_2=3/2+c/2\), \(c=(\epsilon_1-m)(\epsilon_2-m)/(\epsilon_1\epsilon_2)\), giving 2 when \(m\to0\) first. On generic fixed-ratio rays with \(c\ne0\) these limits disagree. C.15 to C.16 cannot then be a boundary-free equality on the same real-cycle completion. This compares unmarked/fixed \(w\)-polynomial matrix densities, not the full physical marked scattering amplitude.

## 1. Exact deformation before Gaussian replacement

Use [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), C.6, C.8–10, C.11–13 and p.35 Table 2/C.14–15. Write \(Q_e=Q+\Delta Q\). Its action on \(B,I,J^\dagger,\phi,\bar\phi,\eta\) and auxiliary partners \(\chi,\mu_K,\mu_L\) is unchanged; only odd partners' second variations and \(H,K,L\) acquire weights. Thus \(\Delta Q[-2\chi\cdot E]=0\) because \(E\) depends on \(B,I,J\); the \(\eta[\phi,\bar\phi]\) variation is unchanged. C.11/C.12 give
\[
\Delta S_B/C=\sum_{s=1}^4\lambda_s\operatorname{Tr}\bar\phi[B_s,B_s^\dagger]-\epsilon J\bar\phi J^\dagger,\quad
\lambda=(\epsilon_1,\epsilon_2,-m,m-\epsilon).
\]
The two adjoint terms vary to \(-\lambda B^\dagger[\bar\phi,B]\) and \(+\lambda B[\bar\phi,B^\dagger]\); cyclicity gives \(-2\lambda\operatorname{Tr}\bar\phi[B,B^\dagger]\), then multiply by \(-1/2\). The fundamental \(J^\dagger\) has weight \(-\epsilon\), conjugate opposite with the negative right gauge action. The fermionic variation is
\[
\Delta S_F/C=\sum_{r=1}^3\lambda_C^r\operatorname{Tr}\chi_C^{(r)\dagger}\chi_C^{(r)}
-m\mu_K^\dagger\mu_K+(m-\epsilon)\mu_L\mu_L^\dagger,\quad
\lambda_C=(\epsilon,\epsilon_1-m,m-\epsilon_2).
\]
C.12's \(-\frac12(\chi^\dagger H+\chi H^\dagger)\) gives \(+\lambda\chi^\dagger\chi\) from the odd Leibniz rule and Grassmann trace cyclicity. \(\chi_R\) neutral. These agree with the C.17 mass terms but **there is no \(\Theta\) quadratic or direct relative \(B_{1,2}\) Gaussian in C.15.** \(\Delta Q\chi=\Delta QE=0\), so the original auxiliary quadratic/linear form including fixed FI shifts and determinant is unchanged; integrate first on the same normalised orientation.

Trace nuance: C.13/C.15 prime \(\chi_{1,\ldots,4}\) while \(H_i\) are in \(\mathrm U(k)\). \(E_{C2,3}\) are pure commutators with zero trace (C.8). The omitted global trace partners have no coupled trace \(E\); their \(H^0\) components give the same normalised free Gaussian, Q-inert after projection. The relative \(T=\operatorname{diag}(1,-1)/\sqrt2\) remains once; \(\chi_{C1}\) and \(\chi_R\) retain global traces and \(\chi_R\) is neutral.

## 2. Uniform even damping at rank two

H1 B1a(3) gives \(w^4\le K V_0\). The B0 trace ASD commutator identity and triangle inequality for \(F^c+W^c\) imply all \(\sum_{\mu<\nu}\|[X_\mu,X_\nu]\|^2\le K V_0\); other adjoint commutators and \(\chi w\) norms are already in \(V_0\). For traceless real Hermitian \(2\times2\) matrices \(A=a\cdot\sigma/\sqrt2\) etc., \(\operatorname{Tr}A[B,C]\) is proportional to \(ia\cdot(b\times c)\), and \(\|[A,B]\|\) proportional to \(|a\times b|\). The determinant of the matrix with columns \(b\times c,c\times a,a\times b\) equals \(\det[a,b,c]^2\); Hadamard gives
\[
|a\cdot(b\times c)|\le (|a\times b||b\times c||c\times a|)^{1/2}.
\]
No inverse or nondegenerate determinant is needed. Decompose complex \(\bar\phi,B_s\) into finitely many corresponding real terms; trace parts drop from commutator traces. Then \(|\operatorname{Tr}\bar\phi[B_s,B_s^\dagger]|\le K V_0^{3/4}\); likewise \(|J\bar\phi J^\dagger|\le K\|J\|\sum\|\chi_a J^\dagger\|\le K V_0^{3/4}\). Thus \(|\Delta S_B|\le KC\delta V_0^{3/4}\). Fixed real FI obeys \(V_\zeta\ge V_0/2-K|\zeta|^2\) (use the corresponding G49 B1/B2 real-part bound for complex bilinear FI, not a Hermitian complex square). Young's inequality gives
\[
\operatorname{Re}S_B^{\rm def}\ge (C/4)V_0-K'C(\delta^4+|\zeta|^2).
\]
No positive rotational confinement is needed; \(C\) and FI are fixed. This even inequality here is only established for rank two.

## 3. Actual fermionic row deletion and integrability

C.6 identifies global translations and eight global chiral rows: \(\Theta_{1,2}\) plus conjugates (four), and \(\chi_{1,\ldots,4}\) (four). C.9 identifies the last four as two real components each of \(\chi_{C3}\) and \(\chi_{C2}\). Per relative trace generator their mass deletes at most four chiral rows; \(\chi_{C1}\) deletes at most two far-centre lambda rows. \(\chi_R,\eta,\Theta\) are untouched.

In adapted trace-orthonormal colour coordinates the mass uses the same colour metric and has no trace/offblock or between-trace elements. Offblock constant mass replaces entries with products of positive \(s^{1/2}\) powers. Fundamental constant masses are colour diagonal and have no near/far cross; deletion of positive-weight far \(\mu,\bar\mu\) only improves the B1 bound. Expand the Pfaffian in these constant bilinears. B1c gives cost \(s^{3/2}\) per deleted low-weight trace row. For \(p\) near and \(q\) far children, \(n=p+q-1\), old exponent \(-8n-6q\), at most \(d=4n+2q\) deletions; new exponent \(\le -2n-3q\). In a pure far subtree \(n=q-1\), old \(-14n\), \(d\le6n\), new \(\le-5n\). At rank two:

| Node | old exponent | max deletion | new upper exponent |
| --- | ---: | ---: | ---: |
| near-near | -8 | 4 | -2 |
| near-far | -14 | 6 | -5 |
| far-far | -20 | 8 | -8 |
| isolated far centre | -6 | 2 | -3 |
| nested pure far split | -14 | 6 | -5 |

Every shell sum remains negative. Leaf polynomials are integrable under H1. Together with uniform even damping, the top form has a finite sum of chart majorants integrable uniformly in \(\delta\); fixed \(w\) polynomials and compact complex Fourier sources are absorbed by spare quartic damping. Dominated convergence gives the stated fixed-\(C\) limit, independent of equivariant ratio. The same envelopes also dominate derivatives in the small weights with the \(V_0^{3/4}\) factor absorbed by spare damping, giving Lipschitz \(O(\delta)\) for fixed \(C\). H1 Theorem B and its FI shift give the source factor \(e^{-2kCJ^2}\) with \(k=2\). This does not commute the limit with \(C\to\infty\).

## 4. JK residues and the failed bridge

C.24/C.25: \(a=\epsilon_1,b=\epsilon_2,e=a+b\),
\[
P(x)=x(x+e)(x+a-m)(x+m-b),\quad
Q(x)=(x+a)(x+b)(x-m)(x+m-e),\quad
f(x)=(x-m)(e-m-x)/(x(e-x)).
\]
Positive JK chamber \(\eta=(1,1)\) anchors \(t_1=0\) and \(t_2=-a,-b\); permutations cancel the pre-existing Weyl \(2!\) once. The anchor cancels outer \(e/[m(m-e)]\). Each residue is
\[
(P'(0)/Q(0))(P(v)/Q(v)) [P(-v)/Q'(-v)] f(-v),\quad v=a,b .
\]
Exact arithmetic yields \(R_a=(2a-m)(a-b+m)/[2a(a-b)]\), \(R_b=(2b-m)(a-b-m)/[2b(a-b)]\), total \(3/2+c/2\). At \(m\to0\) each is one. At \(m\to a\) the result is \(3/2\) by generic analytic limit, not direct substitution at degenerate poles. The polynomial is already G49/D308, not new.

C.16 instead introduces relative \(B_1,B_2\) Gaussians \(\pi/(C\epsilon_s)\) (positive real part in this chamber); \(\Theta_{1,2}\) pairs have constant Gaussian entries, \(\chi_{C2,3}\) masses \(\epsilon_1-m,m-\epsilon_2\). For the relative mode, the normalised odd ratio at fixed \(\epsilon_s\) to the \(m=0\) chamber value is \((\epsilon_1-m)(m-\epsilon_2)/[\epsilon_1(-\epsilon_2)]=c\), with sign fixed by the explicit residue convention. This does not identify a local Gaussian with a physical marked strip. The unmarked discrepancy \(c/2\) follows from the limit comparison; C.15 to C.16 requires an additional boundary correction or change of integration class. No new physical source equivalence follows, and the global Gaussian contour is not positive merely from the relative two planes (the normal weights have sum zero).

**Plane-wave diagnostic (quadratic relative translation factor only).** SWY C.5 has \(B_s=X_{2s-1}-iX_{2s}\), C.2 \(a_\mu=\sqrt{2C}X_\mu\), (2.11) \(x=\pi\sqrt{\alpha'/2}\,a\). Relative centre difference is then \(\Delta x=\pi\sqrt{2C\alpha'}X_{\rm rel}\). Normalised plane-wave Gaussian average for real tangent two-vectors \(p_s\), in the chamber \(\operatorname{Re}\epsilon_s>0\), is
\[
\exp[-(\pi^2\alpha'/2)(|p_1|^2/\epsilon_1+|p_2|^2/\epsilon_2)] .
\]
It remains finite anisotropically when \(\epsilon_s=\delta a_s,p_s=\sqrt{\delta}P_s\); at fixed nonzero real momentum and positive real weights it tends to zero, at zero momentum first it is one. Multiplying by the odd ratio \(c\) describes this *quadratic* relative Gaussian only, not the physical amplitude.

In D381 CONN and D425 CHARGE the actual marked source and connected subtraction can change such weights; a factorised two-single-instanton term has sixteen independent exact chiral rows, vs eight sourced by the external legs. [The formal trace check](MARKED-GAUSSIAN.md) is not a proof transporting the physical source through this noncompact gauge-fermion change. The finite-\(C\) matrix-to-quotient pushforward, marked boundary current, complementary retained/reducible cuts and complete BV contour remain open.

## Reproduction

See [check_regulator.py](check_regulator.py) for the exact arithmetic residue and shell checks. The prior H1 hypotheses and corrected couplings are required; neither physical input nor uniformity is certified by an arithmetic script. An independent OpenAI hostile reader checked the precise C.15 variation, SU(2) lower bound, all shell exponents and limitations against the actual SWY text. No specialist has reviewed the result.
