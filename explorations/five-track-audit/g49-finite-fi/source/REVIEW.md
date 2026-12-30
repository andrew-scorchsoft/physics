# SWY source audit, k=2, N=1

**Physical question.** Does the polynomial certificate apply to the two-instanton integral of [SWY v1](https://arxiv.org/pdf/2602.21281v1)? Prior G49 checks covered structure and convergence, leaving exact fermion equivalence conditional. The quickest way to falsify that equivalence is a rank obstruction on the real zero set of the bosonic action.

**Verdict.** It applies exactly to the Euclidean ten-dimensional action specified below, using (4.9), (4.12), (C.3), and the mixed couplings in (4.11). It does **not** transport to the direct component reading of (4.11) below, even allowing an arbitrary nonzero phase in the undefined bispinor \(a_{\alpha\dot\alpha}\). There is an unresolved conflict among the component shorthand, chirality and axis conventions. The alternative consistent Euclidean action has good source motivation. Confirmation that it is the intended action remains necessary for an unqualified identification. No claim about equality or inequality of the integrated numbers by other mechanisms follows from this obstruction.

## Independent source conventions

I read the original v1 PDF (SHA256 ea1d1bf5319d024cd40d3b8528e9226fdb786b6a63c622149eb556d7d9641631), with visual checks of pp. 16 and 22–23, and inspected the [authors' notebook](https://github.com/Yuchen-Wang-Harvard/D-instanton-on-D3/blob/9b956410b5c7a1d014a9d368849fe5583fd37fa6/D-instanton-on-D3.nb) as plain text at that commit. I did not run Mathematica. The first spin and colour setup predates reading the sampler.

Take \(C=C_{D^2}=1\) until the end. Use \(P=(\tau_1,\tau_2,\tau_3,1)\) with standard Pauli matrices, \(T=P/\sqrt2\) and \(d(H)_{uv}=\mathrm{Tr}(T_u[H,T_v])\). This is the metric beneath (4.2) and (C.1). Let \(E=i\tau_2\), \(E_{12}=1\). Contract undotted indices up then down, dotted down then up, in the order stated before (A.1). Thus \(\theta^{\rm up}=E\theta_{\rm low}\), \(\lambda_{\rm low}=-E\lambda^{\rm up}\) and \(\bar w_{\rm low}=-E\bar w^{\rm up}\). In particular \(\theta_{\rm low}=-E\theta^{\rm up}\). I expand the suppressed \(\lambda_A[\chi,\lambda_B]\) as \(\lambda_{dA}[\chi,\lambda^d_B]\). The symbols in (A.6–7) give \(\Sigma=(\eta,i\bar\eta)\), \(\bar\Sigma=-\Sigma^*\). Here * denotes componentwise conjugation.

The source axes are \(1,2,3,4\). Identify the 0 slot of the Euclidean (A.2) with minus the 4 slot so \(\sigma=(i\tau_i,-1)\). This follows by imposing both identities (3.11) with (A.6), as the script checks componentwise. Using \(+1\) in that slot with all other labels fixed reverses the three \(4i\) signs in (3.11). Write \(a_{\alpha d}=\kappa\sum_\mu\sigma^\mu_{\alpha d}a_\mu\). I did not find an explicit phase definition for this bispinor in SWY.

Use \(w_d\) as colour rows and \(\bar w^d=w_d^\dagger\) as columns per (C.7). Then \(W_c=w^\dagger\tau_c^T w\) follows from contracting \(\bar w_d(\tau_c)^d{}_e w^e\). This agrees with notebook lines 12881–12915 and 13100–13165, and implements the component labels just below (4.11). Adjoint matrices act on columns. A wholesale change to transposed colour matrices has to transpose products coherently.

## Bosonic map

Use the following real, orthogonal change of variables from source to sampler.

\[
 A=(a_1,a_2,a_3,-a_4),\qquad
 H=(-\chi_2,\chi_3,-\chi_1,\chi_4,\chi_6,-\chi_5),\qquad
 V=E w^*,\qquad R=\operatorname{diag}(-1,1,-1).
\]

The resulting six \(S\) blocks are \((-\eta_2,\eta_3,-\eta_1,i\bar\eta_1,i\bar\eta_3,-i\bar\eta_2)\), so \(\sum H_i S_i=\sum\chi_a\Sigma_a\) as tensors. The four traceless \(a\) and six full \(\chi\) give 12 and 24 real variables, plus eight real coordinates for \(w\). The absolute Jacobian is one. The signed orientation of the real reflection does not affect Lebesgue integration. Hermiticity gives \(H V^T=H w^\dagger E^T\) on each relabelled axis, preserving the matter norm. Pairwise commutator norms are also unchanged.

With \(P_i^{\rm src}=2i([a_i,a_4]+[a_j,a_k])\) for cyclic \(i,j,k\), the sampler uses \(z_0=A_4+iA_3,z_1=A_2+iA_1\). Its negative commutator combination is \(2i\,\mathrm{diag}(1,-1,1)_{ii}([A_i,A_4]-[A_j,A_k])=(RP^{\rm src})_i\), and \(V^T\tau_i^T V^*=(RW)_i\). Thus the entire moment map and its trace transform by \(R\). For the shift \(M-h\,1_2/2\), use \(h_{\rm sampler}=R h_{\rm src}\), and likewise \(t_{\rm sampler}=Rt_{\rm src}\) for trace insertions. The \(t=-iJ/\sqrt2\) convention of (4.18) would give a negative exponent for a real Fourier source, if FI constancy holds. This sign leaves the fourth derivatives unchanged. The code checks all 990 basis and pair sums for the homogeneous quadratics, including the projection onto the four \(T\)'s used in B.

## Fermionic test of (4.11)

Use independent \(\theta^{\alpha A},\lambda_A^d,\mu^A,\bar\mu^A\) in that order with colour fastest. The first block is traceless, the second full. Thus \(24+32+8+8=72\) rows, retaining trace \(\lambda\). Denote the sampler's last two sets of rows by \(U,V_f\) to avoid assuming their names identify the same colour convention. Let \(S_F=\psi^T M\psi/2\). For the two equal-species blocks list the **unsymmetrised action** coefficients, which must be doubled in \(M\). Mixed blocks below go directly in the upper triangle with a negative transpose below it.

| Block | Direct (4.11) coefficient | Sampler coefficient |
|---|---|---|
| \(\theta\theta\) | \(+E\otimes\Sigma_a\otimes d(\chi_a)\) | \(-E\otimes\Sigma_a\otimes d(\chi_a)\) |
| \(\lambda\lambda\) | \(-E\otimes\bar\Sigma_a\otimes d(\chi_a)=+E\otimes\Sigma_a^*\otimes d(\chi_a)\) | same |
| \(\theta\lambda\) | \(-\kappa\sigma^\mu\otimes1_4\otimes d(a_\mu)\) | same with \(\kappa=1\) |
| \(\mu\bar\mu\) | \(-2i\Sigma_a\otimes\chi_a\) | \(-2\Sigma_a\otimes\chi_a\) |
| \(\lambda\mu\) | \(i(T_t V_d^T)_j\) | \((T_t V_d^T)_j\) |
| \(\lambda\bar\mu\) | \(i((E V^*)_d T_t)_j\) | \(((E V^*)_d T_t)_j\) |

The mixed fundamental entries have a common internal-index delta. Moving \(\lambda\) to the front gives \(-i\) for both original terms. Substitution of \(\bar w_{\rm low}=-V\) and \(EV^*=-w\) gives the displayed \(+i\). Reordering \(\bar\mu_i^A\mu_j^B(\chi_a)_{ji}\) uses one odd swap and one antisymmetric \(\Sigma\) swap, which cancel. The \(\theta\lambda\) trace is \(-\mathrm{Tr}(\theta[a,\lambda])\). One trace convention cannot by itself explain the residual relative \(i\).

Substitute \(\theta=i\theta_M,\lambda=(-i/\kappa)\lambda_M,(\mu,\bar\mu)=\kappa(U,V_f)\). With all other blocks now identical to the sampler, the multipliers of \(\lambda\lambda,\mu\bar\mu\) are
\[
 (\ell,q)=(-1/\kappa^2,i\kappa^2).
\]
Their product is always \(-i\). The determinant of this trial congruence is \(\kappa^{-16}\), equal to one at \(1,i\). Reversing the suppressed \(\lambda\lambda\) contraction changes this product to \(+i\), also inadequate. More generally, writing the multipliers **before** rephasing for these two blocks as \(b,f\), and for the two \(\lambda w\) blocks as \(g_1,g_2\), the scalar rephasing invariant \(bf/(g_1g_2)\) must equal one. This explains why a common eighth-root phase alone cannot repair the direct reading.

Two tests rule out dismissing the discrepancy as a harmless constant.

* At \(w=0,a_4=2T_3,\chi_1=T_3+T_{\rm identity}\), remaining fields zero, \(S_0=0\). For \(\kappa=1\), literal adjoint rank 16 and fundamental rank 8 give **24**. The sampler has rank 40 here after the map. In fact rank 24 occurs nowhere on its zero-action set. By the prior coercivity argument, \(w=0\) there, and all ten Hermitian matrices commute. Simultaneous diagonalisation leaves the adjoint rank zero or 32 by the real Euclidean Clifford pencil on the two off-diagonal colours, and the fundamental rank zero, 8 or 16 by the two six-vector eigenmasses. This excludes any action-preserving field map with pointwise invertible fermion congruence in this case.
* For \(x_i=((i+1)^3+ni+3)\bmod 11-5\) in source coordinates indexed from zero, \(n=1,2\), the Pfaffians of \(\sqrt2 M\) reduced modulo 101, \(i_{\rm imaginary}\mapsto10\), are respectively \((61,29,26)\) and \((32,0,56)\) in order sampler, direct \(\kappa=1\), direct \(\kappa=i\). The cross products exclude even a complex constant ratio under the displayed field map.

I reviewed [the separate necessary-condition proof](../PHASE-TEST.md) and its two scripts. The relaxation to six copies of the exterior kernel, finite-difference obstruction and dimension argument hold. In particular, a nonzero modular minor bounds the characteristic-zero rank from below, while the eight diagonal solutions supply the opposite bound. A second-prime rerun with \(p=2017,i\mapsto229\) and different lines gives the same exterior rank 3160 and stacked rank 40. Consequently **no nonzero constant \(L\) with polynomial \(R_{\rm Ward}\)** of B's type works here for any \(\kappa\ne0\). This also excludes invertible linear boson changes preserving \(S\) plus constant fermion congruences, since they transport the two necessary identities. The proof leaves more general currents open.

## A Euclidean alternative from (4.9) and (C.3)

In (4.9), use (4.12) and the Euclidean chiral Clifford algebra. The factors \(1/(2\sqrt2)\), \(2\sqrt2\) for a transverse vector, and \(\sqrt2\) for a longitudinal vector (twice for its two mixed terms) give unit unsymmetrised coefficients at \(C=1\). The mixed couplings are as in (4.11), equivalently (C.3) after inverting the (C.2) changes. With \(\gamma_5=s\,{\rm diag}(1_2,-1_2)\), \(C_4={\rm diag}(-E,E)\), \(C_6=-i\begin{pmatrix}0&1_4\\1_4&0\end{pmatrix}\), take (A.2), (A.5), (A.12–13). Use \(\Gamma^M_{\mathcal A\mathcal B}=(\Gamma^M C_{10}^{-1})_{\mathcal A\mathcal B}\) as in the lower-index Dirac notation of (A.11). In the product basis \(C_{10}^{-1}=C_{10}\). Its restriction to the dual of the lower-index \((L_4,L_6)\oplus(R_4,R_6)\) components uses \((\theta^{\rm up},\lambda_{\rm low})\). Equivalently evaluate \(C_{10}\Gamma^M\) on \((L_4,R_6)\oplus(R_4,L_6)\) with \((\theta_{\rm low},\lambda^{\rm up})\). Direct matrix multiplication in the script verifies equality of both prescriptions, with their respective embeddings, on every axis.

On the displayed rows this gives action coefficients
\[
 \theta\theta=-is E\Sigma,\qquad
 \lambda\lambda=+is E\Sigma^*,\qquad
 \theta\lambda=+i\sigma,
\]
suppressing the same colour factors as before. Write the three old-to-new fermion multipliers as \(u,v,r\) on \(\theta,\lambda,(\mu,\bar\mu)\) respectively. Take \(u^2=-i/s,\ v^2=-is,\ uv=i,\ vr=-i\). The residual pair is \((\ell,q)=(s^2,1/s)\). **For \(s=+1\)** the linear change
\[
 (\theta,\lambda,\mu,\bar\mu)_{\rm src}
 =e^{-i\pi/4}(-\theta_M,\lambda_M,U,V_f)
\]
gives the *entire* sampler pencil. Its determinant is \((-1)^{24}e^{-72i\pi/4}=+1\). The inverse Berezin Jacobian is also one. Switching \(\mu,\bar\mu\) as blocks is even. The comparison checks 228,096 Gaussian-integer coefficients including every zero. There are 1,856 nonzero entries counted with both triangles. The corresponding comparison to floating-point newmc at the 44 unit vectors has maximum scaled discrepancy below \(9\times10^{-16}\). For \(s=-1\), \(q=-1\) remains.

There is a real source ambiguity. With Euclidean (A.2) literally inserted into (A.1), \(\gamma_5^2=-1\), inconsistent with (A.12) as a Euclidean Clifford representation. In our ordered basis this is \(s=-i\), reproducing \((\ell,q)=(-1,i)\). A Lorentzian convention continued to Euclidean can explain the phase. The authors' notebook lines 100–246 explicitly use the Euclidean \(G_5={\rm diag}(+,+,-,-)\), and lines 285–319, 411–545, 790–845 and 940–1033 give \(C_4,\Sigma,\bar\Sigma,C_6,C_{10}\) with the six-dimensional chirality order exchanged. Thus \(s=+1\) has independent source support. However \(G_4[4]\) has the positive identity as its off-diagonal block there. Combined with (A.6) in the same axis labels, that is the opposite fourth-axis choice to (3.11). Further, notebook lines 13082–90 explicitly set Sfundorig3 to zero pending the \(\mu w\Psi\) basis match. Notebook chirality does not alone settle the whole action. Neither a change to the bosonic \(IJ\) sign nor the earlier centre-of-mass normalization issue resolves this conflict.

## Measure and scope

The top form uses spin, internal label, colour in decreasing nesting order. Reordering 8-spin blocks to colour-first is even since \(\binom82=28\), and similarly \(\binom42=6\) for the fundamentals. Spin raising and lowering have determinant one. Eq. (4.22)'s \(\lambda,\theta\) interchange is even, and \({\rm Pf}(-M)={\rm Pf}(M)\) since the degree is 36. The \(\mu\) determinant normalisation of footnote 5 is positive in this order. The companion script checks all 81 values of (3.10) via the exterior algebra with \(\theta\tau_c\Sigma_a\theta\) represented by \(-\tau_c E\otimes\Sigma_a\), and checks the sign of (3.3) on two nonzero spinors. Those identities calibrate the component orientation for the product measure over colours. The same footnote gives a factor 2 per complex \(w\), hence 16 against real coordinate Lebesgue measure at \(k=2\). The scale in (4.23) apart from the proposed partition factor is \(2^{23}\pi^{23} C^6\), using the metric volume \(2\sqrt2\,\pi^2\) for \(SU(2)/\mathbb Z_2\). This check concerns the centred integral only.

At general positive \(C\), substituting \(a,w=C^{1/4}(a',w')\), \(\chi=C^{-1/4}\chi'\), \(\theta,\mu,\bar\mu=C^{1/8}(\theta',\mu',\bar\mu')\) and \(\lambda=C^{-3/8}\lambda'\) gives the same tests at \(C=1\) and \(h_M=Rh/\sqrt C\). The real measure contributes \(C^{-1}\), the Berezin measure \(C^7\), net \(C^6\). With a positive linear trace source \(t\) in the exponent the source maps to \(t_M=\sqrt C Rt\).

**Smallest clarification for the authors.** In the basis of (A.2), (A.5) and (3.11), can they confirm that the intended adjoint spinor coupling is the Euclidean \(\Gamma C_{10}^{-1}\) above with left chirality \(+1\), and that the mixed \(\mu w\lambda\) and \(\bar\mu\mu\chi\) terms carry exactly the phases in (4.11) in those same coordinates? Equivalently check the three adjoint coefficients \((-i,+i,+i)\) multiplying \(E\Sigma,E\Sigma^*,\sigma\) here. This is a request for convention matching. It is not a claim that their numerical calculation was wrong.
