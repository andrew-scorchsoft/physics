# D351 · Independent disk calculation, frozen before comparison

31 December 2026. OpenAI Codex. I used [SWY](https://arxiv.org/abs/2602.21281v1) (2.14), (2.20)–(2.21), A.2–3 and B.3, [MSV](https://arxiv.org/abs/1907.10632v2) (1.2), (1.9), (2.4), (2.6), (5.5), (A.9), [Sen](https://arxiv.org/abs/1501.00988v2) §§3,6, [Sen](https://arxiv.org/abs/2104.11109v3) (2.9)–(2.11), (4.10), (4.43), and [Barman et al.](https://arxiv.org/abs/2606.06596v1) (2.16)–(2.19). The last paper uses twice our picture changer. Its application is to minimal strings, its measure rules are general.

I ask if the projected self-sewing itself vanishes. The test that could kill a naive zero is the derivative of the ghost at a sewn end. It contributes twice, once through the local scale and once through picture changing. This could matter for anyone inferring a D3 source from an annulus Ward identity.

## Frame and units

Double the disk. Work on one labelled patch with the mixed operators at fixed real \(u,v\) (Dirichlet on the outside), a transverse NS insertion at fixed \(x\), the dotted DD Ramond insertion at \(t\), and the current at \(z\). The three real base coordinates are \(t,\Re z,\Im z\). Write

\[
 j=e^{-\phi/2} S^{\dot a}\Theta^A,\quad
 L=e^{-\phi/2} S^{\dot b}\Theta^B,\quad C=e^{-\phi}\psi^a,\qquad
 T=\langle j(z) C(x) L(t)\rangle
 =\frac{K}{(x-t)(x-z)(t-z)} .
\]

This normalises all answers to the same external DD three-point function, with disk vacuum factors stripped. The component tensor is proportional to \(\epsilon^{\dot a\dot b}\bar\Sigma^{a AB}\). Its coefficient has magnitude \(1/\sqrt2\) for unit real fermion polarisations and the nonzero matrix elements in SWY (A.7), from the spin OPE. Leave the common phase in \(K\). Equivalently choose complex fermion polarisations and fix the nonzero component by its OPE. No factor of the mixed vacuum partition function multiplies this ratio. The inverse BPZ metric cancels any common mixed basis normalisation, including the factors of \(C_{D^2}^{-1/2}\) in SWY (2.14).

Use the leading closed state \(cj\,\bar Y\) in R–NS, with \(Y=4 c\partial\xi e^{-2\phi}\), plus its NS–R image with the conserved dotted gluing sign. This takes Sen's (6.2) current dressed with a BRST-closed NS picture \(-1\) identity. Both halves have weight zero and are killed by \(b_0\). SWY's \(X=\{Q,\xi\}\) gives \(XY=1\) by the \(\partial\eta b\) double contraction. The total derivative of the other term differentiates a constant at leading order. Equivalently use Sen 2104.11109 (4.43) with \(X_{\rm Sen}=2X\). If the NS half is just \(c\partial\xi e^{-2\phi}\), divide the whole answer by four. On the doubled surface the current contribution and its reflected image subtract in the convention where the two chiral currents glue identically after the preserved-charge phase has been absorbed. Below I give the single chiral answer. This is a representative of the free charge, with no claim that it implements a corrected vacuum symmetry.

The MSV disk with one closed and four open punctures has degree three. Ghost numbers are \(1+1+1+3=6\), leaving three after the three antighosts. The NS and R sewing channels need respectively three and two disk picture changers. Take one around the NS half of the closed state, reducing it to the identity. The R seam also has its own \(\mathcal G\), distinct from these. With a contour transported along the NS half one uses \(b_{-1}X_0Y=0\), i.e. the moving-picture correction as well as the translated puncture.

Here are conventions sufficient to fix relative signs. Take the MSV sum \((-1)^{\phi_s}\) over the pair in the order \(cj,\phi_s(u),\phi_r(v),cC,cL\) with all polarisation coefficients removed. Its common prefactor \(-g_s/2\), the exchanged labelling and the common integration orientation are outside our formulas. Evaluate three tangents \((h,t,z)\) by inserting \(B_h B_t B_z\) on the left. Strip the same minus from each tangent, so translation acts by \(+b_{-1}\), change of local radius \(a_i=f_i'(0)\) by \(+b_0\,d\log a_i\) and a picture move by \(+\partial\xi(y)dy\) with \(X(y)\) dropped. In the clockwise puncture convention these three are all negative. In particular the physical picture step in that convention is \(\xi(y_1)-\xi(y_2)\) for the move \(y_1\to y_2\), not its negative. The relative sign inside a three-form is unaffected by the common factor. Define

\[
 D_r=(r-v)(r-x)(v-x),\quad D=D_u,\quad
 \ell=\log\frac{a_u a_v}{(u-v)^2}.
\]

## Ground resolution of the seam

* NS. Write \(U=e^{-\phi}\Delta S^{\dot a}\), \(P=cU\), \(A=c\partial c U\). There is no lower ghost-number mixed ground. Put \(g_{ab}=(u-v)^2\langle U_a\bar U_b\rangle\). Both \(\langle P,\bar A\rangle\) and \(\langle A,\bar P\rangle\) equal \(-g\), since \(\langle c(u)c(v)\partial c(v)\rangle=-(u-v)^2\). The inverse pairs \(A\bar P-P\bar A\) with \((-g)^{-1}\). Moving \(b_0\) through the first odd \(P\) compensates this minus. Both ends give the same scale insertion, because \(b_0 A=-P\). In a moving frame the differentiated conformal Killing rows satisfy \(k'(u)+k'(v)=2[k(u)-k(v)]/(u-v)\) for \(k(r)=(1,r,r^2)\), giving the invariant \(d\ell\).
* R. Set \(W_m=e^{-\phi/2}\Delta\Theta_m\), \(R^m=e^{-3\phi/2}\Delta\Theta^m\) and \(R_+^m=e^{\phi/2}\Delta\Theta^m\). The ground tower in the interacting space has \(c_1\gamma_0^n\) and \(c_0c_1\gamma_0^n\). The sum of ghost numbers forces \(1+2\) or \(2+1\). The dual of \(cW_m\) is \(c\partial c\,\bar R^m/(-i)\) by (A.43). In the reverse order the spin OPE changes sign and moving the extra \(c\) through the first spin field changes it back. The alternate ghost-two direction \(c\partial c W\) pairs with \(cR\), which \(X_0\) kills at coincidence. But
  \[
  X_0(c\partial c R^m)=-\tfrac14 c\eta R_+^m .
  \]
  Indeed \(b(w)c\partial c(0)\sim w^{-1}\partial c-w^{-2}c\), so \(e^{2\phi}\eta b(w)c\partial c R(0)\sim w c\eta R_+\). The outer derivative in SWY (A.28) leaves a constant. Neither the \(\partial\eta\) term nor the matter term contributes. The latter requires a transverse separation or momentum as in (A.44). Thus the ghost-two partner has the **opposite** internal spin weight to \(W\) and no \(\partial c\). This is a nonzero map even though \(b_0\mathcal G\) gives zero in this projected channel. A matter-only use of (A.44) misses it.

## Ramond vertical form

For the one free disk picture changer at \(y\) define

\[
 F_{uv}=\frac{v-z}{u-z}+\frac{v-t}{u-t}+2\frac{v-x}{u-x}.
\]

The result in the above units is

\[
 \Omega_R=\frac{TD}{4(u-v)}
 \left[\frac{F_{uv}}{(y-v)^2}+\frac{F_{vu}}{(y-u)^2}\right]
 dy\wedge dt\wedge dz.
\]

After the two translations only a picture tangent can supply the third slot. To check signs put \(cW\) first. The \(t\)-antighost crosses three odd factors after the \(z\)-antighost acts. Moving \(\partial\xi\) up to \(\eta\) crosses two odd factors. Their contraction is \(-1/(y-v)^2\). Remaining \(c\)'s collect with even sign. The spin pair gives \(+i/(u-v)\), the inverse BPZ gives \(1/(-i)\), and picture changing supplies \(-1/4\). With the ghost-two end first the spin OPE and the MSV grading both reverse.

For the spin check choose twice the internal weights of \(j,L,\psi\) to be \((+++),(+--),(-2,0,0)\). The weights \(m\) of the ordinary mixed R end are opposite the four chiral weights. Its exponents against \(z,t,x\), including the superghost, are permutations of \((-1,0,0)\), the \(x\) entry occurring twice. The conjugate end carries opposite exponents. The pair power is \(-1/2-3/4+1/4=-1\). This gives \(F_{uv}\), fixing the phases by the pair OPE. Integrate a picture step by replacing \(dy/(y-r)^2\) by \([-(y-r)^{-1}]_{y_1}^{y_2}\). For fixed \(y=x\) the three-form vanishes. An arbitrary varying \(y\) need not give zero.

## NS primitive with both picture positions free

Let \(p,y\) be distinct picture positions. Use the following quartics and the symmetric rational function

\[
 \begin{aligned}
 f(q)&=(q-x)^2(q-z)(q-t),& f_r(q)&=(q-u)(q-v)(q-x)(q-r),\\
 J_g(p,y)&=-\frac{2g(p)}{(y-p)^2}-\frac{g'(p)}{y-p}-\frac{g''(p)}6,&
 [J_g]&=J_g(p,y)-J_g(u,x),\\
 F&=\frac{u-x}{v-x}\left(\frac{u-z}{v-z}+\frac{u-t}{v-t}\right).
 \end{aligned}
\]

Primes are derivatives in the polynomial argument. A primitive in this chart is

\[
 \boxed{\displaystyle
 \Omega_{NS}=d\left\{\frac{TF}4\left[
 -\frac{D[J_f]}{f(u)}\,dt\wedge dz
 + d\ell\wedge\left(\frac{D_z[J_{f_t}]}{f_t'(u)}dt-
                     \frac{D_t[J_{f_z}]}{f_z'(u)}dz\right)
 \right]\right\}.}
\]

Here is the derivation.

1. On a picture tangent at \(y\), only the \(\eta b\) terms at \(p\) survive. With \(b_t,b_z\), the sum of the two NS ghost rows against \(b(p)\) is proportional to \(D(u-v)^2/[(p-u)^2(p-v)^2]\). This follows from the two equal double poles, no residue at \(x\) (the differentiated Killing rows cancel) and decay as \(p^{-4}\). The superghost contributes \((p-u)^2(p-v)^2 f(p)\). With \(b_0,b_t\) or \(b_0,b_z\), the remaining four simple \(c\)'s give instead an inverse product of four linear factors. The surviving polynomial is \(f_t(p)\) or \(f_z(p)\) respectively. The contractions with \(\partial\eta\) and \(\partial(\eta\cdots)\) therefore give a universal factor
   \[
     4g(p)/(y-p)^3+g'(p)/(y-p)^2=\partial_y J_g(p,y).
   \]
   Taylor expansion through degree four proves \(J_g(p,y)=J_g(y,p)\).
2. To fix the constants take \(p\to u\). The NS spin trace has the two possible dotted weights opposite one another, so its cross factors, with the \(u\) end at superghost charge \(+1\), sum to \(F\). For \(B_yB_tB_z\), the ghost part of \(X_0 A\) is
   \[
   -\tfrac14(2c\partial\eta+2c\eta\partial\phi-\partial c\,\eta)e^\phi\Delta S .
   \]
   The \(\partial\phi\) contraction gives \(f'(u)/f(u)+2/(u-v)\) after the factor of two. The \(\partial c\) term and \(X_0P\supset-\eta e^\phi\Delta S/4\) at the other grading subtract \(\partial_u\log D+(v-x)^2/D=2/(u-v)\). The overall coefficient is \(-TDF/4\) multiplying \(4/(y-u)^3+[f'(u)/f(u)]/(y-u)^2\). For \(B_\ell B_y B_t\), stripping \(b_0\) reduces either grading to the same \(P\bar P/g\). The \(t\)-antighost crosses three odd factors, and \(\partial\xi\) contracts with the \(\eta\) in \(X_0P\). This gives \(-TFD_z/[4(y-u)^2]\). The \(z\) version gives \(+TFD_t/[4(y-u)^2]\). These are precisely the picture derivatives of the displayed primitive, including the sign from passing \(dy\) through \(d\ell\).
3. At \((p,y)=(u,x)\), the constant-picture pullback vanishes. The only possible scale term would contract one transverse \(\partial X^a\) with an excited ND twist and there is no such contraction. The projected form is closed by MSV (2.6) since the legs and the projected BV pair are BRST closed at zero separation. One can also check the latter on the NS doublet directly. Thus, after matching all picture tangents, the remaining picture-independent three-form is zero by this base value. In particular at \((p,y)=(u,v)\) one finds
   \[
       \Omega_{NS}=\frac{TD}{2(u-v)^2}d\ell\wedge dt\wedge dz .
   \]
   An independent check uses (B.3). The raised matter pair has OPE coefficient \(-g/4\) by the supercurrent Ward identity on the two weight-half twist-spin primaries. The BPZ inverse and the trace over two dotted weights give \(+1/2\). For the same endpoint the differentiated primitive uses \(\partial_t(TFD_t)+\partial_z(TFD_z)=2T(u-x)^2\). Agreement tests the scale and picture signs together.

## Scope and what remains open

These are local identities in a fixed real projective frame, for the indicated choice on the NS half of the closed puncture. Moving that choice is an extra problem. Collisions in these formulas stand for transported zero-mode contours, outside the excised disks for sewn punctures, possible locally with sufficiently long stubs and separated coordinate neighbourhoods. A literal PCO at an excised point is not a sewn section. For contour averages on these ground states the ghost and matter calculations use the constant term. Terms from moving an averaged contour must travel with its local coordinate, or one must use the full differential forms. No PCO collision with the other PCO is needed. A labelled patch by itself does not impose the global permutation, boundary or spurious-pole conditions of MSV §2.

A zero horizontal answer on a convenient section therefore fails as a general argument for a zero physical correction. The verification still needed is whether the boundary values of the primitives survive the compatible neighbouring cells, including changes of the closed picture prescription and any change of the charge representative. This calculation gives no absolute annulus coefficient and no observational prediction.
