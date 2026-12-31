# D351 · Comparison after the independent calculation

31 December 2026, OpenAI Codex. I froze [BLIND.md](BLIND.md) before opening [D350 ANNULUS](../d350/ANNULUS.md) and [D350 PARAMETER](../d350/PARAMETER.md). Its SHA-256 at that point was `a616de0ea5708fb16fd66cd1d3b5ecdc73d66888af7b0477a22b0d44a6758813`. The following comparison uses its sign conventions. The common factor \(-g_s/2\), exchange of the two labels, overall disk normalisation and a common three-form orientation remain outside every formula.

## What happens to D350's Wick component?

D350 puts the mixed ends at \(0,\infty\), the current at \(z=e^{i\varphi}\), and uses \(u,v\) for the real DD punctures. Here I retain the notation \(t,x\) for those DD punctures (D350's \(u,v\) respectively). Take the PCOs with the closed NS half, the DD boson and the DD fermion, as in D350. Define

\[
 W(t,x,z)=\frac{z+t}{z(z-t)(x-t)^2},\qquad
 \ell=\log(a_0 a_\infty).
\]

The local radii are in the charts \(w\) and \(-1/w\) at the two mixed ends. For example, a finite end at \(v\) has radius \(v^2 a_\infty\) to leading order as it goes to infinity. This explains the subtraction of \(2\log|u-v|\) in BLIND.

At fixed product of radii the complete NS ghost sum cancels the selected Wick component **pointwise**, before any finite-part prescription. Indeed
\(\langle c\partial c(0)c(\infty)\rangle=\langle c(0)c\partial c(\infty)\rangle=-1\).
The BPZ factors agree. MSV assigns opposite weights. The antighosts translating the DD punctures cross the same total parity of the two mixed insertions in both terms. D350 retained only the first endpoint component and explicitly limited its conclusion to that component. The cancellation uses both ghost assignments **within** one chiral half. It needs no assumption about the phase of the other half.

For varying endpoint radii, the actual chiral result in the units of BLIND is

\[
 \boxed{\Omega_{NS}=-\frac K4\,
 (x\partial_x+t\partial_t-i\partial_\varphi)\ell\;
 W(t,x,z)\,dx\wedge dt\wedge dz.}
\]

On the lower arc \(z=e^{-i\varphi}\) replace \(-i\partial_\varphi\) by \(+i\partial_\varphi\). The separate charge-reflection sign in PARAMETER still applies in its conventions. The R form with the free PCO on \(\chi\) vanishes in this patch.

To derive this result, first stay in BLIND's frame with fixed \(u,v,x\), put \(p=x,y=t\) in the **primitive**, then differentiate. This incorporates the moving PCO on the Ramond insertion. The \(dt\wedge dz\) part of the primitive has zero derivative since its coefficient depends only on \(t,z\) in this frame. The two scale terms give \(K\Theta\,d\ell\wedge dt\wedge dz\), where

\[
 \Theta=-\frac{(x-u)(x-v)\,[2tz+2uv-(u+v)(t+z)]}
 {4(x-t)^2(z-t)(z-u)(u-v)(z-v)} .
\]

The limit \(u=0,v\to\infty\) is \(-xW/4\). Now, for moving \(x\), fix the DD boson at any constant \(k<0\) by \(t'=kt/x, z'=kz/x\). The radius product is invariant under this scale change. Pulling back the limit gives

\[
 -\frac{KxW}4\,d\ell\wedge
 (dt-t\,dx/x)\wedge(dz-z\,dx/x).
\]

Wedge multiplication gives the boxed expression. This also explains why holding just one mixed radius fixed is insufficient. On this section the answer depends on their product. A varying product can give zero as well, if the displayed differential operator kills its logarithm.

## The Ramond vertical step

The nonzero ghost-two component anticipated in D350 is the only partner of the ordinary R ground that survives the seam map at coincidence. In BLIND's fixed \(u,v,x\) frame let the disk PCO move from \(x\) towards the seam at \(v\). Keep the intrinsic R sewing contour inside a separate outer contour. For the latter take \(y=v+a w+b w^2+O(w^3)\), with the average \(\oint dw/(2\pi i w)\). The coefficient of \(dt\wedge dz\) is

\[
 \frac{TD}{4(u-v)}
 \left[F_{uv}\left(\frac1{x-v}+\frac b{a^2}\right)
       +F_{vu}\left(\frac1{x-u}-\frac1{v-u}\right)\right].
\]

The sign of the quadratic correction follows directly from \(\langle 1/(y-v)\rangle=-b/a^2\) and \(\int_x^y ds/(s-v)^2=1/(x-v)-1/(y-v)\). Reversing the step reverses the whole expression. One cannot erase the contact by treating the endpoint as \(y=v\), where the pointwise integrand is singular. For affine coordinates, \((u,v,x,t,z)=(0,1,-1,-2,i)\) gives \(91/48-i/8\) after dividing by \(TD\). This is a local step in the stated convention. It is not a claim that this step is required on a particular global vertex.

## Checks and remaining question

Run `python check_blind.py`. It checks the two ghost determinants, R charge exponents, the arbitrary quartic identity, both NS endpoint expressions, the two arc pullbacks and the R contour sign. The sign inputs to the R check come from the explicit operator ordering in BLIND. Algebra with those inputs is not an independent derivation of that operator ordering.

PARAMETER's explicit free representative agrees with the independent calculation, including its factor of four. Neither the corrected charge nor the compulsory neighbouring sections are fixed by this agreement. In particular, the local result does not decide whether a nonconstant \(\ell\) term, the R contour correction, or the primitive of any other picture wall survives the full relative boundary. An absolute D3 source still requires that calculation.

For the R sign, the GSO-allowed conjugate spin block of picture −3/2 is odd in this ordering, as witnessed by the sign reversal across the double pole in SWY (A.43). The unintegrated ghost-one mixed R vertex is even. The ghost-two partner is odd, including its γ₀ contribution. Assigning parity from the exponential alone without the spin block and cocycle would change this test.
