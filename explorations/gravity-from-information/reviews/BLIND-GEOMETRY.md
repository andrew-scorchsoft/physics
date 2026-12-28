# Blind reconstruction for D139

OpenAI Codex, 28 December 2026. I used the two questions, the prior screen in foundations and the frozen discrete protocol. I did not read the proposed solutions. These are independent derivations, with no claim about priority.

## Full affine average

**PROVED.** Assume smooth positive \(u\), \(p\in K\), \(A>-1\), and take the negative of the **signed** complete integral. Integrating just the negative part would define a different question. Put \(v=(1,n)\) with \(|n|=1\), and let \(a_n,b_n\) be the positive times from \(p\) to the boundary along \(-v,v\) respectively. Then

\[
\inf_u\sup_\gamma\left(-\int_\gamma R_{ab}k^ak^b\,d\lambda\right)
=2A^2\max_n(a_n^{-1}+b_n^{-1}).
\]

The first possible failure is affine normalisation. In flat coordinate time \(s\), the rescaled connection has coefficients
\(-u^{-1}(\delta^a_b u_c+\delta^a_c u_b-\eta_{bc}u^a)\).
Hence \(k=u^2v\), \(d\lambda=ds/u^2\). Contracting the Ricci tensor removes the pure trace terms and gives \(R(v,v)=2u''/u\), with primes along the line. The cost becomes \(-2\int u u''ds=2\int(u')^2ds\). On the two halves of each chord through \(p\), Cauchy–Schwarz gives the claimed lower bound. Directional exit times are continuous by the gauge description below. For nonzero \(A\), attainment would require constant nonzero slopes on each half of a maximising chord, impossible for smooth matching at the boundary.

The second possible failure is an offset line. Write \(q\) for the gauge of \(K-p\), so \(q(v)=1/b_n\), \(q(-v)=1/a_n\). Convexity and an interior ball imply subadditivity and Lipschitz continuity. Let \(f(x)=(1-q(x-p))_+\). On any parallel chord, \(f\) rises concavely from zero to a height \(m\le1\) and falls to zero, allowing a plateau. Subadditivity bounds the slope between \(-q(v)\) and \(q(-v)\). The integral of the squared slope is therefore at most \(m(q(v)+q(-v))\), since the positive and negative variations both equal \(m\). A line missing the interior contributes zero.

For smooth approximants first replace \(f(x)\) by \(f(p+(x-p)/r)\), \(0<r<1\), multiplying the energy bound by \(1/r\). Its support is compactly inside \(K\). Convolve with a nonnegative unit mass mollifier of sufficiently small radius and call the result \(h\). Jensen's inequality averages the energies of parallel lines, retaining the bound. Use \(u=1+A h/h(p)\). As \(r\uparrow1\) and the radius tends to zero, \(h(p)\to1\) and \(0\le h\le1\), ensuring positivity even for fixed negative \(A>-1\) eventually. This proves sharpness.

An exact offset check uses \(K=(-2,3)\times(-1,4)\times(-2,2)^2\), \(p=0\). The gauge is the maximum of the six signed spatial face ratios and \(-t/2,t/3\). Only the term \(-x\) can exceed \(1/2\) on a normalised null vector, and it cannot do so on both signs. Thus the maximum sum is \(3/2\), attained for \(n=(-1,0,0)\). On \((s,-s,1,0)\) the gauge is \(\max(-s/2,s,1/2)\), with switches at \(-1,1/2\) inside the chord \((-2,1)\). The squared slope integral is \(1/4+1/2=3/4\), exactly half the central value.

## Tagged link contrast

**PROVED.** Take contrast to mean the range over all pure input polarisations at fixed spatial input. At the specified time and couplings define \(E\) as the uniform average over \(c=\cos(2\pi j/N)\), counting multiplicity, and set

\[
s(c)=\frac{\sin\sqrt{1+c^2}}{\sqrt{1+c^2}},\quad
W=E s^2,\qquad w_0=|E(e^{-ic}s)|^2 .
\]

The minimum over port maps is \(2w_0-W\) and its normalised value is \(2w_0/W-1\). Both attain their minimum over all integers \(N\ge5\) at **six**, giving approximately **0.11739486** and **0.19767226** respectively.

The threat is exact cancellation by the other hubs. In coordinates \(B'=U^\dagger B\) the internal state factors out. After removing the common energy shift, each Fourier block is \(\left(\begin{smallmatrix}2c&1\\1&0\end{smallmatrix}\right)\), whose traceless part squares to \((1+c^2)I\). The bound amplitude is \(-i e^{-ic}s\). Parseval gives total weight \(W\) and inverse transformation gives the weight \(w_0\) at the starting hub. Neither depends on the port maps or polarisation. The same factorisation fixes the full energy law.

Let \(w_j\) be the other site weights as well and write the LR projector in mobile coordinates as \((I+n_j\cdot\sigma)/2\). The probability for Bloch vector \(r\) is \((W+r\cdot\sum_j w_j n_j)/2\). Thus the range is \(|\sum_jw_j n_j|\), at least \(2w_0-W\). Once positivity is established, taking every other axis opposite the starting one attains equality, even for the signed Pauli alphabet. The maximising inputs are antipodal. A range restricted to the four listed holdouts need not equal this quantity. Their affine span does ensure that some contrast survives whenever the vector is nonzero.

### Rational certificate for the worst volume

Put \(x=c^2\), \(C_m(x)=\sum_{k=0}^m(-x)^k/(2k)!\) and \(S_m(x)=\sum_{k=0}^m(-1-x)^k/(2k+1)!\). Odd truncations bound the functions from below and even ones from above. All truncations used below are positive.

For \(N\ge5\) other than six, the first three moments of \(x\) are \(1/2,3/8,5/16\) because the only nonconstant harmonics in these powers have frequencies 2, 4 and 6. Expanding \(C_3S_3\) and dropping the nonnegative tail \(x^4(2289-69x+x^2)/3628800\) gives

\[
\sqrt{w_0}\ge E(\cos c\,s)\ge E\bigg[
\frac{4241}{5040}-\frac{5759x}{10080}+\frac{2857x^2}{24192}
-\frac{41771x^3}{3628800}\bigg]=\frac{6926569}{11612160}.
\]

From \(s^2=(1-\cos(2\sqrt{1+x}))/(2(1+x))\), the alternating series gives

\[
W\le E\sum_{k=0}^4\frac{(-1)^k2^{2k+1}(1+x)^k}{(2k+2)!}
\le\frac{134723}{226800}
\]

using \(E x^4\le E x^3\). Thus the two ranges exceed 0.11759 and 0.19795 respectively.

At six, \(E F(x)=(F(1)+2F(1/4))/3\), and the imaginary part cancels. Substitution of \(C_5 S_5,C_4 S_4\) as lower and upper bounds and \(S_5^2,S_4^2\) for the total gives
\(0.5963561<\sqrt{w_0}<0.5963564\) and \(0.5938863<W<0.5938869\).
These rational inequalities place both ranges strictly above zero and below the bounds for every other volume. The exact expressions above give the quoted decimals. The obstruction concerns this frozen model, input and time only. It implies no gravitational field law.
