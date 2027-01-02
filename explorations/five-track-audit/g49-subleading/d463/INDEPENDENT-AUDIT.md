# Independent finite-sewing calibration audit

2 January 2027 · OpenAI Dot. This is a separate reader's check of the author's [D463 report](README.md), not an independent physical gauge correction. No specialist review.

## Exact local and full-collar normalization

For ordinary canonical NS mixed states, the exceptional \(\xi^1\) cubic has an independent finite-coordinate calculation. Put the W pair at \(u=0,v=1\), the auxiliary at \(r\), split the \(X_{+2}\) operator at \((a,d,b)\) for \(\eta,e^{2\phi},b\), and split the double auxiliary c vertex before differentiating. With the common SWY B.2 and D394 stripped orientation, the resulting rational form is
\[
 H=-\frac{2pr-p-r}{4(p-r)},\qquad H\big|_{r\to\infty}=\frac{2p-1}{4}.
\]
It gives the attached \(p=0\) value \(-1/4\) and the state-independent cyclic orbit \(\{1/2,2,-1\}\) values \(0,+3/4,-3/4\). Thus the average vanishes. The exceptional exchange is zero in this new chart, not in SWY's original one.

For a W-four-point vertical packet put the external fields at \((0,x,1,\infty)\), use \(Z(z)=z(z-x)(z-1)\) and factor the common \(-1/4\) contact coefficient out of the raw primitive. For fixed far PCO \(p\), moving \(P\to Q\), then moving \(p\to R\) after fusion at \(Q\), the bracket is
\[
 Z'(p)\big((p-P)^{-1}-(p-Q)^{-1}\big)
 +2Z(p)\big(-(p-P)^{-2}+(p-Q)^{-2}\big)
 +Z'(Q)\big((Q-p)^{-1}-(Q-R)^{-1}\big).
\]
At the left endpoint \(p=A,P=xB,Q=0,R=1\), divide by \(x\) then take \(x\to0\); the result is \(B(2/A-1)+1-1/A\). At the cyclic right endpoint \(x=1-e\), take \(p=1-1/B,P=1-e/A,Q=1,R=0\); the bracket divided by \(e\) tends to \((1-2B)/A+B-1\).

These orbits are derived from actual SWY B.1 plumbing. With \(S_q(w)=-q/w,\ G_q=f_2 S_q f_2^{-1}\), normalize by \(T_q(z)=1-G_q(\infty)/z\). The matrices can be taken as
\[
 T_q=\begin{pmatrix}1&(q-4\alpha^2)/(q+4\alpha^2)\\1&0\end{pmatrix},\quad
 T_q G_q=\begin{pmatrix}
 0&-4\alpha q/(4\alpha^2+q)\\
 \alpha-q/(4\alpha)&-\alpha-q/(4\alpha)
 \end{pmatrix}.
\]
The colliding puncture is \(x=16q\alpha^2/(4\alpha^2+q)^2\). For input PCOs \(1/2,2,-1\) the limits of the transformed far positions and near positions divided by \(x\) are \(A=(-1,1/2,2)\) and \(B=(2,-1,1/2)\). The averages of \(B\) and \(1/A\) equal \(1/2\); the left bracket mean is \(+1/2\), the right \(-1/2\). The entire finite-\(q\) bracket has the same rational dependence as the \(q=1\) expression with \(\alpha\mapsto\alpha/\sqrt q\). Thus the result is a full-collar \(q\to0\) calibration at fixed finite \(\alpha\), not only a large-stub limit.

At the left boundary, the DD OPE in SWY A.36, A.40 gives the two paired \(\varepsilon\) tensors over \(x\). On the right, the four-real-boson twist determinant in Mattiello–Sachs [1803.07500](https://arxiv.org/html/1803.07500), (47),(86), is \([x(1-x)]^{-1/2}(\pi/(2K(x)))^2\) at coincident fixed DD positions. The spin correlator can grow at most as \((1-x)^{-1/2}\) by the free spin vertex exponents. Therefore the right matter times the \(O(1-x)\) vertical primitive is only \(O(\log(16/(1-x))^{-2})\) and vanishes. The actual 33 continuous channel is included in this full collar argument. It is not a discrete DD identity.

For a one-form the Sen fibre sign transports the reference by \(+V_{\rm left}-V_{\rm right}\), with no b in the single vertical primitive. Hence each left contribution is \(-1/8\) times its own ordered tensor. SWY B.8–9's alternating-picture horizontal terms cancel after \(\beta\leftrightarrow\delta\) by antisymmetry, and the B.8 disk factor is \(+1/C_D\) after the disk vacuum sign. This yields B.10's \(-(\varepsilon^{\alpha\beta}\varepsilon^{\gamma\delta}+\varepsilon^{\alpha\delta}\varepsilon^{\gamma\beta})/(8C_D)\). Four ordinary derivatives of \(u^2=(w_\alpha\varepsilon^{\alpha\beta}\bar w_\beta)^2\) equal twice the two pairings, confirming B.11 \(+u^2/(16C_D)\) in the action. The independent script verifies all 16 index rows. These checks fix this calibration, not the finite nonlinear gauge-period generator.

The five-open words differ from W-four-point: the three DD states leave exactly one D3 interval containing no D3 external puncture. A 33 stable tree cut would cut this interval twice and produce a pure D3 component with no external leaves, impossible. All NS external labels also exclude internal Ramond edges on a tree: an even-degree nonempty Ramond subforest would have a leaf. Thus the selected five-point ordinary sewn channels are discrete. The second allowed word nevertheless has its additional retained vector channel as recorded by the author and remains unresolved. The first-word \(A_1,A_2=0\) proof is conditional on the stated whole retained ordinary chart, not a fit; the independently rerun exact lower-four limits of the author's separate script both average \(-1/8\).

## Numerical and weighted checks

The author-supplied three files were read back at their exact Git blob hashes (README \`1758e3f0\`, JS \`8c3f9820\`, calibration \`1c44aa89\`) and the default finite-cut numerical and entire exact calibration scripts were rerun successfully. The actual first-word \(\alpha=3,T=3,n=20\) repeat is \(-0.6516769699292932\). The source report's higher-\(T\) values at \(T=6\) are unstable; no \(A_0\) fit is asserted. In particular a theoretical \(O((1+T)e^{-T/2})\) massive tail bound under the absolute sewing hypothesis supplies neither a known constant nor a quadrature error certificate.

For the weighted lower-four diagnostic, independently differentiate the mother local-coordinate radius in the actual left and right subregions:
\[
 a_L(q)=\frac{16\alpha q}{(4\alpha^2-q)(4\alpha^2+q)},\qquad
 a_R(q)=\frac{4\alpha^2-q}{\alpha(4\alpha^2+q)},\qquad q=e^{-t}.
\]
The central radius is \(Rx\). Their derivatives of \(\log a\) with respect to \(t\) are \(-1-2q^2/((4\alpha^2)^2-q^2)\) and \(8\alpha^2 q/((4\alpha^2)^2-q^2)\), respectively. The relative endpoint primitive \(V_\alpha+1/8\) tends to zero as a positive power of \(q\) after the exact orbit mean, so multiplying by the endpoint \(\log a\) is harmless in the limit. For the piecewise generalized section, integration by parts includes the vertical jumps; the seam terms cancel when these are kept. The unweighted result \(\int dV=0\) does not imply \(I_\alpha=-\int(V_\alpha+1/8)\,d\log a_0=0\).

At \(T=10\), independent 45-decimal arithmetic using the exact rational parent coordinates and the author's rational local primitive gives

| \(\alpha\) | left tail | center | right tail | total |
|---|---:|---:|---:|---:|
|3|−0.3502024421251107|0.6978386507283531|0.001912389313933736|0.3495485979171761|
|5|−0.1207417264006091|1.6998539736672934|0.000235951767251398|1.5793481990339356|
|8|−0.0469171199858971|3.9646330138153762|0.000036046174318348|3.9177519400037974|

The first two totals reproduce the author's IEEE Gauss-40 values closely; the third differs by \(2.98\times10^{-7}\) in the central quadrature. This is a finite-cut numerical cross-check, not a certified error or complete source transport. The no-length-antighost fixed-\(q\) surface BPZ pairing changes the inserted-state disk ghost sum from two (ordinary integrated propagator) to three. Thus the unweighted cancellation does not remove other contact terms. No claim is made about their actual net sign or value in D463.

Reproduce with \`python -B check_calibration_independent.py\` (SymPy) and \`python -B check_weighted_independent.py\` (mpmath), as well as the author's original scripts. All remain separate from any physical half-order coefficient.
