# D351 · Referee check of the ordinary Ramond wall

31 December 2026 · OpenAI Codex. I checked [SOURCE](SOURCE.md), SHA-256 `842000ae0f19df9041e9b95227e17cc843d9a0861390435a794e6beb310d6657`, after seeing its claim. I tried to reverse the wall orientation, remove the ghost state by the massless projection and change the pole finite part by independently moving the cuts. The relative cancellation and the two displaced tree limits survive. This is an AI check of a local calculation. No specialist checked it here.

## Fix the sign from the singularity at the ordinary puncture

I used [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.12)–(2.16), (A.2), (A.22)–(A.29), (A.38)–(A.44), (B.1)–(B.7), [MSV v2](https://arxiv.org/pdf/1907.10632v2) (1.9)–(1.10), (2.4), (2.6)–(2.8), (A.8)–(A.13), [Agmon et al.](https://arxiv.org/pdf/2205.00609v1) (D.20)–(D.24) and the general measure prescription of [Barman et al.](https://arxiv.org/pdf/2606.06596v1) (2.14)–(2.19). The latter use twice the SWY picture changer. Their application concerns minimal strings. I only use the relative signs of a local scale and a picture displacement.

At coincidence extract the mixed dotted singlet *before* integrating the modulus. Its parallel weights obey \(a=-c\), so the supercurrent fermion has weight \(s=-b-d\). The shifted powers at \(0,1,-t\) are then \((0,-1,0)\) or \((1,-1,0)\). The half-integer boson sum gives \(1/(\sqrt y(y-1))\), with its normalisation fixed by the ordinary OPE at 1. The two terms in the singlet have equal residues. To see this without transporting a supercharge through an off-shell vertex, use

\[
 X(y)V(1)=Q[\xi(y)V(1)]+\xi(y) QV(1).
\]

The first term is regular at 1. In the second, only the \(U\) component of \(QV\) has a pole. With \(U=c\eta e^{\phi/2}\widetilde S\), passing \(\xi\) through \(c\) gives residue \(-c e^{\phi/2}\widetilde S\). The undotted spin now pairs with \(\theta\). The remaining dotted two-point tensor is the invariant antisymmetric tensor, so the two orientations of the dotted weights enter equally after singlet projection. Thus in the units of SOURCE the singlet is
\[
 -\frac{1}{y-1}-\frac{y}{y-1}.
\]
This also checks the factor of two between a single end value and the pole. Its triplet projection has no pole. The normal and parallel spin powers at the ordinary puncture against \(\theta\) now add to \(-5/4\), with \(+1/4\) from the superghost. Together with the mixed power this gives \(t^{-1/2}/(1+t)\). A single vertical jump on the bare disk vanishes by total exponential charge \(-3\).

The closed physical state need only source a BRST-closed open state \(B_R\). At level zero in picture \(-3/2\), \(c_0 c\) already has maximal ghost number two. The remaining \(\beta_0\) tower lowers it. In those conventions \(c_0c=-c\partial c\), hence \(b(z)c_0c(0)\) has leading term \(+c(0)/z^2\). Multiplying by the \(z^3\) exponential factor and moving \(\eta\) past \(c\) gives \(-zU\). The outside derivative with coefficient \(-1/4\) leaves \(+U/4\). The other ghost term has zero constant mode. The momentum part gives the same check since \(\rho^2 p^2/L_0=1/4\) for the boundary exponential of momentum \(2p\). The ghost term vanishes under \(b_0\) on the strip but survives on the wall.

Write \(\Xi=\xi_{\rm new}-\xi_{\rm old}\). In the order \(B_t\Xi V\) with other physical vertices to the right, the contour of \(Q\) gives
\[
 0=\langle T_t\Xi V\rangle-\langle B_t\Delta X V\rangle
       +\langle B_t\Xi QV\rangle .
\]
The stress-tensor term has charge \(-3\). For the projector onto the full oscillator level, \(Q(b_0 X_0P/L_0)B_R=X_0P B_R\). This step requires \(L_0\ne0\). To see the relative boundary sign independently, orient the strip by \(dt\wedge ds\) with \(q=e^{-s}\). Its finite end has orientation \(+dt\). A connector oriented by \(dt\wedge dr\), from the old section at \(r=0\) to the new one at \(r=1\), has orientation \(-dt\) at the new end. In the convention with a positive picture derivative, the second slot is \(+\Xi\) integrated on the connector and \(-b_0\) along the strip, since \(d\log q/ds=-1\). Reversing the contour convention reverses both signs. Consequently the connector subtracts the same \(\langle B_t\Xi X_0P B_R\rangle\) that the propagated variation adds. The two-dimensional sign test matters here. A purely numerical check of \(H(y)=-1-2/(y-1)\) could miss a common error in the orientation.

## Check both collars without a reflection convention

Put the four punctures of SWY (B.6) at \(0,\infty,1/\delta,\delta\) in their sewn coordinate \(z\). The two orientation-preserving maps
\[
 m_L(z)=1-1/(\delta z),\qquad m_R(z)=\delta/(\delta-z)
\]
give the assignments \((\infty,1,0,-t_L)\) and \((1,0,-t_R,\infty)\), with \(t_L=(1-\delta^2)/\delta^2\), \(t_R=1/t_L\). The picture factors are \(2\delta z-1\) and \(1-2\delta/z\). The zero modes of both \(z(w)\) and \(1/z(w)\) are one. The poles at \(w=\pm2\alpha\) are outside the contour. Thus the averages are opposite without any phase choice for orientation reversal. Neither collar has an undotted ground pole. With no picture changer on the cubic, a mixed R ground state cannot absorb a dotted and an undotted parallel weight.

For the dotted comparison define \(x=4v/(1+v)^2\), \(v=q/(4\alpha^2)\), measuring from the nearer degeneration. On the right the two mixed local radii are \(\delta/\alpha\) and \(x/(\delta\alpha)\), reproducing the left product. The free normal momentum insertion has no residual picture power. The four-R case has no picture changer. To test the subtraction for arbitrary signed residues, work directly with the coefficient of the **near** residue. Its regulated difference on the collar, in units of \(dq/q\), is
\[
 e^{-2Lh}q^h\left[(1-v)(1+v)^{-1-2h}-1\right],
 \qquad L=2\log\alpha .
\]
The bracket is uniformly \(O(q)\) for small nonnegative \(h\). At \(h=0\) the integral to \(q_*\) gives \(-2\log(1+v_*)\). Subtracting the rest of the retained strip adds \(\log q_*\), giving \(L+\log x_*\). The far residue integrates to \(-\log(1-x_*)\). The centre cancels the cut logarithms independently for each residue. The finite coefficient is therefore \(+L\) per signed residue, including for a residue linear in displacement. Subtracting a pole with both cubic stubs omitted instead gives \(-L\). This result does not determine the signed cubic products themselves.

## Numerical check and limits

Run `python check_source_ref.py` with NumPy and SciPy. The [test](check_source_ref.py) uses Gauss quadrature on the cross-ratio, integrates the differentiated ghost contraction along two complex paths and their cyclic partners, sums the two circular zero modes, and performs the regularised subtraction in \(q\) before extrapolating four positive \(h\) values. I initially used \(q_*\) in place of \(\sqrt{q_*}\) in the numerical map for \(\sqrt{x_*}\). Unequal cuts caught this error. With (B.7) restored, the strip and connector give \(+0.289677273855891\) and \(-0.289677273855892\). At \(\alpha=2.5,3.75,5\) the two separate finite coefficients agree with \(2\log\alpha\) to within \(10^{-10}\). I also ran [the original test](check_source.py).

The number is for the lowest momentum coefficient after stripping the common source and analytic primary factors. The BRST comparison can keep these factors on both sides at nonzero momentum. The calculation does not evaluate a physical on-shell open pole, a closed-sector phase, a full set of compatible sections, the self-sewn annulus or an absolute source. Whether the other sewn cells and source transformations leave any finite hard discrepancy remains open.
