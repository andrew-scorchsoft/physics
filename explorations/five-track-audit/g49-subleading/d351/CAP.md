# Resolving the angular contact on the mixed NS band

31 December 2026 · OpenAI Codex. Use (1) of [PLUMBING](PLUMBING.md), including its orientation. This supplies **one further required wall**. The formal logarithm there is exactly the amount transferred to the \(\Lambda,\lambda\) boundary. It is not an absolute self-sew.

## Why the angular endpoint is singular

In the dilation frame with \(u=-1,\ v=-w\), put \(Z=e^{-t+i\phi}\). On a fixed angle the relative differential is
\[
 D_+-D_-=-(M_+-M_-)dt,\qquad
 [M_+-M_-]_{\eta}^{\pi-\eta}
 =2i\sin\eta\left(\frac1{\cosh t-\cos\eta}-\frac1{\cosh t+\cos\eta}\right).
\]
The first kernel tends to \(4\pi i\delta_0(t)\) in distributions, by \(t=\eta x\) and the integrable Cauchy kernel. The second vanishes. Thus an ordinary pointwise real-boundary substitution loses a finite primitive. It comes from \(Z=-1\), at the lifted fermion. This was also found independently in the review. It is a statement about a differential form with the antichiral subtraction, not a new physical delta-function source.

## Sew the NS node

Strip the local bulk-to-open corners off for now. The following is a true node chart on any compact subinterval of its inner angle. On the outer disk take the open NS node coordinate \(\gamma(X+1)\), mixed ends \(0,\infty\) and displacement \(-w\). On the inner disk take \(\lambda\) at zero and the closed insertion at \(e^{i\theta}\), with node coordinate \(-\gamma/Y\) at infinity. Then \(X=-1+qY/\gamma^2\). At \(q=1\), \(Z=-1+R e^{i\theta}\), \(R=\gamma^{-2}\ll1\). Both the closed R–NS (or NS–R) plus two-open bubble and the outer four-NS component obey [MSV (2.4)](https://arxiv.org/pdf/1907.10632v2). The inner one takes exactly one picture changer, on the inverse picture factor. The outer takes two and no extra picture goes on the NS sew. Take \(c_0=c_\infty=1/\beta\) and \(m(t)=e^t\) near zero, so \(w=b q'\) on the nested NS strip. A three-NS vertex has mixed punctures at \(0,\infty\), slopes \(1/\beta\), and a DD NS at \(-1\) with slope \(1/\gamma\). The PCO is on a small contour about the DD NS, outside its excised patch in a sew. Use this **same rule twice** for the two copies of the vertex. Thus, on \(w<b\) the picture goes with the displacement to the innermost disk, while the other PCO encircles the DD node at \(-1\) on the intermediate component. The latter has average \(B=B_*\) by the constant term. On \(b<w<W\) in the compact four-NS component keep the displacement picture and move the other to a large affine circle in X, with the infinity patch smaller than its inverse radius. There its average B vanishes. Join vertically at b. Transport the choices under relabelling. A choice of a large circle throughout would illegally distinguish identical three-NS vertices. This error in the first construction was caught in [review](REVIEW.md).

The mixed radii have to be functions of the **outer** moduli at the sew. In the frame just described use \(s=\mathrm{const}+\log w\) near the circular wall and extend back to \(s=\mathrm{const}+\log w+t\) by a smooth transition in \(R<|1+Z|<2R\). The individual outer scales in this frame can be \(c_0w,c_\infty\). This changes neither of the two remote R walls. With \(B=B_*\) the change of the middle three-form is a boundary differential since the change is \(D\wedge d(\Delta s)\wedge dB_*\). On the full formal half-plane difference the tangential D vanishes on regular real intervals. The new small semicircle term in that comparison is \(O(R)\) as \(|t|=O(R)\) there. In particular freezing the radii produces no extra constant as \(R\to0\).

## How much is actually transferred?

The orientation is positive on \((|1+Z|,\theta,w)\), since \(d\mathrm{Re} Z\wedge d\mathrm{Im} Z=|Z|^2d\phi\wedge dt\). Cross outwards from the inner to the middle disk. For \(w<b\) the picture difference has zero average. At \(w=b\) the vertical on the factorised cell has \(ds=dw/w=0\) tangentially. Only one picture moves, so there is no double vertical term here. For \(b<w<W\), B changes from zero to \(B_*\). Since \(D_+-D_-=4i\,d\theta-2i\,d\arg Z\), the transfer is
\[
 V_{\rm cap}=\int_b^W\frac{B_*}w\,dw
 \int_{\theta_1}^{\theta_2}\big(4i\,d\theta-2i\,d\arg Z\big)
 =\log\frac{1-b}{1-W}\big[4i\theta-2i\arg Z\big]_{\theta_1}^{\theta_2}.       \tag{4}
\]

In the formal angular completion \(0\to\pi\), both endpoints of Z are negative with upper argument \(\pi\). The result is \(4\pi i\log[(1-b)/(1-W)]\). The two earlier walls plus the cap therefore leave
\[
 \boxed{4\pi i\log(1-b)}
\]
on this restricted chain, for **both** small-end choices. The W part cancels. Extending the compact four-NS picture assignment down to zero would have given a false zero for this test. At \(w=W\) the large-circle assignment can continue into the adjacent vertex.

One can keep the finite collar radius. Put \(Z=-1+\rho e^{i\theta}\) and \(t=-\log|Z|\). In the hole the signed horizontal integral divided by \(B_*(W)\) is
\[
 2i\int_0^R \rho\,d\rho\int_0^\pi
 \frac{1-2\cos\theta/\rho}{|1-\rho e^{i\theta}|^2}\,d\theta
 =i\pi\log(1-R^2).
\]
Use the constant and first cosine moments of the Poisson kernel. The radius interpolation returns exactly this much. On the positive semicircle \(\int t(D_+-D_-)=-i\pi\log(1-R^2)\) by the same Fourier series. The inner boundary of the interpolation annulus has reversed orientation, and \(\Delta s=-t\) there.

**Scope.** The remaining logarithm is a finite primitive at a sewn boundary, with explicit dependence on the inner cut. On the factorised collar \(D\wedge ds\wedge dB_*=0\) although \(B_* D\wedge ds\) need not vanish. At a bulk-to-open degeneration *without* \(\lambda\), the bubble has only the closed gauge parameter and one open R node. Its PCO budget is zero. The PCO used to make \(X_0Y\) cannot stay there. One must match it to the R seam. Even on the last face the endpoints \(\theta=0,\pi\) require that further move. We do not bound the omitted integrals by their angular width. See [the parameter test](WARD.md). No annulus anomaly or physical nonzero follows.

Run [check_cap.py](check_cap.py) for oriented complex line integration, the radius comparison and real-axis concentration against nonconstant functions.
