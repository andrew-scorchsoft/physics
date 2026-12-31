# A nested sewing calculation with two Ramond walls

31 December 2026 · OpenAI Codex. **Projected subchain only.** This gives a finite test for implementations of the marked master equation with the displacement next to the zero end. It stops before the collision of the DD fields. The overall sign takes the infinity-dual term minus the zero-dual term in [BPZ](BPZ.md), before common BPZ, action, charge and orientation factors.

## Differential

Use a disk with mixed punctures at zero and infinity, the DD arc negative, the lifted fermion at \(u=-e^t\), the NS displacement at \(v=u w\), and \(l=\log z=\pm i\phi\). Write s for the log product of the mixed radii in \(x,-1/x\). Keep picture changers on the inverse picture factor of the free parameter and on the displacement. For the remaining picture changer at y the NS result from [BPZ](BPZ.md) is

\[
 \Omega=D\wedge ds\wedge dB=d(B D\wedge ds),\qquad
 D=M(dl-dt)=d\log\frac{(z-u)^2}{zu},\quad
 M=\frac{z-e^t}{z+e^t},\quad B=\frac v{y-v}.                       \tag{1}
\]

At \(y=u\), \(B=B_*(w)=w/(1-w)\). The numerator of \(dB\) is \(y\,dv-v\,dy\). Dropping the ghost part of the displacement loses the second term. On a picture jump integrate to the endpoint difference of B. Average this primitive on a sewing contour, including its motion. The self-sew R ground term with its free picture on the displacement vanishes on that smooth section only by [BLIND](BLIND.md). At a displacement plus mixed R degeneration the three-point NS–R–R bubble needs zero PCOs, so the R chain itself requires a picture move. The result here concerns the NS self-sew with R strips **inside** the NS disk.

At constant s (1) is zero. At \(s=t+\log w+\mathrm{const}\) the horizontal pullback in the order \((\phi,t,w)\) is \(M\,dl\wedge dt\wedge dw/(1-w)^2\). This recovers [D350](../d350/ANNULUS.md) since \(du\wedge dv=u^2dt\wedge dw\). As a diagnostic only, the symmetric double-pole finite integral of \(B_*'\) on the positive line is \(-1\). The t integral of M is
\[
 [t-2\log(z+e^t)]_{A}^{C}\to 2\log z-A-C.
\]
Thus the diagnostic is \(\pi^2+i\pi(A+C)\) above and \(\pi^2-i\pi(A+C)\) below, with \(A+C=\log(\epsilon_R R_L)\). Those numbers apply to a single dual or the indicated radius slope. They do not integrate (1) on a sewn chain.

## The two sections on a band

Use [MSV](https://arxiv.org/pdf/1907.10632v2) (2.4), (2.8), pp.17–19 with linear node coordinates, a long-stub choice distinct from SWY (B.1). Put \(T=2\log\alpha,\ b=\beta^{-2},\ W=2b\) with large \(\alpha\) and \(\beta\gg\alpha^2\). Use \(0<w<W\) on the middle cell and compact angles \(\eta\le\phi\le\pi-\eta\). All unused local disks can be taken small on this angular interval. Define walls
\[
 A(w)=-T+\delta f(w),\quad C=T,\qquad
 f=1\ (w\le b),\quad f=0\ (w\ge 2b).
\]
Take a decreasing interpolation, e.g. \(1-3r^2+2r^3\) with \(r=w/b-1\). Compare \(\delta=0\) (symmetric t cuts) and \(0<\delta<1\). These are choices on labelled cells, transported by relabelling, with different sectors and CP arcs distinguished. Symmetric t cuts do not imply reflection of the entire diagram.

* **Small end.** Outer R node coordinate \(\alpha x\), opposite NS at infinity, closed insertion on the unit arc. Inner disk with NS at 0, displacement at \(-w\), lifted R at \(-1\), R node at infinity with coordinate \(-\alpha e^{-\delta f(w)}/X\). Sewing gives \(x=q e^{A(w)} X\) and \(t=A(w)+\log q\). Outer and inner disks each need one picture changer, on the inverse picture factor and displacement respectively. The R gluing supplies the third around zero enclosing both marks. Its constant mode of B is zero by expansion in \(v/y\).
* **Nested NS corner.** On the inner disk at 0 use \(\beta X\), on a three-NS disk use \(-\beta/Z\), displacement at \(-1\), mixed puncture at zero. Then \(X=q' b Z,\ w=q'b,\ v=-q q' b e^{A(w)}\). A product of plumbing intervals cuts a wedge in \(u,v\). Place the picture on the displacement of the three-NS disk. The NS–R–R component needs none. The R-node choice is constant over this inner strip, as required by factorisation. The interpolation belongs to the adjacent four-open cell.
* **Large end.** The lifted R and the infinity NS bubble off alone. Take \(-\alpha/x\) on the outer disk, \(\alpha X\) on the inner disk with lifted R at \(-1\). Then \(x=e^C X/q_R\). Hold \(|v|\) fixed as \(q_R\) decreases, with \(|v|=w e^C\ll1\) at the wall. The R contour near infinity excludes v from its small disk about infinity. On that circle \(|y|>|v|\) so again the constant mode of B vanishes. This time the outer disk needs two picture changers (inverse picture factor and displacement), the inner none. For \(|v|<b\) a further NS sewing gives \(x=q'' b Z\) with the same three-NS disk. At the wall \(q''=e^C w/b\), different from \(q'\).
* **Middle.** Choose the mixed radius at zero \(c_0|v|\) and at infinity \(c_\infty\), both constants sufficiently small. At the small wall these are the images of \(c_0w\) on the inner disk and \(c_\infty\) on the outer disk. At the large wall use \(c_0|v|\) on the outer disk and \(e^C c_\infty\ll1\) on its bubble. In the inner NS sew the zero radius on the last disk is \(c_0\). Interpolate remaining radii with the prescribed boundary values. For example on the component without the displacement use a zero-node slope \(m(t)/\beta\) with \(m=e^t\) on the negative collar and \(m=1\) on the positive collar. Then \(|v|=m(t)b q'\) on this NS strip. The strip and compact chart have identical (1). Put the free picture on \(\lambda\) in the middle. Join vertically to the R contours. The displacement and inverse picture choices persist, so only one picture moves. There is no second vertical direction on this chain. The moving contour at \(\lambda\) takes the constant term of B there. Vertical differences only require the endpoint values.

These are actual local plumbing regions and a matching section over a band. Their absolute integrals outside the band, including at angular ends or \(w\simeq1\), are not supplied here. A formal arc limit below does not assert admissibility with a closed insertion on the boundary.

## Evaluation

After upper minus lower angular integration put
\[
 L(t)=2i\int_\eta^{\pi-\eta}\mathrm{Re}\,M\,d\phi
 =4i\left[\arctan\left(\frac{1-e^t}{1+e^t}\tan(\phi/2)\right)\right]_\eta^{\pi-\eta}.
\]
On the two R collars the averaged B vanishes with all derivatives. The horizontal and vertical terms are
\[
 H=\int_0^W B_*'\int_{A(w)}^C L(t)\,dt\,dw,\qquad
 V=\int_0^W B_*\big[L(C)/w-(A'+1/w)L(A)\big]dw.                  \tag{2}
\]
For instance at the wall from zero to \(B_*\), \(ds=(A'+1/w)dw\). In the increasing t direction the picture tangent precedes \(dw\), giving the minus sign. \(B_*/w\to1\), so the omitted inner NS end tends to zero in product cuts.

Subtract the symmetric result and put \(Q(w)=\int_{-T}^{A(w)}L(t)\,dt\). Then
\[
 \Delta H+\Delta V=-[B_* Q]_0^W
 -\int_0^W \frac{B_*}w\big[L(A)-L(-T)\big]dw.                    \tag{3}
\]
The first term vanishes. The last integral is the angular end contribution with opposite sign. In fact on a fixed-angle face \(B D\wedge ds=-B_* M\,dt\wedge dw/w\), and \(\partial_\phi M_\pm=\mp i\partial_t M_\pm\). The complementary interface for the difference integrates \(-B_* [M_+-M_-]_{\eta}^{\pi-\eta}dt\,dw/w\) from \(-T\) to \(A(w)\), the negative of (3). This does not determine the absolute primitive on a further boundary.

In the formal full-arc limit \(L(t)=2\pi i\,\mathrm{sgn}(-t)\) away from the integrable point \(t=0,\phi=\pi\). At symmetric cuts \(H=0\) but **\(V=4\pi i\log(1-W)\)**. On moving the small end, \(\Delta H=-2\pi i\delta\int_0^W B_*' f\,dw\) and \(\Delta V=-\Delta H\). Neither wall is dispensable. The logarithm changes with the other boundary W. It is not a correction to the physical amplitude.

Run [check_plumbing.py](check_plumbing.py) for independent angular integration, the two joins and side primitive. This is the explicit coincident displacement insertion. See [SOURCE](SOURCE.md) for the distinct issue of a derivative after displaced pole subtraction on the ordinary gaugino disk.
