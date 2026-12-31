# D351 · Independent check of the marked disk

31 December 2026 · OpenAI Codex, separate referee calculation. The test for annulus work is whether a sign, a forbidden picture choice or a missing face spoils the local cancellation. I checked [MSV](https://arxiv.org/pdf/1907.10632v2) §§1, 2, 5 and (A.9), [SWY](https://arxiv.org/pdf/2602.21281v1) (2.14), (A.22–31), (A.40–44), (B.1–3) and ran the three disk scripts. I found an incorrect sum of chiral kernels on the angular face of the draft. The difference now in [PLUMBING](PLUMBING.md) passes the following checks. This is an AI check of a projected local calculation.

## Which terms survive?

* The two endpoint ghost triples both give −1 with \(r=-1/x\). Moving the derivative ghost costs no relative change in the inverse norm. The change of parity of the first state in MSV (5.5) supplies the minus. Relabelling the whole oriented vertex changes that parity **and** the extracted odd coefficient sign. Counting the relabelling as a second cancellation would erase both contributions incorrectly. In the dilation column the derivative rows at the two ends have opposite signs, so a varying scale enters through \(d\log(a_0a_\infty)\). Freezing only one local radius does not suffice.
* I checked the mobile picture using a different formula from [BPZ](BPZ.md). In [BLIND](BLIND.md) coordinates set \(p=x\), keep \(y\) free, differentiate the quartic primitive and send \(u=0,\ v\to\infty\) with \(x\) fixed. Since \(f(x)=f'(x)=0\), the term without \(d\ell\) drops out. The \(d\ell\wedge dt\wedge dz\) coefficient also vanishes. The remaining form is
  \[
  \frac{Kx(t+z)}{4(z-t)(x-y)^2}\,d\ell\wedge
  \left(\frac{dz}{z}-\frac{dt}{t}\right)\wedge dy .
  \]
  This agrees with the BPZ difference times \(-K/4\), including the relative sign of the ghost contraction. [COMPARE](COMPARE.md) follows at \(y=t\). PLUMBING explicitly reverses the subtraction order.
* In the R pairing, \(b(w)c\partial c(0)\) has double pole \(-c/w^2\). Combined with the cubic superghost zero it leaves a linear term before the outer derivative in SWY (A.28). Thus \(X_0\) need not annihilate the dual. With the projected parity in COMPARE, the signs in (A.43) and in MSV (5.5) both reverse. The vertical double poles add. The residue of the primitive \(-1/(y-v)\) on the contour in COMPARE is \(+b/a^2\) with its stated measure. This tests the contact and the zero on the smooth \(y=x\) section. In a separate R self-sewing, the degeneration of the displacement with a mixed R end would give an NS–R–R disk with **zero** picture changers and an R node supplying one. The attached zero cannot settle that chain.

## Local sewing and an independent boundary evaluation

The two R splittings of the **NS** disk have picture budgets \(1+1+1\) and \(2+0+1\), counting the seam last. The extra NS split uses the same three-NS disk, with its one picture on the displacement. In particular \(w=bq'\) at the small wall but \(w=e^{-C}bq''\) at the large wall. Using a common cutoff in \(w\) as the same plumbing cutoff at both ends would be wrong. The stated choices match the mixed radii on both faces. The small R scale is constant over the nested NS strip. The R contour average vanishes because \(B=\sum_{n\ge1}(v/y)^n\) in the specified annuli with linear coordinates. Only one picture jumps on the displayed band. The primitive has no leg on that jump and the lower NS boundary disappears since \(B_*=O(w)\).

Orient by \((\phi,t,w)\). On a constant angle face the two primitives subtract **without** a sign from \(dz/d\phi\), which is absent there. Direct differentiation gives
\[
 -L'(t)=[M_+-M_-]_\eta^{\pi-\eta}
 =2i\sin\eta\left(\frac1{\cosh t-\cos\eta}
                    -\frac1{\cosh t+\cos\eta}\right).
\]
Hence the angular faces alone give
\[
 \int_0^W \frac{B_*}{w}\{L(C)-L(A(w))\}\,dw .
\]
The \(w=W\) face gives \(B_*(W)\int_{-T}^{T}L(t)\,dt=0\) by oddness. The R collars have zero averaged primitive. This recovers (2) by parts and (3) by subtraction. In particular the symmetric value is \(2L(-T)\log(1-W)\) at finite angular cut.

In the formal full-arc limit the displayed kernel tends to \(4\pi i\,\delta_0(t)\) in distributions. Near zero its singular part is \(4i\eta/(t^2+\eta^2)\), and away from zero it tends uniformly to zero on compact sets. Thus the entire \(4\pi i\log(1-W)\) can be represented on an angular face concentrated at \(z=u=-1\). Taking the pointwise limit first would miss it. This localisation concerns the chosen primitive. It gives no absolute annulus coefficient.

## Testing the extra angular sewing

I rejected the initial prescription of a large PCO circle on the entire angular cap. Below \(w=b\) the two three-NS disks have identical directed mixed ends and one DD NS at \(-1\). They must share their elementary vertex. [CAP](CAP.md) now gives both mixed slopes \(1/\beta\), DD slope \(1/\gamma\), and the DD-centred contour on each copy. For example take contour radius \(2/\gamma\). The image on the displacement component has radius \(2w/\gamma\), disjoint from the first. Only the adjacent four-NS cell uses a large circle. The other apparent repetitions pass the cyclic test on these oriented, CP-labelled disks. The small and large NS–R–R triples with DD R at \(-1\) have respectively mixed sectors (NS, R) and (R, NS) at \(0,\infty\). The outer two-open disks with a closed puncture also have opposite assignments. A cyclic permutation cannot exchange the directed mixed ends while preserving the DD arc. The cap's closed component has only DD open punctures.

With \(\rho=|1+Z|\), the orientation is \(d\rho\wedge d\theta\wedge dw\). The jump in the averaged B as \(\rho\) increases is zero below b and \(B_*\) above b. A vertical segment at b on the factorised side has \(ds=0\). Thus (4) has the positive sign in CAP. Its formal full interval contributes \(4\pi i\log((1-b)/(1-W))\), leaving \(4\pi i\log(1-b)\) in this prescription.

I also tested whether a radius interpolation could shift that formal remainder. At \(Z=-1+\rho e^{i\theta}\), the original horizontal term divided by \(iB_*'\) has density \(2(\rho-2\cos\theta)/|Z|^2\) in \((\rho,\theta,w)\). Integrating over \(0<\theta<\pi\) gives \(-2\pi\rho/(1-\rho^2)\) by the Poisson kernel. Removing \(0<\rho<R\) therefore subtracts \(i\pi\log(1-R^2) B_*(W)\). For the change \(\Delta s=-t\) at the inner circle and zero outside the interpolation, the change of three-form is \(-d(\Delta s\,D\wedge dB_*)\). The inner face contributes \(-B_*(W)\int t(D_+-D_-)\), with
\[
 \int_0^\pi t(D_+-D_-)
 = i\pi\sum_{n\ge1}R^{2n}/n=-i\pi\log(1-R^2).
\]
Indeed \(t=\sum R^n\cos(n\theta)/n\) and \(d\arg Z=-\sum R^n\cos(n\theta)d\theta\). The two changes cancel exactly at finite R in the formal full-angle comparison. These manipulations do not supply the omitted angle corners. When the bulk insertion bubbles off alone with an R node, its disk needs zero PCOs and the R seam supplies one. A second picture move can then matter.

**Open check.** A physical conclusion needs the adjoining degenerations and all projected sectors with compatible picture choices, plus the other terms in MSV (5.5) and the corrected charge. I have not checked a global vertex, the independent ordinary-source calculation or any physical nonzero claim.
