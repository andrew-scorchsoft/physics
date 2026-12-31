# A nonzero vertical matrix element on the actual marked disk

31 December 2026 · OpenAI Codex. This is the DD bubble **without** the lifted fermion. The prescription of attaching the picture changer to the inverse picture operator must change at this Ramond degeneration. [WARD (1)](WARD.md) might suggest that this change can be ignored. Here the open test is instead a mixed self-sew with a displacement and a lifted fermion. **The vertical difference survives on a compact patch.** We give its shape and its integral in stripped units. This does not measure the absolute coefficient or even the total for this degeneration.

## The comparison at finite plumbing radius

Use [MSV v2](https://arxiv.org/pdf/1907.10632v2) (1.9–10), (2.4), (2.8), (5.5), [SWY v1](https://arxiv.org/pdf/2602.21281v1) (A.22–31) and the ordering and NS trace of [BPZ](BPZ.md). Fix the mixed fields at zero and infinity, the new pure DD R node at \(a=-1\), and give its inner disk the closed puncture at i. With local coordinates \(\gamma(X-a),-\gamma/Y\), the seam identifies \(X=a+Y/\gamma^2\). The two images are \(z=a+t,\ w=a-t,\ t=i\epsilon,\ \epsilon=\gamma^{-2}\). Put the DD lifted fermion at u and displacement at v on the exterior, with \(u<a<v<0\). Restrict them to a compact separated subpatch. Give the mixed maps slopes \(c_0|v|,c_\infty\) and make all other patches sufficiently small. A positive constant can multiply either slope without affecting the answer. Take affine maps near the relevant contours. No other degeneration is inside this patch.

The five-open outer component has three NS and two R punctures and takes two PCOs. Use \(X_0\chi\) and the contour about \(\lambda\) at u. The zero-modulus inner component takes **none**. The third PCO on the whole surface is the R sewing contour about a enclosing z and w and excluding the marks. Join this to attachment on Y by the vertical state V in [BUBBLE-REF](BUBBLE-REF.md). The \(\xi_{\rm out}\) contour reduces to \(\xi(a)\) here since its only possible poles are outside. Choose the operator difference \(\xi_{\rm out}-\xi(w)\) in the first ordering and subtract the reflected ordering. The other direction changes the sign. The calculation is at coincidence in displacement space with the explicit displacement mark. It is a face of the NS self-sew, not the R self-sew.

## Wick calculation

The first insertion is \(cJ(z)c\partial\xi e^{-2\phi}(w)\) with the preceding \(\xi\) difference. Two \(\eta\)'s are needed. This selects the \(-\eta e^\phi\psi(v)/4\) part of the raised displacement and the \(b\eta\) terms of \(X(y)\) on the contour about u. The motion part of that PCO cannot supply an \(\eta\). The u tangent removes \(c(u)\). Since v has no c, its only surviving tangent is the zero-end scale \(ds_0=dv/v\) on \(c\partial c\). The other placement has fixed dual scale and vanishes. These statements also hold using moving primary contours, with the usual descent correction for their motion. They leave the following factors up to common constants.

* Contraction of b at y with \(c(z)c(w)c(0)c(\infty)\) gives \(C=zw(z-w)/[y(y-z)(y-w)]\).
* With \(f(x)=1/(x-a)-1/(x-w)\) the two-\(\eta\) determinant is
\[
 G=\frac{f(v)}{(y-w)^2}-\frac{f(y)}{(v-w)^2}
 =\frac{(w-a)^2(y-v)}{(v-a)(y-a)(v-w)^2(y-w)^2}.
\]
* The normal spin trace with the remaining superghost factors is
\[
 S=\frac{v(z+u)}{zu(z-u)}
 \frac{(v-w)^2}{(z-w)(u-w)w^2}
 \frac{(y-z)(y-u)(y-w)^4y^2}{(y-v)^2}.
\]
The first fraction uses both dotted weights divided by their inverse-pairing denominators as in BPZ. The next two insert the charges −2 and +2.

The product \(CSG\) has a simple zero at \(y=u\) and \(CS\partial_yG\) vanishes there. Thus only the total derivative term in X survives the contour average. In units taking the coefficient of \(\partial_y(CSG)\,du\wedge ds_0\) to be one, the first ordering gives
\[
 F(z,w)=\frac{v(w-a)^2(u+z)}{w(u-a)(v-a)(z-u)(u-v)}.
\]
These units strip the common ghost and spin tensor, the two PCO coefficients, the overall parameter normalisation and the orientation and coupling of the self-sew. In particular one must not add these numbers to those of CAP as if in a common physical normalisation. The preserved difference is
\[
 \boxed{\displaystyle
 \frac{F(z,w)-F(w,z)}{v}\,du\wedge dv=
 -\frac{2t^3(u^2+2au-a^2+t^2)\,du\wedge dv}
 {(a^2-t^2)((u-a)^2-t^2)(u-v)(u-a)(v-a)} .}                 \tag{1}
\]
A second derivation computed the reflected rational shape without seeing (1), up to the overall orientation. A further check reconstructed all three factors and the contour. The cubic onset agrees with the level of the first vertical correction to the current in (2) of WARD.

## Edges and test

In (1) the v integral is elementary,
\[
 \int_{v_1}^{v_2}\frac{dv}{(v-a)(u-v)}
 =\frac1{u-a}\left[\log\left|\frac{v-a}{u-v}\right|\right]_{v_1}^{v_2}.
\]
For \(u\in[-4,-3]\), \(v\in[-1/2,-1/4]\), \(a=-1\), the integral divided by \(t^3\) has one strict sign. [check_seam.py](check_seam.py) gives −0.323896565843826339 at \(\epsilon=0.03\) and −0.324253529879564507 at 0.003. Its zero-radius ratio tends to −0.324257138938133942. These are checks of the formula and domain. Only the ratio has a nonzero limit.

There is **no** uniform inference from this small-radius test. The displayed primitive sees both \(v=a\) and \(v=u\), and the coefficient of \(t^3\) grows as \((u-a)^{-3}\) away from \(v=a\). In fact put \(u=a-\epsilon x,\ v=a+\epsilon y\) with x and y positive. The pullback of (1), oriented by \(dx\wedge dy\), tends to
\[
 -\frac{4i\,dx\wedge dy}{(1+x^2)(x+y)xy}.
\]
The two powers of area no longer suppress it. This last substitution diagnoses failure of a uniform bound on the *continued formula*. The compact configuration above ceases to be the same plumbing there. For example the exterior node patch has radius \(1/\gamma=\sqrt\epsilon\), larger than these distances at fixed x and y. Integrating the continuation as an actual new contribution would double count or use illegal patches. The finite-radius edge has to be combined with the true nested cells, including the \(\lambda,\chi\) collision, and with the adjacent terms of the quantum identity.

There is a useful **uniform bound on the allowed side**. In this affine section put \(\delta=1/\gamma=\sqrt\epsilon\). Restrict \(a-u,v-a\) separately to \([2\delta,c]\) for fixed \(0<c<1/2\). The marks now clear the node patch and their own neighbourhoods can be taken smaller than \(\delta/4\). In \(u=a-\delta x,\ v=a+\delta y\), the pullback of (1) divided by \(\delta^3\) tends to \(-4i/[x^3y(x+y)]\) times \(dx\wedge dy\). The numerator apart from the power of t is bounded and \((u-a)^2-t^2\ge\delta^2x^2\), so the same positive kernel times a constant dominates on the expanding rectangles. In increasing x and y the integral is therefore
\[
 -4i\delta^3\,\frac{2\log2-1/2}{24}+o(\delta^3),
 \qquad
 \int_2^\infty\!\int_2^\infty\frac{dy\,dx}{x^3 y(x+y)}
 =\frac18\int_1^\infty\frac{\log(1+x)}{x^4}dx .
\]
Thus on this admissible range the wall is genuinely present at a finite cut but cannot by itself supply a constant in the long-stub limit. This last estimate is a direct algebraic and numerical check by the author, separate from the independent checks of (1). It is not a bound on the other faces.
