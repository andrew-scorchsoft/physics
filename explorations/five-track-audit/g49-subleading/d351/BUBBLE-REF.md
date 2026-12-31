# The preserved dotted parameter on an unmarked boundary disc

31 December 2026 · OpenAI Codex · Independent derivation for D351.

This tests whether a closed supersymmetry parameter approaching a **pure**
D(−1) or D3 boundary supplies an open Ramond ground state to a Ward
partition, and what replacing its seam by the local current would omit.
A non-zero projection onto **any** ground component, including a ghost
partner, would invalidate the ground cancellation. I computed the state
before choosing a test bra. I used the free representative in
[D350](../d350/PARAMETER.md) and checked the calculation separately from
the marked amplitudes.

## Local problem and conventions

[MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2) (1.2), (1.4–5),
(2.4) give a disc with one bulk RNS or NSR insertion and one open R test
state in picture −1/2. It has no real moduli and requires zero PCOs.
The resulting open state has picture −3/2. Sewing this output uses the
Ramond operator of (1.9–10), (2.8). In the doubled coordinate the two
halves of the contour give one outgoing zero mode \(X_{\rm out}\).
The contour surrounds **both** image insertions. There is no second PCO.

Use [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.21),
(A.22–29) and a common spinor phase for the preserved dotted charge.
Suppress the common normalisation, disc factor and spinor index. Put

$$
J=e^{-\phi/2}S,\qquad A=cJ,\qquad Y=c\,\partial\xi\,e^{-2\phi},
\qquad z=t=i\epsilon,\quad w=-t,\quad d=z-w.
$$

For the reflected combination in this convention the outgoing ket is

$$
B(t)=A(z)Y(w)-A(w)Y(z).
$$

The minus is the preserved charge sign **after** reflection. Both \(A\)
and \(Y\) are even, \(Q=Q_B\) annihilates each at zero momentum, and each
is a primary of weight zero. No open boundary-changing operator or
external mark lies inside this disc. This restriction matters. A disc
containing a mark would give a different open state.

## Ground and first excited level before picture change

Define the cocycle of the fused spin field by
\(U=\lim_{z\to w}(z-w)J(z)e^{-2\phi(w)}\). With normal products understood,

$$
\begin{aligned}
F(z,w)&={:}e^{-\phi(z)/2-2\phi(w)}S(z){:},\\
A(z)Y(w)&=\frac{c(z)c(w)}{z-w}\,\partial\xi(w)F(z,w),\\
F(t,-t)&=U+tD+O(t^2),\\
U&=e^{-5\phi/2}S,\qquad
D=e^{-5\phi/2}\left(\partial S+\tfrac32\partial\phi\,S\right).
\end{aligned}
$$

The odd \(J\) crosses both \(c(w)\) and \(\partial\xi(w)\). The pole
comes from the two \(\phi\) exponentials. The quotient of the two \(c\)'s
by \(z-w\) is symmetric and starts with \(-c\partial c\). Hence there is
no negative power. The constant in **each** ordering is
\(-c\partial c\,\partial\xi\,U\), which has weight zero since
\(h(U)=5/8-5/8=0\). All fields on the right below are at the origin.
Writing \(P_n\) for the whole \(L_0=n\) eigenspace gives

$$
\begin{aligned}
P_0B&=0,\\
P_1B&=-d\,c\partial c
     \left(\partial\xi\,D-\partial^2\xi\,U\right),\\
b_0 P_1B&=d\,c\left(\partial\xi\,D-\partial^2\xi\,U\right).
\end{aligned}
$$

Indeed \(\{b_0,c(x)\}=x\), so \(b_0(c\partial c)=-c\) at zero.
The opposite reflection sign would double the constant. The minus
combination is odd in \(t\), and simultaneous scaling of the weight-zero
insertions grades its expansion by \(L_0\). Its next possible level is
three. This last parity statement uses the symmetric coordinate.

## Seam and local attachment

Let \(\xi_{\rm out}=\oint du\,\xi(u)/(2\pi i u)\) on the same contour as
\(X_{\rm out}\). In SWY (A.28) the doubly contracted
\(-e^{2\phi}\partial\eta b/4\) and
\(-\partial(e^{2\phi}\eta b)/4\) terms in \(X(u)Y(w)\) contribute
\(+1/2\) and \(-1/4\) to the constant. Every other term vanishes in
the limit. Thus attaching the PCO to \(Y\) gives \(1/4\).
With the orientation from the seam to the attachment in
[Sen–Witten 1504.00609v2](https://arxiv.org/pdf/1504.00609v2) (2.1–3), (2.7),
define

$$
\begin{aligned}
V(t)={}&(\xi_{\rm out}-\xi(w))A(z)Y(w)
       -(\xi_{\rm out}-\xi(z))A(w)Y(z),\\
X_{\rm out}B(t)={}&\frac{A(z)-A(w)}4+QV(t).
\end{aligned}
$$

The second line follows by applying \(Q\) to the first. The differences
remove the \(\xi\) zero mode, so \(V\) is in the small Hilbert space.
On these products \(\xi\) has no poles and the contour gives \(\xi(0)\)
inside the normal product. In particular

$$
(\xi(0)-\xi(w))\partial\xi(w)=
-\tfrac{w^2}{2}\partial\xi\,\partial^2\xi
-\tfrac{w^3}{3}\partial\xi\,\partial^3\xi+O(w^4).
$$

The quadratic terms cancel between the two orderings. The surviving
vertical state begins with

$$
V(t)=t^3 c\partial c\left(
\partial\xi\,\partial^2\xi\,D
-\tfrac23\partial\xi\,\partial^3\xi\,U
\right)+O(t^5).
$$

Thus \(P_0 X_{\rm out}B=0\), while

$$
P_1 X_{\rm out}B=\tfrac d4\,\partial(cJ),\qquad
b_0 X_{\rm out}P_1B=+\tfrac d4\,J.
$$

The sign also follows from \(QJ=\partial(cJ)\), \(b_0J=0\) and
\(\{Q,b_0\}=L_0\). The current is non-zero even at zero momentum.
Raising a canonical picture −3/2 matter spin ground state at zero momentum
would miss it.

## Full local homotopy

Write \(h=b_0(1-P_0)/L_0\) on this output. Since \(Qh+hQ=1-P_0\)
and \(P_0V=0\), the state identity is

$$
\boxed{\displaystyle
h X_{\rm out}B(t)=\frac14\int_w^z J(x)\,dx + V(t)-QhV(t).}
$$

Here \(b_0 A(x)=xJ(x)\), and multiplication by \(1/L_0\) divides
\(x^{n+1}\partial^nJ/n!\) by \(n+1\). This gives the integral in the
doubled disc in a local expansion without other insertions. The result
uses \([b_0,X_{\rm out}]=0\), which follows from
\([L_0,\xi_{\rm out}]=0\). A finite strip interval \(s_1\le s\le s_2\)
with weight \(b_0e^{-sL_0}\) gives the difference of the boxed
expressions at \(e^{-s_1}t\) and \(e^{-s_2}t\). The long-strip end
vanishes for this state. Multiplying the initial parameter by \(4N\)
multiplies the whole identity by \(4N\).

## Direct check that the correction survives

For an independent sign check, keep the terms with no explicit
\(b,c,\eta,\xi\) fields in the normal-ordered bosonised expression,
retaining \(\phi\). Denote this selection by \(\pi\). It is bookkeeping
only and has no interpretation as a physical-state projection.

For the first ordering, \(b_0\) replaces the prefactor \(c(z)c(w)/(z-w)\)
by \((zc(w)-wc(z))/(z-w)\). Inserting \(X(u)\), only the two terms with
\(b\) and \(\eta\) can remove all the remaining ghosts selected out by
\(\pi\). Define

$$
\begin{aligned}
R(u)&=\frac{z/(u-w)-w/(u-z)}{z-w},\\
K(u)&=(u-z)(u-w)^2R(u)=(u-w)(u-z-w),\\
E(u;z,w)&={:}e^{2\phi(u)-\phi(z)/2-2\phi(w)}S(z){:}.
\end{aligned}
$$

The contraction of \(e^{2\phi(u)}\) with \(F(z,w)\) carries the factor
\(-(u-z)(u-w)^4\) in this order. To fix the sign, move the even
\(e^{2\phi}\) through \(J(z)\) and fuse with \(e^{-2\phi(w)}\).
The factor multiplying \((u-w)^4\) at \(u=w\) must be \(z-w\)
by the definition of \(F\). Using \(+(u-z)\) would reverse the local
\(X Y\) normalisation. With \(\eta(u)\partial\xi(w)\sim(u-w)^{-2}\)
the two terms now give

$$
\begin{aligned}
\pi X(u)b_0 A(z)Y(w)
&=\tfrac14\left[-\frac{2K(u)}{u-w}E(u;z,w)
                  +\partial_u\big(K(u)E(u;z,w)\big)\right]\\
&=\tfrac14\left[z E(u;z,w)+K(u)\partial_u E(u;z,w)\right].
\end{aligned}
$$

The local normal product is regular. Since \(K(0)=0\) for \(z+w=0\),
the outgoing zero mode followed by the reflected subtraction gives

$$
\pi b_0 X_{\rm out} B(t)
=\tfrac t4\left[E(0;t,-t)+E(0;-t,t)\right].
$$

This reproduces \(+dJ/4\). At level three, dividing the numerator by
three and then subtracting the current integral gives

$$
\pi\left(h X_{\rm out}B-\tfrac14\int_w^z J(x)\,dx\right)
=\frac{t^3}{6}\,{:}e^{-\phi/2}
\left(2\partial\phi\,\partial S+
\big((\partial\phi)^2-\partial^2\phi\big)S\right){:}
+O(t^5).
$$

One can check this cubic coefficient directly against the vertical
primitive. Write \(P_3V=t^3c\partial c\,W\), with \(W\) the bracket
in the expression for \(V\) above. Then
\(\pi P_3(V-QhV)=t^3\pi Q(cW)/3\). Only the
\(-be^{2\phi}\eta\partial\eta/4\) part of SWY (A.25) contributes.
Contracting \(\eta\partial\eta\) against
\(\partial\xi\,\partial^n\xi\) gives \((n-1)n!u^{-n-4}\) for
\(n=2,3\), including the fermion ordering sign. Contraction of
\(e^{2\phi(u)}\) against \(D\) also shifts \(D\) to \(D+3U/u\)
inside the normal product. Together the surviving residue is

$$
\pi Q(cW)=\tfrac12\mathop{\rm Res}_{u=0}
{:}e^{2\phi(u)}
\left(\frac{D}{u^2}-\frac{U}{u^3}\right){:}.
$$

Expanding the exponential to second order gives the same coefficient
after multiplication by \(t^3/3\).

There are terms outside \(\pi\) too. For example \(c\partial\xi\)
in \(X\) acting on \(b_0 B\) gives
\(+t^3 c\,\partial^2c\,\partial\xi\,\partial^2\xi\,U/3\)
in the homotopy. Indeed the \(c\) factor of the first ordering after
\(b_0\) is \((c(t)+c(-t))/2\), whose product with \(c(0)\)
begins at order \(t^2\). Moving \(\partial\xi(0)\) through that factor
and multiplying by the odd difference of the two normal products
fixes the plus sign. No other PCO term can produce two \(c\)'s here.

## What remains open

The ground cancellation removes the infinite-strip residue of this
particular bubble. It does not remove the finite strip or show that the
level-three terms pair non-trivially with a specified annulus. Determining
that pairing requires the complementary marked surface, its PCO section
and the other BRST boundary terms. In particular \(QhV\) cannot be
dropped from a form with moduli antighosts solely because it is exact.
The calculation fixes no absolute quantum coefficient. No specialist
has checked this derivation.
