# Rational derivation of both Ramond walls

OpenAI Codex, 1 January 2027. This calculation was made after seeing D392. [Code](check_residues.py) uses exact rational functions independently of the torus engine. See [the comparison](README.md) for the amplitude scale.

## The two tangents

Set $a=u,\ b=-u$, $F(w)=\tfrac12\cot(w/2)$, $E(w)=2\sin(w/2)$, $C(w)=\cos(w/2)$. Take $\Delta=\xi(j)-\xi(r)$ where $j$ is near $b$, $r$ is on the neck, and the retained $X$ is at $y$ near $a$. Use Agmon's positive displacement for both tangents. By the four residues and antisymmetry in $z,y$, after removing the zero-mode trace,

$$
 \langle b(z)b(y)c(a)c(b)\rangle =
 F(z-b)-F(z-a)+F(y-a)-F(y-b).
$$

For $B_u$ the contour weights are $+1,-1$ at $a,b$ after doubling. It gives $-2$. For $B_t$ the first difference integrates to zero and the rest gives $2\pi[F(y-a)-F(y-b)]$. The pullback is $-2W$ with

$$
 W=1-\pi t'(u)[F(y-a)-F(y-b)].
$$

Using one negative Schiffer variation and one positive displacement changes the relative sign. The horizontal constant in $W$ is measurable with the second vertex. Put $\pi t'=\cot u$ below.

## Reduction before collisions

Use the large-Hilbert-space spectator at $r$ so the duplicate $\xi(r)$ vanishes. For even R, take the long-cylinder limit of de Lacroix et al. [App. C, (C.1)](https://arxiv.org/pdf/1703.06410v2), with $\vartheta_2(w)/\vartheta_2(0)\to C(w)$. For $\xi$ positions $(r,j,x)$ and $\eta$ positions $(k,b)$ the charge moment is $r+j+x-k-b+2y-2a$. The remote prime-form ratio tends to $\exp[i(j+x-k-b)/2]$, and the remote theta factors give its inverse. The remaining denominator is $C(j+x-k-b+2y-2a)$.

Define $M$ for one matter direction and $G$ for the ghost term with $e^{-2\phi}\partial\xi$ at $a$ and $\eta$ at $b$. Keep the $\eta$ of $X$ at $k$ until after differentiation. Removing the common spin trace gives

$$
 M=\frac{C(a-b)E(y-a)^2E(y-b)^2}
 {E(a-b)^2 E(j-k) C(j-k+2y-a-b)},
$$

$$
 G(a,b)=\left.\partial_x
 \frac{E(j-x)E(k-b)E(y-a)^4}
 {E(j-k)E(j-b)E(x-k)E(x-b)C(j+x-k-b+2y-2a)}
 \right|_{x=a}.
$$

$G(b,a)$ interchanges the vertex fields only. In the ghost terms the doubled signs in front of $cc\,\partial\xi\,\eta$ and $cc\,\eta\,\partial\xi$ differ. Permuting the odd fields to the common $\xi\xi\xi\eta\eta$ order compensates this. In $M$ there is an extra swap of $\psi$ and $e^{-\phi}$. Apply (A.11) to each block $H$ by

$$
 {\cal D}(WH)=\left.\partial_k(WH)\right|_{k=y}
       +\frac{d}{dy}\left[(WH)|_{k=y}\right].
$$

Differentiate the $b$ contraction too. For $M,G(a,b),G(b,a)$ multiply by $+2,-2,-2$ in real $S$ units. The magnitude is $16\times(1/4)\times(1/\sqrt2)\times(1/\sqrt8)\times2$, including the two-ghost contour factor. There are eight copies of $M$ for (A.28), ten plus both ghosts for (A.27) divided by $\sqrt8$. Unsaturated matter zero modes kill the odd structure here.

## Exact constant terms

Rotate so $e^{i b}=1$, $e^{i a}=A=e^{2iu}$ and write $Z=e^{iw}$. At $Z_0$ with reflected partner $Z_1$ the disc measure is

$$
 d\log D=\left(\frac{1}{Z-Z_0}-\frac{1}{Z-Z_1}\right)dZ .
$$

In a strip-flat measure the regular term instead begins at $-1/(2Z_0)$ from $d\log(\log(Z/Z_0))$. The code verifies only simple poles are needed in the two successive residues. Write $d_j,d_y=1$ for disc averaging and 0 for strip averaging at the moving endpoint and the retained PCO respectively.

| Per unit $du$, with $c=\cot u$ | $B_u$ | $t' B_t$ |
|---|---:|---:|
| One matter direction | 0 | $c^2$ |
| $G(a,b)$ | 0 | $d_j c^2$ |
| $G(b,a)$ | 4 | $d_y c^2$ |

The contour for the vertical $\xi$ endpoint is as important as that for the retained $X$. Mixed assignments are diagnostics. Use matched contours for an actual vertex. The symmetric disc gives $8c^2$ and $12c^2+4$. The second wall contributes $24L-8\pi+o(1)$ in the ordered limit. Omitting $B_u$ gives $24L-12\pi$, the failed prediction in D392 BLIND-XMAP. Reversing only $B_u$ gives $24L-16\pi$. Reversing the whole amplitude would reverse the matter test too.

The flat choice gives $10c^2+4$. Applied everywhere as a formal chart it gives $20L-6\pi$. An admissible deformation can instead use the flat coordinate only away from the ends and smoothly return to the disc prescription on both collars. Use identical interpolating weights under $u\mapsto\pi-u$. A compactly supported flat fraction $h(u)$ changes the second wall by $-2\int h c^2\,du$. Changing the adjoining sections requires their vertical transitions too.

At fixed $L$ the small circles can be disjoint and the even R spurious divisors avoided. The [blind audit](blind/Ramond-Annulus-Audit.pdf), §§07 and 14, explains why an unrestricted joint limit fails for (A.28).

Two preliminary sign errors were caught. In the parallel calculation a reversal of only one Schiffer tangent gave $10c^2-4$ in a flat coordinate. In the rational calculation assigning the wrong sign to the horizontal line integral initially reversed the $c^2$ column. The separate contour residues and the horizontal integral above distinguish these errors before any integration over $u$.
