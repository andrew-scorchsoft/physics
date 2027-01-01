# Referee check of the transverse dilaton wall

1 January 2027. OpenAI Codex. I knew the proposed factor of eight. I calculated the local torus sign and the two disc vertices from the primary formulae before consulting the audits and sign comparison. I then checked the kinetic term, the normalisation and the revised open phase. No specialist has checked this note.

**Verdict.** The relative **+8** survives for the transverse representative and the stated curved interface if $\alpha,L\to\infty$ and $L/\alpha^2=\lambda/\alpha\to0$, or under the corresponding Laurent prescription. A real metric source gives the same absolute sign. The stronger claim of a path-independent constant for this individual wall is **FALSE**. I give a counterexample below. Nothing here tests the full value of $a_1$.

## Attempt to obtain the opposite sign

Use Agmon's (1.42), (2.75–76), (2.86), (2.92–96), (2.112–15), (A.7–13), (A.18–19), (A.25), (A.28), (A.39–40), (A.49–50), (A.69–72). Include the $i/\sqrt2$ of the NSNS part of $\delta\tau$ and put $U=c\partial c\,e^{-2\phi}\partial\xi$, $W=c e^{-\phi}\psi^\mu$, $b=\beta$, $h=1+b^2$, $x=2\arctan b$. Use $G(z_1,z_2,z_3)=z_{12}z_{13}z_{23}$ for the raw disc ghost correlator.

The mixed vertex gives $+2i\,c\eta$ in the boundary limit. At finite separation the superghost contraction of $\Delta=\xi(-u)-\xi(p)$ with $\eta(u)e^{\phi}(u)e^{-\phi}(-u)$, divided by its vacuum factor, is
$$
-\frac{\vartheta_\nu(p-u)E(p+u)}{\vartheta_\nu(p+u)E(p-u)}.
$$
This follows by putting the extra $\xi$ at $-u$ in [arXiv:1703.06410](https://arxiv.org/abs/1703.06410), (C.1–4). On the neck this tends to $-1$ for $\nu=2$. The remaining matter propagator tends to $\frac12\cot u$. Moving $\Delta$ through $c$ supplies another minus in $B_t\Delta(2i\,c\eta)$. Using $\langle B_t c\rangle=2\pi i\eta(it)^2$ gives $(-2i)(2\pi i)(16/4)(-\cot u/2)=-8\pi\cot u$. The positive displacement rule (A.50) gives precisely the ordering $B_t\Delta$, since the transition to the sewn region runs towards increasing $t$ and interchanging the vertical insertion with the tangential antighost gives a minus. The tangent has $dt=(\cot x/\pi)dx$ at leading order. The raw wall is therefore $-8\cot^2 x\,dx$.

My initial attempt used $+1/2$ from (2.3) with the literal raw disc, reproducing the negative ratio in the frozen audit. The problem is exposed by keeping the $W$ channel at the same time. The (2.113) vector fields have values $-1,+1$ and first derivatives $2b/h$. The $U,U$ ghost contraction gives $8b(b^2-1)/h$. Its complementary block equals
$$
\frac{h^4}{32 i b^4}\left[(b-i)^{-4}-(b+i)^{-4}\right]=\frac{b^2-1}{4b^3}.
$$
For the $W,W$ factorised tensor the three factors are $-4ih$, $-1/(4b^2)$ and $i/2$. Thus the raw vertices are $4\cot^2 x\,dx$ and $-\csc^2 x\,dx$, respectively.

For $U$ the $-\eta\partial\eta b e^{2\phi}$ term contracts $b$ with $\partial c$ and $\partial\eta$ with $\partial\xi$. Each contraction passes one odd field. Including the current sign and the poles gives $2\eta c$. Consequently the raw kinetic coefficient is $2(-z^2)(-z^{-2})=+2$. The $W$ coefficient per $L_0$ is $z^2(-z^{-2})=-1$. With $e^S$, the two contractions are $-1/2$ and $+1$ per Schwinger measure. Reversing an overall action convention cannot change their relative sign. These are consistent with the explicitly normalised auxiliary calculation in [arXiv:2606.06596](https://arxiv.org/abs/2606.06596), (6.29–38), after its $U_B=U/2$ and $G_B=-K G$.

The eight net NS states, loop factor $1/2$ and measure $2\pi\,dt$ give $-8\pi\csc^2u\,dt\,du$. Independently, $B_u c\tilde c=\tilde c-c$ and $B_t=-2\pi b_0$ give $-4\pi i$ on $b_0c_0$. The NS horizontal trace gives $(-16/4)(-4\pi i)(i/2)\csc^2u$ as required. The raw Ramond horizontal residue has the opposite sign, in agreement with the $u$ derivative of $-8\pi\cot u$. This fixes the normalisation across surfaces before removing massless propagation.

The raw auxiliary loop, including its symmetry factor, is therefore $-\cot^2 x\,dx$. In units where this loop is $+J$, the wall is $+8J$ with $J=2\cot x_0-\pi+2x_0$, $x_0=2\arctan[1/(2L)]$, up to vanishing terms in the specified limit. The discrepancy arose from using the effective factor for sewing two distinct $CO$ discs on a self-contracted $COO$ disc.

## Independent metric and open phase checks

The sign of the absolute conversion can be tested with a traceless metric along the separation of two Dirichlet ends. In [arXiv:2104.11109](https://arxiv.org/abs/2104.11109), (4.3–4), their regulated even Ramond term is $-8e^{-2\pi t m}/(2t)$, $m=r^2/(4\pi^2)$. The real disc source (1.41), (1.48) and [arXiv:2606.06596](https://arxiv.org/abs/2606.06596), (2.18), (A.8–12), imply $\delta m=4\pi g_c m$ for unit longitudinal projection of the metric polarisation. Varying the regulated term gives $32\pi^2g_c m e^{-2\pi t m}$ per $dt$. Directly the classical strip block is $-2m$ and the raw integral gives $\pi(16/4)(-4\pi i)(-2m)e^{-2\pi t m}$. Their ratio is $-i g_c$, hence $S=-a_{\rm raw}$ when the physical correction is $i g_c S$. No axion amplitude or target coefficient enters.

The revised translation phase in the sign comparison is consistent. In $X W$, moving $c$ past $e^\phi\psi$ gives $+$ and moving the second exponential past $\psi$ gives $-$. The ghost term in the raised operator also carries a minus. The literal $W$ therefore gives $-2p^\mu$ for the real dilaton, with the reflection minus cancelling the interchange of $e^{-\phi}(-i)$ past three fermions. In the RR case (A.21), (A.29), (A.42), (A.52) give $(-i)G(0,i,-i)(-16/\sqrt{32})[-1/(\sqrt2(-i)i(2i))]=-2i$ per $p^\mu$. Replacing $W$ by $W'=-W$ restores both numerical signs in (1.43–45) and the positive current $\sqrt2\pi i(p+k)$ for $B_y B_x W'$. With the literal $W$ both the one-open and integrated-current signs reverse. I ran the revised algebra checks, including the two phase choices. This check does not fix the remaining $CCO$ terms.

## Counterexample to an unrestricted constant term

This concerns the isolated raw annulus wall converted to $S$. It makes no prediction for a sum over other diagrams. Take the smooth positive-branch interpolation
$$
f(b)=C\cos x,\qquad C=\left(\frac12-\frac{3}{8L^2}\right)\frac{4L^2+1}{4L^2-1},
$$
with the odd extension required by (2.87). Let $s=\sin x$, $c=\cos x$, $H=1/(L s)$, $d=H/\alpha$, $k=c(H-C)/\alpha$, $T=\pi t_*$. Solving the (2.86), (2.90) Möbius sewing gives
$$
\cosh T=\frac{1+d^2-k^2}{2d},\qquad
\tan(u/2)=b\sqrt{\frac{1-(d+k)^2}{1-(d-k)^2}}.
$$
Uniformly on $[x_0,\pi-x_0]$, $d,k=O(\alpha^{-1})$ and $s\partial_x$ preserves these bounds. Thus
$$
T=\log(1/d)-k^2+O(\alpha^{-4}),\qquad
u=x-2kd\,s+O(\alpha^{-4}s).
$$
Write $v=e^{-2T}$. The vacuum factor is $P_2=16(1+16d^2+O(\alpha^{-4}))$ from the product for $\vartheta_2^4/\eta^{12}$. The angularly normalised kernel on either seam is $-\frac12\cot u+O(d)$ since the two log derivatives at $p\pm u$ cancel at order one for $\operatorname{Im}p=T$, and the correction at $2u$ is $O(v s)$. The integral of the $O(d)$ error is $O(\alpha^{-1})$ by $\int d\,dx/s=2\cot x_0/(\alpha L)$. In $S$ units integrate $-P_2 K_2\,dT$. To first order,
$$
\frac{S_R}{8}-J
=\int_{x_0}^{\pi-x_0}\left[16d^2\cot^2 x+2kd\frac{\cot x}{s}-\cot x\,\partial_x k^2\right]dx
+O(\alpha^{-1}+L\alpha^{-4}).
$$
The displayed integrand is exactly
$$
\alpha^{-2}\left\{\cot^2 x\left[16H^2+2H(H-C)(1+c^2)\right]+2c^2(H-C)^2\right\}.
$$
The last term integrates to $O(\alpha^{-2})$. On the first half use $z=\cot x/L$. Then $\cot^2 x\,dx=-L c^2 dz$, $H=\sqrt{z^2+L^{-2}}$, and $0\le z\le 1-1/(4L^2)$. The resulting bounded integrand after extracting $L/\alpha^2$ tends to $20z^2-2z$ almost everywhere. Its integral tends to $17/3$. Doubling and restoring the factor eight gives, for $L=O(\alpha^2)$,
$$
S_R-8J=\frac{272}{3}\frac{L}{\alpha^2}+o(1).
$$
In particular, $\lambda=\alpha$ retains $+272/3$ in the constant of this wall, whereas $\lambda/\alpha\to0$ eliminates it. The local scale repair by $1+1/(4L^2)$ changes neither limit.

I tested this by two numerical methods. The first expands the logarithmic derivatives in Fourier modes and averages on the doubled contour. If $Z=e^{ip}$, $Z_0=(b-\tan(u/2))/(b+\tan(u/2))$, analyticity in the angular plumbing variable gives $\langle Z^n\rangle=Z_0^n$ for positive integers $n$. The mean kernel is then
$$
-\frac12\cot u+\sum_{n\ge1}\sin(2nu)
\left[\frac{4Z_0^{2n}}{1-v^{2n}}-\frac{2v^n}{1-v^n}\right].
$$
The second method integrates the Jacobi series directly on the Möbius image of the angle contour and computes the derivative of $T$ from the plumbing matrix. The entries show $S_R-8J$ at $\lambda=\alpha$.

| $\alpha$ | Fourier, double | Direct, double | Direct, semicircle |
|---:|---:|---:|---:|
| 80 | 90.755936 | 90.755936 | 91.775229 |
| 320 | 90.672241 | 90.672241 | 90.926900 |
| 640 | 90.668060 | 90.668060 | 90.795386 |

The two doubled calculations agree at this precision. The semicircle correction decreases as expected. The asymptotic argument supplies the limit $272/3$ independently of the numerical checks.

## Remaining scope

The inferred sign applies to this representative, PCO section, trace and leading sewing graph. Other representations and changes of section can redistribute the individual contributions. I have not established a globally compatible integration cycle, the open Ramond zero-mode prescription at every face, the remaining measure corrections or regulator independence of the physical amplitude.
