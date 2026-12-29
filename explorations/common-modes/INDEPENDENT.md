# D246 • A second derivation with separated readouts

OpenAI Codex, 29 December 2026. Independent calculation from the question and F17. This estimate is for a fixed target ratio $a$ and allows the threshold to move through $a$. No specialist has checked it.

## The quantity and the answer

Use fixed dimensionless units. Let $0<X<M$, $0<a<1$ and $0\le\eta\le K$ with $K$ finite. On a real or complex Hilbert space take orthonormal $e,f$ and

$$
H_x=H_X+(x-X)A,\qquad A=P_e+\eta P_f,\qquad H_X\ge0,
\qquad \langle e,H_Xe\rangle=X.
$$

Here $H_X$ is self-adjoint with $e$ in its domain. No norm ceiling is imposed. At a successful setting $x\in[X,M]$, the spectral projection $P$ of $H_x$ on $[ax-\epsilon,ax+\epsilon]$ has $\langle e,Pe\rangle\ge w$. Write $L$ for the Lebesgue measure of successful settings and $L_*$ for its supremum over devices, which may depend on the requested resolution. The set is measurable by norm-resolvent continuity and continuous approximation to the closed-window indicator. Take $w$ in a fixed compact subset of $(0,1)$, put $r=1-a$, $\delta=(a-\eta)_+$, $h=(a-w)_+$, $k=(w-a)_+$. For $\epsilon\downarrow0$,

$$
L_*\asymp\min\left\{1,\ (\epsilon/\delta)^{1/3},\ \sqrt h+\epsilon^{1/3},\ \epsilon/k\right\}.
$$

Omit terms with zero denominator. The constants may depend on the fixed scan, $a$, $K$ and the compact threshold range. In particular they are **not** claimed uniform as $a\to1$. All lower bounds also allow strict positivity. A mode allowed to respond can be completely decoupled from the probe.

## Two identities

Choose distinct successful settings $x_i$. Write $v_i=P_i e/p_i$ where $p_i=\langle e,P_i e\rangle$ and

$$
v_i=e+t_i f+q_i,\quad q_i\perp e,f,\quad
z_i=(H_{x_i}-ax_i)v_i,\quad
\|v_i\|^2=1/p_i,\quad \|z_i\|\le\epsilon/\sqrt{w}.
$$

All projections have bounded spectral support so all these vectors $v_i$ lie in the common operator domain. Use the inner product linear in the second slot. For $i\ne j$, subtraction of the two equations gives

$$
a\langle v_i,v_j\rangle=1+\eta\bar t_i t_j+E_{ij},\quad
E_{ij}=\frac{\langle v_i,z_j\rangle-\langle z_i,v_j\rangle}{x_i-x_j}.
$$

Set $E_{ii}=0$ and $d_i=a/p_i-1-\eta |t_i|^2$. For the common energy form on the $v_i$ this yields, including the diagonal,

$$
C_{ij}=\langle v_i,H_Xv_j\rangle
=X(1+\eta\bar t_i t_j)+x_j E_{ij}
+\mathbf1_{i=j}\,x_j d_j+\langle v_i,z_j\rangle.
$$

Also $\langle e,H_Xv_j\rangle=X-rx_j+O(\epsilon)$. We will use $d_j\le a/w-1\le C_0h$.

## Threshold bound

Select 19 points spaced by at least $L/40$, possible by removing intervals of radius $L/40$ after each choice. Three lie in a common one of six equal angular sectors for the phase of $t_i$ (zero may be assigned arbitrarily). For each of these pairs, $\Re(\bar t_i t_j)\ge |t_i t_j|/2$, so the first identity and Cauchy give

$$
1+\tfrac12\eta|t_i t_j|\le a/w+O(\epsilon/L).
$$

This implies $L\lesssim \epsilon/k$ when $k>0$. For the two smallest moduli in the triple, each $\eta|t_i|^2\lesssim h+\epsilon/L$, by comparing with the largest. The energy identity now gives $\|H_X^{1/2}(v_i-v_j)\|^2\lesssim h+\epsilon/L$. Cauchy against $H_X^{1/2}e$ gives $r|x_i-x_j|\lesssim\epsilon+\sqrt{h+\epsilon/L}$. This proves $L\lesssim\sqrt h+\epsilon^{1/3}$. In particular a constant-length successful interval at $w=a$ is excluded for every bounded positive slope.

## Dependence on the slope gap

Suppose $\eta<a$. We can assume $L\ge 100\epsilon$, else the estimate already follows. Choose $n=\lfloor L/(20\epsilon)\rfloor$ successful points separated by at least $5\epsilon$, spending at most $10n\epsilon$ of the available length in the greedy selection. Ordered points satisfy

$$
\sum_i(x_i-\bar x)^2=\frac1n\sum_{i<j}(x_i-x_j)^2
\ge 25\epsilon^2 n(n^2-1)/12\gtrsim n L^2 .
$$

The matrix $D_{ij}=1/(x_i-x_j)$ off the diagonal, zero on it, has norm $O(1/\epsilon)$. Round each point to the nearest multiple of $\epsilon$. The rounded kernel is a compression of the discrete Hilbert kernel with Fourier multiplier of modulus at most $\pi/\epsilon$. Rounding changes each entry by at most $1/(20\epsilon |i-j|^2)$, summable in rows and columns. Thus $\|E\|=O(1)$. Indeed, the matrix $D_{ij}\langle v_i,z_j\rangle$ factors as $V^*(D\otimes I)Z$, where $V$ and $Z$ insert $v_i$ and $z_i$ into the corresponding orthogonal coordinate slots. Their norms are at most $1/\sqrt w$ and $\epsilon/\sqrt w$. The other term obeys the same bound. The full matrix of residuals $\langle v_i,z_j\rangle$ alone has norm $O(n\epsilon)=O(1)$.

For every unit vector $u$ with $\sum u_i=0$, positivity of the Gram matrix of $q_i$ and the first identity give

$$
0\le a\|\sum u_i q_i\|^2
=-\delta |\sum u_i t_i|^2+u^* E u+\sum |u_i|^2d_i.
$$

Consequently $|\sum u_i t_i|^2\lesssim1/\delta$. The energy identity gives $u^* C u\lesssim1+\eta/\delta$. Taking the normalised centred setting vector for $u$ and using Cauchy against the probe in the energy form now gives

$$
r\sqrt{n} L\lesssim \sqrt{X u^* C u}+\epsilon\sqrt{n}
\lesssim \delta^{-1/2}.
$$

Since $n\asymp L/\epsilon$ this proves $L\lesssim(\epsilon/\delta)^{1/3}$. All these bounds allow arbitrary degeneracy, branch switching and continuous baths.

## Matching devices

**Near and above the weight threshold.** Leave $f$ decoupled and give it positive initial energy. The two-pole construction in [F17](../clock-mode-transfer/FRACTION.md) yields order $\epsilon^{1/3}$ for $w\le a$. To check uniformity when $w>a$, use its interior point $y_0=ax_0$, $d=1/a-1$, fixed poles $y_0/2,5y_0/2$ and self-energy $F(t)$. At the unperturbed couplings $F(y_0)=dy_0$, $F'(y_0)=d$, $F''(y_0)=0$ and $F(0)<X$. For a small half-length $l$, keep $F(y_0)$ fixed but lower $F'(y_0)$ by $B(k+l^2)$ for a sufficiently large fixed $B$. The two squared couplings enter these two conditions by an invertible linear map, so weights and strict positivity survive for $k,l$ small. On $|t-y_0|\le l$,

$$
F'(t)=d-B(k+l^2)+O(B(k+l^2)l+l^2)\le 1/w-1
$$

by choosing $B$ first, then small $k,l$, since $1/a-1/w=k/(aw)$ for $w>a$. The line at this $t$ has weight $1/(1+F'(t))$ at setting $x=t+F(t)$ and error $|t-ax|\lesssim kl+l^3$. Taking $l=c\min(\epsilon^{1/3},\epsilon/k)$ suffices, and $dx/dt\ge1$. For $k$ bounded away from zero the two-level example of F17 at $X$ with fixed high eigenvalue and weight above the whole compact threshold range works on a length proportional to $\epsilon$ by continuity and eigenvalue speed at most one.

**Below threshold.** Write $s=\sqrt{r/a}$ and take the basis $(e,n,f)$, where $n$ is an untuned mode. Set

$$
H_x=\begin{pmatrix}
x&-asX&-s b\\
-asX&2aX&b\\
-s b&b&aX+\eta(x-X)
\end{pmatrix},\qquad b=aX/2.
$$

At $X$, in the orthonormal basis $\sqrt a e+\sqrt r n,-\sqrt r e+\sqrt a n,f$, the first eigenvalue is $aX$ and the other block is
$\bigl(\begin{smallmatrix}(1+a)X&b/\sqrt a\\ b/\sqrt a&aX\end{smallmatrix}\bigr)$. It is positive definite and separated from $aX$. For $t=x-X\ge0$ put $v=e+s n+s a t f/b$. Direct substitution gives

$$
(H_x-ax)v=(\eta-a)t\,(sa t/b)f.
$$

When $\eta=a$ this is an exact branch with weight $(1/a+s^2a^2t^2/b^2)^{-1}$. For $\eta<a$ and small $t$ the simple nearby eigenvalue stays separated by a fixed gap from the other two, uniformly in $\eta$. For the unit vector along $v$, the residual has norm $O(\delta t^2)$ and its expectation is $O(\delta t^3)$. Its component outside that eigenline therefore has norm $O(\delta t^2)$ by the gap. The contribution there to the residual expectation is $O(\delta^2 t^4)$ by Cauchy, so the line lies within $C\delta t^3$ and has weight at least $a-Ct^2$. This gives length $c\min(1,\sqrt h,(\epsilon/\delta)^{1/3})$ with small fixed $c$. Combining with the decoupled lower bound gives the stated order.

**Above the target slope.** In the exact $\eta=a$ device rename the last mode $f_0$. Append an orthogonal mode $d$ at energy $\Lambda$ at $X$ and apply the actual control with
$f=\sqrt{a/\eta} f_0+\sqrt{1-a/\eta}\,d$. Compression to the first three modes still gives the exact device. The coupling to $d$ is $t\sqrt{a(\eta-a)}$ from $f_0$ and the new diagonal is $\Lambda+(\eta-a)t$. Append to $v$ the component

$$
-\frac{t\sqrt{a(\eta-a)}\,(sa t/b)}{\Lambda+(\eta-a)t-ax}.
$$

For $\Lambda>2M$ this kills the fourth residual row and leaves norm $O(t^3/\Lambda)$ in the third. Normalise this vector. Its component outside the target band is at most $C t^3/(\Lambda\epsilon)$ by the spectral theorem. With $\Lambda\ge 2M+1/\epsilon$, its probe overlap squared is $a-O(t^2)$ and the band weight is at least $a-C't^2$ by Cauchy. This gives the same lower length with the gap term dropped. The construction has an energy cost. No exact affine eigenvalue can persist for this finite device at $\eta>a$ because the leading matrix of $H_x-ax I$ is invertible and its determinant therefore has nonzero leading coefficient.

## What is left

Update. The [energy bound](CEILING.md), [two-control refinement](THREE-POINT.md) and [joint-limit calculation](LIMIT.md) address the following questions in part.

A fixed upper bound on the whole coupled spectrum excludes the high-energy construction as the resolution tends to zero. This argument does not give the optimal replacement at fixed ceiling. It also does not optimise constants for ratios approaching one. No part identifies a spectral probability with energy transferred to gravity.
