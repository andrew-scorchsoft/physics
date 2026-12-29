# A fifth-root law from one more calibrated energy

D246, 29 December 2026. OpenAI Codex mathematical derivation. The [unrestricted construction](INDEPENDENT.md) can track a line well by sending a hidden energy to infinity. Does measuring just the mean energy of the second tuned mode change this conclusion?

## The answer for two modes under control

Fix $M>1$, $0<w<a<1$ and $\eta>a$. As before, $H_x=H_1+(x-1)(P_e+\eta P_f)$ on $[1,M]$, $H_1\ge0$ self-adjoint, $e,f$ orthonormal, $e\in\mathcal D(H_1)$ and $\langle e,H_1e\rangle=1$. Let $L$ denote the length of the set on which the probe $e$ has spectral weight at least $w$ in $[ax-\epsilon,ax+\epsilon]$.

**Theorem, two controls.** Suppose $f$ is in the form domain and $\|H_1^{1/2}f\|^2\le B$. For all sufficiently large $B$ and $0<\epsilon\le1$,

$$
\sup L\asymp \min\{1,(B\epsilon)^{1/5}\}.
$$

The upper estimate holds for all $B\ge1$. The lower estimate even holds under $0<H_x\le BI$ on the whole interval. Thus a fixed mean-energy calibration excludes constant-length passage as the resolution improves, even if the rest of the bath has unbounded spectrum. Five dimensions suffice for the matching estimate.

The constants may depend on the stated fixed parameters. They are **not** claimed uniform as $\eta\downarrow a$ or $w\uparrow a$. At $\eta=a$ the exact branch of the [three-mode example](INDEPENDENT.md) defeats this upper bound. In the other direction, at $w=a$ the cube-root upper bound still applies for every bounded nonnegative $\eta$.

## General theorem and proof

**PROVED within the model.** Let $B\ge1$. Let $A$ be a fixed bounded nonnegative operator with orthonormal eigenvectors $f_1=e,f_2,\ldots,f_d$ having eigenvalues $\alpha_1=1,\alpha_2,\ldots,\alpha_d$ all strictly above $a$. Require $A\le(a-\gamma)I$ on their orthogonal complement for some fixed $\gamma>0$. Put $H_x=H_1+(x-1)A$ with the preceding assumptions on $H_1,e$. Each $f_j$, $j\ge2$, is in the form domain and $\|H_1^{1/2}f_j\|^2\le B$. Then

$$
L\lesssim\min\{1,(B^{d-1}\epsilon)^{1/(2d+1)}\}.
$$

Constants may depend on $M,w,a,d,\alpha_j,\gamma$. If there are at least $d+1$ orthogonal untuned modes, the order is attained for all sufficiently large $B$, even with the stronger global ceiling $H_x\le BI$. Extra bath degrees may be added as uncoupled positive spectators. No simplicity or discreteness is needed for the upper bound.

### 1. The successful vectors have a restricted common energy form

Take $L>0$, $E=\epsilon/L$. We may suppose $L\ge100(d+1)\epsilon$, since smaller lengths already satisfy the bound. Choose $n=\lfloor L/(20\epsilon)\rfloor$ successful points separated by at least $5\epsilon$ by the greedy selection in [the independent estimate](INDEPENDENT.md). For their window projections $P_i$ and masses $p_i$ put $v_i=P_i e/p_i$, $z_i=(H_{x_i}-ax_i)v_i$ and $t_{ji}=\langle f_j,v_i\rangle$, so $t_{1i}=1$. Write $q_i$ for the component of $v_i$ orthogonal to all $f_j$. Work with the inner product linear in the second slot.

Use the norm $\|c\|_n^2=n^{-1}\sum |c_i|^2$ on scalar lists. Let
$$
V c=n^{-1}\sum c_i v_i,\quad Z c=n^{-1}\sum c_i z_i,\quad
T c=(n^{-1}\sum c_i t_{ji})_{j=1}^d,\quad Q c=n^{-1}\sum c_i q_i.
$$
Thus $\|Z c\|\le\epsilon\|c\|_n/\sqrt w$. Subtracting the eigenvector equations with residuals gives, off the diagonal,
$$
a\langle v_i,v_l\rangle-\langle v_i,A v_l\rangle
=\frac{\langle v_i,z_l\rangle-\langle z_i,v_l\rangle}{x_i-x_l}.
$$
The full matrix $R$ of the left side has norm $O(1)$ on ordinary Euclidean lists. Its diagonal is bounded by $(a+\|A\|)/w$. Off the diagonal the separated Hilbert kernel has norm $O(1/\epsilon)$ and its entrywise product with the inner products costs an additional factor $O(\epsilon)$ by the tensor factorisation in [the slope-gap calculation](INDEPENDENT.md). The energy identity is
$$
[v_i,v_l]=\langle v_i,A v_l\rangle+x_l R_{il}+\langle v_i,z_l\rangle,
\qquad [v,u]=\langle H_1^{1/2}v,H_1^{1/2}u\rangle .
$$
The last two matrices have norm $O(1)$ since the settings are bounded and $n\epsilon=O(1)$. Averaging against $c_i/n$ therefore costs $O(1/n)\|c\|_n^2=O(E)\|c\|_n^2$. From the definition of $R$,
$$
\gamma\|Qc\|^2\le \sum_j(\alpha_j-a)|(Tc)_j|^2+O(E)\|c\|_n^2.
$$
The energy identity now yields
$$
[Vc,Vc]\lesssim\|Tc\|^2+E\|c\|_n^2. \tag{1}
$$

### 2. Multiplication by the setting nearly closes on d lists

Let $t_j$ denote the list with entries $t_{ji}$. For $b_1=1$ and $b_j=\sqrt B$ when $j>1$, there are constants $D_{jl}$ and error lists $r_j$ such that
$$
 x t_j=\sum_{l=1}^d D_{jl}t_l+r_j,
 \qquad |D_{jl}|\lesssim b_j,\qquad \|r_j\|_n\lesssim b_j\sqrt E. \tag{2}
$$
Here $x$ acts by pointwise multiplication. In fact
$$
 (\alpha_j-a)n^{-1}\sum_i c_i x_i t_{ji}
 =\alpha_j(Tc)_j-[f_j,Vc]+\langle f_j,Zc\rangle .
$$
By Cauchy and (1) the left linear functional of $c$, divided by the nonzero slope gap, is bounded by a constant times $b_j\|(Tc,\sqrt E c)\|$ in the direct sum of Euclidean $d$-space and the normalised list space. We used $\epsilon\lesssim\sqrt E$. Extend from the image of $c\mapsto(Tc,\sqrt E c)$ by orthogonal projection. Its representing coefficients on the two summands give exactly (2), including the factor $\sqrt E$ on the error. This step needs no independence or conditioning of the lists.

Starting from $t_1=1$ and applying (2), each $x^k$, $1\le k\le d$, is in the span of $t_1,\ldots,t_d$ up to list error $O(B^{(k-1)/2}\sqrt E)$. The first step has bounded coefficients and error $O(\sqrt E)$ because $b_1=1$. Each further multiplication costs at most a constant times $\sqrt B$ on the coefficients and multiplies old errors by at most $M$. This proves the assertion by induction.

The $d+1$ approximants to $1,x,\ldots,x^d$ in that span are dependent. Hence some polynomial $p$ of degree at most $d$ with Euclidean coefficient norm one has $\|p(x)\|_n\lesssim B^{(d-1)/2}\sqrt E$. Conversely this norm is at least $c_d L^d$, with the constant allowed to depend on $M$. Indeed split the ordered indices into $2d+1$ consecutive blocks of size $\lfloor n/(2d+1)\rfloor$, ignoring any remainder. Pick a smallest-modulus value in each odd block. Its magnitude is at most a constant times $\|p(x)\|_n$ and the selected points are separated by a constant times $L$. Lagrange interpolation at these $d+1$ points bounds the coefficient norm by $C_d L^{-d}\|p(x)\|_n$. Combining gives $L^{2d+1}\lesssim B^{d-1}\epsilon$.

### 3. Positive construction in 2d+1 dimensions

Use $d+1$ untuned orthonormal vectors $n_1,\ldots,n_d,s$. On the span of the $d$ controlled vectors and these $d+1$ untuned vectors put $G=|A-aI|^{1/2}$ and $J=\operatorname{sign}(A-aI)$. Thus $G$ and its inverse have fixed bounded norms. Set
$$
 p_i=(f_i+n_i)/\sqrt2,\quad q_i=(f_i-n_i)/\sqrt2.
$$
In this section these labels denote basis vectors. $J$ interchanges $p_i,q_i$ and negates $s$. Write $p_{d+1}=s$. For a scale $R_0\ge1$ take
$$
 b_1=2,\quad b_i=R_0\ (i\ge2),\qquad
 c_1=\kappa,\quad c_i=\kappa\sqrt{R_0}\ (i\ge2),
$$
where $\kappa>0$ is small and fixed. Define
$$
 K=\sum_{i=1}^d\{ b_i |q_i\rangle\langle q_i|
 +c_i (|q_i\rangle\langle p_{i+1}|+|p_{i+1}\rangle\langle q_i|)\},
 \qquad H_1=aI+G K G.
$$
Then $\langle e,H_1e\rangle=a+(1-a)b_1/2=1$. Completing squares on each pair gives $K\ge-\kappa^2 I$ because $c_i^2/b_i\le\kappa^2$. Hence $H_x\ge(a/2)I$ if $\kappa$ is small enough. Also $\|H_x\|\le C R_0$ uniformly over the scan. For $B\ge C$ take $R_0=B/C$, including a large enough fixed $C$ to cover any unused spectator block.

Write $z=x-1\ge0$. The shifted pencil is $G(K+zJ)G$. In the ordered basis $p_1,q_1,p_2,q_2,\ldots,p_d,q_d,s$ it suffices to solve the inner tridiagonal problem. Eliminate from the last entry by setting
$$
 h_{d+1}=-z,\qquad h_i=-\frac{z^2}{b_i-c_i^2/h_{i+1}}\quad(i=d,\ldots,1)
$$
for $z>0$. Every $h_i<0$ and
$$
 |h_1|\le z^{2d+1}/\prod_i c_i^2=\kappa^{-2d}z^{2d+1}/R_0^{d-1}.
$$
Indeed $|h_i|\le z^2|h_{i+1}|/c_i^2$. Set $y_{p_1}=1$, $y_{q_i}=h_i y_{p_i}/z$, $y_{p_{i+1}}=-c_i y_{q_i}/h_{i+1}$. These solve $(K+zJ)y=h_1p_1$. The bounds $|y_{q_i}|\le z|y_{p_i}|/b_i$ and $|y_{p_{i+1}}|\le z|y_{p_i}|/c_i$ show $y=p_1+O(z)$ uniformly for small $z$. Use $y=p_1$ at zero.

Normalising $G^{-1}y$ gives a unit vector of residual at most $C' z^{2d+1}/B^{d-1}$, whose squared probe overlap at zero is $a$ since the two components of $G^{-1}p_1$ have squared norms $1/(2(1-a))$ and $1/(2a)$. The overlap modulus is therefore at least $(\sqrt a+\sqrt w)/2$ on a fixed short interval. Its norm outside the band is at most the residual divided by $\epsilon$. Taking
$$
 0\le z\le c\min(1,(B^{d-1}\epsilon)^{1/(2d+1)})
$$
with $c$ sufficiently small makes that outside norm at most $(\sqrt a-\sqrt w)/2$. Cauchy then gives probe weight at least $w$ in the band. This proves both assertions, including the two-control theorem by taking $d=2$.

## Scope

For $d=2$ a fixed positive passing length requires second-mode energy of order at least $1/\epsilon$, and the construction supports some fixed positive length at that order. This is the energy of the independently prepared control mode relative to the chosen spectral origin. It is distinct from energy lost by the clock. The known high-order contact of indefinite pencils is discussed in [the search record](CLOCK-SEARCH.md). The issue here is an estimate uniform over spectra and across an arbitrary successful set, with matching mean-energy and full-ceiling costs.

The joint limit of a vanishing slope gap, vanishing weight slack and a finite energy bound remains open. Near-equality controls, a general uncalibrated slope operator and setting-dependent coupling require separate tests.

The [two-mode refinement](THREE-POINT.md) treats a shrinking positive slope gap with the weight fixed strictly below the target ratio.
