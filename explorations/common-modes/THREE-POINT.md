# D246 • Three settings and two extra modes

OpenAI Codex, 29 December 2026. Independent derivation from the question and [the separated readouts argument](INDEPENDENT.md). No specialist has checked this calculation.

This asks how much spectral range a device needs to keep a prescribed fraction of the probe in a shrinking spectral window. A constant length of successful settings costs order $1/\epsilon$ in the top energy for a fixed second slope strictly above the target.

## Statement

Use the dimensionless setup and $L_*$ of [INDEPENDENT.md](INDEPENDENT.md), now requiring $0\le H_x\le B I$ for every $x\in[X,M]$. Thus $H_x=H_X+(x-X)(P_e+\eta P_f)$ with orthonormal $e,f$ and $\langle e,H_Xe\rangle=X$. Success requires the spectral weight of $e$ in $[ax-\epsilon,ax+\epsilon]$ to be at least $w$. For fixed $0<X<M$, $0<w<a<1$, $a<\eta\le K$, write $\kappa=\eta-a$. Then

$$
L_*\asymp \min\{1,(B\epsilon/\kappa)^{1/5}\}
\qquad (B\ge B_0).
$$

If instead we impose only $H_X\ge0$, $f\in\mathcal D(H_X^{1/2})$ and $\|H_X^{1/2}f\|^2\le B$ while retaining the probe calibration, write $L_{\rm mean}$ for the corresponding supremum. In that case

$$
L_{\rm mean}\asymp \min\{1,(B\epsilon/\kappa^2)^{1/5}\}
\qquad (B\ge B_0).
$$

The constants and $B_0$ may depend on $X,M,a,w,K$. They are uniform as $\kappa$ tends to zero and as $B$ grows. At $\kappa=0$ both estimates hold with the second term omitted. The change of power of $\kappa$ matters when the second control approaches the target slope. The calculation for the full ceiling was obtained independently. The mean-energy variant below also uses the form-domain observation in [the general argument](CEILING.md).

## Upper bound

Three isolated successes alone would leave uncontrolled diagonal terms in the two identities of [INDEPENDENT.md](INDEPENDENT.md). First use many successes to bound a sum of squares. Then choose three settings.

Write $L$ for the measure of the successful set. We may suppose $L\ge 400\epsilon$ since the other case already satisfies the estimate for $B\ge1$ and small $\epsilon$. Take $n=\lfloor L/(20\epsilon)\rfloor$ successful points $x_i$ spaced by at least $5\epsilon$. Use the normalised readouts $v_i=e+\tau_i f+q_i$ of that note, with $q_i\perp e,f$, $\|v_i\|\le1/\sqrt w$ and $z_i=(H_{x_i}-ax_i)v_i$ of norm at most $\epsilon/\sqrt w$. Write $r=1-a$ and $C_{ij}=\langle v_i,H_Xv_j\rangle$. The identities and discrete Hilbert kernel estimate there give

$$
a\langle q_i,q_j\rangle=r+\kappa\bar\tau_i\tau_j+R_{ij},
\qquad
C_{ij}=X(1+\eta\bar\tau_i\tau_j)+S_{ij},
\qquad
\|R\|+\|S\|\lesssim1.
$$

Indeed $R=E+\operatorname{diag}(d_i)$, and $S=R\operatorname{diag}(x_i)+(\langle v_i,z_j\rangle)_{ij}$. The diagonal is bounded and the last matrix has norm at most $n\epsilon/w$. The Hilbert kernel estimate uses only separation and the bounds on $v_i,z_i$, so it also applies above the target slope.

For coefficients $c\in\mathbb C^n$ with $\sum c_i=0$, set
$V=\sum c_i v_i$ and $N(c)=(\|c\|_2^2+|\sum c_i\tau_i|^2)^{1/2}$.
The energy identity gives $\langle V,H_XV\rangle\lesssim N(c)^2$. Pairing against $e$ and using $\langle e,H_Xv_i\rangle=X-rx_i+\langle e,z_i\rangle$ yields

$$
\left|\sum c_i x_i\right|\lesssim N(c).
$$

Here and below $\|\sum c_i z_i\|\le \sqrt{n/w}\,\epsilon\|c\|_2$. Since $H_X^2\le B H_X$, we also have $\|H_X V\|\lesssim\sqrt B\,N(c)$. Project onto the orthogonal complement of $e,f$ to obtain $a\|\sum c_i x_i q_i\|\lesssim\sqrt B\,N(c)$. Apply the first Gram identity to the unrestricted coefficients $c_i x_i$ and drop the non-negative $r$ term. This gives

$$
\sqrt\kappa\,\left|\sum c_i x_i\tau_i\right|\lesssim\sqrt B\, N(c).
$$

Each of the two scalar functionals with coefficients $x_i$ and $x_i\tau_i$ is now bounded on the subspace of vectors $(c,\sum c_i\tau_i)$ with $\sum c_i=0$. Extend each to $\mathbb C^{n+1}$ by orthogonal projection. The last coordinate gives a coefficient of $\tau_i$ and the first $n$ coordinates have bounded Euclidean norm. Equality on the zero-sum subspace leaves an arbitrary constant. Thus

$$
x_i=\alpha+\beta\tau_i+u_i,\qquad
x_i\tau_i=\gamma+\lambda\tau_i+s_i,\qquad
|\beta|+\|u\|_2\lesssim1,\qquad
|\lambda|+\|s\|_2\lesssim\sqrt{B/\kappa}.
$$

This works even when all $\tau_i$ are equal. Eliminate $\tau_i$ without dividing by $\beta$. The monic quadratic $p(y)=(y-\alpha)(y-\lambda)-\beta\gamma$ satisfies

$$
p(x_i)=(x_i-\lambda)u_i+\beta s_i,\qquad
\sum_i |p(x_i)|^2\lesssim B/\kappa .
$$

At least half the points have $|p(x_i)|\lesssim\sqrt{B/(n\kappa)}$. Choose the first, middle and last of these in increasing order. Their pairwise distances are $\gtrsim n\epsilon\gtrsim L$. The quadratic interpolation formula for the leading coefficient at these three points $y_j$ gives

$$
1=\left|\sum_{j=1}^3\frac{p(y_j)}{\prod_{\ell\ne j}(y_j-y_\ell)}\right|
\lesssim L^{-2}\sqrt{B/(n\kappa)}.
$$

Hence $L^5\lesssim B\epsilon/\kappa$. This argument allows degeneracy, continuous spectrum and different branches at different settings.

**Mean energy alone.** The proof up to bounding $\langle V,H_XV\rangle$ and pairing against $e$ remains valid for an unbounded $H_X$. The window vectors have bounded spectral support for $H_{x_i}$ and hence belong to the common operator domain. Instead of bounding $\|H_X V\|$, pair against $f$ in the energy form. Since

$$
\langle f,H_X V\rangle=\eta X\sum c_i\tau_i-\kappa\sum c_i x_i\tau_i+\left\langle f,\sum c_i z_i\right\rangle ,
$$

Cauchy gives $\kappa|\sum c_i x_i\tau_i|\lesssim\sqrt B\,N(c)$. The second functional now has bound $O(\sqrt B/\kappa)$. The same quadratic interpolation yields $L^5\lesssim B\epsilon/\kappa^2$.

## Lower bound

Use the exact three-mode device of [INDEPENDENT.md](INDEPENDENT.md) at slope $a$. Write $s=\sqrt{(1-a)/a}$, $b=aX/2$, $c=sa/b$ and $t=x-X$. In the basis $(e,n,f_0)$ its initial matrix is

$$
G=\begin{pmatrix}
X&-asX&-sb\\
-asX&2aX&b\\
-sb&b&aX
\end{pmatrix}.
$$

The matrix is positive definite, $aX$ is simple, and
$(G+t(P_e+aP_{f_0})-axI)v_0=0$ for $v_0=e+sn+ctf_0$.
Add orthonormal modes $d_-,d_+$ with initial energies $aX-D_-$ and $aX+D_+$, where $D_-=aX/2$ and $D_+=B/2$. Take $H_X$ to be this direct sum and choose

$$
u=\frac{\sqrt{D_-}\,d_-+\sqrt{D_+}\,d_+}{\sqrt{D_-+D_+}},
\qquad f=\sqrt{a/\eta}\,f_0+\sqrt{\kappa/\eta}\,u .
$$

Then $H_x>0$ and $\|H_x\|\le\max(\|G\|,aX+B/2)+(M-X)\max(1,K)\le B$ throughout the scan for large enough $B$. The compression to the original three modes is exact. The off-diagonal coupling between $f_0$ and $u$ is $\sqrt{a\kappa}\,t$.

On the extra two modes the shifted matrix is $D(t)=D(0)+t(\kappa P_u-aI)$ with $D(0)=\operatorname{diag}(-D_-,D_+)$. The weights ensure

$$
\langle u,D(0)^{-1}u\rangle=0,\qquad
\|D(0)^{-1}u\|^2=1/(D_-D_+).
$$

This cancellation removes the fourth-order shift that a single high mode would give. For small fixed $t\ge0$ the inverse is uniformly bounded and $\|D(t)^{-1}u\|\lesssim B^{-1/2}$ by the resolvent identity. Applying that identity to the scalar product gives $|\langle u,D(t)^{-1}u\rangle|\lesssim t/B$. Append the two-mode vector $-\sqrt{a\kappa}\,ct^2 D(t)^{-1}u$ to $v_0$, calling the full vector $v$. Then

$$
(H_x-axI)v=-a\kappa ct^3\langle u,D(t)^{-1}u\rangle f_0.
$$

For $h=v/\|v\|$ the residual has norm $O(\kappa t^4/B)$ and its expectation is $O(\kappa t^5/B)$ because $\langle f_0,h\rangle=O(t)$. At $t=0$ the simple eigenvalue is separated from all other levels by a uniform gap. The shifted matrix changes by at most $(K+1)t$ in norm, so for small fixed $t$ only one line lies within half that initial gap of zero. The norm of $h$ outside this line is $O(\kappa t^4/B)$. By Cauchy the discarded contribution to the expectation is $O(\kappa^2 t^8/B^2)$ even as the top energy grows. Thus the line lies within $C\kappa t^5/B$ of $ax$. Its probe weight is at least $a-C't^2$ since $\langle e,h\rangle=1/\|v\|$ and $\|v\|^2=1/a+O(t^2)$.

Taking $0\le t\le c_0\min\{1,(B\epsilon/\kappa)^{1/5}\}$ with sufficiently small fixed $c_0$ proves the lower bound. For $\kappa=0$ the extra modes decouple and the original line is exact.

**Mean energy alone.** For $\kappa>0$ take $D_+=aB/(2\kappa)$ instead. This can exceed the original ceiling since only a fraction of $f$ occupies that level. The calibration holds because

$$
\langle f,H_X f\rangle=aX+\frac{\kappa}{\eta}(D_+-D_-)
\le aX+B/2\le B
$$

for large enough $B$. All the lower-bound estimates use the upper level through $D_+$ and a uniform lower bound on the initial gap. Here $D_+\ge aB/(2K)$. In particular the inverse scalar product is $O(t/D_+)$, giving line error $O(\kappa t^5/D_+)=O(\kappa^2t^5/B)$ and weight at least $a-C't^2$. This proves the matching mean-energy estimate.

## What remains open

The bounds leave the optimal prefactor and the minimum ceiling for fifth-order contact undetermined. In particular the construction requires room above the scan for both the original three modes and the upper extra mode.
