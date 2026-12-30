# Independent derivation for D276

30 December 2026 · OpenAI Codex · blind to the other derivations. Starting material was [START](START.md), [BUDGET](BUDGET.md) and the [source](SOURCE-PRIOR.md) and [pencil](PENCIL-PRIOR.md) screens. This tests whether adding internal levels can rescue the binding part of a common response. A nonconstant integral branch whose conjugates all stay bounded on a real ray, or a bank of flags beating one flag, would defeat the respective arguments. No specialist check or priority claim.

## A norm counts exact successes

**PROVED.** Let $H_s(t),H_c(t)$ be Hermitian on the real axis with polynomial entries of degrees at most $d_s,d_c$, dimensions $n_s,n_c$. Follow two continuous simple eigenvalues $x,y$ on one open interval, with $x-y$ nonconstant. Take fixed observables $A_s,A_c$ and a constant $\lambda\ne0$. The number of distinct dial values on the interval satisfying
$$
 \langle A_s\rangle_x-\langle A_c\rangle_y=\lambda(x-y)
$$
is at most
$$
 m\left[(n_s-1)d_s+(n_c-1)d_c+\max(d_s,d_c)\right],
 \qquad m=[\mathbb C(t)(x,y):\mathbb C(t)]\le n_s n_c.
$$
This counts exact matches on the same branches. It gives no lower bound on a small residual.

Take the two eigenvalue germs at an interior point. For each sector write $p=\det(zI-H)$, $P=\partial_z p$ and $N=\operatorname{tr}(A\operatorname{adj}(zI-H))$. Evaluate at the corresponding germ. The simple-eigenvalue projector gives $N/P=\langle A\rangle$. Form
$$
 F=N_s P_c-N_c P_s-\lambda(x-y)P_s P_c .
$$
The monic characteristic polynomials make $x,y$ integral over $\mathbb C[t]$. Thus $F$ and every conjugate are integral. The field norm (product over the $m$ joint embeddings fixing $t$) belongs to $\mathbb C(t)$ and is integral, hence belongs to $\mathbb C[t]$. The same holds for elementary symmetric functions of the joint conjugates of $x-y$. It matters that the embeddings preserve any algebraic dependence between $x$ and $y$.

If $F=0$ in the field, the identity holds on every joint conjugate. Both denominator elements are nonzero since the selected levels are simple. Their norms are nonzero polynomials, so away from finitely many exceptional dial values the conjugates can be evaluated with simple roots and nonzero denominators. For instance one can exclude the poles and discriminant zeros of a primitive element presentation and the zeros of the denominator norms. At real such $t$, every conjugate pair consists of eigenvalues of Hermitian matrices. Hence all conjugates of $x-y$ are bounded by $(\|A_s\|+\|A_c\|)/|\lambda|$. Their elementary symmetric polynomials are bounded as $t\to+\infty$ and therefore constant. The analytic difference takes values in a fixed finite set and is constant, a contradiction.

Consequently the norm of $F$ is nonzero. On the generic real ray every root in sector $i$ is $O(t^{d_i})$, by the matrix norm. Every cofactor there is $O(t^{(n_i-1)d_i})$, as is the trace of the adjugate. Multiplying the resulting growth estimates for $F$ over the joint embeddings proves the degree bound. Every match kills one factor. Even at an exceptional point we can approach along generic real values from within the interval. The selected germ continues by simplicity, and all other factors stay locally bounded because the eigenvalues and matrix entries do. Continuity of the polynomial norm then gives a zero. Degeneracies elsewhere in the matrices do not spoil this argument.

## Two sharp error floors for independent positive flags

**PROVED under the stated budgets.** Use the full rectangle in BUDGET, $D_i\ge3$, $a_i,g_i\ge0$, $\sum a_i\le1$, $\sum g_i\le8$. The sum over flags is finite but its size is unrestricted. Set $b=(w+\sqrt{w^2+4h^2})/2$, $b_1=1+\sqrt2$, $b_0=b_1/2$. The lowest eigenvalue of $V$ is $-b$. It gives a ground sector because $I-\sum a_i X_i\succeq0$ and the flags commute with $V$. At $u=0$ the lower sector lies strictly below the other one (the positive sector Hamiltonian is positive semidefinite). For linear flags the binding relative to the empty controller is
$$
 B(b,u)=b+\sum_i\left[\sqrt{D_i^2+(a_i b-g_i u)^2}-\sqrt{D_i^2+g_i^2 u^2}\right].
$$
The two free gaps cancel against the threshold. The rigidly rotated empty flags have the same value and derivative at zero. Write $R_i=\sqrt{D_i^2+a_i^2 b^2}$,
$$
 S=-B_u(b,0)/b=\sum_i g_i a_i/R_i,\quad
 T=B(b,0)/b=1+\sum_i a_i r_i,\qquad
 r_i=\frac{a_i b}{R_i+D_i}.
$$
The calibrated response is $q=S/T$ and the defect is $|1-q|$. Since $S$ decreases weakly and $T$ increases weakly, only $b_0,b_1$ need testing. Also $b\le B(b,0)\le 2b$, within the binding window. A wholly ungated extra scalar contact can shift $B$ without shifting $-B_u$ and so need not obey this response. The optimisations below concern the specified shared gate alone.

### A curvature cap

Let $C=\sum_i g_i^2/D_i$ be the magnitude of the empty virtual curvature. For linear flags a stable empty origin requires $C\le m_0^2\le4$. At any $b$ in the rectangle put $m=\sum_i a_i r_i$. Cauchy–Schwarz gives
$$
 S^2\le C\sum_i D_i a_i^2/R_i^2
       =\frac Cb\sum_i a_i L(r_i),\qquad L(r)=\frac{2r(1-r^2)}{(1+r^2)^2}.
$$
Here $a_i b/R_i=2r_i/(1+r_i^2)$ and $D_i/R_i=(1-r_i^2)/(1+r_i^2)$. All $r_i\in[0,b/(\sqrt{9+b^2}+3)]\subset[0,\sqrt2-1]$ since $b<3$. On that interval
$$
 L''(r)=-\frac{4r(r^4-14r^2+9)}{(1+r^2)^4}\le0.
$$
Add any unused weight at zero and apply concavity. This gives a bound uniform even as the gaps grow without limit,
$$
 q^2\le \frac Cb H(m),\qquad H(r)=\frac{2r(1-r)}{(1+r)(1+r^2)^2}.
$$
At $b=b_1$ the maximum occurs at $r_*=0.3022268823\ldots$, the zero in $(0.3022,0.3023)$ of
$3r^4-2r^3-4r^2-2r+1$. This polynomial is strictly decreasing on $[0,\sqrt2-1]$, and multiplying it by $2/[(1+r)^2(1+r^2)^3]$ gives $H'$. The upper endpoint allowed for $m$ is $0.3524003\ldots$. Therefore
$$
 \max_b |1-q(b)|\ge 1-\sqrt{4H(r_*)/b_1}=0.3287613138\ldots .
$$
One linear flag attains the bound with $a=1$, $D=b_1(1-r_*^2)/(2r_*)=3.6292216141\ldots$, $g=2\sqrt D=3.8101032081\ldots$ and $m_0^2=4$. Its endpoint responses are $0.8573425172\ldots$ and $0.6712386861\ldots$. For any smaller allowed curvature $C\in[0,4]$, scaling $g$ to $\sqrt{CD}$ gives the corresponding sharp bound with $4$ replaced by $C$.

The empty potential with linear flags is $m_0^2 u^2/2+\sum_i(D_i-\sqrt{D_i^2+g_i^2 u^2})$. The tangent inequality for the square root makes zero a global minimum for $m_0^2\ge C$. At equality with nonzero coupling the leading restoring term is $\sum_i g_i^4 u^4/(8D_i^3)>0$ for $u\ne0$ near zero. The zero mass refers to the Hessian. Its infinitesimal static inverse on nonzero momenta has coefficient $1/K$ in front of the inverse lattice Laplacian. A finite source at arbitrarily large distance probes a nonlinear field equation. This calculation alone gives no fixed nonzero asymptotic charge for that order of limits. With strictly positive empty mass and $m_0^2\le4$ the quoted optimum is an infimum approached from below in $C$.

### A vertex cap even when the empty curvature cancels

A rigid rotation of each empty term to $D_i[1-Z_i\cos(g_i u/D_i)-X_i\sin(g_i u/D_i)]$ cancels the empty curvature exactly and preserves the tangent. The source budget still imposes a sharp floor. Let $k_i=a_i/D_i$, $M=\max k_i\le1/3$ and, for $j=0,1$, write
$$
 f_j(k)=\frac{k}{\sqrt{1+b_j^2 k^2}},\quad
 c_j(k)=\frac3{b_j}(\sqrt{1+b_j^2 k^2}-1),\quad
 F_j(k)=\frac{8f_j(k)}{1+c_j(k)}.
$$
These $F_j$ are the one-flag responses at $D=3$, $a=3k$, $g=8$. Use subscripts for evaluations at $b_j$. If $S_0=0$ the defect is one. Otherwise define $k$ by $f_0(k)=S_0/8$, so $0<k\le M$. Since $f_1=f_0/\sqrt{1+(b_1^2-b_0^2)f_0^2}$ is concave as a function of $f_0$, weights $g_i/8$ (with any remainder at zero) give $S_1/S_0\le f_1(k)/f_0(k)$.

Furthermore $T_j=1+\sum_i (D_i/3)c_j(k_i)$ and $T_0\ge 1+c_0(M)$. The ratio $c_1/c_0$ decreases with $k>0$ and exceeds one. This follows on rationalising, since the logarithmic derivative of $1+\sqrt{1+b^2 k^2}$ is $(1-1/\sqrt{1+b^2k^2})/k$, increasing in $b$. Hence
$$
 \frac{T_1}{T_0}\ge 1+\left(\frac{c_1(M)}{c_0(M)}-1\right)\frac{T_0-1}{T_0}
 \ge \frac{1+c_1(M)}{1+c_0(M)}
 \ge \frac{1+c_1(k)}{1+c_0(k)}.
$$
For the final step, $(1+c_1)/(1+c_0)$ is increasing on $[0,1/3]$. Indeed $c_1'/c_0'=2\sqrt{1+b_0^2 k^2}/\sqrt{1+b_1^2 k^2}\ge2/\sqrt{1+b_1^2/9}>1.55$, whereas $(1+c_1)/(1+c_0)\le1+c_1(1/3)<1.36$. We obtain
$$
 q_0\le F_0(k),\qquad q_1/q_0\le F_1(k)/F_0(k).
$$
The ratio on the right decreases. Both $F_j$ increase up to $k=0.14$, since $k f_j'/f_j=1/(1+b_j^2k^2)>0.89$ and $k c_j'/(1+c_j)\le3b_j k^2<0.15$ there for $k>0$. Let $k_*=0.1352483850\ldots$ solve $F_0+F_1=2$ between $0.1352$ and $0.1353$ (opposite signs at the endpoints). For $k\le k_*$, $q_1\le F_1(k_*)$. For $k\ge k_*$ the ratio bound implies that $q_0\le F_0(k_*)$ forces $q_1\le F_1(k_*)$, while $q_0>F_0(k_*)$ already costs more at $b_0$. In all cases
$$
 \max_b|1-q(b)|\ge F_0(k_*)-1=1-F_1(k_*)=0.0338334147\ldots .
$$
Equality takes one flag with $D=3$, $a=3k_*=0.4057451550\ldots$, $g=8$. Its virtual curvature costs $64/3$, too much for the linear budget. The rotated empty spectrum is constant for every $u$, so this cost cancels against the direct second derivative. A positive bare mass selects zero, with an arbitrarily small positive value allowed. At zero bare mass the uniform empty direction is flat and a boundary condition can select the reference value. A fixed full gate $a=1$ is a narrower test and need not attain this optimum.

## What remains open

The inequalities use positive weights and independent square roots. Interacting flags or signed weights need a separate estimate. The polynomial argument forbids exact tracking for a fixed finite device but does not control the rate of approximation with increasing dimension. Neither argument proves a long-distance force for finite sources at a critical point.
