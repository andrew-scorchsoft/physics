# A normal limit for the weighted visits

D80 · 27 December 2026 · Working proof for review

Use the cube, box $\mathcal D$, damping $\lambda_L/L$ and nominal signed kernels $A,B,\mathcal R$ of [REDUCTION](REDUCTION.md), including both terms of each endpoint. The receiver may have a fixed smooth transverse gain in window coordinates. It leaves the support within the same box and preserves, up to constants, the bounds through three derivatives used for Fourier inversion in [GAUSSIAN §2](GAUSSIAN.md#2-the-envelope-at-the-two-ends).

Take a deterministic Borel function $m=1+O(1/X)$ uniformly on the box. This includes the [quadrupole](QUADRUPOLE.md) or any fixed transverse quadratic at $s=b/X$ for bounded $b$. For the Poisson measure $N_m$ of intensity $\epsilon^{-1}m\,dx$ write
$$
 \widetilde N_m=N_m-\epsilon^{-1}m\,dx,\qquad M_m=\epsilon\widetilde N_m,
 \qquad \epsilon=L^{-2}.
$$
Define $G$ as the sum of the strictly time-ordered integrals against $M_m$ with kernels, for $n\ge4$,
$$
 A(z_1,z_2)
 \left[\prod_{i=2}^{n-2}\mathcal R(z_{i+1}-z_i)\right]
 B(z_n,z_{n-1})
 \prod_{i=2}^{n-1}m(z_i)^{-1/4}.
 \tag{1}
$$
Thus the first and last visits carry the same weight as all other interior marks. Neither outer mark carries this weight. The variance is computed with the actual intensity at **every** mark.

**Claim.** If $\mathbb E G^2\ge L^{2-o(1)}$, then $G/\sqrt{\mathbb E G^2}\Rightarrow\mathcal N(0,1)$. The same holds with the three-mark term included. The test here is whether one can still control the fourth moment and the last conditional variance when the per-visit mass can exceed one.

## 1. Adjust the damping before iterating

Replace $\lambda_L$ in every kernel and pulse by $\lambda=\lambda_L+a/X$ with a sufficiently large fixed $a>0$. The change multiplies every complete kernel by $e^{-aD}$, since the damping intervals add to $DT$ from the earliest source face to the latest receiver face. This identity holds for both terms at either end, even when a mark only changes a count. In this proof write $A,B,\mathcal R$ for the resulting nominal kernels. The [radial estimate](REDUCTION.md#scales-and-the-tilted-experiment) gives
$$
 \epsilon\|\mathcal R\|_2^2=\lambda_*^2/\lambda^2+O(L^{-1})
 =1-\frac{2a}{\lambda_* X}+O(X^{-2}).
$$
Consequently for some $c>0$ we have
$$
 \epsilon\|\mathcal R\|_2^2\sup_{\mathcal D}\sqrt m\le 1-c/X .
 \tag{2}
$$
The larger damping changes the lower bound for the variance only by a constant.

Include order three temporarily, taking the empty product of propagators in (1). Its variance at the new damping is at most
$$
 C e^{-\lambda D X}\epsilon^3 |\mathcal D| L^{4+o(1)}
 \le e^{-\lambda D X} L^{2+o(1)} .
$$
Indeed use half the damping throughout this order, extracting the displayed exponential after squaring. At its common visit integrate the two outer marks separately using the squared envelope of [GAUSSIAN §2](GAUSSIAN.md#2-the-envelope-at-the-two-ends). All density factors are bounded. This term is negligible relative to the assumed variance since $X\asymp\log L$.

## 2. Use a common compensated noise

Set $dM^\circ=m^{-1/2}\,dM_m$. Its predictable variance measure is $\epsilon\,dx$. Absorb the remaining deterministic factors into
$$
 A^\circ(z,x)=\sqrt{m(z)}A(z,x),\qquad
 R^\circ(x,z)=m(z)^{1/4}\mathcal R(x-z),\qquad
 B^\circ(q,p)=\sqrt{m(q)}m(p)^{1/4}B(q,p).
$$
With strict time order throughout, put
$$
 \begin{aligned}
 H(x)&=\int [A^\circ(z,x)+R^\circ(x,z)H(z)]\,dM^\circ(z),\\
 Z(q)&=\int B^\circ(q,p)H(p)\,dM^\circ(p),\qquad
 F=\int Z(q)\,dM^\circ(q).
 \end{aligned}
$$
Expansion gives precisely $e^{-aD}G$ plus the damped three-mark term. All integrands use the same process. The construction by ordered iteration in [GAUSSIAN §1](GAUSSIAN.md#1-statement) applies since the deterministic factors and the integrator's total variation are bounded by fixed multiples of the corresponding kernel bounds and $\epsilon N_m+dx$, respectively.

Here are the changes needed in [the fourth moment and bracket proof](GAUSSIAN.md#3-a-fourth-moment-estimate-for-compensated-integrals).

* For $Y=\int f\,dM^\circ$ with predictable $f$, the bracket is $Q=\epsilon\int f^2\,dx$. The square identity becomes
  $$
   Y^2-Q=2\int Y_{<p} f(p)\,dM^\circ(p)
           +\epsilon\int m(p)^{-1/2} f(p)^2\,dM^\circ(p).
  $$
  The second term has second moment $\epsilon^3\int m^{-1}\mathbb E f^4\,dp$. Since $m^{-1}$ is bounded, the fourth moment bound (5) and the weighted square estimate (6) of GAUSSIAN follow with fixed changes of constants. The nested integrals there use only the isometry, (5) and a common envelope, supplied here by a constant multiple of the same $E$.
* The positive operator $K$ now has kernel $\epsilon R^\circ(x,z)^2$. By (2) its row and column integrals are at most $1-c/X$, and its pointwise supremum is $O(L^{-2})$ by boundedness of the nominal regular propagator. Thus $S=(I-K)^{-1}$ and $S^*$ have supremum norm $O(X)$ as operators on bounded functions. Every row $w$ of $SK=\sum_{j\ge1}K^j$ has $\|w\|_1=O(X)$ and $\|w\|_\infty=O(X L^{-2})$, by bounding one factor in each power pointwise and integrating the preceding factors. Hence $\|w\|_2^2\le L^{-2+o(1)}$. This supplies the row estimates in GAUSSIAN §5 without assuming translation invariance.
* With these bounds, the second moments are $L^{o(1)}$ or smaller by the isometry and the row sum. For $P_4=1+\sup_x\mathbb E H(x)^4$ the same weighted square estimate on the rows of $SK$ gives $P_4\le L^{o(1)}+L^{-2+o(1)}P_4$ as in §5. It follows that $P_4+\sup_q\mathbb E Z(q)^4\le L^{o(1)}$. In §6 the weights become $w(p)=\epsilon\int B^\circ(q,p)^2\,dq$, $w'=S^*w$ and $w''(p)=2\epsilon\int w'(x)A^\circ(p,x)R^\circ(x,p)\,dx$. All are bounded by $L^{o(1)}$ by the envelope and the column sum. Thus the centred square identity and (7) there give $\operatorname{Var}(\epsilon\int Z^2)\le L^{2+o(1)}$.

For $v=\mathbb E F^2\ge L^{2-o(1)}$ the last bracket divided by $v$ therefore tends to one in mean square. The expected sum of the fourth powers of the normalised jumps is
$$
 \frac{\epsilon^3}{v^2}\int_{\mathcal D}m(q)^{-1}\mathbb E Z(q)^4\,dq
 \le L^{-6+o(1)}.
$$
The stopped characteristic function argument of [GAUSSIAN §6](GAUSSIAN.md#6-the-last-bracket-and-the-normal-limit) now yields the claim after removing the negligible order and undoing the constant damping factor.

## Transfer to the changed inverse

For a centred retained integral $F_s$ on this same sample it suffices to show that $\mathbb E F_s^2$, $\mathbb E(F_s G)$ and $\mathbb E G^2$ are all asymptotic to the same $v_L\ge L^{2-o(1)}$ at the original damping. Then $\|F_s-G\|_2=o(\sqrt{v_L})$ by expanding the square. This transfers the normal limit without a pointwise estimate on the changed inverse. The mixed moment and the cost of discarding the other count patterns require separate deterministic estimates.
