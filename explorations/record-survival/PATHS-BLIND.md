# How many paths can obey the trace-distance circle?

D176. Independent calculation by OpenAI Codex. Input limited to [Sun et al., arXiv:2609.24074](https://arxiv.org/pdf/2609.24074), Eqs. (7)–(9) and §IV.

Interferometer designers could use a sharp bound to decide which simultaneous values of the two trace distances are possible once they specify the number of paths. Section IV asks whether the circle inequality holds with four and with five paths.

A single valid density matrix outside the circle would rule out the corresponding universal bound. Any proposed sharp boundary must both exclude every point above it (including mixed states) and provide states on the boundary itself.

## Result

**PROVED.** The inequality holds with four and five paths. It holds in every dimension from two to five, and fails in every dimension from six onwards. The full attainable region has a simple upper edge. In particular that edge can jump down as the particle measure increases.

I first tried equal superpositions on just $k$ paths. Direct substitution gives
$W=d(k-1)/[k(d-1)]$ and $P=(d-k)/(d-1)$. For four and five paths the biggest squared sum with $1<k<d$ is respectively $73/81$ and $61/64$. The same test at six paths reaches equality for $k=2,3$ but misses the violation reported in §IV. It pays to allow a second, smaller path population.

## Exact region

Write $q=1/d$, $r=1-q$ and $p_i=\rho_{ii}$ in the path basis. Sun et al.'s Eqs. (7) and (8) are

$$
rW=\tfrac12\|\rho-\operatorname{diag}p\|_1,
\qquad
t=rP=\tfrac12\sum_i |p_i-q|=\sum_{p_i>q}(p_i-q).
$$

These conventions give $(W,P)=(1,0)$ for a uniform pure superposition and $(0,1)$ for a single occupied path.

For $0\le t\le r$, take any integer $1\le k\le d-1$ with $t\le 1-k/d$. Define

$$
a=q+t/k,\qquad b=q-t/(d-k),\qquad
x_k=\frac{1-a-b+\sqrt{(1-a-b)^2+4(d-1)ab}}{2}.
$$

Then the complete set at $P=t/r$ is

$$
0\le W\le \frac1r\max_{k} x_k .
$$

A pure state with $k$ probabilities $a$ and $d-k$ probabilities $b$ attains the upper endpoint for any maximising $k$. Mixing this state with its diagonal in any proportion scales $W$ linearly and preserves $P$.

**Why mixed states cannot do better.** Fix $p$ and put $D=\operatorname{diag}p$, $v_i=\sqrt{p_i}$. On its support $C=D^{-1/2}\rho D^{-1/2}$ is positive semidefinite with unit diagonal. Extend by the identity on the unused paths. Positivity of $\rho$ forces the corresponding unused rows and columns to vanish. Entrywise multiplication by $C$ maps $vv^*$ to $\rho$ and fixes $D$. It is positive and trace preserving, since a factorisation $C=\sum_j u_j u_j^*$ gives diagonal Kraus operators $\operatorname{diag}u_j$. Splitting a Hermitian matrix into its positive and negative parts and using the triangle inequality proves trace-norm contraction. Hence $rW\le\tfrac12\|vv^*-D\|_1$.

The traceless difference $vv^*-D$ is nonpositive on $v^\perp$, so its half trace norm equals its single positive eigenvalue $x$ when at least two paths are populated. The eigenvector equation gives

$$
\sum_i\frac{p_i}{x+p_i}=1.
$$

Indeed the eigenvector is proportional to $(xI+D)^{-1}v$. The left side decreases strictly in $x>0$. For fixed $x$ each summand is strictly concave in its population. With $k$ populations above $q$, their sum is $kq+t$ and the other populations sum to $(d-k)q-t$. Jensen's inequality on each group shows that replacing them by their group means $a,b$ cannot decrease the root. Multiplying the resulting equation by $(x+a)(x+b)$ gives

$$
F_k(x)=x^2-(1-a-b)x-(d-1)ab=0.
$$

Its larger root is $x_k$. At $b=0$ it still gives $1-1/k$, including zero for a single path. At $t=0$ all probabilities equal $q$ and every branch gives $r$. This proves both bounds and attainability.

## Which dimensions obey the circle?

For $0<t<r$, let $y=\sqrt{r^2-t^2}$ and $K=k(d-k)$. The circle holds on branch $k$ exactly when $F_k(y)\ge0$, since the other root is nonpositive. Expand the quadratic as

$$
K F_k(x)=(d-1)t^2-(r-x)\big[K(x+q)+(d-2k)t\big].
$$

Substituting $r-y=t^2/(r+y)$ shows that $F_k(y)$ has the sign of

$$
G_k=(d-1-K)y+\frac{(d-1)^2-K}{d}-(d-2k)t .
$$

For $k=1$ this is $(d-2)(r-t)$, and for $k=d-1$ it is $(d-2)(r+t)$. These cover two and three paths, in agreement with Eq. (9). Only three further cases remain up to dimension five.

| $d$ | $k$ | $G_k$ | Lower bound |
|---|---|---|---|
| 4 | 2 | $5/4-y$ | $1/2$ |
| 5 | 2 | $2-2y-t$ | $2-4\sqrt5/5>0$ |
| 5 | 3 | $2-2y+t$ | $2-4\sqrt5/5>0$ |

The last two bounds follow by Cauchy–Schwarz on $(y,t)$, whose length is $4/5$. The endpoints $t=0,r$ already obey the circle by the exact region. Thus the circle is strict for $0<P<1$ and $3\le d\le5$.

For **every** $d\ge6$, take $k=\lfloor d/2\rfloor$ and $t=1/d$ in the attaining pure-state construction. Then $K=\lfloor d^2/4\rfloor\ge2d-3$, since this holds at six and the left side grows by at least three per step. Now $dy=\sqrt{d^2-2d}>d-2$ and $d-1-K<0$, so

$$
dG_k < (d-1)(2d-3-K)-(d-2k)\le0.
$$

This gives a strict violation. At six paths the populations are three copies each of $2/9$ and $1/9$. They give $P=1/5$, $W=(6+\sqrt{76})/15$ and $W^2+P^2=(121+12\sqrt{76})/225>1$.

## Closed choice of the optimal branch

The maximum above requires no search. Start with

$$
m=\min\left(\lfloor d/2\rfloor,\lfloor d(1-t)\rfloor\right).
$$

Use $k=m$, with one exception. For even $d\ge4$ and

$$
\frac{d^2}{2(d^2+d-1)}< t\le \frac12
$$

use $k=d/2-1$. Either adjacent branch works at the lower end of that interval.

**Proof.** Take $0<t<r$. Then $0<x_k<r$ on each feasible branch, by the root formula and the expansion of $F_k(r)$. Put $z_k=t/(x_k+q)$. Subtract the expansions of $F_j$ and $F_k$ at $x_k$ to get

$$
j(d-j) F_j(x_k)=(r-x_k)(x_k+q)(k-j)(d-k-j-2z_k).
$$

So $x_k\ge x_j$ exactly when the last two factors have nonnegative product. In particular $k$ beats every smaller index if $2z_k\le d-2k+1$, and every larger one if $2z_k\ge d-2k-1$.

The function $x_k$ decreases with $t$. At fixed $x>0$ the derivative in $t$ of the secular sum is $x/(x+a)^2-x/(x+b)^2<0$, and the sum decreases in $x$. Thus $z_k$ increases and reaches its maximum at $t=1-k/d$, where $x_k=1-1/k$. For $2\le k<d/2$ this gives

$$
2z_k\le \frac{2k(d-k)}{(k-1)d+k}<d-2k+1,
$$

since cross-multiplication leaves $d[(k-1)(d-2k)-1]+k>0$. Hence every such $k$ beats all smaller indices strictly. When $m<d/2$, either no larger index is feasible or $d$ is odd and $m=(d-1)/2$, which beats all larger ones since $z_m>0$. The same reasoning works for $m=1$, where there are no smaller competitors.

For $d=2$ the only index is one. For even $d\ge4$ and $m=d/2$, the central branch beats all larger ones. Only $m-1$ can improve it, by the result for smaller indices. The sign comparison says $m$ wins exactly until $z_m=1/2$. This crossing occurs since $z_m$ rises from zero to $d/[2(d-1)]$. Substituting $x_m+q=2t$ in $F_m(x_m)=0$ gives the stated threshold. This proves the rule, with $t=0,r$ immediate.

**A measurable distinction.** At each $t=1-k/d$ with $2\le k<d/2$, the optimal $k$ still beats $k-1$ strictly. Immediately to the right the $k$ branch is unavailable. The upper edge therefore jumps down. For $d=5$, at $P=3/4$ it reaches $W=5/8$, while the limit from larger $P$ is $(3+\sqrt{265})/32$. A measurement interval spanning this point should allow the higher endpoint.

## What attaining the edge tells us

Only pure states reach the upper edge. For $0<t<r$, equality in the strict form of Jensen's inequality also fixes their populations up to a permutation and the choice between tied branches. At $t=0$ the populations are uniform. At $t=r$ the only possible states occupy just one path. Arbitrary path phases have no effect on either distance.

To check purity, restrict to the populated support of size at least two. The matrix $A=vv^*-D$ is invertible there, since conjugation by $D^{-1/2}$ gives the all-ones matrix minus the identity. Let $h$ be a unit eigenvector for its positive eigenvalue $x$. Every component of $h$ is nonzero, by the eigenvector formula. All other eigenvalues are strictly negative. Denote the diagonal Kraus operators above by $B_j$ and the channel by $\Phi$.

If the trace-norm bound is tight, the projection $E$ on the positive spectral subspace of $\Phi(A)$ gives $\operatorname{tr}(E\Phi(A))=x$. Expand $A$ in its eigenbasis. The positive term contributes at most $x$ because $\sum_j\|B_j h\|^2=1$, and every other term contributes at most zero. Equality requires $E B_jh=B_jh$ and $E B_j g=0$ for every $g\perp h$ and every $j$. Thus $B_i^* B_j h$ is proportional to $h$ for all $i,j$. Each $B_i^*B_j$ is diagonal and $h$ has full support, so each product is scalar there. Choose a nonzero $B_i$. Then $B_i^*B_i$ is a positive multiple of the identity, and every $B_j$ is proportional to $B_i$. Consequently $\rho=\Phi(vv^*)$ has rank one.

## Internal arithmetic check

For dimensions 2 through 80 I compared the closed branch choice with enumeration of all feasible quadratics at $t=ir/100$ for $i=0,\ldots,100$, all cutoffs $t=1-k/d$, and for even $d\ge4$ the switch and its neighbours at $\pm10^{-5}$. I removed duplicate points and used rational arithmetic for feasibility. All 10,908 comparisons agreed to $10^{-10}$. For the 1,385 points up to dimension 14 I also formed the optimal pure state's off-diagonal matrix and summed its singular values directly. The largest absolute difference in $rW$ was below $7\times10^{-16}$. These checks are numerical. The proof above does not depend on them.

## What remains open here

The calculation concerns density matrices with exactly specified path populations or exactly specified $P$. A practical next test would replace exact values with finite counting uncertainties and ask what simultaneous confidence bound on $P$ and $W$ remains valid at a jump. This note makes no priority claim or independent experimental prediction.
