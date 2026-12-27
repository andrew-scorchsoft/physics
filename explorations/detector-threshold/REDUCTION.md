# Reducing the sampled inverse to a stochastic integral

## Scales and the tilted experiment

Use the [fixed smooth pulse](../finite-detectors/FIXED.md) and the [six-layer sampled reading](../smearing-limit/PROOF.md) with the exact coefficients in [the mean calculation](../smearing-limit/MEAN.md). Lengths are in units of the window width. In this proof $R\ge4$ is the lab separation, $D=2\sqrt R$ and

$$
 T=1/h,\quad L=(h/\ell)^2,\quad \epsilon=L^{-2},\quad X=T/L,\qquad
 0<c\le X/\log T\le C<\infty .
$$

Send $T$ to infinity. Put $\Lambda=\log L$, $w=\log X$ and $b=\exp[-2(w-\log w)^2]$. Write $\lesssim_*$ for an upper bound allowing a factor $C_1 X^{C_2}$, with fixed constants uniform in this band. In particular $\Lambda\asymp X$, $b=L^{-o(1)}$ and $b$ is smaller than every fixed negative power of $X$.

Boost along the first spatial axis with speed $(R-1)/(R+1)$, translate and dilate to smearing units. The earliest source face intersection and latest receiver face intersection in this frame have lab coordinates $(-1/2,1/2)$ and $(R+1/2,R-1/2)$ in the longitudinal plane. For equal transverse positions their separation in the boosted frame is $(D,0,0,0)$ before dilation. No other pair has greater proper time since the time span is already maximal. Put the experiment in $0\le t\le DT$. The two supports are still time ordered (their closest boosted times can touch). All relevant points fit inside a rectangular box of diameter $O(T)$ and volume $O(T^4)$. Enlarge it to include the whole causal hull of the supports. The Poisson intensity is $1/\epsilon$ in these coordinates.

Use $r$ for the ordinary mean kernel and $\mathcal R(y)=e^{-\lambda_L y^0/L}r(y)$ for the damped kernel. As in [COUNTS §6](../typical-smearing/COUNTS.md) choose

$$
 \epsilon\|\mathcal R\|_2^2=1-\Lambda^{-2}=\beta^2,\qquad
 \lambda_*=\left(\pi\int_0^\infty s|r(s)|^2\,ds\right)^{1/2}.
$$

Then $\lambda_L=\lambda_*+O(\Lambda^{-2})$. Indeed, in the radial integral there replace $\sqrt{t^2-s^2}\mathbf1_{s<t}$ by $t$. The error is at most $s$, so after integrating it costs $O(L^{-1})$ uniformly on a compact positive interval containing the limiting root. The resulting function $\lambda_*^2/\lambda^2$ has nonzero derivative there.

Write $J_T,W_T$ for the transformed profiles. Use $P=I+\mathcal R*$ and set

$$
 h_J=L^{-2}P[e^{-\lambda_L t/L}J_T],\qquad
 h_W=L^{-2}P^*[e^{-\lambda_L(DT-t)/L}W_T].
$$

Both are bounded by $\lesssim_* b$, have $L^2$ norms $\lesssim_* b L^2$ and Fourier $L^1$ norms $\lesssim_* b$. To see the small factor consider an inward face distance $d$ in window units. At each end there are two longitudinal faces with positive tilt costs $c_0 X d$ (the boost speed is strictly positive). For either face,

$$
 \sup_{0<d<1} \exp[-\log^2(d(1-d))-c_0 X d]
 \le \exp[-(w-\log w)^2+O(w)] .
$$

Substitute $d=z w/X$ and use the upper bound on $2(w-\log w)\log z-c_0 w z$. The same estimate holds for any fixed number of derivatives in window units. Powers of $X$ cost $O(w)$ in the logarithm, and inverse powers of distance can be absorbed by completing the square in $\log(d(1-d))$ (split at $1/2$). The remaining faces have bounded derivatives. For the tilted inputs this proves the bounds by scaling and the Sobolev inequality for Fourier $L^1$ on fixed compact support. The cone integral gives $\|\mathcal R\|_1=O(L^2)$, so convolution preserves the asserted bounds after division by $L^2$. The same argument controls derivatives of the fields in scaled coordinates, on any fixed compact set, through every fixed order.

## The two endpoint kernels

For a mark $z$ and a later visit $x$ define

$$
 A(z,x)=\mathcal R(x-z)h_J(z)+(B_1 h_J)(x;z).
$$

Here $B_m$ is the **unscaled** operator of [COUNTS §1](../typical-smearing/COUNTS.md). It integrates an edge spanning the marks with kernel $e^{-\lambda_L t/L}k^{(m)}(V)$, then applies $P$, including the identity. Define $B(q,p)$ by the same formula in reversed time, with $h_W$, for a mark $q$ after a visit $p$. Both expressions allow the mark to change an interval count. Keeping only the first summand has no small-error justification at these endpoints.

On the box, $\mathcal R,A,B$ obey the envelope in [the Gaussian estimate](GAUSSIAN.md). In fact for a future displacement of duration $t$ and square $s$ we may take a constant times

$$
 e^{-c_1 t/L}\left[(1+s)^{-1}
      +e^{-c_1s^2}\min(L^2,L/t,1/s)\right]
$$

with a further factor $\lesssim_* b$ for $A,B$. For the changed edge use Fourier inversion of the input and [COUNTS (2)](../typical-smearing/COUNTS.md). The extra cap $L^2$ on the direct integral follows by integrating the absolute Gaussian over the earlier displacement, using $(a+y)^2\ge a^2+y^2$ for future vectors. The visit term uses the decay of $r$.

Write $M=\epsilon\widetilde N$ for the compensated Poisson measure multiplied by $\epsilon$. Define the following integrals in strict time order on the box, all on the original sample.

$$
 \begin{aligned}
 H(x)&=\int [A(z,x)+\mathcal R(x-z)H(z)]\,M(dz),\\
 Z(q)&=\int B(q,p)H(p)\,M(dp),\qquad F=\int Z(q)\,M(dq).
 \end{aligned}
$$

We claim the following approximation in root mean square, with $\kappa$ as in the mean calculation.

$$
 \left\| S-\mathbb ES-\kappa T^{-6}L^4e^{\lambda_L DX} F\right\|_2
 \ \lesssim_* L^{-1}+ L^{-2} b^2 e^{\lambda_L DX}. \tag{1}
$$


## The cost of an interior count change

Let $Y=S/(\kappa T^{-6})$. The [ordered add-one kernels](../smearing-limit/PROOF.md) $F_n=\epsilon^{-n}\mathbb E\Delta_{z_1}\cdots\Delta_{z_n}Y$ give the coupled expansion by [Last and Penrose, Theorem 1.3](https://arxiv.org/abs/0909.3205),

$$
 Y-\mathbb EY=\sum_{n\ge1}\int_{t_1<\cdots<t_n}
 F_n(z_1,\ldots,z_n)\,M(dz_1)\cdots M(dz_n).
$$

The time ordering cancels the factorial. In this expansion a term specifies which marks are visited and which lie in each changed edge. In an ordered multiple integral against $M$ its kernel is the corresponding mean chain with $k^{(m)}$ on an edge containing $m$ marks. Its squared norm includes $\epsilon$ per mark, so in norm estimates attach $L^{-1}$ per mark. Multiplication of all the time weights, including the two pulses, introduces exactly $e^{-\lambda_L DX}$ independent of the path.

Before the terminal operation the possibilities in [COUNTS §5](../typical-smearing/COUNTS.md), including these norm factors, are a visit $\bar V$ propagating by $\mathcal R$, a changed edge $\bar B_m$ starting from the ordinary density, or a visit and a changed edge starting exactly there, $\bar C_m$. The initial ordinary density is $L^2 h_J$ of norm $\lesssim_* bL^4$. There is no fixed initial atom. Work in full space for these operations to preserve the Fourier estimates. Causality orders distinct groups without a cut.

Call a prefix good if it consists of visits, optionally preceded by a single $\bar B_1$. The empty prefix is good. The sum over all prefixes of the bounds on their operator norms is $\lesssim_* 1$. Restricted to the others the sum is $\lesssim_* L^{-1}$. Here and below we bound the sum of individual pattern norms, retaining the signed convolution within each operator. To verify these assertions read a word from the rightmost mark backwards. Remove a final visit at cost $\beta$, a final $\bar B_m$ with $m\ge2$ or $\bar C_m$ with $m\ge1$ at its own cost. If the final operation is $\bar B_1$, remove it together with the preceding operation, unless it is alone, when it costs $O(1)$. By COUNTS the total cost of all removals other than a visit or a lone initial $\bar B_1$ is

$$
 \sum_{j\ge2} C^j\Lambda^2 L^{-\max(j-2,1)}=O(\Lambda^2/L).
$$

In particular $\|\bar B_1\bar V\|+\|\bar B_1^2\|\le C\Lambda^2/L$. The geometric sum converges with denominator at least $(1-\beta)/2$. Marking one exceptional removal costs at most $O(\Lambda^2/L)$ times two such sums. This proves both claims without truncating the number of marks.

## The last operation and reversal

In units $bL^2$ the terminal costs, allowing the same polynomial in $X$ throughout, are

| Last operation | Upper bound including its own marks |
| --- | --- |
| Visit, including its contact with the receiver | $L^{-1}$ |
| One count change from ordinary input | $L^{-1}$ |
| $m\ge2$ marks in one edge from ordinary input | $C^m L^{1-m}$ |
| Visit and $m\ge1$ marks in an edge starting there | $C^m L^{-m}$ |

These are the [terminal estimates](../smearing-limit/PROOF.md) with time limit $DT$. The backward field is now $L^2 h_W$. After division by $b L^2$ and rescaling to window units, multiply it by a smooth cutoff on a fixed larger compact set equal to one wherever needed. The derivative estimates above give the weighted Fourier bound of the [single-mark terminal lemma](../smearing-limit/TERMINAL.md) with polynomial losses in $X$. The extra time exponential on the edge is an allowed bounded factor. The other terminal estimates use only absolute bounds.

Consequently an exceptional prefix, or a terminal operation with bound at most $C^m L^{-2}$, costs in total $\lesssim_* b^2 L^4$ before multiplication by $\kappa T^{-6} e^{\lambda_L DX}$. For $n\ge4$ the outstanding unwanted case is a final ordinary two-mark edge after a good prefix. This prefix ends with a visit. Reverse the chain. It starts with $L^2 h_W$, then a two-mark changed edge, propagated by $\mathcal R$ alone to the previous visit, since in forward order the edge started strictly after that visit. The estimate for $\bar B_2$ with just the propagated part is still $O(\Lambda/L)$ by [COUNTS §4](../typical-smearing/COUNTS.md), which estimates the identity and propagated parts separately. Now sum the remaining operations with the same prefix and terminal bounds in reverse, costing another $\lesssim_* L^{-1}$ besides the field units. More explicitly the remaining marks are visits, with at most one final single changed count. The latter may start at the final visit or strictly after it. This split retains the identity term of the original initial changed edge. Thus this case costs at most the same error.

For every surviving pattern of order $n\ge4$, marks $2,\ldots,n-1$ are visits. Splitting the chain at the first and last of those visits sums all the choices at either end. In particular the last changed count includes both ways of leaving its preceding visit. After removing $L^4$ the ordered kernel is exactly

$$
 A(z_1,z_2)
 \left[\prod_{j=2}^{n-2}\mathcal R(z_{j+1}-z_j)\right]
 B(z_n,z_{n-1}).
$$

These are precisely the orders $n\ge4$ of $F$. Its order three uses one common visit and is also a sum of genuine patterns, by splitting there. For orders one through three bound each original pattern separately by [the fixed-order estimates](../smearing-limit/PROOF.md) with damping length $DT$, so undamping costs a constant. An interior mark costs $O(T/L)$ and the terminal table still saves $L^{-1}$ up to powers of $X$, now without the small factor $b$ at either end. This gives physical root mean square $\lesssim_* L^{-1}$ for those finitely many terms, including the order three of the approximation. Together these estimates prove (1).

## Variance of the retained integral

Set $a=\mathcal R^2$ and $v=\sum_{j\ge1}\epsilon^{j-1}a^{*j}$. Orthogonality of the ordered integrals gives

$$
 \mathbb EF^2=\epsilon^3\int A(z,p)^2 B(q,p)^2\,dz\,dp\,dq
 +\epsilon^4\int A(z,x)^2 v(p-x) B(q,p)^2\,dz\,dx\,dp\,dq. \tag{2}
$$

All intermediate positions between contributing endpoints lie in the causal hull, so the full convolution applies. The squared envelope has integral $O(L^2)$ up to powers of $X$, by the radial estimate in [the Gaussian proof](GAUSSIAN.md). Integrate $z,q$ first, use $\epsilon\|v\|_1\le\Lambda^2$, and bound the remaining volume by $O(T^4)$. Hence $\mathbb EF^2\lesssim_* b^4 L^2$. The [lower estimate](LOWER.md) gives the reverse inequality up to powers of $X$. In particular (1) is small relative to the standard deviation of the approximation. The term without exponential growth is negligible even at the smallest fixed positive $X/\log T$.

