# Fixed positive charge by an off-round evaluation

Use [the same Gaussian projection](GIANT.md), the fixed-point formula (B.1)–(B.3) of [Chester et al.](https://arxiv.org/pdf/1912.13365), and the universal-character insertion (2.30)–(2.31) of [Fucito, Morales and Poghossian](https://arxiv.org/pdf/1507.05426). At fixed rank and charge let $e=1+\delta$, $f=1-\delta$ be the two equivariant parameters, and $u=m^2$. The round mass derivative can be evaluated as
$$
 2\partial_u Z(0,0)=\lim_{\delta\to0}2\partial_u Z(-\delta^2,\delta)
$$
for the **summed**, polynomially inserted fixed-charge contribution. Only the Nekrasov fixed-point expression is continued. No physical squashed-sphere definition of the giant is needed.

For regularity, one can control even coincident real eigenvalues. Take the smooth framed ADHM space $M=M(N,k)$ and its projective map to the affine quotient $M_0$. See [Nakajima and Yoshioka](https://arxiv.org/pdf/math/0306198) Corollary 2.2, (2.3)–(2.5), Lemma 2.8, Proposition 2.9 and Theorem 2.11. With framing weights $i x_j$, plane weights $e,f$ and their row index our column index, the tangent weights occur in pairs $E,2-E$ in the notation of (B.1). Twisting the tangent Euler class by $-1-im$ gives the numerator, since $(E-1-im)(1-E-im)=-((E-1)^2+m^2)$. The chiral character is the equivariant virtual bundle
$$
 W^*-(1-t_1)(1-t_2)V^* ,
$$
with $W,V$ the framing and tautological bundles and $t_1,t_2$ the plane characters. Indeed the proof of Theorem 2.11, after (2.13), gives $V^*$ the box weights $-i x_j+(a-1)e+(b-1)f$ in column $a$, row $b$. Thus each power sum is a scalar multiple of one graded part of the Chern character. Products and the finite polynomial defining the normal-ordered giant give honest equivariant classes. Write $L$ for this insertion times the twisted Euler class.

Embed $M_0$ equivariantly into a finite-dimensional representation $D_0$ using finitely many homogeneous torus eigenfunctions generating its coordinate ring, omitting constants. Each coordinate of the embedding has strictly positive weight under simultaneous dilation of the two planes. Indeed $(B_1,B_2,I,J)\mapsto(tB_1,tB_2,I,t^2J)$ on the affine quotient is equivalent by central gauge transformation to scaling all four entries by $t$. Hence every weight of $D_0$ has the form $n_1 e+n_2 f+i\sum b_j x_j$ with $n_1+n_2>0$. The composite $\pi:M\to D_0$ is proper and maps all fixed points to zero. Apply [Edidin and Graham](https://arxiv.org/pdf/alg-geom/9508001) Theorem 2 on $M$, push forward to $D_0$, and restrict to zero. The self-intersection formula gives
$$
 \sum_{Y}\frac{L|_Y}{e_T(T_Y M)}
 =\frac{(\pi_* L)|_0}{e_T(D_0)}.
$$
The numerator on the right is polynomial in the equivariant parameters. This uses only proper pushforward to $D_0$, so compactness of $M$ is unnecessary. At fixed rank and charge the finitely many denominator weights have real parts bounded away from zero on a complex neighbourhood of $\delta=0$, uniformly in real Coulomb parameters. The sum is polynomial in $u$, holomorphic there and of at most polynomial growth in the real eigenvalues. This proves the claimed evaluation, also after Gaussian integration and with products of traces. Individual diagrams can be singular.

Take generic $e/f$. At $u=-\delta^2$ every removable corner has a self zero, since its weight has $E=f$ in $W(E)=((E-1)^2+u)/(E(E-2))$. One derivative can survive only for a **single nonempty colour with a single rectangle**, of width $p$ and height $q$, $pq=k$. This avoids an assumption about cancellations among partial transpositions after confluence. For self arm and leg indices $0\le h<p$, $0\le v<q$, write $X_{hv}=vf-he$. At this mass the box factor is
$$
 \frac{X_{hv}X_{h+1,v+1}}{X_{h+1,v}X_{h,v+1}} .
$$
Replace the corner numerator $X_{00}X_{11}$ by one for $\partial_u$, then telescope. The result including the factor two is $2(B-A)/(AB(e-f))$ with $A=pe,B=qf$. For a different empty colour, writing $s=(x_\ell-x_j)/i$, the factors telescope to $(s+A)(s+B)/(s(s+A+B))$. The same telescoping in the chiral character yields the polynomial part of $P(z)R(w-z)$. The latter is essential because the singular conjugate pair will differentiate the source. Thus, with $J_N$ defined in the main calculation,
$$
 C_{k,N}(y)=\lim_{\delta\to0}
 \sum_{pq=k}\frac{2(qf-pe)}{pqef(e-f)}\,J_N(pe,qf;y).
$$
This is an ordered sum. Its apparent pole cancels by symmetry. Only round values and first derivatives occur, with fixed $k$. Equivalently each $p<q$ contributes
$$
 -\frac{2(p+q)}{pq}J_N(p,q;y)+
 \frac{2(q-p)}{pq}(p\partial_A-q\partial_B)J_N(p,q;y),
$$
and a square contributes $-2J_N(p,p;y)/p$. This reproduces [GIANT](GIANT.md) (1) including the derivative coefficient. Local uniform convergence $J_N\to1$ at every positive pair gives
$$
 \lim_{N\to\infty}C_{k,N}(y)=-2\sum_{p\mid k}p^{-1}.
$$
There is no interchange with an infinite sum over charges. The same proof holds for the integrated traceless observable by the free-trace argument. This inference concerns neither a sum over charges nor a flat-space limit.

Run [check_allk.py](check_allk.py) to compare the two limiting paths and the rectangle sum against all coloured partitions at 90 decimal digits. The check uses elementary symmetric coefficients from the power sums, before integration. It does not infer the general result from a finite set of samples.

The argument concerns a mass derivative of the polynomially inserted instanton **sum** on the sphere, with the standard equivariant definition. It does not interchange a mass limit and an unregulated integral on the real flat D3 instanton space. The weights in this section cannot be substituted for the physical open-string measure.
