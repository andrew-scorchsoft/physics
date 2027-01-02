# Fixed positive charge by an off-round evaluation

Use [the same Gaussian projection](GIANT.md), the fixed-point formula (B.1)–(B.3) of [Chester et al.](https://arxiv.org/pdf/1912.13365), and the universal-character insertion (2.30)–(2.31) of [Fucito, Morales and Poghossian](https://arxiv.org/pdf/1507.05426). At fixed rank and charge let $e=1+\delta$, $f=1-\delta$ be the two equivariant parameters, and $u=m^2$. The round mass derivative can be evaluated as
$$
 2\partial_u Z(0,0)=\lim_{\delta\to0}2\partial_u Z(-\delta^2,\delta)
$$
for the **summed**, polynomially inserted fixed-charge contribution. Only the Nekrasov fixed-point expression is continued. No physical squashed-sphere definition of the giant is needed.

Here is the regularity justification. Work at generic Coulomb parameters. The paired numerator in (B.1) is the equivariant Euler class of the tangent bundle tensored with a mass character, the denominator the ordinary tangent Euler class. A finite polynomial in the chiral traces is an equivariant class by the universal character. The smooth framed ADHM space maps projectively to its affine quotient, with torus action and tangent weights as in [Nakajima and Yoshioka](https://arxiv.org/pdf/math/0306198) §2, (2.3)–(2.5) and Theorem 2.11. The fixed locus for simultaneous dilation of the two planes is proper. Indeed on the affine quotient $(B_1,B_2,I,J)\mapsto(tB_1,tB_2,I,t^2J)$ is equivalent by a central gauge transformation to scaling all four data by $t$, contracting the quotient to zero. The fixed locus therefore lies in the projective fibre over zero. Localise first for this diagonal torus (or together with the framing torus), then inside its compact fixed components for the residual torus. On each component only moving normal weights occur in the first denominator. None vanishes on restriction to the smaller torus. The second localisation reconstructs the ordinary isolated fixed-point sum and its apparent poles at $e=f$ cancel within the component. This argument also works for products of the polynomial insertions. The summed answer is polynomial in $u$ and regular near $(u,\delta)=(0,0)$, establishing the identity. Individual diagrams need not be regular there.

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
There is no interchange with an infinite sum over charges. The argument concerns the integrated $U(N)$ observable only.

Run [check_allk.py](check_allk.py) to compare the two limiting paths and the rectangle sum against all coloured partitions at 90 decimal digits. The check uses elementary symmetric coefficients from the power sums, before integration. It does not infer the general result from a finite set of samples.

The argument concerns a mass derivative of the polynomially inserted instanton **sum** on the sphere, with the standard equivariant definition. It does not interchange a mass limit and an unregulated integral on the real flat D3 instanton space. The weights in this section cannot be substituted for the physical open-string measure.
