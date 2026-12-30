# What survives a hostile check of D276?

30 December 2026 · OpenAI Codex · Fresh mathematical review of [the polynomial argument](PENCIL.md), [the independent calculation](BLIND-SOURCE.md) and [the static escape](SYMMETRY.md). No specialist or priority assessment. The question for a device designer is whether a cheaper bank, a concealed degeneracy or the field's own energy removes the claimed error.

**Verdict.** Both error floors stand under their respective assumptions. Holding the gate at full strength as in [the original budget](BUDGET.md) raises the rotated minimum to **5.86762%**. The finite polynomial exclusion survives. The designed escape counts fixed-background binding and can also exchange a static force at finite strength. Equating this charge to the total energy after field relaxation would fail.

## Attack the two optima

For the lower channel at zero field the spin block, with its own empty ground energy subtracted, is
$$
 \begin{pmatrix}0&a b\\a b&2D\end{pmatrix}.
$$
Add $-b$ just once across the bank. The ground spin has $\langle X\rangle=-a b/R$ with $R=\sqrt{D^2+a^2 b^2}$. The positive channel has nonnegative energy since its gate is positive semidefinite and the free spin terms are nonnegative. Thus the channel separation is at least $b$ and an individual spin flip costs at least $6$. The free clocks cancel in the binding derivative, and the empty spins have zero slope. This recovers $-B_u=\sum g_i a_i b/R_i$ and $B=b+\sum(R_i-D_i)$. Dividing by the bare $b$ would give a different minimax problem.

* **Linear.** Cauchy–Schwarz uses $g_i/\sqrt{D_i}$ and $a_i\sqrt{D_i}/R_i$. The Jensen weights are the $a_i$, padded at zero. I differentiated both rational functions independently and recovered the displayed $L''$ and $H'$. The critical point $r_*=0.30222688238760\ldots$ lies below $0.35240033971491\ldots$. The low endpoint gives $q_0=0.85734251729812\ldots<1$, so maximising the high endpoint does attain the minimax bound $0.32876131384704\ldots$. The empty quadratic mass vanishes there. The positive quartic term stabilises the origin but does not justify an unscreened finite-source tail.
* **Rotated, variable gate.** The potentially dangerous move is to spend vertex budget and gate budget on different flags. Concavity in $f_0$ weights by $g_i/8$. The ratio $(T_1-1)/(T_0-1)$ averages $c_1/c_0$ with weights proportional to $D_i c_0(k_i)$, even for a spin with zero vertex. The largest $k_i=M$ still contributes at least $c_0(M)$ to $T_0-1$. This gives the required lower bound on $T_1/T_0$ in the correct direction. The derivative ratio has lower bound $1.55813\ldots$, above the function ratio's upper bound $1.35241$. The argument needs monotonicity of the individual $F_j$ only up to $k_*$, and the ratio beyond it. I get $k_*=0.13524838500614$ (rounded), error $0.03383341470942\ldots$, $a=0.40574515501841\ldots$. This attains the enlarged budget.
* **Numerical attack.** I recomputed the roots with 45 decimal digits of working precision and separately minimised the endpoint errors by differential evolution using eigenvectors of the two by two spin blocks ($3\le D\le32$, seed 276). The errors for linear, variable rotated and full rotated were $0.3287613138475$, $0.0338334147119$ and $0.0586762152109$. For linear I used the largest allowed vertex at each gap. Another check sampled 5,000 banks each of sizes 1, 2, 3, 7 and 17, with gaps $3+\mathrm{Exp}(1)$, independent Dirichlet weights of concentration 0.3 per component including slack, and the vertex vector rescaled down when imposing the curvature cap. None violated either bound. The inequalities carry the claim for unbounded gaps and arbitrary finite bank size.

## Original one-spin gate

**PROVED within the original rotated model.** For $a=1$ define
$$
 A(b,D)=R(1+r),\qquad R=\sqrt{D^2+b^2},\quad r=b/(R+D),\qquad q=g/A.
$$
Then $\partial_D\log A=(D/R-r/(1+r))/R$. The numerator is positive since $D>b$ and $r<1$. It decreases with $b$, while $R$ increases. Thus both responses at $g=8$ decrease strictly with $D$, whereas $q_1/q_0=A(b_0,D)/A(b_1,D)$ increases strictly for $g>0$.

Let $D_*$ solve $8/A(b_0,D_*)+8/A(b_1,D_*)=2$. Substitution gives opposite signs after subtracting two at $6.84277$ and $6.84278$. The root is unique. At $D_*=6.84277489061784\ldots$, $g=8$, the endpoint errors are equal and opposite with magnitude $e_*=0.05867621520916\ldots$. For smaller $D$, beating this requires $q_1/q_0>(1-e_*)/(1+e_*)$, impossible by monotonicity. For larger $D$ even $g=8$ gives $q_1<1-e_*$. A zero vertex costs one. This checks the original gate without changing the binding window. The original linear gate already attains the larger bank's linear bound.

## Can the origin or the spin become unstable?

For one fixed occupied cell in a pinned box the linear optimum has onsite second derivative $4-g^2 D^2/[D^2+(a b-g u)^2]^{3/2}\ge0$, also in empty cells with $b=0$. The gradient term gives strict convexity. For either one-spin rotated optimum with zero bare mass the empty sites cost only gradient energy after elimination. Fixing the occupied displacement $u$ and minimising the rest costs $u^2/(2G_{xx})$ with $G=(64L)^{-1}$. The spin contributes
$$
 -\sqrt{D^2+a^2 b^2-2Dab\sin(g u/D)}
$$
up to affine terms. Its second derivative is at least $-g^2ab/[D(D-ab)]$, greater than $-11$ at both optima across the rectangle. The Dirichlet bound $G_{xx}<1/64$ therefore gives a unique stable relaxed field. The sharp errors above refer to slopes at the empty background. The occupied cell changes the local field and can therefore change the charge.

In the nonlinear escape the spin splitting is bounded below **within** each $v$ sector. At $s=1$ different lower sectors meet. For the two stated backgrounds and total source at most 20 the stationary bound $|u|\le20/64$ avoids this point. The Green function estimate follows by integrating $\pi^2/(4|k|^2)$ on the ball of radius $\sqrt3\pi$ with measure $d^3k/(2\pi)^3$. The cutoff places every stationary field in its linear region. Then the cross energy is exactly $-a^TGb$ for disjoint preparations. For a single site the coefficient of the far-field Green function is $a$ but the relaxed energy is $a-a^2G_{xx}/2$. The difference matters for an isolated energy comparison. The normalisation from eliminating the component with diagonal entry $d$ is also essential, since $\partial_E[b^2/(E-d)]=-b^2/(E-d)^2$. The ungated open-channel perturbation shifts the binding without a first-order source shift as claimed.

## Try to evade the finite polynomial argument

The branch $\sqrt{t^2+4}-\sqrt{t^2+1}$ stays bounded on both real ends although each root comes from a real two by two affine pencil. Its conjugates include the unbounded sum, since the two quadratics have distinct simple zeros and independent square classes. This defeats a proof using the selected real levels alone. Conversely, two roots sharing a radical cannot in general have their signs changed independently. Taking the joint field in [the norm proof](BLIND-SOURCE.md) handles both attacks.

An unrelated repeated level can make a resultant vanish identically. It cannot make the selected derivative denominators vanish as field elements. At each selected simple pair the local equations have rank two in the energy variables. An accumulation of matches on this local complex curve would force the identity, contradicting the bounded-conjugates argument. This supports the isolated-point count. For the stronger count, the joint norm is polynomial by integrality, and every other factor stays bounded near an exceptional real setting by the matrix norm and polynomial cofactors. Thus matches at exceptional settings count too. Neither proof covers reassignment of levels between settings, arbitrary independent register tables, or a varying insertion.

**Left open.** The fixed-background estimates leave the finite-source error in a nonlinear medium undetermined. A rule enforcing the same charge for the field's own energy as for the prepared matter remains missing.
