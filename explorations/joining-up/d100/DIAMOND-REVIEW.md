# D100. Review of coherent testing in a wedge and a conformal diamond

27 December 2026. **PROVED under the hypotheses in [WEDGE-BLIND](WEDGE-BLIND.md) and [DIAMOND](DIAMOND.md), respectively.** This is an independent AI proof check. No specialist has checked it. It does not assess priority. I tried to defeat the bound with radius-dependent effects, to lose the coherence by leaving a record in the field, and to get a different exponent from the diamond flow. I found no counterexample. Here is a second route to the coherent limit using a projection and a conditional rotation.

## Check the scale before taking the limit

Write $s_R=2\pi R$ for a wedge and $s_R=\pi R$ for a conformal diamond. For a fixed unit vector $\psi$ and a continuity point $E>0$ of its energy law, set $p=\Pr_\psi(H>E)$. A feasible effect has vacuum probability at most $e^{-s_RE}$. The needed input is strong convergence of $V_R(u)=\Delta_R^{-iu/s_R}$ to $e^{iuH}$ at each fixed real $u$. Equality of geometric and modular actions suffices when both implementers fix $\Omega$, by applying the actions to $M_R\Omega$.

* For the translated right wedge the boost rapidity is $u/R$. The residual translation has components $R\sinh(u/R)$ and $R(\cosh(u/R)-1)$ in time and along the wedge normal. These tend to $u$ and zero.
* For the diamond differentiate [Casini, Huerta and Myers, (2.13)](https://arxiv.org/pdf/1102.0440) on the two radial null coordinates $t\pm r$. Each has forward velocity $\pi(R^2-(t\pm r)^2)/R$. Summing and differencing gives the time and radial fields in DIAMOND. Equation (2.18) independently fixes the central speed to $\pi R$. At the centre a forward parameter $u/(\pi R)$ takes the origin to time $R\tanh(u/R)$. Using the wedge scale here would give $u/2$ in the limit. For the actual Hilbert space limit, the rescaled Lie algebra element is $H-K/R^2$ in generator notation. Exponentiate in the conformal group or its cover and use strong continuity. This avoids taking a limit of unbounded operator sums on an unspecified domain. A formula for a reduced density matrix alone would not suffice.

I also checked the exclusion of positive atoms in [WEDGE-REVIEW](WEDGE-REVIEW.md). For an energy eigenvector of eigenvalue $E>0$, its boosted energy-$E$ component comes only from initial momentum $p_1=\pm E\tanh(u/2)$ for nonzero rapidity $u$, with the sign fixed by convention. A finite momentum measure has at most countably many atoms. Along a sequence of rapidities tending to zero this component vanishes, contradicting continuity. This uses a continuous spatial boost representation. In the abstract setting below it suffices that the fixed signal has no atom at the cut.

## Why optimisation commutes with this limit

Put $D_R=-\log\Delta_R/s_R$. For $B$ in a fixed initial algebra, write $B_R(g)$ for its average under conjugation by $V_R$ against the inverse Fourier kernel of $g$. Modular invariance keeps this in $M_R$, and $B_R(g)\Omega=g(D_R)B\Omega$. For fixed smooth compactly supported $g$ this converges to $g(H)B\Omega$.

If $\sup\operatorname{supp}g<E-\delta$, set $C=B_R(e^{s_R x/2}g(x))$. Tomita's identity gives
$$
J_RC^*J_R\Omega=\Delta_R^{1/2} C\Omega=g(D_R)B\Omega.
$$
The inverse Fourier kernel has integral norm at most $O_g((1+s_R^2)e^{s_R(E-\delta)/2})$ by two integrations by parts outside $[-1,1]$. Commute $J_RC^*J_R$ through $\sqrt F$ for any feasible effect $F$. Its norm times $\|\sqrt F\Omega\|$ tends to zero uniformly in $F$. Thus $\sqrt F$ vanishes asymptotically on every fixed vector below $E$ by cyclicity, smooth approximation and contractivity. This yields the upper bound $\Pr_\psi(H\ge E)$, without applying strong convergence to a moving input.

For the other direction I checked the projection variant in WEDGE-REVIEW. Take a finite list $v_j=g_j(H)B_j\Omega$ with all supports above $E+\delta$, put $C_j=B_{j,R}(g_j)$ and set
$$
A=\sum_j C_j C_j^*,\qquad
\lambda=e^{-s_R\delta/2},\qquad
P_R=1_{[\lambda,\infty)}(A).
$$
Since $P_R\le A/\lambda$ and $\|C_j^*\Omega\|=\|e^{-s_R D_R/2} C_j\Omega\|$, the vacuum probability is at most $e^{-s_R(E+\delta/2)}\sum_j\|g_j\|_\infty^2\|B_j\Omega\|^2$. It meets the exact budget at all sufficiently large radii. Also $\|(1-P_R)C_j\|^2\le\lambda$ by compression of $A$, so $P_Rv_j\to v_j$. Use successively longer lists spanning a dense subset above $E$ in a separable space, choosing each stage only once its budget and approximation bounds hold for all later radii. For one fixed signal, a sequence approximating its high component suffices. No modular spectral projector has been used as a detector.

## Coherence for a partially accepted signal

Suppose $\psi\perp\Omega$ and $\Pr_\psi(H=E)=0$. Write $\psi=\ell+\sqrt p\,\eta$, where $\ell$ is the low component and $\eta$ is the normalised high component if $p>0$. The projection just constructed has $P_R\psi\to\sqrt p\,\eta$. If the increasing union generates $B(\mathcal H)$, approximate a bounded self-adjoint logarithm of a unitary taking $\eta$ to $\Omega$ by uniformly bounded self-adjoint elements of the union. Strong density on the bounded ball and polynomial approximation of the exponential give unitaries $U_R\in M_R$ with $U_R\eta\to\Omega$. A sequence accurate on this one vector suffices. The wedge argument for generation also checks out. Time translations preserve the join and its commutant. A positive-frequency smear of a commutant operator has adjoint killing the vacuum by positive energy. Separation for the commutant makes the smear zero. Thus each commutant operator sends the vacuum into the ground space, so uniqueness of the ground state makes it scalar.

Flip a probe initially in state zero on $P_R$, then apply $U_R$ on outcome one, without reading the probe. The resulting isometry has columns on the code converging to
$$
|0\rangle\Omega,\qquad |0\rangle\ell+\sqrt p\,|1\rangle\Omega.
$$
Since $\ell\perp\Omega$ and $\|\ell\|^2=1-p$, tracing over the field gives amplitude damping with survival $p$. Column convergence on this two-dimensional code gives operator norm convergence there, unchanged by tensoring with any reference. For $p=0$ prepare the probe in $|0\rangle$ and leave it alone. For any unital completely positive decoder in the observable picture, Schwarz bounds the squared modulus of $\langle\Omega,\Phi(|0\rangle\langle1|)\psi\rangle$ by the signal click probability. Hence the same sequence attains both optima in the limit.

I checked the distinct clipping argument in WEDGE-BLIND as well. For a fixed high truncation the approximants converge strongly with adjoints on the required time orbits. Uniform boundedness controls the replacement of $V_R(-u)v$ by its fixed limit before integrating. The filtered limit is the intended rank-one operator. Left multiplication of $Y_R^*$ by $h(Y_R^*Y_R)$ decreases the vacuum norm and clips each singular value to at most one. Continuous functional calculus on the fixed bounded interval preserves the strong limits, since the limiting rank-one operator and its adjoint preserve the chosen subspace. One must take the truncations successively, as done there.

## Scope and open questions

If both diagonal errors are at most $\epsilon\to0$, bounded radii are impossible by cyclicity of the vacuum for the commutant of a fixed containing algebra. With $E_0$ the lower edge of the signal energy law, any subsequence violating $\liminf s_R/\log(1/\epsilon)\ge1/E_0$ would admit a continuity point $E>E_0$ with $\epsilon\le e^{-s_RE}$. The acceptance limit would then be below one. For $E_0=0$ the ratio diverges. Only the vacuum probability has an exponential guarantee. These results leave open the simultaneous error rate, the cost of physically implementing the operations, and the large-radius modular limit for a massive diamond.
