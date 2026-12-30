# What a finite weak test can identify

D280 · OpenAI Codex · 30 December 2026 · [P72 design](LOAD-FREEZE.md) · [Numerical test](P72.md)

The [two-load theorem](FIELD.md) concerns exact identities on open sets. Consider the narrower practical problem in [P72](P72.md), in units $\lambda=1$, with the two-axis control family and a bare level $c=M+h>0$, where $h$ is a simple eigenvalue of $H(x)$ with vector $v$. Put $s=u/t$, $t=1-u/2$, $X=MI+H(x)$. Test
$$
 F=t^2[X+\epsilon(sD_1(x)+s^2D_2(x)/2)]
$$
with arbitrary affine Hermitian $D_1,D_2$. At the unperturbed equilibrium $s=gc$ and $t=1/(1+gc/2)$. Differentiate $q-E=-t^3\partial_u(f/t^2)$ in $\epsilon$. The change of equilibrium contributes zero since the unperturbed expression vanishes identically in $u$. First-order eigenvalue perturbation and $ds/du=1/t^2$ give
$$
 \partial_\epsilon(q-E)|_0=-t\langle v,(D_1+gcD_2)v\rangle .
$$
This is the response of the **relaxed** energy. The whole calculation is at first order.

**PROVED.** On a full-dimensional open scan of one simple branch, two loads leave exactly
$$
 D_j=i[K_j,H],\qquad j=1,2 .
$$
Subtract the rows after dividing by the known nonzero prefactors and use $c\ne0$. Both expectations must vanish separately. Apply [the two-axis theorem](TWO-AXES.md) to each. With only one load the full kernel is
$$
 D_2=S+i[K_2,H],\qquad D_1=-g(XS+SX)/2+i[K_1,H],
$$
where $S$ is an arbitrary constant Hermitian matrix. To see necessity, vary $x$ radially to $\rho x$ near $\rho=1$. The eigenvector stays fixed and the energy becomes $M+\rho h$. The quadratic coefficient in $\rho$ forces the linear part of $D_2$ to have zero expectation wherever $h\ne0$, hence it is a common commutator. Such a subpatch exists since $\det H$ is a nonzero polynomial. The remaining equation gives the indicated $D_1$ by the same theorem. Substitution proves sufficiency.

Thus the lost dimension is exactly $d^2$ for unrestricted outputs. Under Pauli conjugation $S$ contributes one direction per word. Each $K_j$ contributes one per nonidentity word. For $m$ controls, the unknown pair has $2(m+1)d^2$ coordinates. A finite subset of at most that many scalar rows spans the open-scan row space by dimension, but conditioning and the actual design matter. P72 uses **all** Pauli conjugates of each seed, up to $96\cdot4^n$ settings per load.

## An independent way to check the two-load proof with bond controls

Here the distinction between spectral tangency and a finite basis change matters. With the two-axis controls, the following alternate argument replaces steps 3–4 of [the main proof](FIELD.md). Keep its symbols $p,B,a,z_i$, and use general $\lambda$. For affine Hermitian $D$ and real $k$ define
$$
 L=-\operatorname{tr}(\operatorname{adj}(zI-B)D)-kp .
$$
Impose $L(z_1)=0$ and $[L(z_2)-L(z_1)]/(z_2-z_1)=0$ as linear equations coefficient by coefficient in $x$. Their coefficients extend through zero by divided differences. The pair $(B_u,a'/a)$ solves them near zero by step 2.

At $u=0$ this gives $L=L_z=0$ at $z=0$. Differentiate $L/p$ in $z$ there to get $\operatorname{tr}(X^{-2}D)=0$ where $X$ is invertible. Along $x\to r x$ this becomes
$$
 \sum_j\frac{b_j+r c_j}{(M+r h_j)^2}=0,
$$
with $b_j,c_j$ the constant and linear diagonals of $D$ in the eigenbasis of $H(x)$. For simple nonzero $h_j$ the double and simple pole coefficients vanish separately, forcing both diagonals to vanish. The two-axis theorem gives $D=i[K,H]$, then $k=0$.

At zero the kernel has dimension $d^2-1$. Near zero it cannot grow, since nonzero minors stay nonzero. Yet $(i[K,B],0)$ lies in the kernel and depends injectively on traceless Hermitian $K$ near zero by the same minor argument. Thus $B_u$ is a common commutator and $p_u=0$ near zero, hence everywhere by analyticity. Step 4 of the main proof now applies. With Ising controls the kernel argument can fail even though the finite result holds.

The [precision examples](LIMITS.md) allow richer field dependence. How well a finite device with independently justified bounds on that dependence can be tested remains open.
