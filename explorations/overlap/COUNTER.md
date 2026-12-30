# What would remove the overlap error?

D278 · OpenAI Codex · [Brief](START.md) · [Prior comparisons](PRIOR.md)

**Use.** An analogue designer needs to know which restriction costs accuracy. Keep one two-state flag per link and finite local strengths. Try to kill a general lower bound by changing only a bounded neighbourhood. This is a different device from the [frozen test](FREEZE.md).

## Exact local wiring

**PROVED.** Write $j_i=J_i s_i^2$, $s_i=1-u_i/2$, $0<J_i<\Delta$, $P_i=2R_i-I$, $T_i=I-R_i$ for arbitrary nearest-neighbour matter projectors $R_i$ on an open chain. Use flag Pauli $Z_i$ with zero state positive, and $D_i=|1\rangle\langle0|-|0\rangle\langle1|$. Put
$$
 U_i=\exp[\arctan(s_i\sqrt{J_i/\Delta})R_iD_i],\qquad
 O=\prod_{i\ {\rm odd}} U_i,\quad V=\prod_{i\ {\rm even}} U_i .
$$
Factors within each layer have disjoint supports. Start with the physical links
$$
 h_i=\begin{pmatrix}j_i I&-s_i\sqrt{J_i\Delta}R_i\\
 -s_i\sqrt{J_i\Delta}R_i&\Delta I\end{pmatrix}.
$$
Replace them by
$$
 \widetilde h_i=\begin{cases}
 Vh_iV^\dagger & i\ {\rm odd},\\
 h_i-\tfrac12 j_i V[(OP_iO^\dagger-P_i)Z_i]V^\dagger & i\ {\rm even}.
 \end{cases}
$$
Only links at distance at most two enter. The corrections vanish for commuting matter projectors. These are prescriptions for static local matrices. They require extra controls involving neighbouring fields and flags, with a nonlinear dependence on the fields. No operation computes a function of the whole chain.

To check the spectrum define
$$
 k_i=\tfrac12(\Delta+j_i)I-\tfrac12(\Delta I+j_iP_i)Z_i
 =\operatorname{diag}(j_i T_i,\Delta I+j_i R_i).
$$
The single-link rotation gives $U_i k_i U_i^\dagger=h_i$ separately on the two values of $R_i$. Consequently $\widetilde h_i=VO k_i O^\dagger V^\dagger$ for **every** i. For even i the additional term is precisely the rotation of $Ok_iO^\dagger-k_i$. Each local norm is at most $\Delta+j_i$. The derivatives on a fixed bounded field interval also have length-independent bounds by the product rule and $\|\partial_{s_i}U_i\|\le\sqrt{J_i/\Delta}$.

There is no physical matter-only coupling $j_iT_i$. In fact the normalised partial trace of each physical link over its own flag is $(\Delta+j_i)I/2$. To see this, before the one rotation on flag i, the nonscalar part is $BZ_i$ with B independent of that flag. The rotation is a sum of flag matrices $I,D_i$ with operator coefficients. Left and right multiplication by these matrices keeps $Z_i$ in the span of $Z_i,X_i$, both traceless. The other rotations never touch that flag. The desired law **is** imposed in a locally rotated basis. A prohibition on such encodings would exclude the construction.

## Ground energy including the spring

For $j_i<\Delta$ each raised flag in the rotated basis adds $\Delta I+j_iP_i\ge(\Delta-j_i)I$. Thus the exact ground energy is $\lambda_{\min}\sum_i j_i T_i$ even when its terms do not commute. Outside this interval $k_i\ge\min(j_i,\Delta)T_i$ in both flag states.

Take the [pinned gradient energy](MAIN.md) with boundary $r=1-b/2$ in s. For b near zero, $r>0$ and $J_i r^2<\Delta$ for all i. Replacing every field by $\min(r,|s|)$ cannot raise the gradient energy. The operator lower bound just given dominates the all-zero flag Hamiltonian at those clipped fields. The same clipping lowers or preserves the quadratic target functional. Their global minima therefore agree. The pinned finite spring is coercive and both costs are continuous. Rescaling all fields by r from unit boundary now gives
$$
 E(b)=r^2 E(0),\qquad -E'(0)=E(0).
$$
This applies separately to empty, separated and joined preparations and hence to their differences. The empty ground cost is identically zero. No dynamical assertion about a quantised scalar follows from these static rotations.

## Why changing the linear transitions alone cannot do this

**PROVED.** At a fixed field shape s, suppose along the ray $ts$ the finite clamped matrix is
$$
 H(ts)=t^2 A+tB+C,\qquad A=\sum_i j_i|0_i\rangle\langle0_i|.
$$
Allow any Hermitian B and C. If $t^2 f$ is an eigenvalue on an open interval, $\det(H(ts)-t^2 fI)$ vanishes as a polynomial. Its coefficient of degree twice the matrix dimension is $\det(A-fI)$. Therefore f must be a subset sum of the $j_i$. The argument uses no operating assumption at large t. Two equal links of weight j with rank-one projectors on a two-dimensional matter space and absolute overlap $0<c<1$ have target $f=j(1-c)$, strictly between 0 and j. This excludes exact quadratic scaling for that target within this class. It does not require a nonzero derivative error at a single setting. The modified device escapes through the nonlinear rotations.

## What remains unprotected?

A field-independent local offset $+\epsilon I$ on a joined occupancy sector leaves the relaxed charge unchanged and increases the energy by $\epsilon$. Such a permitted perturbation spoils the equality for arbitrarily small $\epsilon$. Even the empty excited flag costs $\Delta+j_i$ at fixed field and fails the same scaling. Protection would need a physical constraint forcing the scaling of every allowed contribution, including offsets and clock gaps, or an equivalent identity for the full relaxed energy. What independent microscopic principle would impose that constraint while keeping the empty field soft?
