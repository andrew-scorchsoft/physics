# Two loads determine the whole static energy law

D280 · 30 December 2026 · OpenAI Codex · [Proof ingredients and attribution](README.md) · [What fails at finite precision](LIMITS.md)

**Question.** A force source can include a hidden spring. Can it pass an exact test on one moving energy level at two different loads while a second clock in the same device fails? Here is a sharp answer for a finite spin device. This goes beyond the [one-level load interval test](../overlap/LOAD.md). We need only two loads, but at each load we need an **open set of internal settings**.

## Model and conclusion

Use $d=2^n$ and linearly independent controls $x$ for a linear Hermitian pencil $H(x)$ on $n$ qubits. Write $X(x)=MI+H(x)$ with fixed $M>0$. All site fields $X_j,Y_j,Z_j$ vary independently. **Any** additional terms, including overlapping bonds, can be included as independent directions. No bond directions are required, but a fixed non-scalar drift outside the controlled span is excluded. The occupied core $F(u,x)$ is Hermitian on the same space, affine in $x$ at each $u$, real analytic in the field $u$ on a connected interval containing zero, with $F(0,x)=X(x)$. Write $t=1-\lambda u/2>0$ there, $\lambda>0$ fixed. No affine dependence on the field is required.

All internal energy, including the controller, belongs in $F$. An independent empty sector has zero energy for every local field after a fixed subtraction. An occupied scalar offset is allowed. Assume a known harmonic exterior of compliance $g>0$ with remote boundary $b$. For a simple core level $f$ take its relaxed energy and boundary charge
$$
 E_g(b,x)= f(u,x)+\frac{(u-b)^2}{2g},\qquad q_g(x)=-\partial_b E_g(0,x).
$$
Here $u$ minimises the displayed sum on the chosen branch. Assume an interior, regular minimum varying smoothly near the measurements. For a ground-state reading require the actual equilibrium. Excited branches would need their own preparation and stability. Compare at fixed controls, load and supports.

**PROVED under these assumptions.** For each of two distinct loads $g_1,g_2$ suppose that on a connected open control patch a simple level obeys $q_g=\lambda E_g(0,x)$ exactly and the equilibrium $u(0,x)$ varies nontrivially across the patch. Even the patches and levels may differ between loads. Then
$$
 F(u,x)=t^2 U(u)X(x)U(u)^\dagger
$$
for one analytic unitary family, $U(0)=I$, **independent of all controls**. If in addition $n\ge3$, the controls include independent $XX,ZZ$ pairs on each edge of a spanning tree, and all inputs and outputs have only site, graph-edge and scalar terms, $U$ can be a product of site rotations. Unrestricted outputs allow entangling rotations.

This theorem involves a nonzero common reference energy $M$ in the occupied pencil. Shifting the physical zero relative to the vacuum in order to satisfy this hypothesis would change the test. We make no assumption of positivity or stability at the unphysical control settings used in polynomial identities.

## 1. What the two measurements imply

Stationarity and the envelope derivative at $b=0$ give $f_u=-u/g$, $q_g=u/g$, $E_g=f+u^2/(2g)$. Consequently
$$
 q_g-\lambda E_g=-t f_u-\lambda f=-t^3\partial_u(f/t^2).
$$
Set $B=F/t^2$ and $p(u,z,x)=\det(zI-B(u,x))$. The measured normalised level is $z_i(u)=u/(g_i\lambda t)$, and its **partial** derivative in $u$ at fixed controls is zero. On the observed surface,
$$
 p(u,z_i(u),x)=p_u(u,z_i(u),x)=0,
$$
where $p_u$ is taken at fixed $z$. Differentiating $p(u,z_i(u),x)$ along $z_i$ instead would give an extra term.

## 2. From an observed surface to polynomial identities

Choose a common direction $v$ in control space with invertible $H(v)$ and nonzero derivative of each equilibrium displacement at some point of its own patch along $v$. This avoids two hyperplanes and the zero set of a nonzero determinant polynomial (a single site Pauli is invertible). Write $x=y+rv$ in complementary coordinates. For each load the map $(r,y)\mapsto(u,y)$ is locally open at the chosen point.

The coefficient $a(u)$ of $r^d$ in $p$ is independent of $z,y$ by affinity, and $a(0)\ne0$. Put
$$
 P_i=p(u,z_i(u),x),\qquad
 R_i=(a p_u-a' p)(u,z_i(u),x).
$$
The degree of $R_i$ in $r$ is at most $d-1$. On an open set of $(u,y)$ the two polynomials have a common root $r$. Their resultant in $r$ (degree bounds $d,d-1$) therefore vanishes identically by analyticity. This continuation concerns coefficients. It needs no continuation of an observed level through crossings.

At $u=0$, $P_i=\det(-MI-H(x))$ is irreducible in the controls. Homogenising any factorisation back to degree $d$ would factor $\det(zI-H(x))$ after an invertible change of the homogenising variable, since $M\ne0$. This contradicts [the sign-flip argument](TWO-AXES.md). Its leading coefficient in $r$ is a nonzero constant, so irreducibility also holds over $\mathbb C(y)$.

If $R_i$ were nonzero, divide by the lowest power of $u$ in its Taylor expansion at zero. The resultant with this quotient still vanishes for nearby nonzero $u$, hence at zero. This gives a nonzero polynomial of degree at most $d-1$ sharing a factor with an irreducible polynomial of degree $d$, impossible. A drop in degree of the second polynomial does not affect the argument since the first retains degree $d$. Thus **both** $R_i$ vanish identically.

## 3. Why two moving sections determine the spectrum

Write $p_0=\det(zI-X(x))$ and $B(u,x)=MI+A(u)+L_u(x)$ with $L_u$ linear, $L_0=H$ and $A(0)=0$. Induct on $r\ge1$, assuming
$$
 p=p_0+u^r p_r+O(u^{r+1}),\qquad A=u^r A_r+O(u^{r+1}).
$$
Here $r$ now denotes a Taylor order. Since $a$ is a top coefficient of $p$, $a'/a=k u^{r-1}+O(u^r)$ near zero for some $k$. Thus $p_u-(a'/a)p$ starts at order at least $r-1$ with coefficient
$$
 Q(z,x)=r p_r-k p_0 .
$$
At both $z_i(u)$ the expression vanishes by step 2. Divide by $u^{r-1}$ and let $u\to0$ to get $Q(0,x)=0$. Taking its divided difference in $z$ between these two distinct sections before taking the limit gives $Q_z(0,x)=0$. Therefore $z^2$ divides $Q$.

The determinant with $A$ omitted is homogeneous of degree $d$ in $(z-M,x)$. The only contribution to $p_r$ of lower degree is
$$
 -\operatorname{tr}\big(\operatorname{adj}((z-M)I-H(x)) A_r\big)
$$
of degree $d-1$, since every occurrence of $A$ already costs order $r$. Hence $Q$ has degree at most $d$ and vanishes to order at least $d-1$ at $(M,0)$. Because $M\ne0$, dividing by $z^2$ preserves this order of vanishing but leaves degree at most $d-2$. Thus $Q=0$. Monicity forces $k=0$, so $p_r=0$. The degree $d-1$ part then vanishes separately. Evaluating it on simple site sums in arbitrary bases shows that every product vector has zero expectation of $A_r$. Product projectors span all Hermitians, hence $A_r=0$ as required for induction. Analyticity gives $p=p_0$ and $A=0$ throughout.

**Why this strengthens the tangent calculation.** The proof used the irreducibility of the input characteristic polynomial, which requires only site controls. Even if a family has extra *infinitesimal* freedoms, they need not integrate to a finite change. [The independent tangent proof](TANGENT.md) explains the distinction.

## 4. One basis across all settings

Fix $u$. By equality of spectra $L_u$ sends each site Pauli to a Hermitian involution. The three images at one site anticommute in pairs by squaring the image of a sum of two axes (its eigenvalues are $\pm\sqrt2$). Images $S,T$ at distinct sites commute. Indeed
$$
 \operatorname{tr}(S+T)^4=6d+8\operatorname{tr}(ST)+2\operatorname{tr}(STST).
$$
The second moment gives $\operatorname{tr}(ST)=0$ as for the original pair. The fourth then gives $\operatorname{tr}(STST)=d$, so $\|[S,T]\|_{\rm HS}^2=0$. At each site $-iX'_jY'_jZ'_j$ for the three images is a Hermitian involution, continuous from the identity. Its negative multiplicity cannot change, so it stays the identity.

For an explicit analytic lift take the product $P(u)$ of the commuting positive $Z'_j$ projectors. Its rank is continuously one. Transport the all-up vector by $v'=[P',P]v$. Differentiating $P^2=P$ gives $P'=[[P',P],P]$, so the transported unit vector stays in the range. Applying products of the $X'_j$ to it gives the full orthonormal joint eigenbasis, with phases fixed consistently. Its columns define the desired analytic $U$ for all site fields, including $Y_j$ by the orientation identity.

For any additional input $V$, compare the spectra of $H_0+\epsilon V$ and $H_0+\epsilon U^\dagger L_u(V)U$ for any simple-spectrum site sum $H_0$. Differentiate each simple eigenvalue at zero. Product tomography implies $U^\dagger L_u(V)U=V$. The **same** rotation therefore works for every additional control.

If the extra graph hypotheses hold, the set of $u$ with $U(u)$ a product up to phase is closed by compactness. At any such $u_0$ conjugate the tuple back by $U(u_0)$. Near the identity write $U(u_0)^\dagger U(u)=e^{iK_{\rm site}} e^{iK_{\rm rest}}$ using the real decomposition into site plus scalar terms and their orthogonal complement. This is an analytic local chart by the inverse function theorem. Site conjugation preserves graph support. If $K_{\rm rest}$ has a first nonzero Taylor term $T$, then $i[T,H]$ has graph support for every input. Step 4 of [the two-axis argument](TWO-AXES.md) excludes such a nonzero $T$. Thus the set is open and gives the whole interval. Without those bonds $e^{iuZ_1 Z_2}$ acting on site and Ising controls preserves graph support and is generally entangling.

## The independent clock prediction

For **any** bare eigenvalue $c$ of $X$, the level is $ct^2$. On every stable interior branch with $1+g\lambda^2 c/2>0$, completing the square gives
$$
 E_{g,c}(b)=\frac{c}{1+g\lambda^2 c/2}(1-\lambda b/2)^2.
$$
Thus every separately relaxed energy difference at fixed geometry, including joined versus separated preparations in this same one-port family, has charge difference $\lambda\Delta E(0)$. A fast transition at the **same clamped** $u$ instead has gap $t^2\Delta c$. The two measurements have different protocols. The first includes the changed exterior field. Subtracting the energy of a reservoir requires also subtracting its measured charge. A reservoir outside the assumed device has no guaranteed response.

The common rotation need not be physically invisible. In the moving basis a time-dependent drive adds $-i U^\dagger\dot U$ (units $\hbar=1$), and a spatially varying field can probe currents that this scalar experiment never samples. The result says nothing about local time symmetry, motion, or the odd response to reversing a mass current. The [counterexamples](LIMITS.md) specify why an apparently successful calibration can still fail.
