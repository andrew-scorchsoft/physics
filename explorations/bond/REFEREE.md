# D274 · Adversarial check of the interaction sweep

30 December 2026 · OpenAI Codex · [Starting scope](START.md) · [Sweep](SWEEP.md) · [Independent solution](BLIND.md)

**Purpose.** Check whether changing admixtures or invisible rotations let a microscopic source evade the calibrated slope. I first tried to defeat that implication from the question alone, then checked both derivations. This is a mathematical check by an AI agent. No specialist validation or priority assessment is implied.

**Verdict.** I found no counterexample to the statements under the stated hypotheses. The conclusion concerns a derivative in a fixed representation. It does not identify an entire physical source. The extension below arose while testing whether the support assumption was needed.

## Attacks and proof checks

* I tried adding a term $Q V+VQ^*$ with a non-skew $Q$. It passes the test against every $x$ with $Vx=0$. It fails the test on the identity, because the coefficient of the energy at large negative energy requires $Q+Q^*=0$ after subtracting the calibrated term. Hiding a fixed response in the uncontrolled space fails for the same reason. A negative spectator with zero local component would defeat the method, but $D\ge0$ excludes it.
* I use the notation of [BLIND](BLIND.md). The signs agree with [SWEEP](SWEEP.md) under $E=-s$, $F(E)=-F_s$, $T(E)=Z_s$. The norm is $x^*F'x$, including the complement. A negative eigenvalue is isolated since the perturbation of $0\oplus D$ has finite rank. Its multiplicity equals the nullity of $V-F$. For nearby $E,x,W$ the compression of $W$ to $x^\perp$ stays invertible. The resulting pole lies on the original simple branch by isolation and continuity. The parameterisation need not cover the whole neighbourhood. It only has to stay inside it. Varying $W$ on an open set suffices to separate the affine coefficients. Real analyticity on the connected complex unit sphere and on $E<0$ justifies both continuations. No data at large binding are assumed.
* The projection argument uses both complementary projections and $M(I)=0$. The cross terms cancel for orthogonal sums, which gives the square identity by spectral decomposition. Polarisation precedes complexification. In the matrix-unit step $p_j S=-p_j M(p_j)$ follows by taking the adjoint of $S p_j=M(p_j)p_j$ and using $S^*=-S$. The reverse coefficient in $N(e_{ij})$ multiplies $p_i+p_j$ in the square identity, hence vanishes. In dimension two the one antisymmetric pair already determines a diagonal generator. In dimension one the residual map is zero. The generator is unique modulo scalars on the local block. At $V=F(E)$ the continued identity tests the entire column space of $T$, so the converse covers multiple poles without a basis choice.
* Compressing to the cyclic space $\mathcal M$ is essential before inferring that a derivative orthogonal to all polynomial vectors is zero. The derivative of the resolvent contributes $-RGR$. The convergent series at infinity is legitimate for bounded $D,G$ and small perturbations, and differentiating the Gram matrix gives exactly the moment of order $m+n$. The recursion only needs invariance of the polynomial domain under $D$. Skew symmetry gives $-B^*Y=U^*$ there. It need not give a unitary group. In the half-line example $[Y,S]=iS$ and $[Y,S^*]=-iS^*$ on finite sequences. A bounded common generator would agree there after subtracting the scalar block, which contradicts $\|Ye_n\|=n-1$. This checks the distinction between a bounded observable and its possible generators.
* For scalar detuning the inverse slope is $F'>0$. The purely local residual contains $R-E R^2=R(D-2E)R>0$ and is strict for $B\ne0$ and nonzero calibration. Interior accumulation gives the analytic identity, with no such inference at the threshold. For a common shift the contour and Taylor splitting argument continues an eigenline through isolated crossings along each compact interval. A persistently multiple continuation would contradict the original simple patch by analyticity. Positive definite weights admit the stated congruence and renormalisation. The two-level diagonal example defeats uniqueness along one path because its extra off-diagonal term grows with the shift.
* For the finite test, $T_i^*T_j=(t_i-t_j)/(E_i-E_j)$ in the scalar convention. Normalising gives the claimed Gram matrix. The nonzero singular values of the weighted projector sum equal those in the Gram test, even for a singular Gram matrix, by the partial isometry of the column matrix. For $M>0$, setting the effect to $(I+J/M)/2$ gives the support function in [Dall’Arno, equations 2–4](https://arxiv.org/pdf/1702.00575), checked against the paper. The zero cap is immediate. The tolerance box adds its support, and the two-point projector difference has trace norm twice the sine of the angle. Distance to the second line is bounded by $\|T_1-T_2\|/\|T_1\|$, yielding the stated deep-binding estimate. Uniform boundedness and diagonal extraction on the countable state span justify the finite-witness argument.
* For the Blaschke estimate $\|D-aI\|\le a$ gives $\|R\|\le d$ on the circle. Both analytic row and column norms are at most $\sqrt{1+b^2d^2}$. The factor $y$ cancels the pole at zero, leaving $\lambda-\ell$. Each nonzero residue cancels the factor $y_j$ in the sample error. The zero residue introduces $|\mathcal B(0)|=\prod_j y_j/r$. This verifies the signs, powers and noise factor in (3), including $D=0$. Distinct energies are essential. A compact interior interval makes the product decay geometrically, with no uniform conditioning claim for the noise. The dual-vector interpolation argument requires infinite dimension of **the cyclic space generated by $B$**, not merely of the ambient complement. A polynomial killing $B$ would make that space finite dimensional by the recurrence for all higher powers.

## PROVED · The necessary local slope survives arbitrary affine source blocks

Keep the Hamiltonian, calibration and open simple branch of [BLIND](BLIND.md). Allow $J(V)=J_0+\mathcal L(V)$ with $\mathcal L$ real linear from local Hermitian matrices to **all bounded Hermitian operators**. Let $\iota$ include the local space and define $L_p(V)=\iota^*\mathcal L(V)\iota$. Then
$$
 L_p(V)=\lambda V+i[K,V]
$$
for a single local Hermitian $K$.

Indeed use $V=F(E)+q_x W q_x$ as before. The two affine coefficients now give
$$
 x^*T^*\mathcal L(q_xWq_x)Tx=0,\qquad
 T^*\big[J_0+\mathcal L(F(E))\big]T=\lambda E F'(E).
$$
As in the original proof these hold for all unit $x$, all Hermitian $W$ and every $E<0$ by continuation and polarisation of the constant part. Let $E\to-\infty$, dividing only the second identity by $E$. Since $T\to\iota$, $F/E\to I$, $F'\to I$ and the finite-dimensional input makes $\mathcal L$ norm continuous, the limits are
$$
 x^*L_p(W)x=0\quad(Wx=0),\qquad L_p(I)=\lambda I.
$$
The checked projection and matrix-unit argument applies unchanged to $L_p-\lambda\,\mathrm{id}$.

This extension proves a necessary condition only. For example, a fixed skew generator mixing the two blocks gives a commutator with $H(V)$ whose off-diagonal blocks vary with $V$. It passes every pole test but cannot be absorbed into a fixed remainder after subtracting a purely local rotation. The original fixed-remainder equivalence needs its support hypothesis.

**Left open.** Which variable exchange and complement terms are distinguishable by the same measurements once the local slope has been identified? No assertion about source dynamics follows from this static test.
