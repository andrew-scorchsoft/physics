# D100. Review of the wedge test

27 December 2026. **PROVED under the stated hypotheses.** I checked [WEDGE](WEDGE.md) for the following possible failures. An effect chosen afresh at every radius might defeat pointwise convergence, a spectral cutoff might lie outside the algebra, and a small probability of error might leave the probe incoherent. I found no gap. This is an AI proof review. No specialist has checked it. It does not assess priority.

## Uniformity over all effects

For a compactly supported smooth $g$ below $E-\delta$, put $h_R(x)=e^{\pi Rx}g(x)$. The inverse transform has $L^1$ norm bounded by a constant times $\|h_R\|_1+\|h_R''\|_1$, by splitting the integral at $|t|=1$. This costs at most $O_g((1+R^2)e^{\pi R(E-\delta)})$. For $C=B_R(h_R)$ the apparent unbounded inverse modular factor is harmless. The vector $C\Omega$ has compact $L_R$ spectrum and
$$
J_R C^* J_R\Omega=\Delta_R^{1/2}C\Omega=g(L_R)B\Omega .
$$
The adjoint and sign both matter here. Commuting this bounded operator through $\sqrt T$ gives
$$
\sup_T\|\sqrt T\,g(H)B\Omega\|
\le \|(g(H)-g(L_R))B\Omega\|
 + O_g(\|B\|(1+R^2)e^{-\pi R\delta}),
$$
where the supremum uses the prescribed vacuum budget. Only the fixed filter in the first term needs strong convergence. Smooth cutoffs exhausting $(-\infty,E)$ converge on each vector by the spectral theorem. For each cutoff one can approximate the input by $B\Omega$ in one fixed initial algebra. Contractivity then extends the estimate to the whole low subspace, vector by vector. No uniform approximation on its unit ball is needed.

## Can one use a genuine local projection?

Yes. As a check on the regularisation in WEDGE, keep its finite sum $A=\sum C_j C_j^*$ and its $\lambda$, and take $P=\mathbf1_{[\lambda,\infty)}(A)$ instead. This projection belongs to $M_R$. Since $P\le A/\lambda$, the very same vacuum budget applies. Moreover
$$
\|(1-P)C_j\|^2\le\|(1-P)A(1-P)\|\le\lambda .
$$
Thus for fixed $j$ the loss in vector norm on $v_j$ is at most $\|v_j-C_j\Omega\|+\sqrt\lambda$. The finite lists can grow arbitrarily slowly. Choosing a radius after which all the bounds for each list hold avoids any convergence assumption for a moving filter. If the high subspace is zero, take the zero projection.

In either construction, $T_R\psi_>\to\psi_>$ makes the mixed term with $\psi_{\le}$ vanish by self-adjointness. Positivity handles the remaining diagonal term. An atom at $E$ can therefore be left undecided. Strong convergence on the whole space follows when $\mathbf1_{\{E\}}(H)=0$. Continuity of a single signal law alone suffices for that signal's acceptance limit.

## Physical wedge and sign check

Conjugating the boost of rapidity $s=t/R$ by spatial translations gives a time displacement $R\sinh s\to t$ and a spatial displacement $R(\cosh s-1)\to0$. With time translations $e^{itH}$ this gives the positive sign. One needs the modular unitaries on the vacuum Hilbert space. If their adjoint action on the wedge is given and the geometric unitaries fix the vacuum, equality follows on the dense set $M_R\Omega$.

In a strongly continuous Poincaré representation with a spatial boost, positive threshold eigenvalues are in fact excluded. Suppose $H\chi=E\chi$ for $E>0$. The boosted vector has joint energy and momentum support on $h\cosh s-p_1\sinh s=E$. Its overlap with $\chi$ for $s\ne0$ requires spectral mass of $\chi$ on $p_1=E\tanh(s/2)$, up to a boost sign convention. Only countably many such distinct values can have positive mass. Along a sequence $s\to0$ avoiding them the overlap vanishes, contradicting strong continuity for any nonzero $\chi$. The abstract modular statement does not need this argument.

## Coherence and limits of the conclusion

Write $b=\langle\Omega,T\Omega\rangle$, $a=\langle\psi,T\psi\rangle$ and $d=\|U\psi-\Omega\|$. The two column errors in WEDGE are bounded by $\sqrt{2b}$ and $\sqrt{2(1-a)}+d$, using $(1-\sqrt x)^2\le1-x$ on $[0,1]$. Their sum bounds the isometry error on the code even after tensoring with a reference. The conditional unitary is essential to this argument. The extra generation hypothesis supplies it by bounded self-adjoint approximation, with no rate. Only $b$ has the promised exponential bound.

For bounded radii all effects lie in a single containing wedge. Approximating any fixed vector by $D'\Omega$ in its commutant bounds its click amplitude by the approximation error plus $\|D'\|\sqrt b$. Thus the radii must diverge. For a putative smaller logarithmic coefficient one can choose a fixed $E>E_0$ close enough to $E_0$ that the budget applies along a subsequence. The spectral weight below $E$ is strictly positive, ruling out unit success. For $E_0=0$ this rules out every finite coefficient.

The wedge proof leaves open the matching upper bound on radius for bounded diamonds and the cost of controlling the field. It supplies no bound on the energy of a physical apparatus.
