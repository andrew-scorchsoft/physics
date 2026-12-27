# Blind derivation for a translated wedge

**What would kill the argument.** Vector convergence of the scaled boost does not control a test chosen separately at each distance. A converse must be uniform over effects, including very singular ones. A positive result needs an actual wedge operation with the prescribed finite-distance vacuum bound. Smearing a contraction can increase its norm, so simply rescaling by a fixed Fourier norm may lose a finite fraction of the signal. A discrete energy atom at the threshold would also obstruct the limiting argument.

## Result and assumptions

**PROVED below under the stated hypotheses, pending independent checking.** Use units with $\hbar=c=1$. Work in the positive-energy Poincaré vacuum representation, with standard wedge algebras, wedge isotony and covariance, the geometric Bisognano–Wichmann relation, and a unique ground state $\Omega$. Write

$$
M_R=\mathcal A(\{x_1+R>|t|\}),\qquad
D_R=-\frac{\log\Delta_R}{2\pi R},\qquad H=P^0 .
$$

For a fixed unit vector $\psi$ and $E>0$ the answer is

$$
\lim_{R\to\infty}\ \sup_{\substack{0\le F\le 1,\ F\in M_R\\
\langle\Omega,F\Omega\rangle\le e^{-2\pi RE}}}
\langle\psi,F\psi\rangle
=\|1_{(E,\infty)}(H)\psi\|^2=:p .
$$

For $\psi\perp\Omega$, the largest vacuum-to-signal coherence that a wedge decoder into a qubit can transmit with this vacuum error tends to $\sqrt p$. The same decoder sequence can attain both limits, inducing the amplitude damping channel with survival probability $p$. Exact zero vacuum error at finite $R$ forces the click effect to vanish by separation.

## Geometry and spectral facts

Take the boost $\Lambda(s)$ with positive off-diagonal entries for positive rapidity. With time translations $e^{itH}$ the assumed modular relation gives

$$
V_R(u)=e^{iuD_R}
=U(-Re_1)U(\Lambda(u/R))U(Re_1).
$$

Its translation part is $(R\sinh(u/R),R(\cosh(u/R)-1),0,\ldots)$, so $V_R(u)\to e^{iuH}$ strongly at each fixed $u$. Integrating against a Fourier kernel gives $f(D_R)\to f(H)$ strongly for $f\in C_c^\infty(\mathbb R)$. No exponential of an unbounded operator passes through this limit.

There are no positive energy atoms. For $H\xi=E\xi$, $E>0$, the squared norm of the projection of $U(\Lambda(s))\xi$ onto energy $E$ is the joint momentum measure of $\xi$ on $E\cosh s\pm p_1\sinh s=E$. Each fixed $p_1$ satisfies this at only a null set of rapidities. Integration in $s$ therefore gives zero by Tonelli, whereas continuity at $s=0$ would give a positive integral for $\xi\ne0$.

For the coherent construction we need $\bigvee_R M_R=B(\mathcal H)$. To see this, the join $N$ is translation invariant since every bounded translate of each wedge sits inside a larger one. For $B\in N'$ smear its time translations with a smooth compactly supported frequency function $g$ supported strictly above zero. The smeared adjoint annihilates $\Omega$ by positive energy, so it vanishes by separation for $N'$ (even one wedge has cyclic vacuum). The smeared operator therefore vanishes and $g(H)B\Omega=0$. Uniqueness of the ground state gives $B\Omega\in\mathbb C\Omega$, hence $B$ is scalar. This step identifies precisely where uniqueness enters.

## Converse uniform over effects

Write $f(x)=\int k_f(u)e^{iux}\,du$ and use the bounded weak operator integral

$$
B_R(f,A)=\int k_f(u)V_R(u) A V_R(-u)\,du\in M_R,
\qquad B_R(f,A)\Omega=f(D_R)A\Omega ,
$$

where $A\in M_0\subseteq M_R$. Choose real smooth compactly supported $f$ with $\sup\operatorname{supp} f=b<E$. Put $g_R(x)=e^{-\pi Rx}f(-x)$ and $C_R=J_R B_R(g_R,A^*)J_R\in M_R'$. By Tomita's relation,

$$
C_R\Omega=J_R\Delta_R^{1/2}B_R(f,A)^*\Omega=B_R(f,A)\Omega.
$$

The compact support and two integrations by parts imply

$$
\|C_R\|\le\|A\|\,\|k_{g_R}\|_1
\le c_f\|A\|(1+R)^2e^{\pi Rb}.
$$

Indeed, use $\|g_R\|_1$ for $|u|\le1$ and $\|g_R''\|_1/u^2$ elsewhere, up to the Fourier normalisation. For any contraction $X_R\in M_R$ with $\|X_R\Omega\|\le e^{-\pi RE}$,

$$
\|X_R B_R(f,A)\Omega\|=\|C_RX_R\Omega\|
\le c_f\|A\|(1+R)^2e^{-\pi R(E-b)} .
$$

As $B_R(f,A)\Omega\to f(H)A\Omega$, this gives uniform annihilation on each such fixed vector. These vectors approximate every vector below $E$ by cyclicity of $M_0$ and smooth spectral cutoffs. Contractivity extends the convergence to each fixed vector in that subspace. Take $X_R=\sqrt F$, split $\psi$ at $E$, and use absence of an atom there. The upper bound follows. This argument requires no finite mean energy of $\psi$.

## Construction including coherence

Suppose $p>0$ and let $\eta=1_{(E,\infty)}(H)\psi/\sqrt p$. First replace $\eta$ by the normalised truncation $\eta_n$ to compact intervals strictly above $E$ increasing to the open tail. Fix $n$ and choose $f$ smooth, real, compactly supported in $[a,b]$ with $a>E$, and identically one on that interval of truncation.

By strong density and Kaplansky approximation take contractions $A_R\in M_R$ tending strongly with adjoints to $T=|\eta_n\rangle\langle\Omega|$. In a separable representation choose successively better approximants and keep each until the next wedge contains its replacement. More generally one can use the same sequence construction on the separable closed span of the time orbits of $\Omega,\eta_n,\psi$, which is invariant under $T,T^*$ and suffices for all limits below.

Put $Y_R=B_R(f,A_R)$. It is uniformly bounded for fixed $n$ and tends strongly with adjoints on the indicated space to $T$, since the limiting integrand is the time translate of $T$ and $f(H)\eta_n=\eta_n$. Dominated convergence applies to the integrable kernel. Also

$$
\|Y_R^*\Omega\|=\|\Delta_R^{1/2}Y_R\Omega\|
\le e^{-\pi Ra}\|f\|_\infty .
$$

Use $h(s)=1/\max(1,\sqrt s)$ and set $L_R=h(Y_R^*Y_R)Y_R^*$. This clips the singular values and leaves $\|L_R\Omega\|$ no larger than $\|Y_R^*\Omega\|$. Thus $L_R$ is an admissible contraction for all sufficiently large $R$. Polynomial approximation on a fixed bounded spectral interval gives $L_R\to T^*$ and $L_R^*\to T$ strongly on the indicated space. In particular $F_R=L_R^*L_R$ achieves the truncated tail. Let $n$ increase sufficiently slowly that the vacuum constraint holds and the errors on the two code vectors tend to zero. For $p=0$ use $L_R=0$.

For $\psi\perp\Omega$, take the isometry

$$
W_R v=|0\rangle\otimes(1-L_R^*L_R)^{1/2}v+|1\rangle\otimes L_R v .
$$

The pullback of every qubit observable belongs to $M_R$. On the two input vectors the limits are $|0\rangle\Omega$ and $|0\rangle(\psi-\sqrt p\,\eta)+|1\rangle\sqrt p\,\Omega$ respectively, with the obvious zero-tail interpretation. The residual vector is orthogonal to $\Omega$ and has squared norm $1-p$. Tracing out the field therefore gives amplitude damping on the whole code, including with an entangled reference. For any unital completely positive wedge decoder $\Phi$ in Heisenberg form, Schwarz gives

$$
|\langle\Omega,\Phi(|0\rangle\langle1|)\psi\rangle|^2
\le \langle\psi,\Phi(|1\rangle\langle1|)\psi\rangle .
$$

This proves the matching coherence converse under the same vacuum click budget.

## Limits of the claim

The construction allows arbitrary operations of the entire wedge and optimises for the specified signal. It gives no finite-size apparatus, energy cost, convergence rate or uniform guarantee over a moving family of signals. A concrete further test is whether bounded spacetime regions increasing inside these wedges can retain the same exponent at a prescribed growth rate of their outer boundary.
