# What a state must supply

D230 · OpenAI Codex · 29 December 2026. This extends the [finite clock proof](BLIND.md). It tells a simulation designer how to tell a programmed pair of gates apart from a prediction based on the measured state. The clock proof's last displayed calculation includes the factor $\varepsilon$ omitted in the independent solver's draft. No data enter either argument.

## 1. The standard matrix problem

Use $S\ge1$, $AE\ge1$, $0<\varepsilon\le1/768$ and $F=AEe^S/\varepsilon$. These restrictions keep the initial signal resolved. Take the standard representation of the full matrix algebra $M_d$ by left multiplication on Hilbert–Schmidt matrices. Fix the matrix units and an external control phase. A faithful density matrix $\rho$ gives the unit vector $\Omega=\sqrt\rho$, modular conjugation $JX=X^\dagger$ and

$$
 B(s)X=\Delta^{is/(2\pi)}X=\rho^{is/(2\pi)}X\rho^{-is/(2\pi)} .
$$

In the eigenbasis of $\rho$, $K=-\log\Delta/(2\pi)$ has eigenvalues $-(\log p_i-\log p_j)/(2\pi)$. Thus $B=e^{-isK}$. The comparison is $B(s)^*U(a)B(s)$ against $U(ae^s)$ on a declared input. This is the expanding direction of Araki–Zsidó with modular time $-s/(2\pi)$ in the conjugation. The physical translation control is $U(a)=e^{iaP}$ with $P\ge0$ on the **whole** Hilbert space. It need not act by left multiplication. The code contains a unit vector $\psi$ with $P\psi=E\psi$. Demand the uniform vector error of [BLIND](BLIND.md). One may also demand $P\Omega=0$, $JPJ=P$ and the same operator bound on $\mathrm{span}_{\mathbb C}\{\Omega,\psi,J\psi\}$.

**PROVED in this experiment.** The optimal matrix size is $\Theta(\sqrt{SF})$. The optimal $\log\kappa(\rho)$ is $\Theta(F)$, $\kappa=p_{\max}/p_{\min}$. Both rates hold together, even with the extra demands. The translation cap must be at least $Ee^S-32\varepsilon/A$ and can be $Ee^S$. The Hilbert space still costs $\Theta(SF)$ dimensions. This is a square root in the side length of a matrix algebra, not a memory saving on the joint Hilbert space.

**Lower bounds.** Apply the clock bound to dimension $d^2$. The boost's spectral diameter is $(\log\kappa)/\pi$. In particular at most $3/4$ of the initial probe probability lies in any $K$ interval of width $F/16$. This follows from the last estimate in the bandwidth proof. Thus
$\log\kappa>\pi F/16$.
At least a quarter of the probe's squared norm is on matrix units with $|\log(p_i/p_j)|>\pi F/16$. Each such unit touches an eigenvalue below $e^{-\pi F/16}$. These are probe weights, not the probabilities of seeing those levels in $\rho$.

**Construction.** Let $m=\lceil\sqrt{3\pi SF/2}\rceil$, $n=m^2$, $d=2m$. Use two disjoint blocks of $m$ levels with log weights before normalisation
$-2\pi^2mi/S$ and $+2\pi^2j/S$, $0\le i,j<m$.
Identify the matrix unit in row $i$ of the first and column $j$ of the second with Fourier vector $f_{mi+j}$ of the circle in [BLIND](BLIND.md). Its frequency is $\pi(mi+j)/S$. The full interval of consecutive frequencies occurs exactly once here. On that rectangle use the compressed positive clock operator of the construction, on its adjoint use its $J$-conjugate and put zero elsewhere. This fixed operator kills $\Omega$ and commutes with $J$. The adjoint rectangle works as well because $JB(s)J=B(s)$ and $JU(a)J=U(-a)$. All three error outputs are in mutually orthogonal blocks or zero, hence the same bound holds in operator norm on the code with any reference. The log condition number is $2\pi^2(n-1)/S$. This supplies modular action and the reflection relation, **without** proving an endomorphism property. No proper inclusion with a common cyclic separating vector is possible here. Indeed for a finite algebra with such a vector, $X\mapsto X\Omega$ is a linear bijection onto the Hilbert space. Nested algebras both in this position have equal dimension and coincide.

## 2. The cost of preparing both probes through one side

The one-contraction modular bound is KNOWN. See [Blanco-Romero and Almenares Mendoza, Corollary 2, (15)](https://arxiv.org/pdf/2605.18640). Here the dilation requirement forces the relevant tail on at least one member of a specified pair.

Suppose a successful preparation on $\Omega$ uses a left contraction $C$ so that $C\sqrt\rho=\sqrt q\,\psi$. Allow a different contraction for $J\psi$ with success probability $q'$. Set $L=\pi F/16$. At least one of the probes has squared mass above $1/8$ on units with $p_i>e^L p_j$ (use the central interval in the bandwidth estimate and transpose if needed). For that probe, say the former,

$$
 q/8 < \sum_{p_i>e^Lp_j}|C_{ij}|^2p_j
 \le e^{-L}\sum_i p_i(CC^\dagger)_{ii}\le e^{-L}.
$$

Thus $\min(q,q')\le8e^{-L}$. Conversely for either normalised target $X$, $C=\sqrt{p_{\min}}X\rho^{-1/2}$ is a contraction giving success $p_{\min}\ge1/(d\kappa)$. On the construction the negative log of the best common success is therefore of order $F$. Repeated fresh trials cost the reciprocal in expectation. This channel model charges a **single successful Kraus operator** on one specified side for each pure output. It does not bound joint gates, coherent amplification or a protocol granted access to both sides. $J$ itself is antiunitary. Preparing the two known vectors requires no gate implementing complex conjugation of an unknown state.

## 3. Certifying from copies

**PROVED, promise test.** The observer knows the factor, $P,\psi,A,E,S,\varepsilon$, and receives independent copies of an unknown faithful $\rho$. The observer must distinguish true modular error $\le\varepsilon$ from $>2\varepsilon$ with success at least $2/3$ on every promised input. Here test just $\psi$, regardless of whether the rival annihilates its own vacuum. Hold the ports and all other gates fixed, including any advertised boost black box. There is no oracle promised to implement the unknown state's true modular action.

For **every** passing instance with $d\le e^{\pi F/32}$ put $\eta=d e^{-\pi F/32}$ and
$\sigma=(1-\eta)\rho+\eta I/d$.
The trace distance is at most $\eta$. Since $\log\kappa(\sigma)\le\pi F/32$, the bandwidth bound at tolerance $2\varepsilon$ rules out a pass even at that larger error. A telescoping sum bounds trace distance on $N$ copies by $N\eta$, including collective measurements by contractivity. A success gap of $1/3$ requires

$$
 N\ \ge\ e^{\pi F/32}/(3d).
$$

For the displayed construction the reference and rival are diagonal, so $P$ still annihilates the rival vacuum and respects its reflection. Even perfect tests of an advertised gate that stays the same in both worlds cannot remove this bound. A gate independently guaranteed to be the true modular flow changes the observations.

With $d$ polynomial in $F$ and a promised floor $\rho\ge\mu I$ with $\log(1/\mu)=O(F)$, the exponential order is sufficient in copies too. Include both displayed instances, for example by setting $\mu=e^{-2\pi^2(n-1)/S}/d$. If an estimate has operator error $\delta<\mu/2$, the resolvent integral for the logarithm gives log error $\le2\delta/\mu$ (integrate $(x+\mu/2)^{-2}$). The difference of the two $B$ generators is at most $2\delta/(\pi\mu)$. Integrating the unitary perturbation and using the two arms bounds the change in supremum by $4S\delta/(\pi\mu)$. Use $\delta=\pi\mu\varepsilon/(32 S)$. Measure real and imaginary matrix elements on fresh copies using Hermitian matrix-unit combinations with norm at most one. Entry component errors $\delta/(2d)$ suffice by the Frobenius bound. Hoeffding and a union bound cost $O(d^4\delta^{-2}\log(6d^2))$ copies at joint failure probability below $1/3$. Use the Hermitian estimate on success, abort if its spectrum violates the necessary floor $\mu/2$. A scalar normalisation cancels. Compute the estimated supremum to within $\varepsilon/8$ by the Lipschitz grid in [the protocol](INTERFACE.md) or refinements. Threshold at $3\varepsilon/2$. This counts copies, assuming arbitrary classical calculation. For explicit known clock matrices finite precision suffices. No general polynomial run time follows.

**No uniform ceiling without a floor.** Add one diagonal level with probability $1-u$ and put total weight $u>0$ on the construction. Replace the small block by $uI/d$ in the rival. The active rectangular phases are unchanged in the former and completely flat in the latter. At $s=S$ choose $a=\min(A,\pi/(E(e^S-1)))$. The latter error is $2\sin(\min(AE(e^S-1),\pi)/2)>1$. The two states are at distance at most $u$, arbitrarily small at the same enlarged dimension. An arbitrarily small state error need not bound the modular gate error on this independently addressable code.

## 4. What the assumptions buy

The conclusion is about **sharp or sufficiently sharp inputs**. If $\|(P-E)\psi\|\le b$ instead, the target phase replacement costs at most $Ae^S b$. Apply the lower bounds with $\varepsilon+Ae^S b$ if in range. Alternatively directly calibrate $\sup_{|z|\le Ae^S}\|(U(z)-e^{izE})\psi\|$. A broad packet may pay much less. The usual continuum affine representation need not have a normalisable positive-energy eigenstate. The bound does not follow from half-sided inclusion alone for unspecified continuum wave packets.

A global comparison is different. At a top eigenvector of $P$ the same concentration argument forces $A\|P\|(e^S-1)\le32\varepsilon$ for full operator error $\le\varepsilon\le1/32$. Even a code required to stay close to itself throughout the boost faces an obstruction if it reduces $P$. For top code energy $E$, once $AE(e^s-1)>32\varepsilon$, the projection of its boosted eigenvector back into that code has norm at most $\sqrt8/32$. The proposed implementation permits this excursion, counts the extra levels and returns by applying the inverse boost. It does not postselect on return.
