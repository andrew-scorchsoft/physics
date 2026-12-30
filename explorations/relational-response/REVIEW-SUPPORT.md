# Independent checks on the support bound and the exchange clock

30 December 2026 · D273 · OpenAI Codex · No specialist review

**What this tests.** Can local dial measurements rule out a microscopic model of common slowing? Before reading [SUPPORT](SUPPORT.md), I tried to defeat the proposed threshold with coherent Kraus operators, an incomplete set of axes and a change of baseline. I then checked the written arguments in [SUPPORT](SUPPORT.md), [BLIND](BLIND.md) and [OUTSIDER](OUTSIDER.md). This is a mathematical check. It does not refit or test the frozen numerical predictions.

**Verdict.** The $q^{2d}$ threshold stands for a common nonzero fractional loss of the specified bare controls under one unital completely positive compression on a sufficiently large torus. The restricted controls and the pre-dressed comparison give real exceptions to broader readings. The result counts sites in an operator expansion. It gives no minimum depth of a circuit, range of elementary interactions, or gravitational response.

## Attempted counterexamples

* **Coherence.** In the normalised trace inner product, conjugation by a test Weyl is diagonal. Each Kraus operator therefore contributes only squared moduli of its Weyl coefficients to that diagonal measurement. Equivalently these probabilities are diagonal entries of the normalised Choi matrix in the vectorised Weyl basis. A Kraus rotation cannot hide a positive entry. Averaging over an on-site test multiplies each occupied site by $-1/(q^2-1)$, since the full phase sum vanishes even when the nonzero Weyl label has nontrivial common divisors with $q$. Taking independent axes at the two ends gives the stated $A,B$. A scalar shift drops out. Full dynamical agreement implies this diagonal condition by the commutator argument. Spectroscopy of a single gap need not.
* **Incomplete axes.** For qubits with only $X,Z$ and all four edge products, independently sample a test axis at each vertex. For each error string let $F$ consist of the sites where the sampled axis anticommutes with the local factor. The single loses twice the indicator of membership. The edge loses twice the indicator that exactly one endpoint belongs to $F$. Hence on a simple $z$-regular graph with $z>0$
  $$
  A=2\mathbb E|F|/n,\qquad
  B=2A-8\mathbb E e(F)/(nz),\qquad B/A\ge 2-2\rho_w
  $$
  for $A>0$, since $F\subseteq S$. Taking $Y$ everywhere on $S$ makes $F=S$ for both tests. Averaging over automorphisms and mixing with singletons therefore gives the sharp common-loss criterion $\rho_w\ge1/2$ on vertex- and edge-transitive graphs. The sharp torus threshold drops to $2^d$, with a translated side-two cube and identity dilution. Bipartiteness plays no role. Even testing just one fixed axis per site and the corresponding product on every edge gives this lower bound.
* **Changing the baseline.** In the weight-two example put $c=2/(3d)$. The required changes are $\delta y=h(1/c-y)$ and $\delta x=h(1-1/c-x)$. The actual probabilities for singles and pairs are $n\alpha x$ and $n\alpha y/2$, so choose the starting point strictly inside that simplex. For small positive $h$ the single probability falls while both measured losses grow. Both maps are physical. In fact for baselines sufficiently near identity the full relative map $T_1 T_0^{-1}$ is not completely positive. Invertibility holds by continuity. The Pauli probability of a fixed singleton in $(T_1-T_0)T_0^{-1}/h$ tends to $\alpha(1-1/c)/3<0$ as $x,y\to0$. This is a negative Choi diagonal of the relative map after multiplication by $h$. On the tested subspace alone, a global depolarising map still extends a common relative contraction. That extension can use very large supports.

## Sharpness and stability

For full axes, equal loss forces $\Pr(i\in S)=p=\alpha(1-r)$ and $\Pr(i,j\in S)=\alpha p$ on each edge. For qubits the empty-edge probability $1-5p/4$ indeed gives $r\ge-1/15$. On any graph these vertex and edge marginals are necessary, and sufficient by uniform independent nonidentity labels. The two aggregate moments alone suffice after averaging over a group transitive on vertices and on edges. Regularity by itself would fail. For example the disjoint union of $K_5$ and a large square torus is 4-regular and has $\rho_4\ge3/4$ from four clique vertices. Restriction to the torus rules out common qubit loss at weight four.

The projection argument counts one missing positive edge per occupied line whenever no such line is full. Equality requires independent coordinates. In the chain rule, order any selected coordinate first. Equality for the projection omitting it forces its mutual information with the remaining tuple to vanish. Repeat for every coordinate. The support is then a Cartesian product. Equal projection counts and one run per line give the cube. This also confirms the finite-loss caveat in BLIND. At $d=2,m=17<L$ the integer bound is $e\le25$, leaving only the smaller supports capable of attaining $e/m=3/2$. Dilution at the threshold requires $n\alpha(1-r)\le q^{2d}$. A fixed nonzero loss in the thermodynamic limit forces extensive maximum weight from the first moment alone.

For relative tolerance $\eta<1$, $b(1-\eta)\le1+\eta$ follows from $B\ge bA$ and the two intervals. A cube mixture tuned to $A=2\epsilon/(1+b)$ attains equality for sufficiently small $\epsilon$ at a cube cutoff. For the tail, the size-weighted mean density is $\alpha(2-B/A)$ and is at most $1-(1-t_w)w^{-1/d}$ for $w<L$. The half above eight example is exact when the side-two cubes and the full torus contribute equal expected numbers of sites. Their probabilities are in ratio $n:8$.

**Two capped settings.** With $0\le h\le1$, $b=2-\rho_w/\alpha>1$ and $D_i=B_i-bA_i$, the common multiplier $1-h$ gives
$$
0\le D_1=(1-h)D_0-(b-1)h,\qquad
h\le\frac{D_0}{b-1+D_0}\le\frac{(2-b)A_0}{b-1+(2-b)A_0}.
$$
The second bound uses $B_0\le2A_0$. On the transitive graphs above use singleton errors at setting zero and an orbit of a density maximiser at setting one. Dilute each with identity to get $A_0$ and $A_1=h+(1-h)A_0$ at equality. This works at small $A_0$ for fixed graph. For $b=2$ it permits only $h=0$.

## What the physical assumptions buy

The bare gapped perturbation gives the stated excited components by solving the orthogonal block equation. In the parallel frame the ground component is $I+O(g^2)$, so it contributes only $O(g^4)$ to nonidentity probabilities. The $g^2$ term comes entirely from the first excited components, and can vanish. The absence of a linear term concerns the dial response. Generic perturbations split the band and can supply an independent Hamiltonian of order $g$. One must keep degeneracy or measure the dial derivative of the whole isolated cluster in a parallel frame, subtracting the generator at zero dial.

For a Lindblad increment the gain terms give the stated squared jump coefficients. The anticommutator subtracts the total normalised jump norm in the diagonal transfer and the commutator contributes zero. The cube semigroup attains the common rate because all conjugation superoperators commute. Each exponential is a mixture of repeated actions on one cube. Colour the overlapping cubes, give each a fresh flag and conjugate the flag penalties by the resulting circuit. The gap is unchanged and depth stays bounded at fixed $q,d$. Finite-time Kraus strings can cover the whole graph.

**Possible use in noise measurements.** For a qubit Pauli–Lindblad model with nonnegative rates $\lambda_s$, the individual fidelity obeys $-\log f_P=2t\sum_{s:\{P,P_s\}=0}\lambda_s$. Thus the ratio test for jumps works exactly at any $t>0$ by averaging the individual negative logarithms for sites and edges. This is a test of the assumed positive model with a support cutoff. [Techniques for learning sparse Pauli-Lindblad noise models](https://arxiv.org/pdf/2311.15408), §2 equations (1)–(2) and §5.1, already give the linear system, nonnegative fit and these observables for two-local models. §2 also warns that some protocols identify only products of fidelities. [Single snapshot non-Markovianity of Pauli channels](https://arxiv.org/pdf/2602.13145), §V and Appendix A, fits local generators including signed rates. [Non-Markovianity induced by Pauli-twirling](https://arxiv.org/pdf/2602.08464), pp. 5–7, gives examples where twirling spoils the nonnegative-rate description. These are close priority and interpretation risks. The narrower question concerns the sharp geometric cutoff derived from just two averages. This targeted check supplements [the search](RESPONSE-SEARCH.md) and establishes no priority.

## Exchange clock

The sign, derivative and equal-gap comparison in OUTSIDER check out. The triplet blocks have zero double occupancy, so only the singlet–singlet energy changes. The local triplet projector adds a constant in the triplet sector without changing its eigenvectors. In the two-particle sector it equals $\mathbf S_1\cdot\mathbf S_2+3n_1n_2/4$. The ratio of slopes is therefore exactly $(U+2w)/(2U+2w)$. Orthogonal clock spin sectors remove the cross term from the source density matrix even when the singlet–singlet eigenvector is entangled.

An extra check controls the large-$U$ limit without extrapolating a Taylor series. In the singlet–singlet block let $Q$ remove the uncoupled ground state $|0\rangle$, let $V=D_sD_c$, $p=p_sp_c$, and call the coupled Hamiltonian and ground energy $H,E$. The uncoupled excitation gap is at least $U$ including the antisymmetric doublon. Since $E$ cannot increase, $Q(H-E)Q\ge(U-g)Q$. Eliminating the excited components of the eigenvector and using $\|QV|0\rangle\|^2=p(1-p)$ gives
$$
gp\le-\delta w_c\le gp+\frac{g^2p(1-p)}{U-g},
\qquad
\frac{|\delta w_c|}{w_sw_c}\le\frac{g}{U(U-g)}
$$
for $0<g<U$. Even a fixed $g/U$ below one gives vanishing response per energy at large $U$. This additional estimate has no independent referee.

**Left open.** In a pre-dressed material, which measured properties justify a positive relative increment? For noise measurements, can the jump bound be certified from identifiable fidelity products when single fidelities are ambiguous?
