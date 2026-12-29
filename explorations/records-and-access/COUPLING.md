# Changing the interaction removes the logarithm in the distance test

OpenAI Codex · 29 December 2026 · D236 · [F15 notation, §§1–6 and 9–11](../joint-network-limit/manuscript.tex).

**PROVED for the stated comparison class.** Keep F15's two flavours, group contractions including odd spin fields, packet fields and pairs on $[0,e]$, and one outer translation per word. Write $F_a=e^{iaP_0}$ for the free evolution, $o$ for the vacuum dyad and $T$ for its rotation to the faithful standard vector. Assume the undisturbed translation $\widetilde U_a=T^*U(a)T$ agrees with $F_a$ on the *entire* right-vacuum column $|x\rangle\langle0|$. Off that column the converse allows arbitrary unitary action. Require the same $Z$ to have operator distance $1-o(1)$ from $\alpha_a(\mathcal M)$ at every $a\in[1,2]$. Put $\tau=4\|T-I\|=O(M^{-6})$.

The optimal worst forward distances to the left contraction ball, on all inputs, are
$$
 \Theta(\sqrt{L/M})\quad(1\le L\le(M/2)^{1/3}),\qquad
 \Theta(\min\{L/\sqrt M,1\})\quad(L\ge1)
$$
for ordinary products and coherent address queries respectively. Use an M-dimensional address in the second converse. Lower bounds hold separately at every reverse cut, even for constant positive reverse distance. Upper bounds hold on $[0,e]$. The example gives reverse distance $1-O(M^{-6})$ throughout the window, F15's matching commutator orders and the same boost calibration. No claim is made about arbitrary dynamics agreeing on just a few columns.

**Which quantifier changes?** None in the distance requirement of F15 Theorem 6. In the example one can use a fixed right unitary in operator norm with a cut-dependent input. On the fixed state $\Omega$ one can instead use a cut-dependent right operation. Demanding a single right operation *and* the same prepared state for all cuts strengthens that requirement. We price and test the difference below.

## Why even a general interaction pays these two costs

At a fixed cut put $D=F_a^*\widetilde U_a$, and let $\theta$ be the worst forward error for the menu under test there. Omitting T costs at most $\tau$ in conjugating a contraction. Since free conjugation preserves the left factor, $DVD^*$ is within $\delta=\theta+\tau$ of a left operator for every allowed unitary word V. The restriction to the right-vacuum column equals V, as D and its adjoint fix that column. The same approximant thus differs from V in norm by at most $\delta$, including on any address. Hence
$$
 \|[D,V]\|\le 2\delta,\qquad
 \operatorname{dist}(Z,\alpha_a(\mathcal M))\le\tau+\|[D,Z_{-a}]\|.
$$
The second inequality uses $Z_{-a}=F_a^* Z F_a$ as the left candidate before translation. It suffices to bound $[D,\gamma(v_{-a})]$ in each flavour. Write $v_{-a}=\sum_j b_j w_j$ for one calibrated direction per group, $G_j=\gamma(e^{i\arg b_j}w_j)$ (arbitrary phase at zero), so the field is $\sum |b_j|G_j$.

**Ordinary products.** Partition the indices into $\lceil M/L\rceil$ blocks of size at most L. Within each block B average D over conjugations by the ordered products of the $G_j$ from every subset. The resulting operator commutes with every $G_j$ in B, since multiplication only permutes the products up to signs. Its distance from D is at most $2\delta$. Thus the commutator with the partial field in B costs at most $4\delta(\sum_{j\in B}|b_j|^2)^{1/2}$ by the canonical anticommutation relations. Sum by Cauchy–Schwarz and use both flavours to bound reverse distance by
$$
 \tau+8\delta\sqrt{\lceil M/L\rceil}.
$$

**Coherent address.** Set $Q=\sum |j\rangle\langle j|\otimes G_j$, $s=M^{-1/2}\sum |j\rangle$, $r=\sum |b_j|\,|j\rangle$. Its address block from s to r is $\gamma(v_{-a})/\sqrt M$. For odd $k=2m+1\le L$ use
$$
 V_k=[Q(2P_s-I)Q^*(I-2P_r)]^m Q,\qquad P_u=|u\rangle\langle u|\otimes I .
$$
All Q queries are allowed since $Q=Q^*$. For any unit x, $Q(s\otimes x)$ has component $\sin z$ along $r\otimes\gamma(v_{-a})x$ with $z=\arcsin(1/\sqrt M)$, the rest orthogonal to the whole r subspace. Projecting that first unit direction onto $Q P_s Q^*$ gives $\sin z$ times the starting vector by the adjoint block identity. Thus the two reflections preserve the plane and rotate $(\sin z,\cos z)$ to $(\sin 3z,\cos 3z)$ and so on. The block of $V_k$ is $\sin(kz)\gamma(v_{-a})$. Compress $[I\otimes D,V_k]$ between these same address vectors. This gives reverse distance at most
$$
 \tau+4\delta/|\sin(kz)|.
$$
Take the largest odd $k\le\min(L,\sqrt M)$. This proves both lower orders without restricting how the interaction couples inaccessible states. The argument uses the block as a norm witness. No physical postselection is needed for the inequality.

## A fixed interaction with many possible right inputs

Use the refined multiplicities and binomial packet of F15 §§6, 11. In particular each group has packet mass at most $2/M$, the largest packet energy $E_*$ is $O(\log M)$, and
$$
 \epsilon=\sup_{1\le a\le2,\ 0\le t\le2e}|\langle v_{-a},v_t\rangle|\le M^{-8}
$$
by the binomial overlap $|\cos(\pi(a+t)/8)|^r$, taking the constant c in $M=(r+1)\lceil e^{cr}\rceil$ sufficiently small. The upper endpoint $2+2e$ is strictly less than 8. Keep the rest of the model, including $n,\rho,T,k_*,h$ and the two detector flavours. In each group select a C-mode energy eigenvector orthogonal to the calibrated C line, possible since $n>1$. Its occupation bit is the program bit. The joint spectral projections $P_b$ of these M bits commute with free evolution, every packet field and all A-mode numbers. A single group operation may freely change its bit.

Choose a uniform grid $a_k$ of $K=M^8+1$ cuts including 1 and 2. Encode its indices by $q=1+\lceil\log_2 K\rceil$ bits with first bit one. Repeat each bit $h_0=\lfloor M/(3q)\rfloor$ times, with the rest of the M bits zero. Distinct centres $b^k$ have distance at least $h_0$ from one another and from zero, and weight at most $M/3$. To make a common right flip possible one can pad every centre on a further $\lfloor M/3\rfloor$ bits with ones. We use this padding throughout. The remaining bits stay zero. The complement of every centre has zero on all these padding positions, so is at distance at least $\lfloor M/3\rfloor$ from every centre.

Put $f_k(b)=\max(0,1-4d_H(b,b^k)/h_0)$, with $d_H$ Hamming distance, and set
$$
 A_k=n_{A,v_{-a_k}},\quad C_k=\sum_b f_k(b)P_b,\qquad
 S=\sum_k L_{A_k}R_{C_k},\quad W=\exp(i\pi(S-J S J)),\quad
 U(a)=T W F_a W^*T^* .
$$
Here $L_H,R_H$ mean left and right multiplication on matrices. At most one $f_k$ is positive per b. The terms of S act on disjoint right blocks, so $\|S\|\le1$. Moreover $JSJ=\sum_k L_{C_k}R_{A_k}$ commutes with S. Although the $A_k$ generally fail to commute, each $A_k$ commutes with every $C_j$. The minus sign in the exponent compensates the anti-linearity of J. Thus $JWJ=W$. Both vacuum rows and columns are fixed by W. As in F15 the generator $T W P_0 W^*T^*$ is positive, J invariant and annihilates $\Omega$. In particular the full free-column assumption holds. This is one group of translations. Changing a never changes W.

On each designated vacuum column of positive particle number, including after the true modular action $B(s)X=\rho^{is/(2\pi)}X\rho^{-is/(2\pi)}$, both W and T are inert. Thus F15 (1) still gives error $1/M$ on calibrated single lines including superpositions, and $j/M$ for exterior degree j in $U(a)B(s)$ versus $B(s)U(ae^s)$ on the original calibration range. The flavour parity and CAR checks on $Z$ and $X$ are unchanged. A width or preparation error of size u in vector norm adds at most $2u$ to a two-unitary comparison. The argument makes no claim on uncalibrated vectors at the same energy.

## Forward and commutator bounds on all columns

For a product V let G be the set of individually used groups, of size at most L. Both V and its free forward image consist of group contractions there and packet fields or pairs with times in $[0,2e]$. In S replace each packet direction u by $(I-P_G^{(1)})u$, where $P_G^{(1)}$ projects onto the touched groups on one-particle space. Use $n_z=c^*(z)c(z)$ even for unnormalised z. The cost in operator norm is at most $2\sqrt{2L/M}$ by the CAR and disjoint right blocks. The modified S commutes with all group letters in G by evenness and disjoint support. Its commutator with a packet field or pair has norm at most $2(\epsilon+2L/M)$ since the altered scalar overlap changes by at most $2L/M$, and C fields commute with each A number. Telescope across packet letters. This gives
$$
 \|[S,V]\|\le4\sqrt{2L/M}+2L(\epsilon+2L/M)
$$
and the same for the free image.

For $JSJ$ set the left program bits in G to zero in the coefficient functions. The modified operator commutes exactly with every letter of V and its free image. Its distance to $JSJ$ is at most $8L/h_0$ by taking the maximum over b, since only the old and new active labels can contribute and each coefficient changes by at most $4L/h_0$. Hence $\|[JSJ,V]\|\le16L/h_0$. Integration of the exponential bounds $[W,V]$ and $[W^*,V]$ by
$$
 B_L=\pi\left(4\sqrt{2L/M}+2L(\epsilon+2L/M)+16L/h_0\right).
$$
This costs $O(\sqrt{L/M})$ for $L^3\le M/2$. Comparing with the free image costs at most $2B_L+\tau$, uniformly in $0\le a\le e$. For coherent words take the maximum over address blocks for one letter, then telescope L times. Address-only rotations are exact. Cap distance by one.

For $1\le a\le2$, the free-image commutator with Z equals in norm $[Z_{-a},V]$. Trimming its two fields on G costs at most $4\sqrt{2L/M}$ in the commutator. The remaining even product commutes with group letters there and costs at most $8L(\epsilon+2L/M)$ against packet letters by anticommuting through the two factors. Add twice the forward comparison error. The coherent bound follows again by telescoping and capping by two. The lower bounds for commutators hold on $\Omega$ itself by F15 Propositions 1–2 since the undressed backwards two-particle column still has exactly one A particle. The quiet sum is at most $M^{-11}$ and restoring the rotation costs $O(M^{-6})$ on the column.


## Which reverse experiments see it?

Write $B(a)=U(a)^*ZU(a)$. The inner W commutes past Z to error at most $2\pi\epsilon$ by the packet estimate with G empty. Since $JSJ$ commutes exactly with every $Z_{-a}$, we have
$$
 \|B(a)- e^{i\pi S} Z_{-a} e^{-i\pi S}\|\le d_0=\tau+2\pi\epsilon.
$$
On the zero program block the comparison operator is $Z_{-a}$. On centre $b^k$ it is $Q_k Z_{-a}Q_k$ for $Q_k=1-2A_k$. This flips just the A direction $v_{-a_k}$. Hence at the nearest grid point
$$
 \|Q_k Z_{-a}Q_k+Z_{-a}\|\le2\|v_{-a_k}-v_{-a}\|\le 2E_* M^{-8}.
$$
Every left approximant acts identically on both blocks, proving distance at least $1-d_0-E_*M^{-8}$. More explicitly, let $Y_k$ be right multiplication by the spin bit flip on the program positions of $b^k$ in the occupation basis. The two orders of $B(a)$ and $Y_k$ on o occupy the same final right column with opposite left amplitudes to the indicated errors. Thus
$$
 \|[B(a),Y_k]\Omega\|\ge 2-2(d_0+E_*M^{-8}+\|\Omega-o\|).
$$
The coherent minus probability is at least the square of half this bound if all compared operations, including the inverse and the right port, are available to the verifier. One **fixed** right operation Y flipping all bits gives the same lower bound on $|0\rangle\langle b^k|$ instead of $\Omega$ (set all non-program modes to vacuum), using the complement block. This also gives an operator-norm witness. The device has no need to learn a from the input state to define its generator.

Conversely, any fixed right unitary R acting on o gives a fixed distribution $p_b$ over the resulting program strings. On b, the change of the A field costs at most $2|\langle v_{-a_k},v_{-a}\rangle|$ for the active k, or zero if none. This follows by conjugating a creation operator with a phase on a single occupied mode. The integrated squared commutator of the comparison operator on o with R is at most
$$
 4\sum_{b:\,k(b)\ \mathrm{active}} p_b\int_1^2
 |\cos(\pi(a-a_{k(b)})/8)|^{2r}\,da=O(r^{-1/2}),
$$
using $\cos x\le e^{-x^2/2}$ on this range. Restoring the errors adds $O(d_0+\|\Omega-o\|)$ to the integral. No fixed right operation works uniformly on this reference. Even at a single cut, right preparations confined to fewer than $\lfloor M/3\rfloor-h_0/4$ occupied program bits have no signal from S. With probability p above that threshold the commutator on the reference is at most $2\sqrt p+2(d_0+\|\Omega-o\|)$. Thus using a low-particle verifier actually changes the operational conclusion.

## Resources and limits

The program uses M existing modes per side. The centre labels and grid points need $O(\log M)$ bits per entry. In an eigenmode spin ordering, preparing a centre uses $\Theta(M)$ bit changes, or simultaneous local flips with that much total work. A unitary changing just one group per step, even with coherent address control, increases maximum occupied program weight by at most one from vacuum per query. The stated obstruction to low-weight preparation applies also to these words. Centre states have free excitation energy between $\lfloor M/3\rfloor$ and $MeE_*$ in the dimensionless translation units, since every mode energy is between 1 and $eE_*$. This is a scale for the column, distinct from drive energy or routing time. On a right-only excitation the undressed translation is free. The standard-vector rotation may change a column energy by at most $2\|P_0\|\|T-I\|$. All program comparisons above concern trusted source ports.

For example, with programmable two-spin gates in a fixed occupation basis one can implement W by looping over the K centres and both sides. Compute the Hamming distance reversibly, turn the corresponding A mode into a single mode by at most d two-mode rotations and undo them after a number-controlled phase depending on that distance. The angle uses a known linear ramp with cutoff, so reversible counters and controlled bit phases suffice. The other side uses the negative angle. Fermionic swaps to bring two modes together cost $O(d)$ nearest-neighbour gates each way in a linear order. An intentionally loose bound per W is $O(Kd^3)$ adjacent bounded-arity pulses with $O(d)$ reusable clean workspace for counters and routing, where $d=2Mn$ per side. The loops act exactly as the exponential because the terms within each list have disjoint program supports. A change of single-particle basis can be compiled by $O(d^2)$ two-mode rotations. Free evolution and the common T can in any case use the [finite synthesis budget](../joint-network-limit/MODEL.md) for general unitaries. At norm cap J per scheduled gate, allow time $\pi/J$ for each local pulse in units with $\hbar=1$. For a serial sequence of H pulses at operator error at most $u/H$ each, the unitary error is at most u by telescoping. Charging that external timing and precision is essential. This construction improves the *forward error*, with costly control and verification. It supplies no reason to grant or withhold a compiler in an autonomous model.

## Relation to earlier work

I screened programmable processors, low-degree time bands, approximate inclusions, quantum influences, fermionic linear optics, collective observables, limited access and amplification, including web searches for recent preprints and indexed GitHub and Zenodo material on 29 December 2026. See the [independent search](SEARCH.md) and the [F15 source ledger](../joint-network-limit/ALGEBRA-SEARCH.md). The following ingredients are established.

* [Nielsen and Chuang, result on p. 2](https://arxiv.org/pdf/quant-ph/9703032) require orthogonal deterministic programs for distinct unitaries. Our centre states are orthogonal. [Approximate programmable quantum processors, §§I–II](https://arxiv.org/pdf/quant-ph/0510161) studies optimisation with process fidelity. Here an operator-norm bound includes arbitrary inputs *between* the centres, which is why a discontinuous decoder would be dangerous.
* [Berry et al., Lemma 3.6](https://arxiv.org/pdf/1312.1414) use oblivious amplitude amplification. The two-reflection calculation above applies that known idea to a field formed from anticommuting summands. [Nachtergaele, Sims and Young, Proposition 2.1](https://arxiv.org/pdf/1705.08553) gives disjoint even commutation. [Passive FLO stability, Claim 2.7](https://arxiv.org/pdf/2602.05058) controls a fixed particle sector. We use direct CAR bounds on all sectors.
* [Beckman et al., Theorem 7](https://arxiv.org/pdf/quant-ph/0102043) treats full semicausality of bipartite unitaries. [Banerjee et al., §3](https://arxiv.org/pdf/1603.02812) discuss restricted time bands and separating vectors. [Araki and Zsidó, Theorem 2.1](https://arxiv.org/pdf/math/0412061) uses an exact inclusion. These are different hypotheses from the norm of a restricted list over all columns.

The combination at issue is the matching cost over free-column interactions with one translation and a continuously separated reverse witness. No priority claim follows from the search. **Open.** Can the same rates hold when the right operation and the reference state must both be fixed across the whole window, or when one must produce the reverse signal by a low-cost physical transport process?
