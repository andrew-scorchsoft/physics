# How deep must Bob's circuit be?

Revision 2 · 28 December 2026. AI-assisted, no specialist review. Constants are absolute unless said otherwise, and most are not evaluated.

## Status

- **Revision 2.** On 27 December we claimed that a growing number of blocks alone rules out a signal with vanishing entanglement. This is false. Section 4 now bounds the largest block and gives the missing relative entropy argument. The lattice proof keeps every output, including at the boundary.

- One independent AI referee read the first version line by line and tried to break it ([REVIEW-SHALLOW.md](REVIEW-SHALLOW.md)). It found no error in any stated result.
- This version applies the referee's fixes. The rewritten passages (the block count in Theorem B, steps T1 to T4 of Proposition T with "Labels kept" and (7), and the small-$\operatorname{tr}E_b$ step for ancillas) were re-read line by line by a second independent AI referee, who found no error ([REVIEW-SHALLOW-2.md](REVIEW-SHALLOW-2.md)). That referee recomputed (8), Lemma N, the T2 map and the block construction with separate code ([shallow-code/review2/](shallow-code/review2/)). It asked for three routine sentences (boundary cubes, cluster placement, grid order), which are now added and have not been re-read. Steps T5 to T7 were not re-read in that round.
- Proposition T should be read as a written argument in which one referee found no error, not as a specialist-checked proof.
- The referee of the condensed paper also checked Lemma S.
- The bounds are asymptotic. The constants are far too large to say anything about devices of today's size.

## Setting

As in [SPIN.md](../counts/SPIN.md) and [JOINT.md](JOINT.md). There are $n$ Bell pairs. Alice reports $Y_a=J_a+sZ$ with $Z\sim N(0,1)$. $K$ is the least expected relative entropy to a single local model, in bits. The count noise is $s=c_0n^{1/4}$ with $c_0>0$ fixed. Bob's effect, transposed onto Alice's qubits, is $E_b$, so $\Pr(\cdot,b)=2^{-n}\operatorname{tr}(\cdot\,E_b)$. $\tau$ is normalised trace.

**Bob's circuit class.** For each question he applies a unitary circuit $U$ to his $n$ qubits and measures all of them. There are no ancillas, no mid-circuit measurements and no feedback. All classical processing of the $n$ output bits is allowed, and so is a random choice of circuit. Transposing the circuit does not change its depth or layout, so $E_b=U^\dagger|b\rangle\langle b|U$ with $U$ in the same class.

## Results

| | Statement | Status |
|---|---|---|
| 1 | One dimension, depth $d=o(\sqrt n)$: $K\to0$ (discard strips) | PROVED, given JOINT |
| 2 | Theorem A: for shallow circuits, a modular $J_x$ and a modular $J_z$ cannot both be sharp | PROVED |
| 3 | Theorem B: $D$-dimensional lattice, depth $d=o\big((n/\ln^2n)^{1/D}\big)$: $K\to0$ | PROVED |
| 4 | Theorem B: any connectivity, two-qubit gates, $2^{10d}=o(\sqrt n/\ln n)$: $K\to0$. So depth at least about $\frac1{20}\log_2n$ is needed | PROVED |
| 5 | Results 3 and 4 survive $o(\sqrt M)$ clean ancillas on a lattice and $o(\sqrt n/2^{10d})$ with arbitrary layout | PROVED (short extension) |
| 6 | The same limits with unlimited clean ancillas, still without feedback | CONJECTURE |
| 6a | Lemma S: Clifford circuits of any depth, any ancillas, no feedback, Alice asking $x$ or $z$: exact local model for every $s\ge0$ | PROVED by the referee, probably KNOWN |
| 7 | At $s\le0.005\,n^{1/4}$, $O(\log M)$ ebits per cut and LOCC between $M$ blocks give $\liminf\mathrm{CHSH}\ge2.05$ for fixed or slowly growing $M$ | PROVED |
| 8 | Entanglement of vanishing robustness does not help if every block has size $o(n)$ | PROVED, given JOINT |
| 9 | Constant quantum depth with measurement, fast feedback and many ancillas | KNOWN components, combined circuit still to check |
| 10 | For any Bob, $\limsup_nK\le C(1+c_0^4)e^{-8c_0^4}$ | PROVED |

"Proved" means that a complete written argument is below. See Status for who has read it. Results 2 to 5 do not use JOINT, apart from its Lemmas 3 and 5, which are short general inequalities.

**Practical meaning.** Take $n$ qubits, no spare qubits and no feedback. A violation that survives as $n$ grows then needs depth at least of order

- $n/\ln^2n$ on a line,
- $\sqrt n/\ln n$ on a square grid,
- $\ln n$ with all-to-all gates.

An ordinary light-cone argument does not give this. Every output bit may be read, and classical post-processing can add up all $n$ of them. For one axis, depth one plus classical addition already gives the count modulo anything. The obstacle is needing two incompatible modular counts.

Mid-circuit measurement, fast nonlocal classical control and many ancillas may allow constant quantum depth on a nearest-neighbour grid. Section 5 describes the proposed circuit.

## 1. The strip argument on a line

**Theorem 1 (PROVED, given JOINT).** On a line, if $d=o(\sqrt n)$ then $K\to0$ at $s=c_0n^{1/4}$.

*Proof.* Cut the line into $M$ equal groups separated by strips of $2d$ qubits, the widest a product argument needs. Write Alice's sharp count as $X_G+X_S$, with $X_S$ from the strips. Compare the true law of $(X_G+X_S+sZ,b)$ with that of $(X_G+sZ,b)$. Couple them on the same $(X_G,X_S,b)$. By the shift bound in JOINT,
$$H^2\le\mathbb E X_S^2/(4s^2)=2dM/(16s^2).$$
Only the marginal law of $X_S$ enters. Its correlation with $b$ does no harm.

The second law involves only $\operatorname{tr}_SE_b$. For $O_1,O_2$ on different groups, $UO_1U^\dagger$ and $UO_2U^\dagger$ have disjoint supports. So their product has a product expectation in $|b\rangle$. Hence $\operatorname{tr}_SE_b$ is a product operator across groups. It is separable, and JOINT applies with blocks of size $n/M$. It gives a local model with $H^2\le C(c_0)[e^{-cM}+o(1)]$, where Alice's strip spins are simply absent. That model does not depend on the other party's question, because it is JOINT's model for a legal experiment. Let $M\to\infty$ so slowly that $dM/\sqrt n\to0$. JOINT's Lemma 5 turns the Hellinger bound into relative entropy. $\square$

**Two traps.**

- FALSE: "the same proof works with ancillas in $|0\rangle$". The effect then contains $\langle0|$ on the strip ancillas. That projection can entangle the groups. A chain of ancilla Bell pairs with Bell measurements does so at constant depth and any distance.
- The proof fails for $D\ge2$. Strips hold at least of order $n^{1-1/D}\ge\sqrt n$ qubits, so their count noise is not small against $s^2$.

The next two sections replace it.

## 2. Two modular counts cannot both be sharp

**Light cones.** For a set $X$ of input wires, $N_f(X)$ is the set of output wires in its forward cone. For a set of output wires, $N_b$ is the backward cone. So $UO_XU^\dagger$ is supported on $N_f(X)$ and $U^\dagger O_XU$ on $N_b(X)$. On a lattice each grows a set by distance $d$. For two-qubit gates of any layout each multiplies the size by at most $\ell=2^d$.

**Blocks.** Choose *clusters* $I'_1,\dots,I'_M$ of input wires. Put $I_i=N_bN_fN_bN_f(I'_i)$ and require the sets $N_f(I_i)$ to be disjoint.

For $\xi\in\mathbb R^3$ let $A_\xi=e^{i\xi\cdot J}=g_\xi^{\otimes n}$, and let $\chi_b(\xi)=\langle b|UA_\xi U^\dagger|b\rangle$. Let $\gamma\in[0,2\pi)$ be the rotation angle of $g_\xi g_{\xi'}g_\xi^{-1}g_{\xi'}^{-1}$. Then
$$\sin(\gamma/4)=\sin(|\xi|/2)\sin(|\xi'|/2)\sin\angle(\xi,\xi').$$
So $0.9|\xi\times\xi'|\le\gamma\le1.1|\xi\times\xi'|$ for small vectors.

**Theorem A (PROVED).** Let $t_i=\gamma\sqrt{|I_i'|}\le1$ and $|\xi|^2,|\xi'|^2\le0.01\,t_i$ for every $i$. For $b$ uniform on $\{0,1\}^n$,
$$\mathbb E_b\,|\chi_b(\xi)\chi_b(\xi')|^2\le\exp\Big(-c_1\sum_i t_i\Big),\qquad c_1=3.7\times10^{-4}.$$

**The clusters must be large.** Since $\gamma\le1.1|\xi||\xi'|\le0.011\,\gamma\sqrt{|I_i'|}$, the hypotheses can hold only if $|I_i'|\ge(1/0.011)^2\approx8.3\times10^3$. Below that size the theorem is vacuous.

**Step 1. Decoupling.** Fix a block and drop its index. Let $W_\xi=UA_\xi U^\dagger$ and let $W_I=UA_{\xi,I}U^\dagger$ be the part from inputs in $I$. Define

- $\mathrm{int}$: the outputs whose backward cone lies in $I$,
- $e=N_f(I)\cap N_f(I^c)$, so $N_f(I)=\mathrm{int}\sqcup e$ (outputs with an empty cone do not occur),
- $P$: the projector on $|b_{\rm int}\rangle$, and $\varepsilon_\xi(b)=1-\|PW_\xi|b\rangle\|^2$.

$W_{I^c}$ acts off $\mathrm{int}$, so also $\varepsilon_\xi=1-\|PW_I|b\rangle\|^2$. The operator $W_\xi^\dagger P_iW_\xi$ is supported in $N_f(I_i)$. These sets are disjoint and $|b\rangle$ is a product state. Hence
$$|\chi_b(\xi)|^2\le\langle b|W_\xi^\dagger\prod_iP_iW_\xi|b\rangle=\prod_i(1-\varepsilon_{\xi,i}(b)),\tag{1}$$
and $\varepsilon_{\xi,i}$ depends only on the bits of $b$ in $N_f(I_i)$.

**Step 2. Repairing the edge.** Let $\rho_e$ be the reduced state on $e$ of $W_I|b\rangle$. The operator $W_I^\dagger O_eW_I$ is supported in $e^*:=N_fN_b(e)\supseteq e$. So $\rho_e$ depends only on $b_{e^*}$. Let $\theta$ be a leading eigenvector of $\rho_e$, chosen as a function of $b_{e^*}$ only. Let $Y$ be a unitary on $e$ with $Y\theta=|b_e\rangle$, again fixed by $b_{e^*}$. Put $K_\xi=YW_I$ and $\kappa=\langle b|K_\xi|b\rangle$. Then
$$|\kappa|^2\ge1-3\varepsilon_\xi .\tag{2}$$
Indeed $PW_I|b\rangle=|b_{\rm int}\rangle\otimes\chi$ up to untouched wires, with $\|\chi\|^2=1-\varepsilon$ and $\rho_e\ge|\chi\rangle\langle\chi|$. The top eigenvalue is at least $1-\varepsilon$ and the others are at most $\varepsilon$. With $x=|\langle\hat\chi|\theta\rangle|^2$ this gives $1-\varepsilon\le x+\varepsilon$. So $|\kappa|^2=(1-\varepsilon)x\ge(1-\varepsilon)(1-2\varepsilon)$.

Consequently $\|K_\xi b-\kappa b\|$ and $\|K_\xi^\dagger b-\bar\kappa b\|$ are at most $\sqrt{3\varepsilon_\xi}$. Write $K,K'$ for $\xi,\xi'$ and $\delta=\varepsilon_\xi+\varepsilon_{\xi'}$.

**Step 3. The commutator.** Let $Z=N_f(I')$ (output wires). Then $Z\cap e^*=\emptyset$. Suppose instead that $o\in Z\cap N_fN_b(e)$. Then some input $x\in N_b(o)$ feeds some $e'\in e$. So $e'\in N_fN_bN_f(I')$ and $N_b(e')\subseteq I$. This contradicts $e'\in N_f(I^c)$.

Write $W=W_I^\xi$, $W'=W_I^{\xi'}$. Then
$$C:=KK'K^\dagger K'^\dagger=\underbrace{Y(WY'W^\dagger)}_{E_1}\;U\,g_\omega^{\otimes I}U^\dagger\;\underbrace{(W'Y^\dagger W'^\dagger)Y'^\dagger}_{E_2},$$
where $g_\omega$ is the one-spin commutator, a rotation by $\gamma$ about some axis $\hat n$. $E_1,E_2$ act on $e^*$ and are fixed by $b_{e^*}$.

Let $J=\hat n\cdot J^{I'}$, $k=|I'|$ and $h(x)=\max(-1,\min(1,2x/\sqrt k))$. Put $T=Uh(J)U^\dagger$, which is supported on $Z$. It commutes with $E_1$, $E_2$ and $Ug_\omega^{\otimes I}U^\dagger$, so $[T,C]=0$ exactly.

*Averaging over $b_Z$ with the other bits fixed.* This is a normalised partial trace over $Z$. For $v$ acting on $I'$, the operator $UvU^\dagger$ is supported on $Z$, so the partial trace is unchanged by conjugation with it. Average over all $v$. For any function $H$ on $I'$, with $\mathrm{sh}=I\setminus I'$,
$$\operatorname{tr}_Z[U(g_\omega^{\otimes\rm sh}\otimes H)U^\dagger]=\tau(H)\operatorname{tr}_Z[Ug_\omega^{\otimes\rm sh}U^\dagger].$$
So there is one number $q$ with $|q|\le1$ such that
$$\mathbb E_Z\langle b|C|b\rangle=q\,\tau(e^{i\gamma J}),\quad\mathbb E_Z\langle b|TC|b\rangle=q\,\tau(h(J)e^{i\gamma J}),\quad\mathbb E_Z\langle b|T|b\rangle=\tau(h(J))=0.\tag{3}$$

*Size.* Put $X=2J/\sqrt k$, so $\mathbb EX^2=1$ and $\mathbb EX^4\le3$. Since $\min(|x|,x^2)\ge x^2-x^4/4$, we have $\mathbb E|X|\min(1,|X|)\ge\frac14$. With $t=\gamma\sqrt k\le1$ and $|\sin y-y|\le|y|^3/6$,
$$|\tau(h(J)e^{i\gamma J})|=\tau(h(J)\sin\gamma J)\ge t/8-0.048\,t^3\ge0.07\,t.\tag{4}$$

**Step 4. Commutator against defects.** Let $r=Kb-\kappa b$ and $r'=K'b-\kappa'b$. Then $(KK'-K'K)b=(K-\kappa)r'-(K'-\kappa')r$. Also $KK'-K'K=(C-1)K'K$. Let $\eta=\|[K^\dagger,T]b\|$ and similarly $\eta'$. Moving $T$ to the left vector,
$$|\langle b|T(C-1)K'K|b\rangle|\le(\sqrt{3\varepsilon}+\eta)\sqrt{3\varepsilon'}+(\sqrt{3\varepsilon'}+\eta')\sqrt{3\varepsilon}\le4.5\,\delta+\tfrac12(\eta^2+\eta'^2).$$
Next, $\|K'Kb-\kappa\kappa'b\|\le\sqrt{3\varepsilon}+\sqrt{3\varepsilon'}$. Also $\|(C^\dagger-1)b\|\le2(\sqrt{3\varepsilon}+\sqrt{3\varepsilon'})+3\delta$, and $T$ commutes with $C$. So replacing $K'K$ by $\kappa\kappa'$ costs at most $12\delta+3\delta\sqrt{6\delta}\le22.4\,\delta$. Replacing $|\kappa\kappa'|\ge1-3\delta$ by one costs $6\delta$. Altogether
$$|\langle b|T(C-1)|b\rangle|\le33\,\delta(b)+\tfrac12(\eta^2+\eta'^2).\tag{5}$$

*The commutator with $T$.* $Y$ acts off $Z$. So $|[K^\dagger,T]|^2$ equals $U|[A_{\xi,I'}^\dagger,h(J)]|^2U^\dagger$, which is supported on $Z$. Its average over $b_Z$ is the normalised trace. Rotating $J$ by $A_\xi$ turns the axis $\hat n$ by at most $|\xi|$. A scalar function with Lipschitz constant $L$ is $L$-Lipschitz in Hilbert–Schmidt norm. Hence $\mathbb E_Z\eta^2\le\big(\frac2{\sqrt k}\cdot|\xi|\frac{\sqrt k}2\big)^2=|\xi|^2$.

**Step 5. Conclusion.** Average (5) over $b_Z$ and use (3), (4):
$$0.07|q|t\le33\,\mathbb E_Z\delta+\tfrac12(|\xi|^2+|\xi'|^2)\le33\,\mathbb E_Z\delta+0.01t .$$
If $|q|\ge\frac12$ then $\mathbb E_Z\delta\ge7.5\times10^{-4}t$. If $|q|<\frac12$ then $\frac12\le\mathbb E_Z|1-\langle C\rangle|\le2\sqrt{6\mathbb E_Z\delta}+3\mathbb E_Z\delta$, so $\mathbb E_Z\delta\ge0.009\ge0.009t$. Either way $\mathbb E_b\delta_i\ge7.5\times10^{-4}t_i$.

By (1), $|\chi_b(\xi)\chi_b(\xi')|^2\le\prod_i(1-\varepsilon_{\xi,i})(1-\varepsilon_{\xi',i})\le\prod_i(1-\delta_i/2)$. The $\delta_i$ depend on disjoint sets of bits, so they are independent. Take expectations. $\square$

**Why this beats strips.** Each block of $n/M$ qubits must lose about $t_i\sim|\xi\times\xi'|\sqrt{n/M}$. The $M$ losses add, giving $|\xi\times\xi'|\sqrt{Mn}$. At the relevant scale $|\xi|\sim n^{-1/4}$ this is $\sqrt M$. The edges may be repaired in any way at all, however wide they are. The repair depends only on nearby bits. The phase it must cancel depends on far bits, through $J_{\hat n}$ of the interior.

**Choice of blocks.**

- *$D$-dimensional cube of $n$ qubits.* Use cubes of side $\ell_0\ge20Dd$, with $I'$ the cube less a margin $5d$. Then $|I'|\ge\frac12\ell_0^D$, and any $M\lesssim n/(20Dd)^D$ is possible.
- *Any connectivity.* Two inputs conflict if their five-step sets $N_fN_bN_fN_bN_f$ meet. Each input has at most $\ell^{10}$ conflicts. So greedily we get clusters of any size $k$ with $M\ge n/(k\ell^{10})-1$.

## 3. From Theorem A to a local model

For general effects let $\chi_b(\xi)=\operatorname{tr}(E_bA_\xi)/\operatorname{tr}E_b$. Give $b$ its true weight $p_b=2^{-n}\operatorname{tr}E_b$.

**Tube property.** For all fixed $R_0,\rho>0$ and all large $n$, the following holds except on a set of $b$ of weight at most $n^{-10}$. There is no pair $\xi,\xi'$ with $|\xi|,|\xi'|\le R_0n^{-1/4}$, $|\xi\times\xi'|\ge\rho/\sqrt n$ and $|\chi_b(\xi)|,|\chi_b(\xi')|\ge n^{-10}$.

**Proposition T (PROVED).** If Bob's measurements have the tube property uniformly, then $K\to0$ at every fixed $c_0$, and hence for all $s\ge c_0n^{1/4}$.

**Theorem B (PROVED).** $K\to0$, uniformly over circuits and questions, if

- the layout is a $D$-dimensional cube with $D$ fixed and $d^D\ln^2n/n\to0$, or
- the layout is arbitrary and $2^{10d}\ln n/\sqrt n\to0$.

*Proof of B from T and A.* The function $\chi_b$ is $n$-Lipschitz. So check pairs on a grid of mesh $n^{-20}$, with $|\xi\times\xi'|\ge\rho/(2\sqrt n)$. There are $n^{O(1)}$ pairs. By Markov we need $c_1\sum_it_i\ge C\ln n$.

*Lattice.* Choose clusters only in complete cubes and retain all output bits. The product bound (1) uses just the chosen clusters and holds for the full string $b$. Boundary cubes occupy a vanishing fraction since the cube side is $o(n^{1/D})$. Use cubes of $\max\big((20Dd)^D,\,C(R_0^2/\rho)^2\big)$ qubits, up to a constant factor. So $M\asymp n/\max\big(d^D,C(R_0^2/\rho)^2\big)$, and $M/\ln^2n\to\infty$. Then $t_i\ge c\rho/\sqrt M$, so $\sum t_i\ge c\rho\sqrt M\gg\ln n$. Also $t_i\le CR_0^2/\sqrt M\le1$ for large $n$. The condition $|\xi|^2\le R_0^2/\sqrt n\le0.01t_i$ holds because each block has at least $C(R_0^2/\rho)^2$ qubits.

*Arbitrary.* Take clusters of a fixed size $k\ge C(R_0^2/\rho)^2$. Then $t_i\ge c\rho\sqrt{k/n}\ge100R_0^2/\sqrt n$ as needed. And $\sum t_i\ge cM\rho\sqrt{k/n}\ge c'(k,\rho)\sqrt n/2^{10d}\gg\ln n$. $\square$

**Lower bounds on depth.** By uniformity, for each $\delta,c_0$ there is $c>0$ such that $K\ge\delta$ at $s=c_0n^{1/4}$ and $n$ large forces $d\ge c\,(n/\ln^2n)^{1/D}$ on a lattice. For arbitrary layout it forces $d\ge\frac1{20}\log_2n-\frac1{10}\log_2\ln n-C$. The factor $\frac1{20}$ is not optimised. The constant $C$ is very large, because Proposition T uses clusters whose fixed size is a high power of its parameter $A$.

### Proof of Proposition T

**Parameters.** $A$ is large, $\lambda=A^{-C_*}$ with $C_*$ a large absolute constant, $\tau_0=\lambda n^{-1/4}$ and $R=A/s$. Send $n\to\infty$ first, then $A\to\infty$. $o(1)$ refers to the first limit. "Small" means vanishing in the double limit, uniformly over Bob.

**T1. A gentle look at all three components.** Let $G\ge0$ be smooth, radial, supported in the unit ball, with $\int G^2=(2\pi)^{-3}$. Let $\hat g(\eta)=\tau_0^{-3/2}G(\eta/\tau_0)$ and
$$N_c=\int\hat g(\eta)e^{-i\eta\cdot c}e^{i\eta\cdot J}d\eta,\qquad c\in\mathbb R^3 .$$
$N_c$ is self-adjoint. By Plancherel, for every $X$,
$$\int N_cXN_c\,dc=\int w(\eta)\,e^{i\eta\cdot J}Xe^{-i\eta\cdot J}d\eta,\qquad w=(2\pi)^3\hat g^2 .$$
So $\int N_c^2dc=I$, and the look acts on Alice's count as a small random rotation with an isotropic law. For the spectral projections of $J_a$ the right side commutes with $J_a$. The twirled projection is diagonal in $m$ within each spin-$j$ sector, but its entries depend on $j$. So the latent variable is the pair $(j,m)$, a refinement of Alice's sharp count. Given $(j,m)$, the new count $m'$ comes from a stochastic kernel $\mathsf K_j(m'|m)$ that never involves $b$. This couples the two counts with the same $b$, as in JOINT step 1. Its mean square shift is $\int w\,\tau\big((J_a-e^{i\eta J}J_ae^{-i\eta J})^2\big)\le\tau_0^2n/4$. The cost is $H^2\le\lambda^2/(16c_0^2)$, small. The label $c$ has density $\tau(N_c^2)$, the same for all of Bob's questions.

**T2. Moments.** Let $D_a=J_a-c_a$. For each $p$,
$$\int dc\,\tau\big(|D_{a_1}\cdots D_{a_p}N_c|^2\big)\le C_p(\lambda)\,n^{p/2},\tag{6}$$
and for $p=1$ the bound is $C\sqrt n(\lambda^2+\lambda^{-2})$.

*Proof.* Write $N_c=\int e^{-i\eta\cdot c}F(\eta)\,d\eta$ with $F=\hat gA_\eta$. Integrating by parts, $D_aN_c$ corresponds to $J_aF+i\partial_aF$. Also $\partial_aA_\eta=i(\mathcal JJ)_aA_\eta$, where $\mathcal J(\eta)=\int_0^1e^{u\,\mathrm{ad}(\eta)}du$ is a real matrix with bounded derivatives and $\mathcal J(0)=1$. So if $F=\Phi(\eta)A_\eta$, with $\Phi$ a polynomial in $J$ whose coefficients depend on $\eta$, then $D_a$ sends
$$\Phi\ \longmapsto\ [J_a,\Phi]+\Phi\,((1-\mathcal J)J)_a+i\,\partial_a\Phi .$$

*Weights.* Consider terms
$$\Phi=\tau_0^{-3/2-l}\,H(\eta/\tau_0)\;\eta^\beta\;\alpha(\eta)\;m(J),$$
with $H$ smooth and supported in the unit ball, $|\beta|=r$, $\alpha$ smooth with bounded derivatives, and $m$ a monomial of degree $k$. Give such a term the weight $\frac l4-\frac r4+\frac k2$. Since $\tau(|m(J)|^2)\le C_kn^k$, a term of weight $w$ satisfies $\int d\eta\,\tau(|\Phi A_\eta|^2)\le C(\lambda)n^{2w}$.

*Induction.* Claim: after $p$ steps $\Phi$ is a finite sum of such terms, each of weight at most $p/4$. The number of terms and their constants depend only on $p$. For $p=0$, $\Phi=\hat g$ has weight $0$. For the step, take each piece of the map in turn.

- $[J_a,m(J)]$ is a sum of monomials of the same degree. The weight does not rise.
- $1-\mathcal J=\sum_c\eta_c\alpha_c(\eta)$ with $\alpha_c$ smooth. So the second piece raises $r$ and $k$ by one each. The weight rises by $\frac14$.
- $\partial_a$ on $H$ raises $l$ by one: weight up by $\frac14$. On $\eta^\beta$ it lowers $r$ by one: weight up by $\frac14$. On $\alpha$ it changes nothing.

This proves the claim. Plancherel in $c$ gives (6). For $p=1$ the two surviving terms are $\hat g\,(1-\mathcal J)J$, with norm squared at most $C\tau_0^2n$, and $\partial\hat g$, with norm squared $C\tau_0^{-2}$. $\square$

*With a small rotation.* For $|\xi|\le R$ let $\mathcal R$ be the rotation matrix of $A_\xi$. Then
$$D_aA_\xi N_c=A_\xi\big[D_a+((\mathcal R-1)J)_a\big]N_c .$$
The entries of $\mathcal R-1$ are $O(R)=O(An^{-1/4}/c_0)$, so the extra term also has weight $-\frac14+\frac12=\frac14$. Left multiplication by $J$ keeps the class of terms above. So (6) holds with $A_\xi N_c$ in place of $N_c$, with constants depending also on $A$ and $c_0$.

**Labels kept.** $N_c$ commutes with the total spin $\hat\jmath$. In sector $j$, $\sum_aD_a^2\ge\big(|c|-\sqrt{j(j+1)}\big)^2$. With (6) for $p=1$ and the moments of $J^2/n$, the labels outside $\sqrt n/A\le|c|\le A\sqrt n$ have small total weight. We ignore them. On the labels kept, the sectors with $j<\sqrt n/(2A)$ force $|D|\ge c\sqrt n/A$. By (6) and Markov they have weight $O(n^{-p/2})$ for every $p$. So we may also assume $j\ge\sqrt n/(2A)$. Let $u=c/|c|$ and $\hat\nu=\hat\jmath-u\cdot J\ge0$. The identity $(\hat\jmath+\frac12-u\cdot J)(\hat\jmath+\frac12+u\cdot J)=J_1^2+J_2^2+\frac14$ has $J_{1,2}=D_{1,2}$ across $u$. On the spectral part $u\cdot J\ge\sqrt n/(2A)$ it gives $\hat\nu+\frac12\le C A(D_1^2+D_2^2+1)/\sqrt n$. Powers of $D_1^2+D_2^2$ expand into words covered by (6). The other part has $|D_u|\ge\sqrt n/(2A)$, so by (6) and Markov its weight is $O(n^{-p/2})$ for every $p$. There $\hat\nu\le n$. So
$$\int dc\,\tau(N_c\hat\nu^pN_c)\le C_p(\lambda,A)\quad\text{for all }n.\tag{7}$$

**T3. One oscillator.** Map $V_j$ to Fock space by $|j,m\rangle_u\mapsto|\nu=j-m\rangle$, and let $S$ be the resulting isometry. Let $[x,p]=i$, $q_1=\sqrt{\hat\jmath}\,x$, $q_2=\sqrt{\hat\jmath}\,p$, and for $\xi\in\mathbb R^3$
$$X_\xi=(\xi\cdot u)\hat\jmath+\xi_1q_1+\xi_2q_2 .$$
*One space for both operators.* Let $\bar J_\xi=SJ_\xi S^\dagger$. It acts on Fock space, it is bounded in each sector, and it vanishes on the levels $\hat\nu>2\hat\jmath$ outside the range of $S$. The law of $J_a$ in $\psi$ is the law of $\bar J_a$ in $S\psi$. For $|\xi|=1$ and **every** $\varphi$ in the domain,
$$\|(\bar J_\xi-X_\xi)\varphi\|\le C\|(\hat\nu+1)\varphi\|+C\|\hat\jmath^{-1/2}(\hat\nu+1)^{3/2}\varphi\|.\tag{8}$$

- *On levels $\nu\le2j$.* $J_u$ becomes $j-\hat\nu$ and $J_+$ becomes $\sqrt{2j-\hat\nu}\,a$, while $q_+=\sqrt{2j}\,a$. Use $|\sqrt{2j-\nu}-\sqrt{2j}|\le\nu/\sqrt{2j}$. The adjoint is the same, and at the edge $\nu=2j$ both sides of (8) are of the same order.
- *On levels $\nu>2j$.* $\bar J_\xi=0$ and $\|X_\xi\varphi\|\le j\|\varphi\|+C\sqrt j\,\|(\hat\nu+1)^{1/2}\varphi\|\le C\|(\hat\nu+1)\varphi\|$.

So leakage out of the range needs no separate estimate.

*Kicks.* $e^{i\theta X_a}$ is a phase times a displacement of the oscillator by $O(|\theta|\sqrt{\hat\jmath})$. Hence
$$\|(\hat\nu+1)^{m}e^{i\theta X_a}\varphi\|\le C_m\big\|(1+|\theta|\sqrt{\hat\jmath})^{2m}(\hat\nu+1)^m\varphi\big\|.$$

*Comparison.* Apply JOINT's Lemma 3 on Fock space with $X=\bar J_a$, $X'=X_a$ and $\omega=\sum_b\omega_{b,c}$, where $\omega_{b,c}=2^{-n}SN_cE_bN_cS^\dagger$. The operator $X_a$ is unbounded. The proof of the lemma still holds, since Duhamel's formula is used only on vectors with finite moments of $\hat\nu$. There $\theta$ is Gaussian of size $1/s$, so $\theta^2\hat\jmath$ has bounded moments. By (7), (8), the lower bound on $j$ and Cauchy–Schwarz, the cost is $H^2\le C(\lambda,A,c_0)/s^2+$ small. From now on Alice's outcome is $X_a+sZ$ in the positive operators $\omega_{b,c}$.

**T4. Phase-space functions.** For fixed $j$ let $W(q)$, $q\in\mathbb R^2$, be the Wigner function of $\omega_{b,c}$ for the pair $[q_1,q_2]=ij$. Put it on the plane $ju+q$ in $\mathbb R^3$, sum over $j$, and convolve with $N(0,s^2I_3)$. Call the result $V_{b,c}(T)$. It is real and may be negative. Two exact facts:

- the marginal of $V_{b,c}$ along $a$ is the law of $(X_a+sZ,b)$ given $c$;
- $\sum_bV_{b,c}=V_c$ does not depend on Bob's question, because $\sum_bE_b=I$.

**Lemma N.** For an effect in sector $j$, $\|W*N(0,vI_2)\|_{L^1}\le\max(1,j/(2v))\operatorname{tr}\omega$.

*Proof.* The value at $q$ is $\operatorname{tr}\omega\mathcal K(q)$, where $\mathcal K(q)$ is a displaced copy of $\mathcal K_0\propto r^{\hat\nu}$ with $r=(v'-\frac12)/(v'+\frac12)$ and $v'=v/j$. Displacements average $|\mathcal K_0|$ to a multiple of the identity. So the bound is $\|\mathcal K_0\|_1/\operatorname{tr}\mathcal K_0=(1-r)/(1-|r|)$. This is $1/(2v')$ for $v'<\frac12$ and $1$ otherwise. $\square$

So $\|V_{b,c}\|_1\le\operatorname{tr}\omega_{b,c}\max(1,\hat\jmath/(2s^2))$. *Tails.* Let $\Lambda=\lambda^{-1.05}n^{1/4}$ and $B_c=\{|T-c|\le\Lambda\}$. Claim: the part of $\int|V_{b,c}|$ outside $B_c$, summed over $b$ and integrated over $c$, is at most $C(A,c_0)\lambda^{0.1}+o(1)$ from sectors $j\le A\sqrt n$, with $C(A,c_0)$ a power of $A$. The sectors $j>A\sqrt n$ are dealt with in T6.

- $|V_{b,c}(T)|\le\operatorname{tr}\omega_{b,c}|\mathcal K|(T)$, and $|\mathcal K_0|\propto|r|^{\hat\nu}$ is a thermal state up to its trace. So $|V_{b,c}|$ is at most $\max(1,\hat\jmath/2s^2)$ times the density of an honest reading $T^+$.
- In the plane, $T^+$ equals $q$ plus Gaussian noise. The noise variance is $(j/2)(1+|r|)/(1-|r|)$, which is $j^2/(4s^2)$ if $s^2<j/2$ and $s^2$ otherwise. Along $u$, $T^+$ is $j$ plus noise of variance $s^2$.
- In the state, $j-|c|=\hat\nu+D_u$, and $q_i$ equals $D_i$ up to the error in (8). By (6) with $p=1$, (7) and (8), $\mathbb E|T^+-c|^2\le C\sqrt n\,(\lambda^{-2}+A^2/c_0^2+c_0^2)+C(\lambda,A,c_0)$.
- By Chebyshev the mass outside $B_c$ is at most $C(A/c_0^2+1)$ times this over $\Lambda^2=\lambda^{-2.1}\sqrt n$.

**T5. Smoothing that makes them positive.** Put $\kappa_1=\lambda$ and $\rho=2\kappa_1/A$, and use the tube property with radius $2R$. For a typical $b$ let $\mathcal S_b$ be the set of $|\xi|\le2R$ with $|\chi_b(\xi)|\ge n^{-10}$. Let $R_1$ be the greatest length in $\mathcal S_b$, attained in direction $e$. Every $\xi\in\mathcal S_b$ has $|\xi\times e|\le\rho/(\sqrt nR_1)$. Define a covariance:

- if $R_1^2\ge\rho/\sqrt n$: $\Sigma_b=v_\parallel ee^T+v_\perp(1-ee^T)$, $v_\parallel=\kappa_1/R_1^2$, $v_\perp=\kappa_1nR_1^2/\rho^2$;
- otherwise, and for atypical $b$: $\Sigma_b=\frac12A\sqrt n\,I$.

Then $v_\perp\ge v_\parallel$ and $v_\parallel v_\perp=\frac14A^2n$. On $\mathcal S_b$, $\xi\cdot\Sigma_b\xi\le2\kappa_1$. The largest eigenvalue is at most $v_{\max}=CA^4\sqrt n/(c_0^2\kappa_1)$.

*Positivity.* Let $\tilde V_{b,c}$ be $V_{b,c}*N(0,\Sigma_b)$ with only sectors $j\le A\sqrt n$ kept. Fix $T$ and $j$. As a function of $q$, the density $N_{\Sigma_b}(T-ju-q)$ is a Gaussian whose inverse covariance is $\Sigma_b^{-1}$ compressed to the plane. By interlacing its determinant is at most $1/(v_\parallel v_\perp)$. So its covariance has determinant at least $\frac14A^2n\ge(j/2)^2$. A Gaussian allowed by the uncertainty relation is a mixture of Wigner functions of pure Gaussian states. Its integral against $W$ is therefore nonnegative. Hence $\tilde V_{b,c}\ge0$ exactly.

**T6. The smoothing changes little.** Claim: $\sum_b\int dc\,\|V_{b,c}-\tilde V_{b,c}\|_1$ is small.

Dropping sectors $j>A\sqrt n$ costs at most $\mathbb E[\max(1,j/2s^2);j>A\sqrt n]$, small by Lemma N. Atypical $b$ cost at most $n\cdot n^{-10}$. Outside the box use T4 for $V$. For $\tilde V$ add the independent Gaussian with covariance $\Sigma_b$ to $T^+$. Its variance is small against $\Lambda^2$, since $v_{\max}/\Lambda^2\le C(A,c_0)\lambda^{1.1}$.

Inside the box $\|\cdot\|_{L^1}\le|B_c|^{1/2}\|\cdot\|_{L^2}$. Let $F(\xi)=\operatorname{tr}(\omega_{b,c}e^{iX_\xi})$. The Fourier transform of $V-V*N(\Sigma_b)$ is $F(\xi)e^{-s^2\xi^2/2}(1-e^{-\xi\cdot\Sigma_b\xi/2})$, and $|F|\le\operatorname{tr}\omega_{b,c}$. Split the $\xi$ integral.

1. $|\xi|>R$. This gives at most $C(\Lambda/s)^{3/2}e^{-A^2/4}\operatorname{tr}\omega_{b,c}$. Small, as $\lambda$ is a power of $A$.
2. $|\xi|\le R$ and within $3\tau_0$ of $\mathcal S_b$. The last factor is at most $2\kappa_1+9\tau_0^2v_{\max}\le C(A,c_0)\lambda$, with $C(A,c_0)$ polynomial in $A$, of degree independent of $C_*$. In units $n^{-1/4}$ this region has volume at most $CA(\rho^{3/2}+\lambda^2+\rho^2)\le CA\lambda^{3/2}$, for both choices of $\Sigma_b$. So the contribution is at most $C(A,c_0)\,\lambda^{-1.575}\lambda^{0.75}\lambda=C(A,c_0)\lambda^{0.175}$ times $\operatorname{tr}\omega_{b,c}$. Small for large $C_*$.
3. $|\xi|\le R$ and farther than $3\tau_0$ from $\mathcal S_b$. Compare $F$ with $F_0(\xi)=2^{-n}\operatorname{tr}(N_cE_bN_ce^{i\xi\cdot J})$.
   - $F_0$ is an integral of $\hat g(\eta)\hat g(\eta')\operatorname{tr}(E_bA_\eta A_\xi A_{\eta'})$. The product is $A_{\xi^*}$ with $|\xi^*-\xi-\eta-\eta'|\le CR^2\ll\tau_0$. So $\xi^*\notin\mathcal S_b$ and $|F_0|\le Cp_b\tau_0^3n^{-10}$. Integrated over $|c|\le A\sqrt n$ this is negligible.
   - $F-F_0$: by Duhamel $e^{iX_\xi}S-Se^{i\xi J}=i\int_0^1e^{i(1-u)X_\xi}(X_\xi S-SJ_\xi)e^{iu\xi J}du$. Let $\psi$ run over the vectors $2^{-n/2}N_cE_b^{1/2}|k\rangle$. Then $|F-F_0|\le\sum\|\psi\|\,\|(e^{iX_\xi}S-Se^{i\xi J})\psi\|$. By Cauchy–Schwarz over $b,c$ and (7), the contribution is at most $C(\Lambda R)^{3/2}\cdot C(\lambda,A)R=C(\lambda,A,c_0)\,n^{-1/4}=o(1)$.

This is why the look comes first. It keeps $\Lambda R$ bounded in $n$.

**T7. The local model.** Share $c$, and share $T$ with density proportional to $(V_c)_+$. Neither depends on any question. Alice outputs $a\cdot T$. Bob outputs $b$ with probability $\tilde V_{b,c}(T)/\sum_{b'}\tilde V_{b',c}(T)$. By T6 the nonnegative function $\sum_b\tilde V_{b,c}$ is close in $L^1$ to $V_c$, so to its normalised positive part. Hence the model's law of $(a\cdot T,b)$ is close in total variation to the marginal of $V_{b,c}$. By T4, T3 and T1 that is close to the truth, uniformly in both questions. JOINT's Lemma 5 with its reference model (5), whose constant depends only on $c_0$, gives $K\to0$. $\blacksquare$

### A by-product for unrestricted Bob

**Corollary (PROVED).** For any Bob, $\limsup_nK\le C(1+c_0^4)e^{-8c_0^4}$ for $c_0\ge1$.

*Proof.* Run T1 to T4 and T7 with $(V_{b,c})_+$ in place of $\tilde V_{b,c}$. By Lemma N the total negative mass is at most $\frac12\mathbb E(j/2s^2-1)_+$. As $n\to\infty$, $j/\sqrt n$ tends to a variable with density proportional to $x^2e^{-2x^2}$. So the error tends to at most $C\,\mathbb E(x/2c_0^2-1)_+\le Ce^{-8c_0^4}$. Then use Lemma 5, whose logarithm gives the factor $1+c_0^4$. $\square$

This improves the $1/c_0^2$ of SPIN for large $c_0$. We do not know whether $K$ is exactly zero in the limit beyond some $c_0$.

### A few clean ancillas

**Extension (PROVED).** Add $a_0$ wires starting in $|0\rangle$. Theorem B still holds if $a_0=o(\sqrt M)$ on a lattice, where $M\asymp n/\max(1,d^D)$. For arbitrary layout it needs $a_0=o(\sqrt n/2^{10d})$.

*Proof.* Now $\operatorname{tr}(E_bA_\xi)=\langle b|U(A_\xi\otimes|0\rangle\langle0|)U^\dagger|b\rangle$. This is the average over $z\in\{0,1\}^{a_0}$ of $\langle b|U(A_\xi\otimes Z^z)U^\dagger|b\rangle$. In the proof of Theorem A replace $A_\xi$ by $A_\xi\otimes Z^z$ and $A_{\xi'}$ by $A_{\xi'}\otimes Z^{z'}$. The strings are products over wires, commute with each other and with everything Alice's, and cancel from $C$. So the theorem holds for each $z,z'$. They also commute with $h(J)$, so the bound on $\eta$ is unchanged.

*Normalisation.* Now $\operatorname{tr}E_b\le1$ may be small, and the true law of $b$ over the $2^{n+a_0}$ strings is $2^{-n}\operatorname{tr}E_b$, at most $2^{a_0}$ times uniform. Discard every $b$ with $\operatorname{tr}E_b\le n^{-20}2^{-a_0}$. Their total true weight is at most $2^{n+a_0}\cdot2^{-n}n^{-20}2^{-a_0}=n^{-20}$. Take the clusters $I'_i$ among Alice's wires, not the ancillas. Move $\xi,\xi'$ to the grid first, using the normalised $\chi_b$, and only then split over $z$; splitting first would need a mesh finer than $n^{-30}2^{-a_0}$ (refining the mesh instead also works, at a factor $2^{O(a_0)}$ that is absorbed below). For the others, $|\chi_b(\xi)|\ge n^{-10}$ forces $|\operatorname{tr}(E_bA_\xi)|\ge n^{-30}2^{-a_0}$, so some $z$ has $|\langle b|U(A_\xi\otimes Z^z)U^\dagger|b\rangle|\ge n^{-30}2^{-a_0}$. The same holds for $\xi'$. Apply Theorem A, Markov, and a union over the grid and the $4^{a_0}$ pairs $(z,z')$. The exceptional true weight is at most $2^{Ca_0}n^{C}e^{-c_1\sum t_i}$. This is below $n^{-10}$ when $a_0+\ln n\ll\sum_it_i$. So the tube property holds as stated, and Proposition T applies. Finally $\sum_it_i\ge c\rho\sqrt M$ on a lattice, with $M\asymp n/\max(1,d^D)$. $\square$

### Unlimited ancillas, no feedback

**Conjecture 6.** The limits of Theorem B hold with any number of clean ancillas, if there is no feedback.

The proof fails at once, because $b$ is no longer uniform and $\langle0|$ on the ancillas is a projection. The first version of this file gave a heuristic: a bond between blocks cannot know the phase it must cancel. That undersold the difficulty. With ancillas, circuits of constant depth and no feedback perform any Clifford circuit, however deep and nonlocal. They measure a cluster state, and the Pauli by-products are known parities of the outcomes, so they only relabel $b$. The referee settled that Clifford case.

**Lemma S (PROVED by the referee; probably KNOWN).** Suppose Alice's questions are $x$ and $z$ only. For each question Bob applies a Clifford circuit of any depth to his $n$ qubits and any number of $|0\rangle$ ancillas, and measures everything in the computational basis. He may choose the circuit at random and process the outcomes freely. There is no feedback. Then there is an exact local model, for every $s\ge0$ and every processing of Alice's outcomes.

*Proof.* Fix the circuit. Given $b$, Alice's state is a (possibly mixed) stabilizer state. Its unsigned stabilizer group $G$ does not depend on $b$. Only the signs do. Let $S_X=\{u:X(u)\in\pm G\}$ and $S_Z=\{v:Z(v)\in\pm G\}$. Since $G$ is abelian, $u\cdot v=0$ for $u\in S_X$, $v\in S_Z$. Given $b$, Alice's $x$ string is uniform on the coset of $S_X^\perp$ fixed by the signs of $X(S_X)$. Her $z$ string is uniform on the coset of $S_Z^\perp$ fixed by the signs of $Z(S_Z)$. Draw the two strings independently given $b$.

Alice's reduced state is maximally mixed. So for $(u,v)\ne0$ the average over $b$ of the product of the signs of $X(u)$ and $Z(v)$ is $\langle X(u)Z(v)\rangle=0$. The signs are therefore jointly uniform, and so $(x,z)$ is uniform on $\{0,1\}^{2n}$. That law does not depend on Bob's question. Share $(x,z)$. Alice uses the string for her question and adds her own noise. Bob draws $b$ from its conditional law given $(x,z)$ for his circuit. Both pair laws are exact. $\square$

*Scope.* The two product settings on Alice's side matter. If both sides may measure joint Pauli observables, stabilizer measurements on Bell pairs can violate a Bell inequality, as in Mermin's magic square.

*Known relatives (brief search, 27 December 2026).* We did not find this statement with one side joint and the other a two-axis product. Close results:

- [Howard and Vala, 1112.1516](https://arxiv.org/abs/1112.1516) (abstract read) state that a two-qubit system with only stabilizer operations cannot violate a Bell inequality.
- [Gatto Lamas and Chitambar, 2208.04731](https://arxiv.org/abs/2208.04731), Theorem 1, give a local model for pure stabilizer states with Clifford gates in networks without questions. They note that Gottesman–Knill simulation alone does not give locality, because it updates global information. They use the magic square to show that mixed stabilizer states can break their theorem.
- [Tessier, Caves, Deutsch, Eastin and Bacon, quant-ph/0503047](https://arxiv.org/abs/quant-ph/0503047) (abstract read) model Pauli measurements on GHZ states with $n-2$ bits of communication.

**The real obstruction: the frame.** SPIN's measurement needs non-Clifford elements. In a measurement-based circuit without feedback, a non-Clifford rotation after a teleportation picks up a random sign, $R_z(\theta)X=XR_z(-\theta)$. The sign is known afterwards but cannot be corrected. So the class of Conjecture 6 contains two families that neither Theorem A nor Lemma S covers:

1. a shallow non-Clifford layer on Bob's qubits, followed by any stabilizer-basis measurement;
2. circuits of unbounded effective depth whose non-Clifford rotations carry random known signs.

A proof of the conjecture must show that these random frames spoil the two modular counts. The referee tried an uncorrected GHZ fan-out, singlet measurements and divisible codes as counterexamples. All failed.

## 4. Entanglement between blocks

**Vanishing robustness (PROVED, given JOINT).** Let $s=c_0n^{1/4}$ for fixed $c_0>0$. For each setting partition Bob's qubits into $M$ blocks with largest size $k=o(n)$ uniformly over settings and random choices. The joint measurement on the qubits and a shared auxiliary state $\psi$ is PPT across all unions of the enlarged blocks. Suppose $\psi\le(1+\epsilon)\sigma$ with $\sigma$ PPT across the same cuts. Let $P'$ be the law with $\sigma$ in place of $\psi$. Its effective effects are PPT. Indeed, partial transposition of an effective effect replaces both the full effect and $\sigma$ by their partial transposes on the same blocks. Contracting a positive effect against a positive state gives a positive operator.

Include the questions in both laws. Then $P\le(1+\epsilon)P'$. By JOINT we can choose one local $Q$ with $D(P'\Vert Q)\to0$. In nats, with $\mathrm{TV}=\tfrac12\|\cdot\|_1$,

$$
D(P\Vert Q)\le\ln(1+\epsilon)+(1+\epsilon)
  \big[D(P'\Vert Q)+\mathrm{TV}(P',Q)\big].
$$

Indeed $\ln(P/Q)\le\ln(1+\epsilon)+\ln(P'/Q)$ on the support of $P$. Drop the negative part of the last logarithm before replacing the averaging law by $(1+\epsilon)P'$. The amount dropped under $P'$ is at most $\mathrm{TV}(P',Q)$ by $-u\ln u\le1-u$ for $0\le u\le1$, with $u=P'/Q$. Pinsker gives $\mathrm{TV}(P',Q)\to0$, so $K\to0$ if $\epsilon\to0$. For uniform independent CHSH questions the win probability is at most $(1+\epsilon)(3/4+o(1))$, giving for bounded $\epsilon$

$$\mathrm{CHSH}\le2+6\epsilon+o(1).$$

**FALSE without the size condition.** Take $\epsilon=0$, $r=\lfloor n^{1/4}\rfloor$, one block of $n-r$ qubits and $r$ singletons. At $s=0.04\,n^{1/4}$ use [SPIN](../counts/SPIN.md) on the large block at $t=2(n-r)^{-1/4}$, with Bob ignoring the singletons. Alice still counts all $n$ pairs. Their extra phase has variance $t^2r/4\to0$. The phase of the large block with the detector noise tends to uniform modulo $2\pi$. A change of sign needs an extra phase larger than a fixed $\delta>0$ or an original phase within $\delta$ of a band boundary. Taking $n\to\infty$ then $\delta\downarrow0$ makes this probability vanish. Thus $\liminf\mathrm{CHSH}>2.10$ even though $M=r+1\to\infty$.

**What domination cannot do.** If $\psi$ has Schmidt rank $r$ across a cut, then $|\psi\rangle\langle\psi|\le r\sum_i\lambda_i|ii\rangle\langle ii|$. So $F_b\le r F'_b$ with $F'$ PPT across that cut. Even if the reference win rate were $3/4$, the bound $3r/4$ would say nothing once $r\ge2$. The next result shows that no argument of this kind can rule out constant entanglement for a fixed number of blocks.

**Enough (PROVED).** Let $s\le0.005\,n^{1/4}$. Split Bob's qubits into $M$ blocks in a chain. With LOCC between blocks and at most $6\lceil\log_2(3200M)\rceil+3$ ebits across each cut, he reaches $\liminf\mathrm{CHSH}\ge2.05$. This holds for fixed $M$, and for $M\to\infty$ slowly.

*Proof.* Use SPIN's observables with $A=f(tJ_x)$ replaced by $A_q=f\big(\sum_ir_q(tJ_x^{(i)})\big)$. Here $r_q$ rounds a phase to a multiple of $2\pi/q$. Treat $B$ likewise. These are reflections, so $D_\pm$ stay legal. The phase error is at most $M\pi/q$ and $tJ_x$ is asymptotically uniform on the circle. So the sign flips with probability at most $2M/q+o(1)$, and $\|A-A_q\|_2\le\sqrt{8M/q}+o(1)$. The CHSH value is a sum of two terms of the form $\frac18\tau[g(9A-BAB)]$ and changes by at most $3\sqrt{8M/q}$. For $q=3200M$ that is $0.15$. SPIN's bound at $ts\le0.01$ is $2.204$.

For the cost, CIRCUIT uses three controlled reflections. For each one, pass a register of $\lceil\log_2q\rceil$ qubits along the chain adding rounded phases, apply the sign in the last block, and pass it back to uncompute. Sharing the selector qubit along the chain costs one more ebit per cut, undone by an $X$ measurement and a phase correction. $\square$

At $s=c_0n^{1/4}$ with $0<c_0\le0.005$, take $M$ balanced blocks with $M\to\infty$ slowly. Then zero entanglement gives $K\to0$ and $O(\log M)$ ebits per cut give a fixed violation. Exact addition modulo the period needs only $\frac14\log_2n+O(1)$ qubits, so the need never exceeds $O(\min(\log M,\log n))$ per cut. We do not know whether $O(1)$ ebits per cut suffice as $M\to\infty$.

## 5. All-to-all gates, and feedback

**No feedback.** The bound $2^d\ge cn$ is *not* immediate, and we do not claim it. Light-cone blocks overlap, and an output bit need not see most of the inputs, since the outputs are combined classically. What we prove is $2^{10d}\gtrsim\sqrt n/\ln n$, with few ancillas. This has the right order. CIRCUIT's reflections need only a coherent Hamming weight in a register, which has unitary depth $O(\log n)$ with $o(n)$ clean ancillas ([Zi, Yuan, Nie and Zhang, 2608.04627](https://arxiv.org/abs/2608.04627), Corollary 3.2). (The logarithmic-depth circuits of [Rethinasamy, LaBorde and Wilde, 2404.07151](https://arxiv.org/abs/2404.07151) are a different thing. They project onto a Hamming weight and use qubit resets.) The upper bound uses more ancillas than our lower bound allows. So the two do not strictly meet.

**With feedback (KNOWN circuits).** Zi et al. compute the Hamming weight coherently in constant depth on a two-dimensional nearest-neighbour grid, given mid-circuit measurement, nonlocal classical feedback and $O(n^{1+\varepsilon}\,\mathrm{polylog}\,n)$ ancillas (their Cor. 4.18). [Buhrman, Folkertsma, Loff and Neumann, 2307.14840](https://arxiv.org/abs/2307.14840) place fan-out, Hamming weight and threshold gates in a similar constant-depth model. CIRCUIT uses a fixed number of reflections. Each one is a controlled basis change, a Hamming weight, a comparison of an $O(\log n)$-bit register, a sign, and the reverse. All of these are in that model. We expect their combination to give constant quantum depth for SPIN's violation. We have yet to write out and check the combined circuit.

Three costs are not in "constant quantum depth". The classical controller itself needs logarithmic depth (it is an NC¹ circuit) and must reach the whole device. There is a constant number of measurement rounds. The ancillas number at least $n^{1+\varepsilon}$.

Section 4 treats the separate question of entanglement across cuts.

| Hardware | Can it do the collective measurement? |
|---|---|
| Line, no feedback, few ancillas | Not below depth of order $n/\ln^2n$ |
| Square grid, no feedback, few ancillas | Not below $\sqrt n/\ln n$. With $O(\log^2n)$ ancillas, $O(\sqrt n)$ is enough, up to the counter arithmetic |
| All-to-all, no feedback, few ancillas | Not below about $\frac1{20}\log_2n$ |
| Square grid, $n^{1+\varepsilon}$ ancillas, nonlocal feedback | Proposed constant quantum depth |
| Separate modules | With largest size $o(n)$ and fixed $c_0>0$, a persistent violation requires entanglement between modules. For balanced modules, $M\to\infty$ slowly and $0<c_0\le0.005$, $O(\log M)$ ebits per cut suffice. |

For the grid upper bound, $O(\log^2n)$ ancillas is within our allowance $o(\sqrt M)$ until $d$ is close to $\sqrt n/\ln^2n$. So on a grid the upper and lower bounds differ only by logarithms.

These are statements about ideal gates and one test. They say nothing about whether a device "becomes classical".

## Literature check

Brief, 27 December 2026. Web search for depth lower bounds on collective, permutation-symmetric, total-spin and Hamming-weight measurements, and on shallow circuits in state discrimination and Bell tests. We opened the papers named here and read the parts cited, not whole papers.

- Zi, Yuan, Nie and Zhang (2608.04627), in the proof of Theorem 4.8, show that depth $\Omega(\sqrt n)$ is needed on a grid. The task is to put the Hamming weight in an output register. The argument is that one output bit is the parity of all inputs. It does not cover our task, where all outputs are measured and combined classically. Parity is then trivial at depth one.
- Yu (2404.05714), Theorem 2, says constant-depth circuits give no advantage for decision problems when *one output qubit* is the answer. The proof is that this qubit sees constantly many inputs. Again the outputs are not combined.
- Li, Wang and Zheng (2609.07233) bound how many copies are needed under collective separable measurements. A text search of the paper found no circuit depth bound.
- That Bell violation needs negative quasi-probability is an old theme. The search returned, for example, [2105.01685](https://arxiv.org/abs/2105.01685), which we have not read. Our T4 is a use of that idea, not a new principle.

We found no earlier depth lower bound for a measurement whose outputs are all read and freely post-processed, in a collective-spin task. This was a brief search, not a full one.

## Numerical checks

NUMERICAL, scratch code only.

- These test the steps of Theorem A only. Its statement is vacuous for clusters below about $8\times10^3$ qubits, so no small computation can test it.
- Steps 1 to 3: a nine-qubit, two-layer circuit with a genuine edge region, $|I'|=3$, all 512 values of $b$, six cases (random gates and gates near the identity, two sizes of $\xi$). Inequality (1) for one block and (2) held for every $b$. $\theta$ depended only on $b_{e^*}$ to $10^{-14}$. $[T,C]=0$ to $10^{-8}$. Identity (3) held to $10^{-13}$, and so did the formula for $\gamma$.
- The ratio $\mathbb E_Z\delta/t$ was at least $0.72$ in these cases. The proof gives $7.5\times10^{-4}$.
- Lemma N: the trace norm matched $\max(1,j/2v)$ at five values.

- The referee independently checked all five steps on ten qubits, with no violation. In a search over 112 circuit parameters on eight qubits, $\mathbb E_Z\delta/t$ stayed above $0.54$.
- Lemma S (referee): 100 random Clifford circuits gave a uniform $(x,z)$ to $3\times10^{-16}$. With T gates in place of phase gates the deviation was $0.047$.

Nothing tests Proposition T as a whole.

## Where the next referee should push

1. The rewritten parts of T2 (the induction), T3 (inequality (8) on all of Fock space) and T4 (the tail claim).
2. T6, item 2. The margin is only $\lambda^{0.175}$ against fixed powers of $A$. The first referee confirmed that those powers do not depend on $C_*$, so $C_*$ can be chosen large enough.
3. The normalisation step in the ancilla extension.

## What remains open

- Do unlimited clean ancillas without feedback help? This is the main gap for real devices. The next case to try is one shallow non-Clifford layer followed by any stabilizer-basis measurement.
- Do circuits whose non-Clifford rotations carry independent random known signs keep the tube property at any depth?
- Can the constants be made small enough to say anything about a device with thousands of qubits?
- Are the logarithms real? They come only from a union bound over $\xi$ and from the size of the phase space. Applying the look block by block might remove them.
- What is the best constant in the all-to-all bound, now $\frac1{20}\log_2n$?
- How many ebits per cut are needed as the number of blocks grows: $O(1)$ or $\log M$?
- With feedback allowed only within a bounded distance or time, which limit applies?
- Does noise in Bob's gates change these scalings?
