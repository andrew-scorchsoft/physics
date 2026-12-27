# How deep must Bob's circuit be?

27 December 2026. AI-assisted, no specialist review. **No independent referee has read these proofs.** Constants are absolute unless said otherwise, and most are not evaluated.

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
| 5 | Results 3 and 4 survive $o(\sqrt M)$ clean ancillas, with $M$ the block number below | PROVED (short extension) |
| 6 | The same limits with unlimited clean ancillas, still without feedback | CONJECTURE |
| 7 | With $O(\log M)$ ebits per cut and LOCC between $M$ blocks, CHSH stays above $2.05$ | PROVED |
| 8 | Entanglement of vanishing robustness between blocks does not help | PROVED, given JOINT |
| 9 | With measurement and feedback, constant quantum depth is enough | KNOWN circuits + SPIN |
| 10 | For any Bob, $\limsup_nK\le C(1+c_0^4)e^{-8c_0^4}$ | PROVED |

"Proved" means that a complete written argument is below. Nobody else has checked it. Results 2 to 5 do not use JOINT, apart from its Lemmas 3 and 5, which are short general inequalities.

**Practical meaning.** Take $n$ qubits, no spare qubits and no feedback. A violation that survives as $n$ grows then needs depth at least of order

- $n/\ln^2n$ on a line,
- $\sqrt n/\ln n$ on a square grid,
- $\ln n$ with all-to-all gates.

An ordinary light-cone argument does not give this. Every output bit may be read, and classical post-processing can add up all $n$ of them. For one axis, depth one plus classical addition already gives the count modulo anything. The obstacle is needing two incompatible modular counts.

Feedback changes the answer completely. With mid-circuit measurement, fast classical control and ancillas, nearest-neighbour hardware can do it in constant quantum depth.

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

*Lattice.* Merge cubes so that $M\le\ln^3n$ while $M/\ln^2n\to\infty$. Then $t_i\ge c\rho/\sqrt M$, so $\sum t_i\ge c\rho\sqrt M\gg\ln n$. Also $t_i\le CR_0^2/\sqrt M\le1$, and $|\xi|^2\le R_0^2/\sqrt n\ll t_i$.

*Arbitrary.* Take clusters of a fixed size $k\ge C(R_0^2/\rho)^2$. Then $t_i\ge c\rho\sqrt{k/n}\ge100R_0^2/\sqrt n$ as needed. And $\sum t_i\ge cM\rho\sqrt{k/n}\ge c'(k,\rho)\sqrt n/2^{10d}\gg\ln n$. $\square$

**Lower bounds on depth.** By uniformity, for each $\delta,c_0$ there is $c>0$ such that $K\ge\delta$ at $s=c_0n^{1/4}$ and $n$ large forces $d\ge c\,(n/\ln^2n)^{1/D}$ on a lattice. For arbitrary layout it forces $d\ge\frac1{20}\log_2n-\frac1{10}\log_2\ln n-C$. The factor $\frac1{20}$ is not optimised.

### Proof of Proposition T

**Parameters.** $A$ is large, $\lambda=A^{-C_*}$ with $C_*$ a large absolute constant, $\tau_0=\lambda n^{-1/4}$ and $R=A/s$. Send $n\to\infty$ first, then $A\to\infty$. $o(1)$ refers to the first limit. "Small" means vanishing in the double limit, uniformly over Bob.

**T1. A gentle look at all three components.** Let $G\ge0$ be smooth, radial, supported in the unit ball, with $\int G^2=(2\pi)^{-3}$. Let $\hat g(\eta)=\tau_0^{-3/2}G(\eta/\tau_0)$ and
$$N_c=\int\hat g(\eta)e^{-i\eta\cdot c}e^{i\eta\cdot J}d\eta,\qquad c\in\mathbb R^3 .$$
$N_c$ is self-adjoint. By Plancherel, for every $X$,
$$\int N_cXN_c\,dc=\int w(\eta)\,e^{i\eta\cdot J}Xe^{-i\eta\cdot J}d\eta,\qquad w=(2\pi)^3\hat g^2 .$$
So $\int N_c^2dc=I$, and the look acts on Alice's count as a small random rotation with an isotropic law. For the spectral projections of $J_a$ the right side commutes with $J_a$. As in JOINT step 1, the new count $m'$ comes from $m$ by a kernel that ignores $b$. Its mean square shift is $\int w\,\tau\big((J_a-e^{i\eta J}J_ae^{-i\eta J})^2\big)\le\tau_0^2n/4$. The cost is $H^2\le\lambda^2/(16c_0^2)$, small. The label $c$ has density $\tau(N_c^2)$, the same for all of Bob's questions.

**T2. Moments.** Let $D_a=J_a-c_a$. For each $p$,
$$\int dc\,\tau\big(|D_{a_1}\cdots D_{a_p}N_c|^2\big)\le C_p(\lambda)\,n^{p/2},\tag{6}$$
and for $p=1$ the bound is $C\sqrt n(\lambda^2+\lambda^{-2})$.

*Proof.* Under Plancherel, $D_a$ acts on $F(\eta)=\hat g(\eta)A_\eta$ as $F\mapsto J_aF+i\partial_aF$. We have $\partial_aA_\eta=i\sum_b\mathcal J_{ab}(\eta)J_bA_\eta$, where $\mathcal J=\int_0^1e^{u\,\mathrm{ad}}du$ has bounded derivatives and $\mathcal J-1=O(|\eta|)$. So each $D_a$ produces one of: a derivative of $\hat g$ or of a smooth coefficient; a factor $O(|\eta|)J$; or a commutator $[J_a,\cdot]$, which does not raise the degree in $J$. Give $\eta$ weight $-\frac14$ and $J$ weight $\frac12$, since $\tau$ of a degree-$2m$ monomial is $O(n^m)$. Then each step raises the weight by at most $\frac14$. For $p=1$ the terms are $(1-\mathcal J)J$ and $\partial\hat g/\hat g\sim\tau_0^{-1}$. $\square$

The same bound holds with $A_{\xi}N_c$ in place of $N_c$ for $|\xi|\le R$, with constants depending on $A$, because $A_\xi$ rotates $J$ by $O(R|J|)=O(An^{1/4})$.

By (6) and $J^2/n$ having bounded moments, all labels outside $\sqrt n/A\le|c|\le A\sqrt n$ have small total weight. We ignore them. Let $u=c/|c|$, let $\hat\jmath$ be the total spin (as an operator) and $\hat\nu=\hat\jmath-u\cdot J\ge0$. The identity $(\hat\jmath+\frac12-u\cdot J)(\hat\jmath+\frac12+u\cdot J)=J_1^2+J_2^2+\frac14$ has $J_{1,2}=D_{1,2}$ across $u$. On the spectral part $u\cdot J\ge\sqrt n/(2A)$ it gives $\hat\nu+\frac12\le C A(D_1^2+D_2^2+1)/\sqrt n$. The other part has weight $O(n^{-p})$ for every $p$. So
$$\int dc\,\tau(N_c\hat\nu^pN_c)\le C_p(\lambda,A)\quad\text{for all }n.\tag{7}$$

**T3. One oscillator.** Map $V_j$ to Fock space by $|j,m\rangle_u\mapsto|\nu=j-m\rangle$, and let $S$ be the resulting isometry. Let $[x,p]=i$, $q_1=\sqrt{\hat\jmath}\,x$, $q_2=\sqrt{\hat\jmath}\,p$, and for $\xi\in\mathbb R^3$
$$X_\xi=(\xi\cdot u)\hat\jmath+\xi_1q_1+\xi_2q_2 .$$
Since $J_+$ becomes $\sqrt{2\hat\jmath-\hat\nu}\,a$ and $q_+=\sqrt{2\hat\jmath}\,a$, for $|\xi|=1$
$$\|(SJ_\xi-X_\xi S)\psi\|\le\|\hat\nu\psi\|+C\|\hat\jmath^{-1/2}(\hat\nu+1)^{3/2}\psi\| .$$
Apply JOINT's Lemma 3 with $X=J_a$, $X'=X_a$. The kicks $e^{i\theta X_a}$ with $\theta\sim1/s$ displace the oscillator by $O(\sqrt j/s)=O(\sqrt A/c_0)$, so (7) controls the moments. The cost is $H^2\le C(\lambda,A,c_0)/s^2+$ small. From now on Alice's outcome is $X_a+sZ$ in the positive operators $\omega_{b,c}=2^{-n}SN_cE_bN_cS^\dagger$.

**T4. Phase-space functions.** For fixed $j$ let $W(q)$, $q\in\mathbb R^2$, be the Wigner function of $\omega_{b,c}$ for the pair $[q_1,q_2]=ij$. Put it on the plane $ju+q$ in $\mathbb R^3$, sum over $j$, and convolve with $N(0,s^2I_3)$. Call the result $V_{b,c}(T)$. It is real and may be negative. Two exact facts:

- the marginal of $V_{b,c}$ along $a$ is the law of $(X_a+sZ,b)$ given $c$;
- $\sum_bV_{b,c}=V_c$ does not depend on Bob's question, because $\sum_bE_b=I$.

**Lemma N.** For an effect in sector $j$, $\|W*N(0,vI_2)\|_{L^1}\le\max(1,j/(2v))\operatorname{tr}\omega$.

*Proof.* The value at $q$ is $\operatorname{tr}\omega\mathcal K(q)$, where $\mathcal K(q)$ is a displaced copy of $\mathcal K_0\propto r^{\hat\nu}$ with $r=(v'-\frac12)/(v'+\frac12)$ and $v'=v/j$. Displacements average $|\mathcal K_0|$ to a multiple of the identity. So the bound is $\|\mathcal K_0\|_1/\operatorname{tr}\mathcal K_0=(1-r)/(1-|r|)$. This is $1/(2v')$ for $v'<\frac12$ and $1$ otherwise. $\square$

So $\|V_{b,c}\|_1\le\operatorname{tr}\omega_{b,c}\max(1,\hat\jmath/(2s^2))$. The same proof with $|\mathcal K|$, a positive reading with bounded variance ratio, controls tails. For $\Lambda=\lambda^{-1.05}n^{1/4}$, the part of $\int|V_{b,c}|$ outside the box $B_c=\{|T-c|\le\Lambda\}$, summed over $b,c$, is small. This uses (6) for $p=1$, with second moment $O(\sqrt n\lambda^{-2})$ up to powers of $A$.

**T5. Smoothing that makes them positive.** Put $\kappa_1=\lambda$ and $\rho=2\kappa_1/A$, and use the tube property with radius $2R$. For a typical $b$ let $\mathcal S_b$ be the set of $|\xi|\le2R$ with $|\chi_b(\xi)|\ge n^{-10}$. Let $R_1$ be the greatest length in $\mathcal S_b$, attained in direction $e$. Every $\xi\in\mathcal S_b$ has $|\xi\times e|\le\rho/(\sqrt nR_1)$. Define a covariance:

- if $R_1^2\ge\rho/\sqrt n$: $\Sigma_b=v_\parallel ee^T+v_\perp(1-ee^T)$, $v_\parallel=\kappa_1/R_1^2$, $v_\perp=\kappa_1nR_1^2/\rho^2$;
- otherwise, and for atypical $b$: $\Sigma_b=\frac12A\sqrt n\,I$.

Then $v_\perp\ge v_\parallel$ and $v_\parallel v_\perp=\frac14A^2n$. On $\mathcal S_b$, $\xi\cdot\Sigma_b\xi\le2\kappa_1$. The largest eigenvalue is at most $v_{\max}=CA^4\sqrt n/(c_0^2\kappa_1)$.

*Positivity.* Let $\tilde V_{b,c}$ be $V_{b,c}*N(0,\Sigma_b)$ with only sectors $j\le A\sqrt n$ kept. Fix $T$ and $j$. As a function of $q$, the density $N_{\Sigma_b}(T-ju-q)$ is a Gaussian whose inverse covariance is $\Sigma_b^{-1}$ compressed to the plane. By interlacing its determinant is at most $1/(v_\parallel v_\perp)$. So its covariance has determinant at least $\frac14A^2n\ge(j/2)^2$. A Gaussian allowed by the uncertainty relation is a mixture of Wigner functions of pure Gaussian states. Its integral against $W$ is therefore nonnegative. Hence $\tilde V_{b,c}\ge0$ exactly.

**T6. The smoothing changes little.** Claim: $\sum_b\int dc\,\|V_{b,c}-\tilde V_{b,c}\|_1$ is small.

Dropping sectors $j>A\sqrt n$ costs at most $\mathbb E[\max(1,j/2s^2);j>A\sqrt n]$, small by Lemma N. Atypical $b$ cost at most $n\cdot n^{-10}$. Outside the box use T4. The extra spread $v_{\max}$ is small against $\Lambda^2$.

Inside the box $\|\cdot\|_{L^1}\le|B_c|^{1/2}\|\cdot\|_{L^2}$. Let $F(\xi)=\operatorname{tr}(\omega_{b,c}e^{iX_\xi})$. The Fourier transform of $V-V*N(\Sigma_b)$ is $F(\xi)e^{-s^2\xi^2/2}(1-e^{-\xi\cdot\Sigma_b\xi/2})$, and $|F|\le\operatorname{tr}\omega_{b,c}$. Split the $\xi$ integral.

1. $|\xi|>R$. This gives at most $C(\Lambda/s)^{3/2}e^{-A^2/4}\operatorname{tr}\omega_{b,c}$. Small, as $\lambda$ is a power of $A$.
2. $|\xi|\le R$ and within $3\tau_0$ of $\mathcal S_b$. The last factor is at most $2\kappa_1+9\tau_0^2v_{\max}\le C(A,c_0)\lambda$, with $C(A,c_0)$ polynomial in $A$. In units $n^{-1/4}$ this region has volume at most $CA(\rho^{3/2}+\lambda^2+\rho^2)\le CA\lambda^{3/2}$, for both choices of $\Sigma_b$. So the contribution is at most $C(A,c_0)\,\lambda^{-1.575}\lambda^{0.75}\lambda=C(A,c_0)\lambda^{0.175}$ times $\operatorname{tr}\omega_{b,c}$. Small for large $C_*$.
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

**Extension (PROVED).** Add $a_0$ wires starting in $|0\rangle$. Theorem B still holds if $a_0=o(\sqrt M)$ on a lattice, where $M\sim n/d^D$. For arbitrary layout it needs $a_0=o(\sqrt n/2^{10d})$.

*Proof.* Now $\operatorname{tr}(E_bA_\xi)=\langle b|U(A_\xi\otimes|0\rangle\langle0|)U^\dagger|b\rangle$. This is the average over $z\in\{0,1\}^{a_0}$ of $\langle b|U(A_\xi\otimes Z^z)U^\dagger|b\rangle$. In the proof of Theorem A replace $A_\xi$ by $A_\xi\otimes Z^z$ and $A_{\xi'}$ by $A_{\xi'}\otimes Z^{z'}$. The strings are products over wires, commute with each other and with everything Alice's, and cancel from $C$. So the theorem holds for each $z,z'$. A union over $4^{a_0}$ pairs, and a factor $2^{a_0}$ because the true law of $b$ is at most $2^{a_0}$ times uniform, are absorbed when $a_0\ll\sum_it_i$. The tube property then holds with $|\operatorname{tr}(E_bA_\xi)|\le n^{-10}$ up to further factors $2^{a_0}$, absorbed in the same way in T6. $\square$

**Conjecture.** The limits of Theorem B hold with any number of clean ancillas, if there is no feedback. Heuristic: with ancillas, distant blocks can share entanglement up to known Pauli errors. But the phase that the bond between two blocks must cancel is $\gamma J_{\hat n}$ summed over everything to one side. No bond can know it without feedback. The proof fails at step 1, because $b$ is no longer uniform and $|b\rangle$ is not the relevant product state.

## 4. Entanglement between blocks

**Not enough (PROVED, given JOINT).** Let Bob use a PPT measurement across $M$ blocks together with a shared state $\psi$. Suppose $\psi\le(1+\epsilon)\sigma$ with $\sigma$ PPT across the blocks. Replace $\psi$ by $\sigma$. The new effects are PPT, and the laws obey $P\le(1+\epsilon)P'$, so $\|P-P'\|_1\le2\epsilon$. Hence $K\to0$ if $\epsilon\to0$ and $M\to\infty$. A win probability is at most $1+\epsilon$ times its PPT value. So for $M\to\infty$ and a two-setting test,
$$\mathrm{CHSH}\le2+6\epsilon+o(1).$$

**What domination cannot do.** If $\psi$ has Schmidt rank $r$ across a cut, then $|\psi\rangle\langle\psi|\le r\sum_i\lambda_i|ii\rangle\langle ii|$. So $F_b\le r F'_b$ with $F'$ separable. This bounds the win rate by $\frac34r$, which says nothing once $r\ge2$. The next result shows that no argument of this kind can rule out constant entanglement for a fixed number of blocks.

**Enough (PROVED).** Let $s\le0.005\,n^{1/4}$. Split Bob's qubits into $M$ blocks in a chain. With LOCC between blocks and at most $6\lceil\log_2(3200M)\rceil+3$ ebits across each cut, he reaches $\liminf\mathrm{CHSH}\ge2.05$. This holds for fixed $M$, and for $M\to\infty$ slowly.

*Proof.* Use SPIN's observables with $A=f(tJ_x)$ replaced by $A_q=f\big(\sum_ir_q(tJ_x^{(i)})\big)$. Here $r_q$ rounds a phase to a multiple of $2\pi/q$. Treat $B$ likewise. These are reflections, so $D_\pm$ stay legal. The phase error is at most $M\pi/q$ and $tJ_x$ is asymptotically uniform on the circle. So the sign flips with probability at most $2M/q+o(1)$, and $\|A-A_q\|_2\le\sqrt{8M/q}+o(1)$. The CHSH value is a sum of two terms of the form $\frac18\tau[g(9A-BAB)]$ and changes by at most $3\sqrt{8M/q}$. For $q=3200M$ that is $0.15$. SPIN's bound at $ts\le0.01$ is $2.204$.

For the cost, CIRCUIT uses three controlled reflections. For each one, pass a register of $\lceil\log_2q\rceil$ qubits along the chain adding rounded phases, apply the sign in the last block, and pass it back to uncompute. Sharing the selector qubit along the chain costs one more ebit per cut, undone by an $X$ measurement and a phase correction. $\square$

So with $M\to\infty$ blocks, zero entanglement gives $K\to0$, and $O(\log M)$ ebits per cut give a fixed violation. Exact addition modulo the period needs only $\frac14\log_2n+O(1)$ qubits, so the need never exceeds $O(\min(\log M,\log n))$ per cut. We do not know whether $O(1)$ ebits per cut suffice as $M\to\infty$.

## 5. All-to-all gates, and feedback

**No feedback.** The bound $2^d\ge cn$ is *not* immediate, and we do not claim it. Light-cone blocks overlap, and an output bit need not see most of the inputs, since the outputs are combined classically. What we prove is $2^{10d}\gtrsim\sqrt n/\ln n$, with few ancillas. This has the right order. CIRCUIT's reflections need only a coherent Hamming weight, which has depth $O(\log n)$ with ancillas ([Rethinasamy, LaBorde and Wilde, 2404.07151](https://arxiv.org/abs/2404.07151); [Zi, Yuan, Nie and Zhang, 2608.04627](https://arxiv.org/abs/2608.04627), Table 1). The upper bound uses more ancillas than our lower bound allows. So the two do not strictly meet.

**With feedback (KNOWN circuits).** Zi et al. compute the Hamming weight coherently in constant depth on a two-dimensional nearest-neighbour grid, given mid-circuit measurement, nonlocal classical feedback and $O(n^{1+\varepsilon}\,\mathrm{polylog}\,n)$ ancillas (their Cor. 4.18). [Buhrman, Folkertsma, Loff and Neumann, 2307.14840](https://arxiv.org/abs/2307.14840) place fan-out, Hamming weight and threshold gates in a similar constant-depth model. CIRCUIT uses a fixed number of such reflections. So constant quantum depth suffices for SPIN's violation. In that setting the scarce resource is entanglement across cuts, as in section 4, and not depth.

| Hardware | Can it do the collective measurement? |
|---|---|
| Line, no feedback, few ancillas | Not below depth of order $n/\ln^2n$ |
| Square grid, no feedback, few ancillas | Not below $\sqrt n/\ln n$. With $O(\log^2n)$ ancillas, $O(\sqrt n)$ is enough, up to the counter arithmetic |
| All-to-all, no feedback, few ancillas | Not below about $\frac1{20}\log_2n$ |
| Square grid with ancillas and feedback | Yes, constant quantum depth |
| Separate modules | Needs entanglement between modules. $O(\log M)$ ebits per cut is enough |

For the grid upper bound, $O(\log^2n)$ ancillas is within our allowance $o(\sqrt M)$ until $d$ is close to $\sqrt n/\ln^2n$. So on a grid the upper and lower bounds differ only by logarithms.

These are statements about ideal gates and one test. They say nothing about whether a device "becomes classical".

## Literature check

Brief, 27 December 2026. Web search for depth lower bounds on collective, permutation-symmetric, total-spin and Hamming-weight measurements, and on shallow circuits in state discrimination and Bell tests. We opened the papers named here and read the parts cited, not whole papers.

- Zi, Yuan, Nie and Zhang (2608.04627), section 4.1, prove that depth $\Omega(\sqrt n)$ is needed on a grid. The task is to put the Hamming weight in an output register. The argument is that one output bit is the parity of all inputs. It does not cover our task, where all outputs are measured and combined classically. Parity is then trivial at depth one.
- Yu (2404.05714), Theorem 2, says constant-depth circuits give no advantage for decision problems when *one output qubit* is the answer. The proof is that this qubit sees constantly many inputs. Again the outputs are not combined.
- Li, Wang and Zheng (2609.07233) bound how many copies are needed under collective separable measurements. A text search of the paper found no circuit depth bound.
- That Bell violation needs negative quasi-probability is an old theme. The search returned, for example, [2105.01685](https://arxiv.org/abs/2105.01685), which we have not read. Our T4 is a use of that idea, not a new principle.

We found no earlier depth lower bound for a measurement whose outputs are all read and freely post-processed, in a collective-spin task. This was a brief search, not a full one.

## Numerical checks

NUMERICAL, scratch code only.

- Theorem A, steps 1 to 3: a nine-qubit, two-layer circuit with a genuine edge region, $|I'|=3$, all 512 values of $b$, six cases (random gates and gates near the identity, two sizes of $\xi$). Inequality (1) for one block and (2) held for every $b$. $\theta$ depended only on $b_{e^*}$ to $10^{-14}$. $[T,C]=0$ to $10^{-8}$. Identity (3) held to $10^{-13}$, and so did the formula for $\gamma$.
- The ratio $\mathbb E_Z\delta/t$ was at least $0.72$ in these cases. The proof gives $7.5\times10^{-4}$.
- Lemma N: the trace norm matched $\max(1,j/2v)$ at five values.

Nothing tests Proposition T as a whole.

## Where a referee should push

1. T6, item 2. The powers of $\lambda$ must beat the box volume. The margin is only $\lambda^{0.175}$, against fixed powers of $A$.
2. T2. The weight count for repeated $D_a$ is stated briefly.
3. Step 3 of Theorem A: $E_1,E_2$ must be constant while $b_Z$ is averaged. This rests on $\theta$ and $Y$ being functions of $b_{e^*}$ alone.
4. The order of limits, $n\to\infty$ before $A\to\infty$, with uniformity over circuits.

## What remains open

- Do unlimited clean ancillas without feedback help? This is the main gap for real devices.
- Are the logarithms real? They come only from a union bound over $\xi$ and from the size of the phase space. Applying the look block by block might remove them.
- What is the best constant in the all-to-all bound, now $\frac1{20}\log_2n$?
- How many ebits per cut are needed as the number of blocks grows: $O(1)$ or $\log M$?
- With feedback allowed only within a bounded distance or time, which limit applies?
- Does noise in Bob's gates change these scalings?
