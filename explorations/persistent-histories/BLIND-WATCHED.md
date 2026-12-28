# Watched and unwatched registers: a blind derivation

This was worked out from the problem statement alone, with no reading of the other files here and no literature search. So nothing below is claimed to be new. No specialist or second agent has checked the proofs. `watched_check.py` tests the formulas (about ten seconds).

**Notation.** $d_j=2^{m_j}$ and $M=\sum_j(d_j-1)$. $D$ is the trace distance between the unwatched and watched final states, with $R$ read. $\mathcal P(\rho)=\sum_yP_y\rho P_y$ is the final reading. It cannot increase trace distance. References count as part of $A$. The watcher's log is not part of the final state.

## Answers in brief

| Question | Answer | Status |
|---|---|---|
| 1. Bound | $D\le\sqrt{MQ}+Q/2$, also $D\le\sqrt{(M+1)Q}$ | PROVED |
| One gate | $D\le\sqrt{MQ-(M+1)^2Q^2/4}$, up to a cap $M/(M+1)$ | PROVED |
| 2. Sharp? | Yes, for every list of $m_j$ as $Q\to0$. The one-gate bound is met exactly for all $Q\le 2M/(M+1)^2$ | PROVED |
| 3. Layers | Nothing changes, not even $Q$ | PROVED |
| 4. Dephased input | The distance can be larger, by a factor approaching 2 for one-qubit gates and never more than 2 at leading order | PROVED |
| 5. Histories | No factor for the number of histories. Only already written qubits that a gate could change count | PROVED |
| 6. Continuous time | $D\lesssim\sqrt{M_H\,(T/\tau)\,Q}$. As $\tau\to0$, $Q\to0$ but $D$ need not | PROVED |

There is no need for $2^n$ unless one gate touches all $n$ qubits. Then $M=2^n-1$ is unavoidable.

## 1. The bound

**Splitting a gate by what it changes.** A gate touching the set $S_j$ can only turn word $x$ into $x\oplus s$ with $s$ supported on $S_j$. Put $K_{j,s}=\sum_xP_{x\oplus s}G_jP_x$. Then $G_j=\sum_sK_{j,s}$, with $d_j$ terms, and $s=0$ means "no change".

Let $\phi=G_N\cdots G_1\Psi$, $g_j=K_{j,0}\cdots K_{1,0}\Psi$ and $g=g_N$. In $g$, the component with $R=x$ is exactly the watched branch that started at $x$ and never changed. So

- $\|g\|^2=1-Q$, and the watched state is $\rho_W=\mathcal P(gg^\dagger)+B$ with $B\ge0$, $\operatorname{tr}B=Q$;
- the unwatched state is $\rho_U=\mathcal P(\phi\phi^\dagger)$.

**Lemma 1 (PROVED).** $b:=\phi-g$ obeys $\|b\|^2\le MQ$.

*Proof.* Telescoping, $b=\sum_j\sum_{s\ne0}b_{j,s}$ with $b_{j,s}=G_N\cdots G_{j+1}K_{j,s}\,g_{j-1}$. For fixed $s$, the map $x\mapsto x\oplus s$ is one-to-one, so the pieces from different $x$ are orthogonal and $\|b_{j,s}\|^2=\sum_x\|P_{x\oplus s}G_jP_xg_{j-1}\|^2$. This is the probability that the first change happens at gate $j$ with pattern $s$. These sum to $Q$. There are $M$ vectors, so Cauchy–Schwarz gives the claim. $\square$

**Theorem 1 (PROVED).** $D\le\sqrt{MQ}+Q/2$ and $D\le\sqrt{1-(1-\tfrac{(M+1)Q}{2})_+^2}\le\sqrt{(M+1)Q}$. Also $D\le1-2^{-\sum m_j}$.

*Proof.* Since $B\ge0$, $D$ is at most the positive eigenvalue of $\phi\phi^\dagger-gg^\dagger$:
$$\lambda=\tfrac Q2+\sqrt{(1-\tfrac Q2)^2-|\langle\phi,g\rangle|^2}.$$
From $\|b\|^2=2-Q-2\mathrm{Re}\langle\phi,g\rangle$ we get $\mathrm{Re}\langle\phi,g\rangle=1-\frac Q2-\frac{\|b\|^2}2$. The square root is then at most $\sqrt{\|b\|^2(1-\frac Q2)-\frac{\|b\|^4}4}\le\|b\|$. This is the first bound.

For the others, let $a_h$ be $K_{N,s_N}\cdots K_{1,s_1}\Psi$ for a pattern list $h$. Then $\phi=\sum_ha_h$. The final word and the pattern list together fix the whole log, so $\rho_W=\mathcal P(W')$ with $W'=\sum_ha_ha_h^\dagger$. Hence $D\le\sqrt{1-\langle\phi|W'|\phi\rangle}\le\sqrt{1-|\langle\phi,g\rangle|^2}$, which gives the second bound. There are $2^{\sum m_j}$ lists, so $W'\ge2^{-\sum m_j}\phi\phi^\dagger$ by Cauchy–Schwarz, which gives the cap. $\square$

**Theorem 2, one gate (PROVED).** With $M=2^m-1$,
$$D\le F_M(Q)=\sqrt{MQ-\tfrac{(M+1)^2Q^2}{4}}\quad\text{for }Q\le Q_*=\tfrac{2M}{(M+1)^2},\qquad D\le\tfrac{M}{M+1}\text{ otherwise.}$$

*Proof.* Now $W'=gg^\dagger+\sum_{s\ne0}b_sb_s^\dagger\ge gg^\dagger+bb^\dagger/M$. So $D$ is at most the positive eigenvalue of $Y=\phi\phi^\dagger-gg^\dagger-(\phi-g)(\phi-g)^\dagger/M$. Write $\|b\|^2=\beta Q$ with $\beta=\theta M$, $0\le\theta\le1$. In the span of $\phi,g$, $\operatorname{tr}Y=(1-\theta)Q$ and $\det Y=-(1-Q-|\langle\phi,g\rangle|^2)$, where $\mathrm{Re}\langle\phi,g\rangle=1-(1+\beta)Q/2$. Hence
$$D\le h(\theta)=\tfrac{(1-\theta)Q}2+\sqrt{MQ\theta\Big[1-\tfrac{(M+1)Q}{4M}\big(2+\theta(M-1)\big)\Big]}.$$
The expression under the root is a concave quadratic, so $h$ is concave, and $h(1)=F_M(Q)$. The condition $h'(1)\ge0$ reads $M(1-\frac{(M+1)Q}2)\ge F_M(Q)$. At $Q_*$ both sides equal $M/(M+1)$. Below $Q_*$ the left side is larger and the right side smaller. So $h\le h(1)$ on $[0,1]$. For $Q>Q_*$ use the cap $1-2^{-m}$ from Theorem 1. $\square$

The same proof covers many gates if the watcher logs only the pattern of the first change and then stops looking.

## 2. Sharpness

Take $R=|+\rangle^{\otimes n}$ (all $r_x$ equal) and let $u$ be the uniform vector on a touched set of $d=2^m$ words.

**One gate on all of $R$ (PROVED).** Start $A$ in $\sqrt{1-a}|0\rangle+\sqrt a|1\rangle$. If $A=1$, apply the reflection $1-2|u\rangle\langle u|$. Its entries are $-2/d$ off the diagonal and $1-2/d$ on it. So $Q=4a(d-1)/d^2$. For every word, the coherence of $A$ is $-\sqrt{a(1-a)}$ unwatched and $(1-\frac2d)\sqrt{a(1-a)}$ watched, with equal populations. Hence $D=\frac{2(d-1)}d\sqrt{a(1-a)}=F_{d-1}(Q)$ exactly, for all $a\le\frac12$. With $m=n$, $D/\sqrt Q\to\sqrt{2^n-1}$. At $a=\frac12$, a chance of change of only about $2\cdot2^{-n}$ goes with $D=1-2^{-n}$.

**Many gates, any $m_j$ (PROVED).** Start $A$ in $|0\rangle$. Let $G_j=\exp(-i\varepsilon O_j\otimes X_A)$ with $O_j=\sum_{s\ne0}X^s$ on $S_j$. All $O_j$ commute and $O_j|+\rangle^{\otimes n}=(d_j-1)|+\rangle^{\otimes n}$. The unwatched $A$ ends in $\cos(M\varepsilon)|0\rangle-i\sin(M\varepsilon)|1\rangle$ for every word. Each gate changes the word with probability $(d_j-1)\varepsilon^2+O(\varepsilon^4)$, so $Q=M\varepsilon^2+O(\varepsilon^4)$ and $D=M\varepsilon+O(\varepsilon^2)=\sqrt{MQ}(1+o(1))$. For $N$ one-qubit gates $D\approx\sqrt{NQ}$, whether they act on $N$ different qubits or all on one.

**The $Q/2$ is needed when $N\ge2$ (PROVED).** Take $n=1$ and let $G_j=e^{-i\varepsilon X\otimes X_A}C_j$. Here $C_j$ acts only if $A=1$, and moves $|-\rangle|1\rangle$ to a fresh level of $A$. The unwatched run never fills $|-\rangle|1\rangle$. In the watched run half of what has leaked is lost at each step. Testing with the projector onto $(|0\rangle-i|1\rangle)_A/\sqrt2$ gives
$$D\ge\sqrt{NQ}+Q\Big[\tfrac12-\tfrac{1-2^{-N}}N\Big]-O(Q^{3/2}).$$
So $\sqrt{MQ}$ alone is false for a full watcher, and the constant $\frac12$ cannot be lowered for all $N$.

## 3. Layers

**PROVED.** Suppose the gates in a layer touch disjoint parts of $R$. They may share $A$. The check on $S_i$ after gate $i$ commutes with every other gate in the layer, since those gates do not act on $S_i$. All these checks can therefore be postponed to the end of the layer. The end-of-layer watcher gives the same log, the same $Q$ and the same state. The right count is still $M=\sum_j(2^{m_j}-1)$ over all gates, not $2^{\sum_{\rm layer}m_j}-1$, and not the number of layers.

It stays sharp when the gates are also disjoint on $A$. Take $A$ in a GHZ state and one layer of $e^{-i\varepsilon X_i\otimes Z_{A_i}}$. Every $Z_{A_i}$ makes the same state, so $D\approx n\varepsilon=\sqrt{nQ}$.

If gates in a block overlap on $R$, a change can be undone before the watcher looks. Then treat the block as one gate touching the union.

## 4. Dephased input

Let $D'$ be the distance between the unwatched runs from $\Psi$ and from its dephased version. $Q$ is still the watched probability.

**Why it differs.** From a fixed input word $x$, the unwatched system can leave $x$ and come back. A dephased input keeps this return path. A watcher destroys it.

**Theorem 3 (PROVED).** If $N$ gates touch $R$,
$$D'\le\sqrt{Q\Big[\sum_{j<N}\big(\sqrt{d_j-1}+1\big)^2+(d_N-1)\Big]}+\tfrac{NQ}2 .$$
So $D'\le2\sqrt{MQ}+NQ/2$. For one-qubit gates, $D'\le\sqrt{(4N-3)Q}+NQ/2$.

*Proof.* Write $\Phi_x$ for the run from $P_x\Psi$, $\phi=\sum_x\Phi_x$, $k=\sum_xP_x\Phi_x$ and $c=\phi-k$. As in Theorem 1, grouping the final words $y=x\oplus s$, the dephased-input state is $\mathcal P(kk^\dagger)+(\ge0)$, with $\|k\|^2=1-Q'$. Here $Q'$ is the chance that the final word differs from the input word. So $D'\le\|c\|+Q'/2$.

Let $e_{j,x}=(1-P_x)G_jP_xg_{j-1}$, $q_j=\sum_x\|e_{j,x}\|^2$ and $U_j=G_N\cdots G_{j+1}$. Then $\sum_jq_j=Q$. Also $(1-P_x)\Phi_x=(1-P_x)\sum_jU_je_{j,x}$, so $Q'\le\sum_x\|\sum_jU_je_{j,x}\|^2\le NQ$.

Next, $c=\sum_j\sum_x(1-P_x)U_je_{j,x}$. Let $\Pi_x$ project onto the $d_j-1$ words that gate $j$ can reach from $x$. The adjoint of $(e_x)_x\mapsto\sum_x(1-P_x)U_j\Pi_xe_x$ sends a unit $v$ to $(\Pi_xU_j^\dagger v-\Pi_xU_j^\dagger P_xv)_x$. The first part has norm $\sqrt{d_j-1}$, because $\sum_x\Pi_x=(d_j-1)\mathbb 1$. The second has norm at most $(\sum_x\|P_xv\|^2)^{1/2}=1$. So the term for gate $j$ is at most $(\sqrt{d_j-1}+1)\sqrt{q_j}$. For $j=N$ there is no later gate, $P_xe_{N,x}=0$, and the factor is $\sqrt{d_N-1}$. Cauchy–Schwarz over $j$ finishes. $\square$

**Worst example (PROVED).** Use $N_1$ weak leaks $e^{-i\varepsilon O\otimes X_A}$ on the same $m$ qubits, from $R=|+\rangle^{\otimes n}$. Then, only if $A=1$, apply $V=(2|u\rangle\langle u|-1)_S\otimes(2|\beta\rangle\langle\beta|-1)_{\rm rest}$, with $\beta$ uniform on $r=2^{n-m}$ values. $V$ never affects $Q$ because it acts only after a failure. In the unwatched run it does nothing overall, but for a fixed input word it returns amplitude with a minus sign. The entry $V_{x,x\oplus s}=-\frac2d(1-\frac2r)$ gives
$$\|c\|=\sqrt{N_1(d-1)Q}\,\Big[1+\tfrac2d\big(1-\tfrac2r\big)\Big].$$
$V$ costs a fixed amount. Any hidden unitary takes $2n-1$ gates touching one qubit each: swap $n-1$ qubits into $A$, act, swap them back. So as $N_1\to\infty$ and then $n\to\infty$, $D'/\sqrt{MQ}\to1+2^{1-m}$. **For one-qubit gates this is 2, matching Theorem 3.** For $m\ge2$ the proved ceiling is $1+(2^m-1)^{-1/2}$. A search over the return step (check 9, $d=3,4,8$) always gave $1+2/d$, so I believe that is the true constant (NUMERICAL).

**Small cases (NUMERICAL, blind seesaw).** Largest leading-order $D'^2/Q$, against $M$ for the watched problem:

| Qubits touched by each gate | $D'^2/Q$ | $M$ |
|---|---|---|
| {1},{1} or {1},{2} | 2 | 2 |
| {1},{2},{1} | 3.333 | 3 |
| {1},{2},{1},{2} | 4.618 | 4 |
| {1},{1,2} | 5.25 | 4 |
| {1},{1,2,3} | 10.06 | 8 |

The value 5.25 is $4(1-\frac14)^2+3$ and has an explicit circuit in the script. One gate shows no excess, because there $D'=D$. Nor does $n=1$: then $\|c\|\le\sqrt{MQ}$, since the adjoint map above becomes $(1-P_x)U_j^\dagger(1-P_x)v$, with norm at most 1 (PROVED).

## 5. Growing histories

Fresh cells start at a known value. Gate $j$ may write some of them. The watcher logs each new entry when it is written and rechecks all older ones. $Q$ is the probability that an entry ever changes after being written. Gates may be chosen from earlier records: the records read, $w$, select the set $S_j(w)$ of already written qubits that gate $j$ may change. The selecting cells are read, not changed. Let $m_j=\max_w|S_j(w)|$.

**Theorem 4 (PROVED).** $D\le\sqrt{MQ}+Q/2$ and $D\le\sqrt{(M+1)Q}$ with $M=\sum_j(2^{m_j}-1)$. Writing fresh entries, reading old ones, and the number of possible histories all cost nothing.

*Proof.* Let $P_w$ now project onto the word of entries written before gate $j$. Number the non-zero patterns on $S_j(w)$ as $s=1,\dots,2^{m_j}-1$ (missing ones give zero). Let $\pi_s(w)$ be $w$ with pattern $s$ applied. Put $K_{j,s}=\sum_wP_{\pi_s(w)}G_jP_w$ and $K_{j,0}=\sum_wP_wG_jP_w$, with new cells left free. The gate does not alter the selecting cells, so $S_j(\pi_s(w))=S_j(w)$ and each $\pi_s$ is one-to-one. Three facts suffice:

1. In $g_j=K_{j,0}\cdots K_{1,0}\Psi$, the component with register content $w$ is exactly the watched branch with history $w$ and no violation. Distinct histories occupy orthogonal register states. So $\|g_N\|^2=1-Q$, and $\rho_W=\mathcal P(g_Ng_N^\dagger)+B$ with $B\ge0$ and $\operatorname{tr}B=Q$.
2. $\sum_{s\ne0}\|K_{j,s}g_{j-1}\|^2=\sum_w\|(1-P_w)G_jP_wg_{j-1}\|^2=q_j$, the probability of a first violation at gate $j$. This uses that each $\pi_s$ is one-to-one. So $\sum_jq_j=Q$.
3. $\phi-g_N$ is a sum of $M$ vectors with squared norms adding to $Q$.

Both bounds now follow as in Theorem 1. The second uses only $\langle\phi|(g_Ng_N^\dagger+B')|\phi\rangle\ge|\langle\phi,g_N\rangle|^2$, where $B'$ is the undephased failed part. $\square$

The reason is simple: an unchanged register carries its own history, so different histories are already orthogonal. Records copied into $A$ and used as controls are covered too, since the gate preserves them. Section 2 is the special case where everything is written at the start, so the constants stay sharp. Whether $\max_w$ inside the sum can be replaced by a maximum over whole histories of $\sum_j$ is open.

## 6. Continuous time

Let $\|H(t)\|\le\eta$ act for time $T=N\tau$, with a look every $\tau$. $M_H$ is the number of non-zero patterns $s$ that $H$ can cause directly. For $H=\sum_aH_a$ with $H_a$ touching $m_a$ qubits, $M_H\le\sum_a(2^{m_a}-1)$.

**Theorem 5 (PROVED).**
$$D\le\sqrt{M_H\,\tfrac T\tau\,Q}+T\eta^2\tau\Big(1+\tfrac{\sqrt{M_H}}2\Big)+\tfrac Q2,\qquad Q\le\eta^2T\tau .$$

*Proof.* Over one interval $G=1-i\int H+\mathcal R$ with $\|\mathcal R\|\le(\eta\tau)^2/2$. The word-changing part of $G$, acting on $g_{j-1}$, is the word-changing part of $-i\int H$ plus an error of norm at most $2\|\mathcal R\|$. The first has $M_H$ patterns, so its norm is at most $\sqrt{M_H}(\sqrt{q_j}+\|\mathcal R\|)$. Sum over intervals with $\sum_j\sqrt{q_j}\le\sqrt{NQ}$. This bounds $\|b\|$, and Theorem 1's proof gives $D\le\|b\|+Q/2$. Finally $\sqrt{q_j}\le\|G-1\|\le\eta\tau$. $\square$

The factor $T/\tau$ is real. For $H=\omega X\otimes X_A$, $Q\approx\omega^2T\tau\to0$ while $D\to\sin\omega T$ (for $\omega T\le\pi/2$). In general the watched run freezes into the evolution under the word-preserving part of $H$ (the Zeno effect), while the unwatched run follows $H$. **Looking so often that nothing is ever seen to change is not evidence that looking was harmless.** The useful certificate is small $QT/\tau$, not small $Q$.

If changes leak into a bath that forgets, leaks at well-separated times should add in probability, and the factor $T/\tau$ should drop to about the number of leaks that can still interfere (GUESS).

## What this leaves open

- The exact optimum of $D$ at finite $Q$ for two or more gates. We have only the first two orders.
- A proof that $1+2^{1-m}$ is the constant for $m\ge2$ with a dephased input, and a formula for the finite cases, such as 3.333 and 4.618.
- Whether adaptive circuits need the per-gate maximum in Theorem 4.
