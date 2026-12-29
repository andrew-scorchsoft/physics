# Can every pair of branches be hard to interfere while the whole state is easy to undo?

29 December 2026 · Claude, asked to defend the claim and only then to break it. No specialist has checked any of this, and no fresh referee has read it yet. Script: [branches.py](branches.py) (exact state vectors, under a second of CPU).

## Answer

**Partly rescued.** The claim is Taylor and McCulloch's Eq. (53): the cost of interfering two branches roughly lower-bounds the cost of undoing the whole state.

* **It holds up to a factor $1/\sqrt{p_{\min}}$ for every state** (Theorem A, PROVED). Here $p_{\min}$ is the smaller weight of the pair. So it can only fail when the weights are tiny, i.e. when there are very many branches.
* **It holds with a factor of 2 if "pairs" are replaced by "packets"**, meaning two complementary groups of branches (Lemma P1, PROVED). The same repair also fixes the Section 8 sum over pairs (Lemma P2, PROVED).
* **The random-function counterexample stands only in the oracle model.** There, undoing takes one query, and any fixed pair needs $\Omega(\epsilon\sqrt M)$ queries (Theorem B, PROVED for each fixed pair on average over $f$, and with short classical advice). "Every pair at once" is still a CONJECTURE.
* **In the paper's own model (gate counts, with circuits allowed to depend on the state) it fails outright for a truly random $f$**, because there the pair is *cheaper* than the whole. A counterexample in that model needs an unproved non-uniform hardness assumption about a pseudorandom $f$. No unconditional gate-count counterexample stands.
* **Depth route.** Every construction that gets topological branches from measurement outcomes of a stabiliser state has *all sibling pairs* related by a single layer of Paulis (Lemma D, PROVED). So it cannot give "every pair hard".

Nothing here meets the bar of a step forward in physics. At most it is a correction to one appendix of one paper, plus a repaired definition, for people who define branches by complexity.

## Definitions used (opened: [2308.04494](https://arxiv.org/abs/2308.04494), v4, as accepted in Quantum)

* Def. 1: $C_R(|a\rangle,|b\rangle,\Delta)$ is the fewest gates in any $U$ with $|\langle b|U|a\rangle|\ge\Delta$. Gates are arbitrary two-qubit gates, not necessarily local (footnote 1).
* Def. 3, the interference proxy: $C_I(|a\rangle,|b\rangle,\Delta)$ is the fewest gates in any $U$ with $|\langle a|U|b\rangle|+|\langle b|U|a\rangle|\ge2\Delta$. It works on **one copy**, and the circuit may depend on the states. The paper says nothing about ancillas. We allow ancillas that start in $|0\rangle$.
* Def. 4: a decomposition is good if $C_I(\psi_i,\psi_j,\epsilon)-C_D(\psi_i,\psi_j,1-\epsilon)\gg1$ for **all** $i\ne j$.
* Eq. (53), App. B: $C_I(\psi_i,\psi_j,\Delta)\lesssim C(\Psi_t,\Psi_0,\Delta)$ for all $\Delta$. The paper says this "does not assume any of the 'second law of complexity' conjectures". The step in its proof that fails is: "since $|\Psi_t\rangle=\sum_ic_i|\psi_i\rangle$, the relative complexity … must be at least as large as" that of $(\psi_i\pm e^{i\theta}\psi_j)/\sqrt2$.
* App. D.1, Eqs. (67)–(68): interfering $a$ with a packet $\sqrt p\,b+\sqrt{1-p}\,c$ at $\epsilon$ is no harder than interfering $a$ with $b$ at $\epsilon/\sqrt p$. That is the coarse-to-fine direction. Our question is the converse.

Notation: $\Psi=\sum_i c_i\psi_i$, $p_i=|c_i|^2$, $\psi_i=\Pi_i\Psi/|c_i|$. The $\Pi_i$ are commuting projectors, for example readout of a label register. $R_0=2|0\rangle\langle0|-1$ costs $O(n)$ gates.

## 1. Trying to save the claim

**Theorem A (PROVED).** Let $A$ be a circuit of $C$ gates with $A|0\rangle=\Psi$ exactly, and let $C_\Pi$ be the cost of the reflection $1-2\Pi_i\otimes|1\rangle\langle1|$. Then for $\Delta\le\frac12$,
$$C_I(\psi_i,\psi_j,\Delta)\;\le\;\Big(\tfrac{\pi}{2\sqrt{p_i}}+\tfrac{\pi}{2\sqrt{p_j}}+4\Big)\big(C+C_\Pi+O(n)\big).$$

*Proof.* Let $\theta=\arcsin\sqrt{p_i}$, $k=\lceil\pi/4\theta-\frac12\rceil$ and $\theta'=\pi/(2(2k+1))\le\theta$. Add an ancilla rotated so that its $|1\rangle$ amplitude is $\sin\theta'/\sin\theta$, and call the result $A'$. The "good" part ($\Pi_i\otimes|1\rangle$) of $A'|0\rangle$ then has amplitude exactly $\sin\theta'$. After $k$ Grover steps $-A'R_0A'^\dagger(1-2\Pi_i\otimes|1\rangle\langle1|)$ the good amplitude is $\sin((2k+1)\theta')=1$. So $B_i:|0\rangle\mapsto\psi_i|1\rangle$ exactly, using $A$ $2k+1\le\pi/(2\sqrt{p_i})+2$ times. Now $T=B_jB_i^\dagger$ maps $\psi_i|1\rangle$ to $\psi_j|1\rangle$, so the proxy sum is at least 1, i.e. $\Delta\ge\frac12$. $C_I$ only increases with $\Delta$. ∎

*Check (NUMERICAL).* A random brickwork state on 10 qubits, depth 6, with 2–5 label qubits, using the two lightest branches. The swap amplitude is $1.000000000000$ every time. $U$ is used 12, 18, 22 and 34 times, within the bound (`branches.py`, part B).

*Approximate undo.* $A$ must be accurate to well within $\sqrt{p_{\min}}$. An error of size $\delta$ can sit entirely on branch $i$ and shift it by $\delta/|c_i|$. So for exponentially many branches the theorem needs the undo to be exponentially accurate. That matches the paper's "for all $\Delta$".

**So Eq. (53) is true up to a factor $O(p_{\min}^{-1/2})$, unconditionally.** With polynomially many branches it holds up to polynomial factors. It can only fail when $M$ is super-polynomial. The paper expects exactly that: "exponential proliferation of branches".

**Lemma C, label-controlled branching (PROVED).** Suppose $\Psi=W(\sum_s c_s|s\rangle\otimes|\chi\rangle)$ with $W=\sum_s|s\rangle\langle s|\otimes W_s$. Then $V=W(X^{s\oplus s'}\otimes1)W^\dagger$ swaps $\psi_s=|s\rangle W_s|\chi\rangle$ and $\psi_{s'}$ exactly, so $C_I(\psi_s,\psi_{s'},1)\le2C(W)+|s\oplus s'|$. *Proof:* $W^\dagger$ takes $\psi_s$ to $|s\rangle|\chi\rangle$, the flip makes it $|s'\rangle|\chi\rangle$, and $W$ makes that $\psi_{s'}$. ∎ The script confirms $1.000000000000$ for all 28 pairs at $M=8$ (part C).

This covers the standard decoherence and measurement models, in which the pointer basis controls everything that follows. In those models every pair costs at most twice the circuit that made the state. Lemma C bounds the pair by the label-controlled circuit, not by the cheapest undo. So **a counterexample needs a state whose cheap preparations never use the label as a control.** In the random-function state below, the label is a coarse-grained function of a fine-grained control register, and preparing the state under label control would itself be expensive.

**Trivial tests, for the record.** Undoing $\Psi$, reflecting and redoing gives a pair signal of exactly $2\sqrt{p_ip_j}$, which is $2/M$ for equal weights. For $M>2/\epsilon$ it is no pair test at fixed $\epsilon$. Amplifying it is Theorem A.

## 2. The random-function state

$\Psi_f=N^{-1/2}\sum_x|x\rangle|f(x)\rangle$, with $f:[N]\to[M]$ uniformly random. The branches are $\psi_y=|S_y\rangle|y\rangle$, where $S_y=f^{-1}(y)$. One query and $n$ Hadamards undo it. Reading the label distinguishes branches, so $C_D=O(\log M)$.

**Theorem B (PROVED, oracle model).** Fix $y\ne y'$. Fix any algorithm $V$ that makes $k$ queries to $O_f:|x,z\rangle\mapsto|x,z\oplus f(x)\rangle$. It may depend on $y,y'$, use ancillas, and do anything else for free. Then
$$\mathbb E_f\,|\langle\psi_y|V|\psi_{y'}\rangle|\;\le\;\frac{2k+1}{\sqrt{M-1}}+\mathbb E\,|D|^{-1/2},\qquad |D|\approx N(1-\tfrac1M).$$
The same holds for the reverse amplitude, so the same bound holds for the proxy $\Delta$.

*Proof.* Resample: set $\tilde f=f$ off $S_y$, and on $S_y$ give each point an independent label that is uniform in $[M]\setminus\{y,y'\}$. Then $S_{y'}$ is the same under $f$ and $\tilde f$, so the input $\psi_{y'}$ is a function of $\tilde f$ alone. Given $\tilde f$, each $x$ in $D=\{x:\tilde f(x)\ne y'\}$ lies in $S_y$ independently with probability $q=1/(M-1)$, by Bayes' rule. Points outside $D$ never do.

(i) $\phi(x)=\langle x,y,0|V_{\tilde f}|\psi_{y'}\rangle$ does not depend on $S_y$. Condition on $|S_y|=m$: then $S_y$ is a uniform $m$-subset of $D$. Expanding the square and using $|\sum_x\phi(x)|^2\le|D|\,\|\phi\|^2$ gives $\mathbb E|\langle\psi_y|\phi\rangle|^2\le (m+1)/|D|$. Averaging over $m$ gives at most $q+1/|D|$.

(ii) The usual telescoping (hybrid) argument gives $\|(V_f-V_{\tilde f})\psi_{y'}\|\le2\sum_{t=1}^k\|\Pi_{S_y}\phi_t\|$. Here $\phi_t$ is the state before query $t$ in the $\tilde f$ run, which does not depend on $S_y$, so $\mathbb E\|\Pi_{S_y}\phi_t\|^2\le q$.

Add (i) and (ii), using Cauchy–Schwarz on each. ∎

*Advice (PROVED).* The same steps give $\mathbb E|A|^2\le(8k^2+2)q+2\,\mathbb E|D|^{-1}$. With $a$ bits of classical advice, $\mathbb E_f\max_\alpha|A_\alpha|\le2^{a/2}\sqrt{(8k^2+2)q+2\mathbb E|D|^{-1}}$. Advice of $a\ll\log M$ bits changes nothing. Quantum advice is not covered.

*Which pairs (PROVED / CONJECTURE).* For a fixed family $\{V_{y,y'}\}$, Markov's inequality shows that for most $f$, most pairs need $k=\Omega(\epsilon\sqrt M)$ queries. **"For most $f$, every pair" is a CONJECTURE.** The second-moment bound loses a factor $M$ in a union over $M^2$ pairs, and the tail of the hybrid term really is only about $1/M$: a single query lands in $S_y$ with probability $1/M$. That alone does not help much, but it blocks the simple proof.

*Upper bound (PROVED for equal packet sizes, NUMERICAL otherwise).* Flip the sign of both labels, then reflect about the uniform state. $(|S_y\rangle-|S_{y'}\rangle)/\sqrt2$ is fixed, and $(|S_y\rangle+|S_{y'}\rangle)/\sqrt2$ rotates by $2\theta$ per step, with $\sin\theta=\sqrt{2K/N}$. That gives $\Delta=\sin^2(k\theta)$, so $\epsilon$ is reached after about $\sqrt{\epsilon M/2}$ steps, at 2 queries each. In the script ($N=4096$) Grover never beats the proved bound. A signal above 0.9 needs 6, 10, 16 and 26 queries at $M=4,16,64,256$. Every one of the 120 pairs at $M=16$ behaves alike: $\Delta$ ranges from 0.72 to 0.85, which only reflects packet sizes (part A).

**The round-two conjecture "about $\epsilon\sqrt M$" is only the lower bound.** The best algorithm found costs $\sqrt{\epsilon M}$. The truth lies between the two. CONJECTURE: it is $\Theta(\sqrt{\epsilon M})$. At $\Delta=\Theta(1)$ the two bounds meet at $\Theta(\sqrt M)$, so Theorem A's factor is tight in the oracle model.

**Conclusion (oracle model).** Undoing takes 1 query and every fixed pair needs $\Omega(\epsilon\sqrt M)$. So in this relativised sense, hard interference does not imply hard reversal.

## 3. Gate counts: the counterexample fails for random $f$ and is conditional otherwise

The paper's $C_I$ minimises over all circuits, *including circuits that depend on $f$*. With unlimited dependence the oracle lower bound does not transfer.

* **Truly random $f$: the pair is cheaper (PROVED in outline; constants not tracked).** *Pair:* map $|S_y\rangle$ onto a uniform superposition over $[|S_y|]$ by $O(|S_y|)$ basis-state transpositions of $\mathrm{poly}(n)$ gates each. Then use generic state preparation on $\lceil\log_2\max(|S_y|,|S_{y'}|)\rceil$ qubits, and run the same steps backwards for $y'$. This gives $C_I(\psi_y,\psi_{y'},\tfrac12)\le O\big(\tfrac NM\big)\mathrm{poly}(n)$. *Whole state, by counting:* if one $U$ undoes both $\Psi_f$ and $\Psi_g$ with fidelity at least 0.9, then $|\langle\Psi_f|\Psi_g\rangle|\ge\cos(2\arccos0.9)>0.6$, so $f$ and $g$ agree on more than $0.6N$ inputs. That forces at least $M^{0.6N}/2^N$ distinct circuits. Circuits of $s$ gates from a fine net number $2^{O(s\log(ns))}$. So for most $f$, $C(\Psi_f\to|0\rangle,0.9)=\Omega(N\log M/\log N)$. For $M\gg\mathrm{poly}(n)$ the pair is cheaper than the whole, so **Eq. (53) holds here**.
* **Pseudorandom $f$: conditional.** Undoing costs $\mathrm{poly}(n)$. A counterexample needs *Assumption H*: there is a family $f_\kappa$ of $\mathrm{poly}(n)$ size such that, for most keys $\kappa$ and every pair, $C_I(\psi^\kappa_y,\psi^\kappa_{y'},\epsilon)=n^{\omega(1)}$, **even for circuits that know $\kappa$, $y$ and $y'$.** This is a "for most keys, no circuit" statement, stronger than the usual "for every circuit, most keys". We know of no reduction to a standard assumption; the literature agent should check. Theorem B with advice supports it under a random-oracle heuristic, and only for most pairs.
* **Why an unconditional gate-count example is out of reach (remark, not a theorem).** The pair is fixed by the $s$-gate circuit for $\Psi$ plus two labels, so its description is about $s\log s$ bits. Counting arguments cannot push $C_I$ above that, up to logarithms. Beating $C(\Psi)$ by more than a polynomial would need a super-polynomial lower bound for an explicitly described state, beyond present techniques. The paper's remark about needing no complexity conjecture is right for the inequality it proves. But it also means the inequality cannot be refuted in its own model without one.

## 4. Depth: an unconditional route, but not every pair

Round two's example (cluster state plus readout-basis qubits; see [SIDEWAYS.md](SIDEWAYS.md)) has one pair that needs depth growing with system size, while the whole state has fixed depth. It breaks the paper's proof but not its statement.

**Lemma D (PROVED).** Let $|S\rangle$ be a stabiliser state, measured in commuting Pauli observables $P_1,\dots,P_m$. Any two outcomes $s,s'$ of nonzero probability leave post-measurement states, label qubits included, that are related by a single Pauli string $R$. So $C_I\le n$ single-qubit gates (depth 1), with $\Delta=1$.

*Proof.* The stabiliser group after outcome $s$ is generated by the elements of the old group that commute with every $P_i$, together with $(-1)^{s_i}P_i$. So the groups for $s$ and $s'$ have the same elements up to sign. Because the symplectic form is nondegenerate, a Pauli can anticommute with any chosen subset of an independent generating set, so some $R$ realises the sign change. Then $R$ maps one state to the other, and since $R^2=\pm1$ it maps them back. ∎

This applies inside each readout-basis setting $c$ of round two's construction. So sibling branches are always cheap, and "every pair hard" fails for every measurement-of-a-stabiliser-state route. The script checks this on the 12-qubit cluster state on a $2\times2$ torus: 8 branches of weight 1/8, odd patterns exactly zero, and all 28 sibling pairs related by an X-string on edges, with $|\langle TC_{s'}|X_P|TC_s\rangle|=1.000000000000$ (part D). We found no constant-depth, non-stabiliser state with every pair hard in depth. That remains open.

## 5. Ordinary dynamics, and exponentially many branches

* We did **not** run a brickwork study of "cheapest pair against undo". At 12–14 qubits gate complexity cannot be computed, and the factor in question, at most $\sqrt M\le2^3$, cannot be told apart from constants. Instead we give the analytic Lemma C, plus the Theorem A check on brickwork states.
* What follows when $M\sim e^{cn}$:
  1. Eq. (46) at fixed $\epsilon$ is empty (round two).
  2. Undoing the whole is a pair test only at signal $2/M$.
  3. The worst-case gap between a pair and the whole is $e^{cn/2}$ (Theorem A), and that gap is attained relative to an oracle (Theorem B).
  4. For decoherence that is label-controlled, the gap is at most 2 measured against the preparing circuit (Lemma C). That is not the same as the optimal undo.

  So the paper's irreversibility inference is safe for branching made by records under pointer control. It is not established for macro-branches that are coarse-grainings of scrambled micro-states. Whether thermalising dynamics produces "one-way" coarse-grainings of that kind is the physical question this leaves.

## 6. The repair: test packets, not only pairs

**Def. 4′.** Fine pairs must satisfy $C_D(\psi_i,\psi_j,1-\epsilon)$ small, as before. In addition, **every** two-way split of the labels into packets $P,Q$, with $\psi_P\propto\sum_{i\in P}c_i\psi_i$, must have $C_I(\psi_P,\psi_Q,\epsilon)$ far above the feasibility threshold. Pairs are the special case of packets of size 1, and for $M=2$ the definition is the paper's own.

**Lemma P1, undo ⇒ packet test (PROVED).** Suppose $|\langle0|U\Psi\rangle|\ge\Delta_U$, and let $\eta=\sqrt{2(1-\Delta_U)}$. Then $V=U^\dagger R_0U$ gives $|\langle\psi_Q|V|\psi_P\rangle|\ge2(\sqrt{w_P}-\eta)(\sqrt{w_Q}-\eta)$ at a cost of $2C(U)+O(n)$. If no branch weighs more than 2/3, some split has $w_P\in[\frac13,\frac23]$, giving $\Delta\ge0.94-O(\eta)$. *So if every balanced packet pair is hard at $\Delta=0.9$, undoing is hard, with a factor 2: Eq. (53) is repaired.*

**Lemma P2, whole-state test ⇒ packet test (PROVED).** Let a circuit of $C$ gates give a two-outcome test $E$ with $\mathrm{tr}E\rho-\mathrm{tr}E\rho_{\rm diag}=\delta$. Since $\rho_{\rm diag}=\mathbb E_\sigma|\Psi_\sigma\rangle\langle\Psi_\sigma|$ over uniformly random signs $\sigma\in\{\pm1\}^M$, some $\sigma$ has $\langle\Psi|E|\Psi\rangle-\langle\Psi_\sigma|E|\Psi_\sigma\rangle\ge\delta$. Let $P$ and $Q$ be its $+$ and $-$ sets. The difference equals $4\sqrt{w_Pw_Q}\,\mathrm{Re}\langle\psi_P|E|\psi_Q\rangle$, so $|\langle\psi_P|E|\psi_Q\rangle|\ge\delta/2$. Then $V=1-2E$, built with $2C+1$ gates, has packet proxy $\Delta\ge\delta$. *So if every packet pair is hard at $\delta$, then $\rho$ and $\rho_{\rm diag}$ are hard to tell apart at advantage $\delta$, with no sum over $M^2$ pairs: Eq. (46) and Section 8 are repaired.*

**Is the repair enough, or just "test the whole"?** It is enough for both of the paper's inferences, and it correctly rejects the random-function state: there a balanced packet interferes with 2 queries, by Lemma P1. It is not the same as "undoing is hard". For $M=2$, $C_I$ is a relative cost and can be small while undoing is hard, for example when $\psi_2=X\psi_1$ with $\psi_1$ complex. Up to constants it is equivalent to "for every two-way coarse-graining $\rho_{PQ}$, no cheap circuit tells $\Psi$ from $\rho_{PQ}$". By Lemma P2 this implies indistinguishability from $\rho_{\rm diag}$, and the converse may fail. The honest cost: there are $2^{M-1}$ conditions, and **pairs alone can no longer certify branching** once $M$ exceeds polynomial size.

## What would change our mind

* A cheap circuit that interferes some pair in *every* poly-size state whose labels are readable. That would refute Assumption H and restore Eq. (53) without the factor.
* A reduction of Assumption H to a standard assumption, or a published version of any of Theorems A, B, Lemma D or P1–P2. The literature agent's report decides "KNOWN".
* A proof that "every pair" fails for typical $f$ in the oracle model, which would weaken the relativised counterexample to "most pairs".

## What this leaves open

1. Prove the every-pair version of Theorem B, and close the gap between $\epsilon\sqrt M$ and $\sqrt{\epsilon M}$.
2. Is there a constant-depth, non-stabiliser state with every pair of locally labelled branches needing growing depth? That would be an unconditional counterexample in depth.
3. Do natural thermalising dynamics make "one-way" coarse-grainings, with macro-branches hard to swap although the whole is easy to undo? If not, packets and pairs agree for natural states up to constants, and the repair is a footnote.
4. For practical branch-finding: which small family of packet tests (pairs plus a few coarse splits) certifies Def. 4′ for states of physical interest?
