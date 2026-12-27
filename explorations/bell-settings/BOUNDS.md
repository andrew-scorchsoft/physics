# How much information must the two Bell settings share?

D45 · Mathematical working note · 27 December 2026 · AI-assisted, no specialist review

[Foundations 01](../../papers/foundations/foundations-01/) gives a way to approach one bit of statistical evidence per Bell pair with many pairs and correlated settings. [Foundations 02](../../papers/foundations/foundations-02/) puts a half-bit ceiling on independent settings. Here we ask what the questions in a test between those extremes must tell each player about the other question.

**The restriction works in both directions.** Above the half-entropy ceiling the questions must share information. Yet each player must still be uncertain about the other question. Two identical questions can provide no evidence at all, even if each question consists of a million random bits.

## 1. Statement

Use finite sets of settings and outcomes, local measurements (arbitrary POVMs), and a fixed finite-dimensional bipartite state independent of the settings. Keep all trials. A run can measure many entangled pairs jointly on each side. Alice and Bob cannot communicate. The settings $(X,Y)$ have an arbitrary joint law $\mu$. Logarithms are base two.

Write $P_{xy}$ for the distribution of answers $(A,B)$ at settings $x,y$. A local model draws a shared variable independently of both settings, then each party uses only that variable, their own setting and private randomness. For the whole run define

$$
E=\min_{Q\text{ local}}\sum_{xy}\mu(x,y)D(P_{xy}\Vert Q_{xy}),
\qquad D(P\Vert Q)=\sum_{a,b}P(a,b)\log_2\frac{P(a,b)}{Q(a,b)}.
$$

Ignore zero-weight pairs and zero target probabilities. Positive target mass with zero model mass costs infinity. The local polytope is compact and contains a full-support model. This is statistical strength at the specified setting distribution. It measures evidence against local explanations in expectation. A single observed transcript need not supply that many bits.

**Proposed theorem.** Let $S$ be the entanglement entropy of a pure state. For either $h=H(Y\mid X)$ or $h=H(X\mid Y)$,

$$
2E\le S+I(X;Y),\qquad
E\le -\log_2\!\left[2^{-S}+(1-2^{-S})2^{-h}\right].
\tag{1}
$$

For $S=0$ this forces $E=0$. For $S>0$ the finite alphabet forces $E<S$. In this positive-entropy case put

$$
C=\max(0,2E-S),\qquad
L=\log_2\frac{2^S-1}{2^{S-E}-1}.
$$

Inverting (1) gives $I(X;Y)\ge C$ and both conditional entropies at least $L\ge E$. The chain rule then gives

$$
H(X),H(Y)\ge L+C,\qquad H(X,Y)\ge 2L+C.
\tag{2}
$$

Here $I(X;Y)$ refers to the two settings themselves. A local model's hidden variable remains independent of their joint value. For example, aiming for 90 bits of evidence on 100 ideal Bell pairs requires at least 80 bits of mutual information between settings and over 90 bits of conditional entropy in each direction. Each setting therefore needs over 170 bits of entropy. These are necessary conditions. We have no strategy attaining those numbers.

## 2. Proof of the shared-information bound

Let $R_{xy}=P_A(\cdot\mid x)P_B(\cdot\mid y)$, a local model by no signalling. Write $I_{xy}=D(P_{xy}\Vert R_{xy})$ for the outcome mutual information at fixed settings and $M=\sum\mu(x,y)I_{xy}$. Then $E\le M$.

### One advance measurement

We give the step from F02, Theorem 1, before it invokes setting independence. Given Alice's setting $x$, let $p_a$ be her outcome probabilities and $\beta_a$ Bob's conditional states. Suppress $x$ in this notation. The average $\rho_B=\sum_a p_a\beta_a$ is independent of $x$. Fix a setting $z$ for Bob and write $\mathcal N_z$ for the channel measuring it and recording the classical result.

By [Sutter, Berta and Tomamichel, Corollary 4.2](https://arxiv.org/pdf/1604.03023), a recovery map $\mathcal R_z$ depending only on $\rho_B,\mathcal N_z$ satisfies

$$
D_{\rm M}(\beta_a\Vert\mathcal R_z\mathcal N_z(\beta_a))
\le D(\beta_a\Vert\rho_B)
-D(\mathcal N_z(\beta_a)\Vert\mathcal N_z(\rho_B)).
$$

Here the left side is measured relative entropy, which upper bounds the classical divergence for any one actual measurement. On the right, state relative entropy uses the trace of the first state times the difference of the logarithms. Every positive-probability $\beta_a$ is supported on $\rho_B$. Restrict to that support and omit zero-probability outcomes of $z$.

Define $Q^z$ as follows. Share a result $c$ drawn from $\mathcal N_z(\rho_B)$. Alice samples from the conditional law of her answer given $c$ at $(x,z)$. Bob uses the actual $y$ on the state recovered from $c$. This specifies a local response distribution. Given Alice's outcome $a$, the law of $c$ is $\mathcal N_z(\beta_a)$ by Bayes' rule, so Bob's effective state is $\mathcal R_z\mathcal N_z(\beta_a)$. Alice's marginal agrees exactly with the target.

Average the last display over $a$. The two terms on the right average to $S(\rho_B)-\sum_a p_a S(\beta_a)\le S$ and $I_{xz}$, respectively, using von Neumann entropies. Thus for **every** actual $y$,

$$
D(P_{xy}\Vert Q^z_{xy})\le S-I_{xz}.
\tag{3}
$$

In particular $I_{xz}\le S$, including for settings the experiment never pairs.

### One mixture for the whole experiment

Use the local model $Q=\sum_z \mu_Y(z) Q^z$. For a supported $(x,y)$ compare the two distributions on $(z,a,b)$

$$
\mu(z\mid x)P_{xy}(a,b)
\quad\text{and}\quad
\mu_Y(z)Q^z_{xy}(a,b).
$$

Only the target side of the comparison uses $\mu(z\mid x)$. Making the model choose its shared $z$ this way would invalidate locality. Marginalisation, the chain rule for relative entropy and (3) give

$$
D(P_{xy}\Vert Q_{xy})
\le D(\mu(\cdot\mid x)\Vert\mu_Y)+S-\sum_z \mu(z\mid x) I_{xz}.
$$

Average under $\mu$. The first term contributes $I(X;Y)$ and the last sum contributes $M$. Hence $E\le I(X;Y)+S-M$. Add $E\le M$ for the first part of (1).

## 3. Proof of the remaining-uncertainty bound

Share a table with independent entries $b_z$, one per Bob setting, drawn from Bob's correct marginals. Bob returns $b_y$. Alice privately guesses $z$ from $\mu(\cdot\mid x)$, independently of the table. She samples her answer using the true conditional law given Bob's answer $b_z$ at $(x,z)$. Specify arbitrary replies on null events.

At fixed $x,y$ the guess is right with probability $t=\mu(y\mid x)$. On a hit the pair has law $P_{xy}$. On a miss $b_y$ is independent of the entry Alice consulted and her averaged marginal is still correct by no signalling. The local law is exactly

$$
tP_{xy}+(1-t)R_{xy}.
$$

Unlike a detection-loophole simulation, the table returns outcomes on every trial. The immediate pointwise domination by $tP_{xy}$ gives $E\le H(Y\mid X)$ even for a general no-signalling box.

For the finite correction take $V=\log_2(P_{xy}/R_{xy})$ on the support of $P_{xy}$. Its mean under $P_{xy}$ is $I_{xy}$. The function $v\mapsto-\log_2[t+(1-t)2^{-v}]$ is increasing and concave (allowing constant cases). Jensen's inequality and (3) give

$$
D(P_{xy}\Vert tP_{xy}+(1-t)R_{xy})
\le -\log_2[t+(1-t)2^{-I_{xy}}]
\le -\log_2[2^{-S}+(1-2^{-S})t].
$$

Substitute $t=2^{-u}$. The last expression is concave in $u$ by the same log-sum inequality. Its average is bounded above by its value at $\mathbb E u=H(Y\mid X)$. Swap the parties to finish (1).

The guessing technique has a precedent in [Massar and Pironio, Theorem 1](https://arxiv.org/pdf/quant-ph/0210103). The mixture inequality is standard, see [Kolchinsky and Tracey, derivation of Eq. (13)](https://arxiv.org/pdf/1706.02419). [The separate search](PRIOR.md) describes what these results already cover.

### Mixed states

Both bounds hold with $S$ replaced by entanglement of formation. Indeed, take any pure-state decomposition with probabilities $w_i$ and entropies $S_i$. For the same measurements and settings, mix the components' best local models with those probabilities. The mixture remains local. Joint convexity of divergence gives $E\le\sum_i w_i E_i$. At fixed $h$ the second ceiling in (1) is a concave increasing function of $S$, by symmetry in $h,S$. The first is affine. Both therefore hold at $\sum_i w_i S_i$. Take the infimum over decompositions and use continuity. The entanglement of formation here is for the entire measured state, without any additivity assumption.

## 4. How close to one bit per pair?

A published result already rules out the target $E \ge n-O(1)$ for all large $n$ on $n$ maximally entangled qubit pairs. Let $d=2^n$ for $n\ge 1$ Bell pairs. [Kotowski and Oszmaniec, Eq. (17) and Proposition 4(i)](https://arxiv.org/pdf/2501.09339) supply a local model for the isotropic state with visibility

$$
t=\frac{0.02}{d}\sum_{k=2}^d\frac1k.
$$

Under the same local POVMs the white-noise component has law $R_{xy}$ because the original marginals are maximally mixed. Thus the same mixture estimate, now with $S=n$ and constant $t$, gives

$$
E\le n-\log_2(1+(d-1)t)=n-\log_2 n+O(1).
$$

This consequence uses their model and holds even without a setting budget. It leaves room for $E/n\to1$. For that goal (2) already requires at least $2n-o(n)$ bits per side and $3n-o(n)$ jointly. F01's Theorem 10 uses a uniform coset among $2^{2^n}/2^n$ cosets on each side, hence $2^n-n$ bits per setting. These counts concern the distribution of questions, not the cost of implementing the measurements.

## 5. Finite checks and failure cases

Run `python explorations/bell-settings/check_bounds.py` from the repository root with Python 3.10 or later. It uses the standard library and synthetic probabilities only.

* For twelve CHSH tests, the script exhibits a local mixture $Q$ and checks all 16 deterministic vertices $V$. The maximum $m$ of $\sum_{xyab}\mu(x,y)P_{xy}(a,b)V_{xy}(a,b)/Q_{xy}(a,b)$ bounds the same expression for all local models by linearity. Ignore zero-weight settings. Jensen applied to the log likelihood ratio bounds the gap from optimality by $\log_2 m$. The numerical gap is below $10^{-10}$ bits in every case.
* The ideal uniform case gives 0.04627385 bits, also checked against the binary divergence to a win probability of 3/4. Perfectly matched settings give zero. A 0.85 visibility tests the same constructions on a noisy state using the one-bit reduced entropy ceiling. This checks neither a formula for entanglement of formation nor a general recovery channel.
* A three-setting negative control uses the three Pauli bases with conjugate bases on the opposite side. Omitting the input-dependence term makes the estimate for the **specific advance mixture** fail. It does not show that every local model fails the independent-setting ceiling.

These bounds make no prediction of a laboratory outcome. Communication, a preparation correlated with the settings or discarding trials based on outcomes can take the data outside the theorem.

## What remains open

Can $n$ Bell pairs supply $n-O(\log n)$ bits of evidence with only $O(n)$ bits of entropy per setting? Even $n-o(n)$ at that setting cost would close a substantial gap. A small alphabet would suffice, but a low-entropy distribution on a large alphabet could also work. Any proposed compression must preserve statistical strength, since a large ratio of game biases alone does not certify it.
